"""DEM feature tracking with Lagrangian elevation sampling. See README.md.

Dependencies: GDAL, numpy, scipy, opencv-python-headless. No input is modified.
Edit user_settings.py, then run: python Landslide_DEM_3D_Displacment_v2.py
For another project: add --settings path/to/project_settings.py
"""
from __future__ import annotations

import argparse
import csv
from copy import deepcopy
from datetime import date
import hashlib
import json
import math
import numbers
import runpy
from pathlib import Path
import time

import cv2
import numpy as np
from scipy import ndimage as ndi
from osgeo import gdal, osr, ogr
from displacement_uncertainty import (DEFAULT_UNCERTAINTY, resolve_uncertainty,
    uncertainty_settings, evaluate_uncertainty, detection_mask)

gdal.UseExceptions()
cv2.setNumThreads(1)

# All project inputs are in user_settings.py (or the file passed to --settings).
# Defaults below support the model internals; do not edit them for a project.
# User inputs override the selected preset, which overrides internal defaults.
SCREENING_FILTERS = (
    "filter_texture", "filter_correlation", "filter_peak_margin",
    "filter_search_boundary", "filter_subpixel", "filter_forward_backward",
    "filter_horizontal_limit")
SCREENING_PRESETS = {
    "standard": dict(min_correlation=.60, min_peak_margin=.05,
                     min_texture_std=.03, max_fb_error_px=.75),
    "low_peak_margin": dict(min_correlation=.60, min_peak_margin=.02,
                   min_texture_std=.03, max_fb_error_px=.75),
    "relaxed": dict(min_correlation=.50, min_peak_margin=.01,
                    min_texture_std=.01, max_fb_error_px=1.0),
    "strict": dict(min_correlation=.75, min_peak_margin=.08,
                   min_texture_std=.05, max_fb_error_px=.50),
}
SCREENING_KEYS = ("screening_preset", *SCREENING_FILTERS, "min_correlation",
                  "min_peak_margin", "min_texture_std", "max_fb_error_px",
                  "peak_exclusion_px", "max_subpixel_offset_px")

DEFAULTS = dict(resolution_m=None, grid_spacing_m=10, template_size_m=31,
                max_horizontal_m=50, smooth_sigma_m=1, tpi_scales_m=[3, 10],
                openness_radius_m=10, resampling="auto", min_correlation=0.6,
                min_peak_margin=0.05, peak_exclusion_px=2,
                max_fb_error_px=0.75, min_texture_std=0.03, max_subpixel_offset_px=.75,
                screening_preset="standard", boundary_recovery=True,
                **dict.fromkeys(SCREENING_FILTERS, True),
                z_scale_1=1, z_scale_2=1, z_offset_1=0, z_offset_2=0,
                stable_mask=None, stable_mask_layer=None,
                uncertainty=deepcopy(DEFAULT_UNCERTAINTY),
                max_coreg_shift_m=10, save_features=True, max_grid_cells=40000000,
                methods={"slope": {"slope": 1},
                         "multiscale": {"slope": 0.5, "tpi_3": 0.25, "tpi_10": 0.25}})


def resolve_config(user):
    """Expand a preset, then let explicit values win; never mutate the input."""
    preset = user.get("screening_preset", DEFAULTS["screening_preset"])
    if not isinstance(preset, str) or preset not in SCREENING_PRESETS:
        raise ValueError(f"screening_preset must be one of {tuple(SCREENING_PRESETS)}")
    cfg = deepcopy(DEFAULTS | SCREENING_PRESETS[preset] | user)
    cfg["uncertainty"] = resolve_uncertainty(user.get("uncertainty"))
    return cfg


def screening_settings(cfg):
    """Effective controls, also recorded alongside outputs for interpretation."""
    return {key: cfg.get(key, DEFAULTS[key]) for key in SCREENING_KEYS}


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False), encoding="utf-8")


def stats(a):
    a = np.asarray(a)
    a = a[np.isfinite(a)]
    if not a.size:
        return {"count": 0}
    med = np.median(a)
    return dict(count=int(a.size), median=float(med),
                nmad=float(1.4826 * np.median(np.abs(a-med))),
                p05=float(np.percentile(a, 5)), p95=float(np.percentile(a, 95)))


def prior_flags(folder, horiz, az, gt, srs, cfg):
    """Priors are review flags, not an imposed movement field."""
    if cfg.get("expected_horizontal_m") is not None:
        flag = np.where(np.isfinite(horiz),(horiz>cfg["expected_horizontal_m"]).astype(np.float32),np.nan)
        write_tif(folder/"above_expected_displacement.tif",flag,gt,srs,
                  ["1_requires_review_0_within_expected_range"])
    if cfg.get("expected_azimuth_range"):
        low,high = cfg["expected_azimuth_range"]
        within = (az>=low)&(az<=high) if low<=high else (az>=low)|(az<=high)
        valid = np.isfinite(az)&(horiz>=cfg.get("direction_check_min_m",0.5))
        flag = np.where(valid,(~within).astype(np.float32),np.nan)
        write_tif(folder/"direction_review.tif",flag,gt,srs,
                  ["1_outside_expected_direction_0_inside_nan_too_small_or_invalid"])


def direction_filtered(folder, arrays, z1, gt, ogt, srs, xx, yy, cc, days, cfg,
                       uncertainty=None, uncertainty_model=None, prefix=""):
    if not cfg.get("azimuth_filter"):
        return
    low,high = cfg["azimuth_filter"]
    az=arrays[9]
    within = (az>=low)&(az<=high) if low<=high else (az>=low)|(az<=high)
    filtered=[np.where(within,a,np.nan) for a in arrays]
    names=["dx_m","dy_m","dz_m","horizontal_m","magnitude_3d_m","vx_m_per_year",
           "vy_m_per_year","vz_m_per_year","speed_3d_m_per_year","grid_azimuth_deg"]
    output_prefix = f"direction_filtered_{prefix}"
    write_tif(folder/f"{output_prefix}displacement.tif",filtered,ogt,srs,names,
              ["m"]*5+["m/year"]*4+["degree"],
              dict(azimuth_filter=f"{low} to {high} inclusive, grid north",
                   note="Directional selection, not independent validation",
                   uncertainty=json.dumps(uncertainty_model or {})))
    write_vectors_3d(folder/f"{output_prefix}vectors_3d.gpkg",z1,gt,srs,xx,yy,
                     filtered[0],filtered[1],filtered[2],cc,days,uncertainty,uncertainty_model)
    write_qgis_products(folder,filtered,z1,gt,ogt,srs,xx,yy,cc,prefix=output_prefix,
                        uncertainty=uncertainty,uncertainty_model=uncertainty_model)


def clear_detection_products(folder, cfg):
    """Prevent stale optional exports if a user reruns this output folder.

    Only exact generated optional filenames are removed. Unrestricted
    displacement/quality products and input data are untouched.
    """
    names = ["uncertainty.tif"]
    prefixes = ["detected_", "direction_filtered_detected_"]
    # A prior directional layer must not retain old uncertainty fields when a
    # rerun disables both direction selection and uncertainty assessment.
    if not cfg.get("azimuth_filter"):
        prefixes.append("direction_filtered_")
    for prefix in prefixes:
        names.extend(prefix+suffix for suffix in ("displacement.tif", "vectors_3d.gpkg",
                     "displacement_points.gpkg", "displacement_multiband_mperyr.tif"))
    for name in names:
        (folder/name).unlink(missing_ok=True)


def write_detection_subset(folder, arrays, z1, gt, ogt, srs, xx, yy, cc, days,
                           cfg, uncertainty, model):
    """Optional extra products; never zero small components or alter raw vectors."""
    if cfg.get("uncertainty", {}).get("mode", "off") != "subset":
        return
    selected = detection_mask(uncertainty, cfg)
    filtered = [np.where(selected, a, np.nan) for a in arrays]
    names = ["dx_m","dy_m","dz_m","horizontal_m","magnitude_3d_m","vx_m_per_year",
             "vy_m_per_year","vz_m_per_year","speed_3d_m_per_year","grid_azimuth_deg"]
    write_tif(folder/"detected_displacement.tif",filtered,ogt,srs,names,
              ["m"]*5+["m/year"]*4+["degree"],dict(uncertainty=json.dumps(model),
              note="Selection by component detection flags; not a joint 3D confidence test"))
    write_vectors_3d(folder/"detected_vectors_3d.gpkg",z1,gt,srs,xx,yy,
                     filtered[0],filtered[1],filtered[2],cc,days,uncertainty,model)
    write_qgis_products(folder,filtered,z1,gt,ogt,srs,xx,yy,cc,prefix="detected_",
                        uncertainty=uncertainty,uncertainty_model=model)
    direction_filtered(folder,filtered,z1,gt,ogt,srs,xx,yy,cc,days,cfg,
                       uncertainty,model,prefix="detected_")


def horizontal_srs(srs):
    s = srs.Clone()
    s.StripVertical()
    s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return s


def footprint(ds, target):
    """Densify all four affine edges before transforming bounds (rotations supported)."""
    src = horizontal_srs(ds.GetSpatialRef())
    trans = osr.CoordinateTransformation(src, target)
    t = np.linspace(0, 1, 129)
    w, h = ds.RasterXSize, ds.RasterYSize
    pixels = [(u*w, 0) for u in t] + [(u*w, h) for u in t]
    pixels += [(0, u*h) for u in t] + [(w, u*h) for u in t]
    xy = [gdal.ApplyGeoTransform(ds.GetGeoTransform(), c, r) for c, r in pixels]
    pts = np.asarray(trans.TransformPoints(xy))[:, :2]
    if not np.isfinite(pts).all():
        raise ValueError("Non-finite transformed footprint; choose a suitable local CRS")
    return [*pts.min(axis=0), *pts.max(axis=0)]


def write_tif(path, arrays, gt, srs, names, units=None, metadata=None):
    if isinstance(arrays, np.ndarray) and arrays.ndim == 2:
        arrays = [arrays]
    rows, cols = arrays[0].shape
    ds = gdal.GetDriverByName("GTiff").Create(str(path), cols, rows, len(arrays),
            gdal.GDT_Float32, options=["COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES", "BIGTIFF=IF_SAFER"])
    ds.SetGeoTransform(tuple(gt))
    ds.SetProjection(srs.ExportToWkt())
    if metadata:
        ds.SetMetadata({k: str(v) for k, v in metadata.items()})
    for i, (a, name) in enumerate(zip(arrays, names), 1):
        b = ds.GetRasterBand(i)
        b.WriteArray(a)
        b.SetNoDataValue(float("nan"))
        b.SetDescription(name)
        if units:
            b.SetUnitType(units[i-1])
    ds.FlushCache()
    ds = None


def add_uncertainty_fields(ds, layer, uncertainty, model):
    """Unknown component uncertainties are NULL in GPKG, never false/zero."""
    if model is not None:
        ds.SetMetadataItem("uncertainty_model", json.dumps(model, allow_nan=False))
    for key in uncertainty or {}:
        kind = ogr.OFTInteger if key.startswith("detected_") else ogr.OFTReal
        layer.CreateField(ogr.FieldDefn(key, kind))


def set_uncertainty_fields(feature, uncertainty, j, i):
    for key, array in (uncertainty or {}).items():
        value = array[j, i]
        if np.isfinite(value):
            feature.SetField(key, int(value) if key.startswith("detected_") else float(value))


def write_vectors_3d(path, z1, gt, srs, xx, yy, dx, dy, dz, cc, days,
                     uncertainty=None, uncertainty_model=None):
    """True 3D line geometry at unexaggerated scale; zero vectors remain in rasters."""
    driver = ogr.GetDriverByName("GPKG")
    if Path(path).exists():
        driver.DeleteDataSource(str(path))
    ds = driver.CreateDataSource(str(path))
    layer = ds.CreateLayer("displacement_3d",srs,ogr.wkbLineString25D)
    for field in ("dx_m","dy_m","dz_m","length_m","speed_m_yr","ncc"):
        layer.CreateField(ogr.FieldDefn(field,ogr.OFTReal))
    add_uncertainty_fields(ds, layer, uncertainty, uncertainty_model)
    layer.StartTransaction()
    for j,i in zip(*np.where(np.isfinite(dx))):
        x,y = gdal.ApplyGeoTransform(gt,float(xx[i])+0.5,float(yy[j])+0.5)
        z = float(z1[yy[j],xx[i]])
        vx,vy,vz = float(dx[j,i]),float(dy[j,i]),float(dz[j,i])
        length = math.sqrt(vx*vx+vy*vy+vz*vz)
        geom = ogr.Geometry(ogr.wkbLineString25D)
        geom.AddPoint(x,y,z)
        geom.AddPoint(x+vx,y+vy,z+vz)
        feature = ogr.Feature(layer.GetLayerDefn())
        feature.SetGeometry(geom)
        for key,val in zip(("dx_m","dy_m","dz_m","length_m","speed_m_yr","ncc"),
                           (vx,vy,vz,length,length*365.25/days,float(cc[j,i]))):
            feature.SetField(key,val)
        set_uncertainty_fields(feature, uncertainty, j, i)
        layer.CreateFeature(feature)
    layer.CommitTransaction()
    ds = None


def write_qgis_products(folder, arrays, z1, gt, ogt, srs, xx, yy, cc, prefix="",
                        uncertainty=None, uncertainty_model=None):
    """Legacy four-band compatibility plus PointZ for QGIS vector-field symbols."""
    a=arrays
    corr=np.where(np.isfinite(a[0]),cc,np.nan)
    write_tif(folder/f"{prefix}displacement_multiband_mperyr.tif",[a[4],a[8],a[9],corr],ogt,srs,
              ["Magnitude","mperyr","Azimuth","Corr"],["m","m/year","degree","1"],
              dict(note="Legacy four-band order; Magnitude is 3D length, not plan-view arrow length",
                   uncertainty=json.dumps(uncertainty_model or {})))
    path=folder/f"{prefix}displacement_points.gpkg"
    driver=ogr.GetDriverByName("GPKG")
    if path.exists():
        driver.DeleteDataSource(str(path))
    ds=driver.CreateDataSource(str(path))
    layer=ds.CreateLayer("displacement_points",srs,ogr.wkbPoint25D)
    fields=["Magnitude","Rate","Azimuth","Corr","dx_m","dy_m","dz_m","Horizontal",
            "HorizRate","vx_m_yr","vy_m_yr","vz_m_yr","Z_Start","Z_End","X_End","Y_End"]
    for name in fields:
        layer.CreateField(ogr.FieldDefn(name,ogr.OFTReal))
    add_uncertainty_fields(ds, layer, uncertainty, uncertainty_model)
    layer.StartTransaction()
    for j,i in zip(*np.where(np.isfinite(a[0]))):
        x,y=gdal.ApplyGeoTransform(gt,float(xx[i])+.5,float(yy[j])+.5)
        z=float(z1[yy[j],xx[i]])
        geom=ogr.Geometry(ogr.wkbPoint25D)
        geom.AddPoint(x,y,z)
        feat=ogr.Feature(layer.GetLayerDefn())
        feat.SetGeometry(geom)
        vals=[a[4][j,i],a[8][j,i],a[9][j,i],cc[j,i],a[0][j,i],a[1][j,i],a[2][j,i],
              a[3][j,i],np.hypot(a[5][j,i],a[6][j,i]),a[5][j,i],a[6][j,i],a[7][j,i],
              z,z+float(a[2][j,i]),x+float(a[0][j,i]),y+float(a[1][j,i])]
        for key,val in zip(fields,vals):
            if np.isfinite(val):
                feat.SetField(key,float(val))
        set_uncertainty_fields(feat, uncertainty, j, i)
        layer.CreateFeature(feat)
    layer.CommitTransaction()
    ds=None


def align(cfg, out):
    datasets = [gdal.Open(cfg[k]) for k in ("dem1", "dem2")]
    for ds in datasets:
        if not ds.GetSpatialRef():
            raise ValueError(f"Missing CRS: {ds.GetDescription()}; supply correctly tagged data")
        if ds.RasterCount != 1:
            raise ValueError("Each input must contain one elevation band")
    srs = horizontal_srs(datasets[0].GetSpatialRef())
    if cfg.get("target_crs"):
        srs = osr.SpatialReference()
        srs.SetFromUserInput(cfg["target_crs"])
        srs = horizontal_srs(srs)
    if not srs.IsProjected() or abs(srs.GetLinearUnits()-1) > 1e-8:
        raise ValueError("Target CRS must be projected in metres; set target_crs to a local metric CRS")
    info = []
    nominal_res = []
    for ds in datasets:
        # Suggested output resolution is in TARGET units, not raw geographic degrees/feet.
        vrt = gdal.Warp("", ds, format="VRT", srcSRS=horizontal_srs(ds.GetSpatialRef()).ExportToWkt(),
                        dstSRS=srs.ExportToWkt())
        nominal_res.append(max(abs(vrt.GetGeoTransform()[1]), abs(vrt.GetGeoTransform()[5])))
        b = ds.GetRasterBand(1)
        info.append(dict(path=ds.GetDescription(), size=[ds.RasterXSize, ds.RasterYSize],
                         geotransform=list(ds.GetGeoTransform()), crs_wkt=ds.GetProjection(),
                         nodata=str(b.GetNoDataValue()), unit=b.GetUnitType(),
                         scale=b.GetScale(), offset=b.GetOffset(), metadata=ds.GetMetadata(),
                         projected_nominal_resolution_m=nominal_res[-1]))
    res = float(cfg["resolution_m"] or max(nominal_res))
    bounds = [footprint(ds, srs) for ds in datasets]
    xmin, ymin = np.max(np.array(bounds)[:, :2], axis=0)
    xmax, ymax = np.min(np.array(bounds)[:, 2:], axis=0)
    if cfg.get("bounds"):
        x0, y0, x1, y1 = cfg["bounds"]
        xmin, ymin, xmax, ymax = max(xmin,x0), max(ymin,y0), min(xmax,x1), min(ymax,y1)
    # Anchor to reference origin when already in target CRS; snap inward to complete cells.
    ref = datasets[0]
    if horizontal_srs(ref.GetSpatialRef()).IsSame(srs) and ref.GetGeoTransform()[2] == ref.GetGeoTransform()[4] == 0:
        ax, ay = ref.GetGeoTransform()[0], ref.GetGeoTransform()[3]
    else:
        ax = ay = 0.0
    xmin = ax + math.ceil((xmin-ax)/res-1e-8)*res
    xmax = ax + math.floor((xmax-ax)/res+1e-8)*res
    ymin = ay + math.ceil((ymin-ay)/res-1e-8)*res
    ymax = ay + math.floor((ymax-ay)/res+1e-8)*res
    width, height = round((xmax-xmin)/res), round((ymax-ymin)/res)
    if min(width, height) <= 0:
        raise ValueError("No overlap after transformation/grid snapping")
    if width*height > cfg["max_grid_cells"]:
        raise ValueError("Grid exceeds max_grid_cells: choose coarser resolution or bounds")
    gt = (xmin, res, 0, ymax, 0, -res)
    arrays = []
    for i, ds in enumerate(datasets, 1):
        alg = cfg["resampling"]
        if alg == "auto":
            alg = "average" if res > 1.25*nominal_res[i-1] else "bilinear"
        opts = dict(format="MEM", outputBounds=[xmin,ymin,xmax,ymax], width=width, height=height,
                    srcSRS=horizontal_srs(ds.GetSpatialRef()).ExportToWkt(), dstSRS=srs.ExportToWkt(),
                    resampleAlg=alg, outputType=gdal.GDT_Float32, dstNodata=float("nan"),
                    overviewLevel="NONE", errorThreshold=0,
                    warpOptions=["INIT_DEST=NO_DATA", "UNIFIED_SRC_NODATA=YES"])
        warp = gdal.Warp("", ds, **opts)
        a = warp.ReadAsArray().astype(np.float32)
        b = ds.GetRasterBand(1)
        # GDAL warp does not unpack scale/offset metadata. Do so explicitly once.
        a = (a*(b.GetScale() if b.GetScale() is not None else 1) +
             (b.GetOffset() if b.GetOffset() is not None else 0))
        unit = b.GetUnitType().lower().strip()
        if unit not in ("", "m", "metre", "meter", "metres", "meters") and cfg[f"z_scale_{i}"] == 1:
            raise ValueError(f"Elevation unit {unit!r} requires explicit z_scale_{i} to metres")
        a = a*cfg[f"z_scale_{i}"] + cfg[f"z_offset_{i}"]
        a[~np.isfinite(a)] = np.nan
        arrays.append(a)
        info[i-1]["resampling"] = alg
        info[i-1]["valid_aligned_cells"] = int(np.isfinite(a).sum())
        write_tif(out/f"aligned_dem{i}.tif", a, gt, srs, [f"elevation_{i}"], ["m"])
    if not np.any(np.isfinite(arrays[0]) & np.isfinite(arrays[1])):
        raise ValueError("Bounding boxes overlap but valid data do not")
    return arrays, gt, srs, info


def sample(a, r, c):
    return ndi.map_coordinates(a, [np.atleast_1d(r), np.atleast_1d(c)], order=1,
                               mode="constant", cval=np.nan, prefilter=False)


def load_stable_mask(path, shape, gt, srs, layer_name=None):
    """Align a 1-valued raster or polygon interiors to the working DEM grid."""
    path = str(path)
    rows, cols = shape
    target = horizontal_srs(srs)
    # Probe raster support quietly; ordinary vector files are not raster datasets.
    gdal.PushErrorHandler("CPLQuietErrorHandler")
    try:
        try:
            raster = gdal.OpenEx(path, gdal.OF_RASTER | gdal.OF_READONLY)
        except RuntimeError:
            raster = None
    finally:
        gdal.PopErrorHandler()
    grid = gdal.GetDriverByName("MEM").Create("", cols, rows, 1, gdal.GDT_Byte)
    grid.SetGeoTransform(tuple(gt))
    grid.SetProjection(target.ExportToWkt())
    grid.GetRasterBand(1).Fill(0)
    if raster is not None:
        if layer_name is not None:
            raise ValueError("STABLE_MASK_LAYER applies only to polygon datasets")
        if raster.RasterCount != 1 or raster.GetSpatialRef() is None:
            raise ValueError("Stable raster must have one band and a defined CRS")
        # Warp floating values before comparing with 1; byte rounding could turn
        # other source values into stable cells. Preserve source NoData exclusion.
        aligned = gdal.GetDriverByName("MEM").Create("", cols, rows, 1, gdal.GDT_Float64)
        aligned.SetGeoTransform(tuple(gt))
        aligned.SetProjection(target.ExportToWkt())
        aligned.GetRasterBand(1).Fill(float("nan"))
        gdal.Warp(aligned, raster, srcSRS=horizontal_srs(raster.GetSpatialRef()).ExportToWkt(),
                  dstSRS=target.ExportToWkt(), resampleAlg="near", dstNodata=float("nan"),
                  errorThreshold=0, overviewLevel="NONE")
        mask = aligned.ReadAsArray() == 1
        info = dict(kind="raster", path=path, selection="valid cells equal to 1")
    else:
        vector = ogr.Open(path)
        if vector is None:
            raise ValueError(f"Cannot open stable mask as a raster or polygon dataset: {path}")
        if layer_name is None:
            if vector.GetLayerCount() != 1:
                raise ValueError("Stable polygon dataset has multiple layers; set STABLE_MASK_LAYER")
            layer = vector.GetLayer(0)
        else:
            layer = vector.GetLayerByName(layer_name)
        if layer is None:
            raise ValueError(f"Stable polygon layer not found: {layer_name}")
        if layer.GetSpatialRef() is None:
            raise ValueError("Stable polygon layer must have a defined CRS")
        source = horizontal_srs(layer.GetSpatialRef())
        transform = osr.CoordinateTransformation(source, target)
        driver = "MEM" if int(gdal.VersionInfo()) >= 3110000 else "Memory"
        memory = ogr.GetDriverByName(driver).CreateDataSource("")
        polygons = memory.CreateLayer("stable", srs=target, geom_type=ogr.wkbUnknown)
        count = 0
        for feature in layer:
            geom = feature.GetGeometryRef()
            if geom is None or geom.IsEmpty():
                raise ValueError(f"Stable feature {feature.GetFID()} has empty geometry")
            if ogr.GT_Flatten(geom.GetGeometryType()) not in (ogr.wkbPolygon, ogr.wkbMultiPolygon):
                raise ValueError("Stable layer must contain only Polygon or MultiPolygon features")
            if not geom.IsValid():
                raise ValueError(f"Stable feature {feature.GetFID()} is invalid; repair its geometry")
            geom = geom.Clone()
            geom.FlattenTo2D()
            if geom.Transform(transform) != 0 or not np.isfinite(geom.GetEnvelope()).all():
                raise ValueError("Stable polygon transformation failed")
            if not geom.IsValid():
                raise ValueError("Stable polygon is invalid after CRS transformation")
            item = ogr.Feature(polygons.GetLayerDefn())
            item.SetGeometry(geom)
            if polygons.CreateFeature(item) != 0:
                raise ValueError("Could not prepare stable polygon for rasterization")
            count += 1
        if not count:
            raise ValueError("Stable polygon layer contains no features")
        if gdal.RasterizeLayer(grid, [1], polygons, burn_values=[1],
                               options=["ALL_TOUCHED=FALSE"]) != 0:
            raise ValueError("Could not rasterize stable polygons")
        mask = grid.ReadAsArray() == 1
        info = dict(kind="polygon", path=path, layer=layer.GetName(), features=count,
                    selection="all features; cell centres inside polygons, excluding holes")
    if not mask.any():
        raise ValueError("Stable mask selects no cells on the working DEM grid")
    info["selected_grid_cells"] = int(mask.sum())
    return mask, info


def coregister(z1, z2, mask, res, max_shift):
    """Robust small-translation gradient fit ONLY on user-designated stable terrain.

    Fit z2(row+dr,col+dc)+dz ~= z1(row,col). No rotation/tilt is fitted.
    The user must exclude glaciers, landslides, vegetation and real surface change.
    """
    valid = ndi.binary_erosion(mask & np.isfinite(z1) & np.isfinite(z2), iterations=3)
    rr, cc = np.where(valid)
    if len(rr) < 500:
        raise ValueError("Stable mask requires at least 500 interior valid cells")
    stride = max(1, len(rr)//100000)
    rr, cc = rr[::stride], cc[::stride]
    gr, gc = np.gradient(z2)
    shift = np.zeros(3)
    before = stats(z2[rr,cc]-z1[rr,cc])
    for _ in range(20):
        r, c = rr+shift[0], cc+shift[1]
        residual = z1[rr,cc] - (sample(z2,r,c)+shift[2])
        design = np.column_stack([sample(gr,r,c), sample(gc,r,c), np.ones(len(rr))])
        good = np.isfinite(residual) & np.isfinite(design).all(axis=1)
        if good.sum() < 500:
            raise ValueError("Insufficient valid stable terrain during coregistration")
        A, b = design[good], residual[good]
        med = np.median(b)
        scale = max(1.4826*np.median(np.abs(b-med)), 0.01)
        w = np.minimum(1, 1.5*scale/np.maximum(np.abs(b-med),1e-9))
        A, b = A*np.sqrt(w[:,None]), b*np.sqrt(w)
        if np.linalg.cond(A) > 1e4:
            raise ValueError("Stable terrain gradients cannot constrain horizontal registration")
        delta = np.linalg.lstsq(A,b,rcond=None)[0]
        shift += delta
        if np.hypot(*shift[:2])*res > max_shift or abs(shift[2]) > max_shift:
            raise ValueError("Coregistration exceeded max_coreg_shift_m")
        if np.linalg.norm(delta) < 1e-3:
            break
    after = stats(sample(z2,rr+shift[0],cc+shift[1])+shift[2]-z1[rr,cc])
    if after["nmad"] > before["nmad"]*1.05+0.001:
        raise ValueError("Stable-terrain registration worsened NMAD")
    corrected = ndi.shift(z2, (-shift[0],-shift[1]), order=1,
                          mode="constant", cval=np.nan, prefilter=False)+shift[2]
    return corrected, dict(sample_offset_row_px=float(shift[0]), sample_offset_col_px=float(shift[1]),
                          added_z_m=float(shift[2]), before=before, after=after,
                          note="Training residuals; not independent validation")


def smooth_valid(z, sigma):
    valid = np.isfinite(z)
    radius = int(math.ceil(4*sigma))
    a = ndi.gaussian_filter(np.where(valid,z,0), sigma, radius=radius)
    # No filled values enter accepted derivatives: erode by full filter support.
    good = ndi.minimum_filter(valid, size=2*radius+1, mode="constant", cval=0)
    return a.astype(np.float32), good


def features(z, res, cfg, wanted):
    sm, valid = smooth_valid(z, cfg["smooth_sigma_m"]/res)
    gr, gc = np.gradient(sm, res)
    deriv_valid = ndi.minimum_filter(valid, size=3, mode="constant", cval=0)
    raw = {}
    if "slope" in wanted:
        raw["slope"] = (np.degrees(np.arctan(np.hypot(gr,gc))), deriv_valid)
    if "gradient_x" in wanted:
        raw["gradient_x"] = (gc, deriv_valid)
    if "gradient_y" in wanted:
        raw["gradient_y"] = (-gr, deriv_valid)
    if "curvature" in wanted:
        # Explicitly Laplacian curvature proxy, NOT profile/plan curvature.
        raw["curvature"] = (ndi.laplace(sm)/res**2, deriv_valid)
    for scale in cfg["tpi_scales_m"]:
        key = f"tpi_{scale:g}"
        if key in wanted:
            broad, good = smooth_valid(z, scale/res)
            raw[key] = (sm-broad, valid & good)
    if "openness" in wanted or "negative_openness" in wanted:
        radius = int(math.ceil(cfg["openness_radius_m"]/res))
        sums = [np.zeros_like(sm), np.zeros_like(sm)]
        for dr, dc in ((0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1)):
            hi, lo = np.full_like(sm,-np.inf), np.full_like(sm,np.inf)
            n = max(1, int(math.floor(radius/math.hypot(dr,dc))))
            for k in range(1,n+1):
                shifted = np.roll(sm, (-dr*k,-dc*k), axis=(0,1))
                angle = np.arctan((shifted-sm)/(k*res*math.hypot(dr,dc)))
                hi = np.maximum(hi,angle)
                lo = np.minimum(lo,angle)
            sums[0] += np.pi/2-hi
            sums[1] += np.pi/2+lo
        good = ndi.minimum_filter(valid,size=2*radius+1,mode="constant",cval=0)
        for name, a in zip(("openness","negative_openness"),sums):
            if name in wanted:
                raw[name] = (np.degrees(a/8),good)
    missing = set(wanted)-set(raw)
    if missing:
        raise ValueError(f"Unknown features or missing tpi scale: {missing}")
    result = {}
    for name,(a,good) in raw.items():
        a = a.astype(np.float32)
        a[~good] = np.nan
        result[name] = a
    return result


def standardize_pair(f1, f2, allow_missing=False):
    """Global scaling improves numeric conditioning; NCC still normalizes each chip."""
    for name in f1:
        values = np.concatenate([a[name][::8,::8].ravel() for a in (f1,f2)])
        values = values[np.isfinite(values)]
        if not len(values):
            if allow_missing:
                continue  # Recovery may use shorter-range features on narrow footprints.
            raise ValueError(f"No usable {name} features")
        center = np.median(values)
        scale = max(np.percentile(values,90)-np.percentile(values,10),1e-6)
        for f in (f1,f2):
            f[name] = ((f[name]-center)/scale).astype(np.float32)


def patch(a, r, c, radius):
    """Subpixel chip using bilinear sampling; integer chips are views for speed."""
    if float(r).is_integer() and float(c).is_integer():
        r,c = int(r),int(c)
        if r-radius < 0 or c-radius < 0 or r+radius >= a.shape[0] or c+radius >= a.shape[1]:
            return None
        return a[r-radius:r+radius+1,c-radius:c+radius+1]
    rr,cc = np.mgrid[-radius:radius+1,-radius:radius+1].astype(np.float32)
    return ndi.map_coordinates(a,[rr+r,cc+c],order=1,mode="constant",cval=np.nan,prefilter=False)


def match(f1, f2, r, c, half, search, weights, cfg):
    """Weighted mean of per-band zero-mean NCC surfaces (not raw band stacking)."""
    surface = None
    total = 0
    for name,weight in weights.items():
        t = patch(f1[name],r,c,half)
        s = patch(f2[name],r,c,half+search)
        if t is None or s is None or not np.isfinite(t).all() or not np.isfinite(s).all():
            return None, 1  # strict full support avoids NoData-edge attraction
        texture = float(np.std(t))
        # CCOEFF_NORMED is undefined for constant templates even with filtering
        # off; OpenCV may otherwise report a misleading perfect correlation.
        if texture <= 1e-7 or (cfg.get("filter_texture", True) and texture < cfg["min_texture_std"]):
            continue
        corr = cv2.matchTemplate(s,t,cv2.TM_CCOEFF_NORMED)
        if not np.isfinite(corr).all():
            return None, 4  # mandatory invalid-score guard, even when NCC screening is off
        surface = weight*corr if surface is None else surface+weight*corr
        total += weight
    if surface is None:
        return None, 2
    surface /= total
    if not np.isfinite(surface).all():
        return None, 4  # mandatory guard also covers weighted-score overflow
    iy,ix = np.unravel_index(np.argmax(surface),surface.shape)
    peak = float(surface[iy,ix])
    ex = cfg["peak_exclusion_px"]
    other = surface.copy()
    other[max(0,iy-ex):iy+ex+1,max(0,ix-ex):ix+ex+1] = -np.inf
    competitor = float(np.max(other))
    # No remaining competitor is missing evidence, not infinite confidence.
    margin = peak-competitor if np.isfinite(competitor) else float("nan")
    boundary = iy in (0,2*search) or ix in (0,2*search)
    result = dict(dr=float(iy-search),dc=float(ix-search),cc=peak,margin=margin,
                  subpixel_refined=False, search_boundary_peak=bool(boundary))
    if boundary and cfg.get("filter_search_boundary", True):
        return result, 3
    if cfg.get("filter_correlation", True) and peak < cfg["min_correlation"]:
        return result, 4
    if cfg.get("filter_peak_margin", True) and (not np.isfinite(margin) or margin < cfg["min_peak_margin"]):
        return result, 5
    if boundary:
        # Boundary rejection was explicitly disabled. Missing neighbours cannot
        # support a parabola; retain the integer peak without indexing outside.
        return result, 0
    # Separable three-point parabolic peak fit; reject flat or non-concave peaks.
    offsets = []
    for a,b,d in ((surface[iy,ix-1],peak,surface[iy,ix+1]),
                  (surface[iy-1,ix],peak,surface[iy+1,ix])):
        denom = float(a-2*b+d)
        off = 0.5*float(a-d)/denom if denom < -1e-7 else np.nan
        if not np.isfinite(off) or abs(off) > cfg.get("max_subpixel_offset_px", .75):
            return result, 6 if cfg.get("filter_subpixel", True) else 0
        offsets.append(off)
    result["dc"] += offsets[0]
    result["dr"] += offsets[1]
    result["subpixel_refined"] = True
    return result, 0


def screened_match(f1, f2, r, c, half, search, weights, cfg, res):
    """One shared forward/radial/reverse path for production and diagnostics.

    Disabled checks do not manufacture diagnostic successes. Reverse keys are
    absent if skipped. The caller performs the mandatory finite-height check.
    """
    found, code = match(f1, f2, r, c, half, search, weights, cfg)
    if code == 0 and cfg.get("filter_horizontal_limit", True):
        if np.hypot(found["dc"], found["dr"])*res > cfg["max_horizontal_m"]:
            code = 7
    if code == 0 and cfg.get("filter_forward_backward", True):
        reverse, rev_code = match(f2, f1, r+found["dr"], c+found["dc"], half, search, weights, cfg)
        found["reverse_status_code"] = rev_code
        if rev_code:
            code = 8
        else:
            fb = float(np.hypot(found["dr"]+reverse["dr"], found["dc"]+reverse["dc"]))
            found["fb_px"] = fb
            if fb > cfg["max_fb_error_px"]:
                code = 9
    return found, code


def recovery_stages(weights):
    """Feature subsets ordered by spatial context, never by match quality."""
    stages = [(1, "full", dict(weights))]
    tpi = [key for key in weights if key.startswith("tpi_")]
    if tpi:
        widest = max(tpi, key=lambda key: float(key[4:]))
        compact = {key: weight for key, weight in weights.items() if key != widest}
        if compact:
            stages.append((2, f"without_{widest}", compact))
    local = {key: weight for key, weight in weights.items()
             if key in ("slope", "curvature", "gradient_x", "gradient_y")}
    if local and local != stages[-1][2]:
        stages.append((3, "local_derivatives", local))
    return stages


def search_patch(a, r, c, radius):
    """Pad out-of-array search space with invalid values, never observations."""
    result = patch(a, r, c, radius)
    if result is not None:
        return result
    r, c = int(r), int(c)  # Only integer patches return None from patch().
    result = np.full((2*radius+1, 2*radius+1), np.nan, np.float32)
    r0, r1 = max(0, r-radius), min(a.shape[0], r+radius+1)
    c0, c1 = max(0, c-radius), min(a.shape[1], c+radius+1)
    if r0 < r1 and c0 < c1:
        result[r0-r+radius:r1-r+radius, c0-c+radius:c1-c+radius] = a[r0:r1, c0:c1]
    return result


def candidate_support(f1, f2, r, c, half, search, weights):
    """Support of each candidate chip across all requested bands; no scores used."""
    good = np.ones((2*search+1, 2*search+1), bool)
    for name in weights:
        template = patch(f1[name], r, c, half)
        if template is None or not np.isfinite(template).all():
            return np.zeros_like(good)
        finite = np.isfinite(search_patch(f2[name], r, c, half+search))
        good &= ndi.minimum_filter(finite, size=2*half+1, mode="constant", cval=0)[half:-half, half:-half]
    return good


def recovery_planning_mask(search, res, cfg):
    """Direction helps plan feature support; it never excludes NCC competitors."""
    dr, dc = np.mgrid[-search:search+1, -search:search+1]
    planning = np.ones(dr.shape, bool)
    if cfg.get("filter_horizontal_limit", True):
        planning &= np.hypot(dr, dc)*res <= cfg["max_horizontal_m"]
    if cfg.get("azimuth_filter"):
        low, high = cfg["azimuth_filter"]
        az = np.degrees(np.arctan2(dc, -dr)) % 360
        sector = (az >= low) & (az <= high) if low <= high else (az >= low) | (az <= high)
        planning &= sector | ((dr == 0) & (dc == 0))
    return planning


def supported_surface(f1, f2, r, c, half, search, weights, cfg):
    """NCC scores for fully finite candidate chips inside an incomplete search."""
    good = candidate_support(f1, f2, r, c, half, search, weights)
    if not good.any():
        return None, good, 1
    surface, total = None, 0
    for name, weight in weights.items():
        template = patch(f1[name], r, c, half)
        texture = float(np.std(template))
        if texture <= 1e-7 or (cfg.get("filter_texture", True) and texture < cfg["min_texture_std"]):
            continue
        area = search_patch(f2[name], r, c, half+search)
        # Zeros are computational placeholders only. Every candidate touching
        # one of the invalid cells is excluded from peak and competitor selection.
        area = np.where(np.isfinite(area), area, 0).astype(np.float32)
        corr = cv2.matchTemplate(area, template, cv2.TM_CCOEFF_NORMED)
        if not np.isfinite(corr[good]).all():
            return None, good, 4
        corr = np.where(good, corr, 0)
        surface = weight*corr if surface is None else surface+weight*corr
        total += weight
    if surface is None:
        return None, good, 2
    surface /= total
    if not np.isfinite(surface[good]).all():
        return None, good, 4
    return surface, good, 0


def supported_match(f1, f2, r, c, half, search, weights, cfg):
    """Apply configured peak checks to all supported candidates, in any direction."""
    raw, support, code = supported_surface(f1, f2, r, c, half, search, weights, cfg)
    if code:
        return None, code
    scores = np.where(support, raw, -np.inf)
    iy, ix = np.unravel_index(np.argmax(scores), scores.shape)
    peak = float(scores[iy, ix])
    other = scores.copy()
    ex = cfg["peak_exclusion_px"]
    other[max(0, iy-ex):iy+ex+1, max(0, ix-ex):ix+ex+1] = -np.inf
    competitor = float(np.max(other))
    margin = peak-competitor if np.isfinite(competitor) else float("nan")
    boundary = iy in (0, 2*search) or ix in (0, 2*search)
    found = dict(dr=float(iy-search), dc=float(ix-search), cc=peak, margin=margin,
                 subpixel_refined=False, search_boundary_peak=bool(boundary))
    if boundary and cfg.get("filter_search_boundary", True):
        return found, 3
    if cfg.get("filter_correlation", True) and peak < cfg["min_correlation"]:
        return found, 4
    if cfg.get("filter_peak_margin", True) and (not np.isfinite(margin) or margin < cfg["min_peak_margin"]):
        return found, 5
    if boundary:
        return found, 0
    if not all(support[y, x] for y, x in ((iy, ix-1), (iy, ix+1), (iy-1, ix), (iy+1, ix))):
        return found, 6 if cfg.get("filter_subpixel", True) else 0
    offsets = []
    for a, b, d in ((raw[iy, ix-1], peak, raw[iy, ix+1]),
                    (raw[iy-1, ix], peak, raw[iy+1, ix])):
        denom = float(a-2*b+d)
        off = 0.5*float(a-d)/denom if denom < -1e-7 else np.nan
        if not np.isfinite(off) or abs(off) > cfg.get("max_subpixel_offset_px", .75):
            return found, 6 if cfg.get("filter_subpixel", True) else 0
        offsets.append(off)
    # Axial neighbours alone do not guarantee a finite diagonal corner for
    # bilinear sampling at the refined endpoint. Check the actual endpoint chip.
    for name in weights:
        target = patch(f2[name], r+found["dr"]+offsets[1], c+found["dc"]+offsets[0], half)
        if target is None or not np.isfinite(target).all():
            return found, 6 if cfg.get("filter_subpixel", True) else 0
    found["dc"] += offsets[0]
    found["dr"] += offsets[1]
    found["subpixel_refined"] = True
    return found, 0


def match_with_recovery(f1, f2, r, c, half, search, weights, cfg, res):
    """Keep screened matches; retry only forward or reverse missing-support cases."""
    found, code = screened_match(f1, f2, r, c, half, search, weights, cfg, res)
    initial_code = code
    missing = code == 1 or (code == 8 and found and found.get("reverse_status_code") == 1)
    if not cfg.get("boundary_recovery", True) or not missing:
        return found, code, 0, initial_code
    stages = recovery_stages(weights)
    chosen = stages[-1]
    planning = recovery_planning_mask(search, res, cfg)
    for stage in stages:
        support = candidate_support(f1, f2, r, c, half, search, stage[2])
        if support[planning].all():
            chosen = stage
            break
    stage_id, _, selected_weights = chosen
    found, code = supported_match(f1, f2, r, c, half, search, selected_weights, cfg)
    if code == 0 and cfg.get("filter_horizontal_limit", True):
        if np.hypot(found["dc"], found["dr"])*res > cfg["max_horizontal_m"]:
            code = 7
    if code == 0 and cfg.get("filter_forward_backward", True):
        reverse, reverse_code = supported_match(f2, f1, r+found["dr"], c+found["dc"],
                                                half, search, selected_weights, cfg)
        found["reverse_status_code"] = reverse_code
        if reverse_code:
            code = 8
        else:
            found["fb_px"] = float(np.hypot(found["dr"]+reverse["dr"], found["dc"]+reverse["dc"]))
            if found["fb_px"] > cfg["max_fb_error_px"]:
                code = 9
    return found, code, stage_id, initial_code


STATUS = {0:"accepted", 1:"nodata_or_border", 2:"low_texture", 3:"search_boundary", 4:"low_correlation",
          5:"ambiguous_peak", 6:"invalid_subpixel_peak", 7:"horizontal_limit", 8:"reverse_match_failed",
          9:"forward_backward_error", 10:"invalid_elevation"}


def tracking_indices(shape, margin, step, anchor=None):
    """Optional row/column pixel anchor preserves grid phase across window tests."""
    starts=[margin,margin]
    if anchor is not None:
        if len(anchor)!=2 or any(not np.isfinite(v) or int(v)!=v for v in anchor):
            raise ValueError("grid_anchor_px must be two finite integer row/column indices")
        starts=[margin+(int(v)-margin)%step for v in anchor]
    return tuple(np.arange(start,n-margin,step) for start,n in zip(starts,shape))


def track(z1,z2,f1,f2,gt,srs,cfg,name,weights,out):
    start = time.time()
    # Validate optional accuracy assumptions before expensive tracking work.
    cfg = cfg | {"uncertainty": resolve_uncertainty(cfg.get("uncertainty"))}
    res = gt[1]
    half = max(2, int(round((cfg["template_size_m"]/res-1)/2)))
    search = max(2, math.ceil(cfg["max_horizontal_m"]/res))
    step = max(1, round(cfg["grid_spacing_m"]/res))
    # Same grid for all methods. Borders carry rejection codes, not invented vectors.
    yy,xx = tracking_indices(z1.shape,half+search,step,cfg.get("grid_anchor_px"))
    if min(len(yy),len(xx)) == 0:
        raise ValueError("Overlap smaller than search+template footprint")
    shape = (len(yy),len(xx))
    fields = {k:np.full(shape,np.nan,np.float32) for k in ("dx","dy","dz","cc","margin","fb")}
    diagnostics = {k:np.full(shape,np.nan,np.float32) for k in
                   ("reverse_status_code", "subpixel_refined", "search_boundary_peak",
                    "feature_support_stage")}
    status = np.ones(shape,np.uint8)
    initial_status = np.ones(shape,np.uint8)
    for j,r in enumerate(yy):
        for i,c in enumerate(xx):
            m,code,stage,initial = match_with_recovery(f1,f2,r,c,half,search,weights,cfg,res)
            initial_status[j,i] = initial
            diagnostics["feature_support_stage"][j,i] = stage
            if m:
                fields["cc"][j,i],fields["margin"][j,i] = m["cc"],m["margin"]
                fields["fb"][j,i] = m.get("fb_px", np.nan)
                for key, raster in diagnostics.items():
                    if key != "feature_support_stage":
                        raster[j,i] = m.get(key, np.nan)
            if code == 0:
                dz = float(sample(z2,r+m["dr"],c+m["dc"])[0]-z1[r,c])
                if not np.isfinite(dz):
                    code = 10
                else:
                    fields["dx"][j,i] = m["dc"]*res
                    fields["dy"][j,i] = -m["dr"]*res
                    fields["dz"][j,i] = dz
            status[j,i] = code
        if j % 20 == 0:
            print(f"{name}: row {j+1}/{len(yy)}, accepted {np.count_nonzero(status[:j+1]==0)}",flush=True)
    dx,dy,dz = (fields[k] for k in ("dx","dy","dz"))
    horiz = np.hypot(dx,dy)
    mag = np.sqrt(horiz**2+dz**2)
    az = np.degrees(np.arctan2(dx,dy)) % 360
    az[horiz < 1e-6] = np.nan
    days = (date.fromisoformat(cfg["date2"])-date.fromisoformat(cfg["date1"])).days
    rate = 365.25/days
    # Output pixel CENTRES coincide with the original tracking template centres.
    ogt = (gt[0]+(xx[0]+0.5)*res-step*res/2, step*res, 0,
           gt[3]-(yy[0]+0.5)*res+step*res/2, 0, -step*res)
    folder = out/name
    folder.mkdir(exist_ok=True)
    clear_detection_products(folder, cfg)
    uncertainty, uncertainty_model = evaluate_uncertainty(dx,dy,dz,z2,gt,xx,yy,cfg)
    dump(folder/"uncertainty_model.json",uncertainty_model)
    meta = dict(date1=cfg["date1"],date2=cfg["date2"],interval_days=days,
                azimuth_reference="projected grid north", position="template centre at first epoch",
                interpretation="passes enabled checks only; no field validation",
                screening=json.dumps(screening_settings(cfg)),
                boundary_recovery=str(cfg.get("boundary_recovery", True)),
                feature_support_stages=json.dumps({0: "regular full-support matching", **{
                    code: label for code, label, _ in recovery_stages(weights)}}),
                uncertainty=json.dumps(uncertainty_model, allow_nan=False),
                reverse_note="NaN means reverse error was not evaluated, not zero error")
    arrays = [dx,dy,dz,horiz,mag,dx*rate,dy*rate,dz*rate,mag*rate,az]
    names = ["dx_m","dy_m","dz_m","horizontal_m","magnitude_3d_m","vx_m_per_year",
             "vy_m_per_year","vz_m_per_year","speed_3d_m_per_year","grid_azimuth_deg"]
    write_tif(folder/"displacement.tif",arrays,ogt,srs,names,["m"]*5+["m/year"]*4+["degree"],meta)
    write_tif(folder/"quality.tif",[fields["cc"],fields["margin"],fields["fb"],status],ogt,srs,
              ["peak_ncc","peak_margin","forward_backward_error_px","status_code"],metadata=meta)
    write_tif(folder/"match_diagnostics.tif",list(diagnostics.values()),ogt,srs,list(diagnostics),metadata=meta)
    if uncertainty:
        write_tif(folder/"uncertainty.tif",list(uncertainty.values()),ogt,srs,
                  list(uncertainty),["m"]*4+["1"]*2,metadata=meta)
    prior_flags(folder,horiz,az,ogt,srs,cfg)
    write_vectors_3d(folder/"vectors_3d.gpkg",z1,gt,srs,xx,yy,dx,dy,dz,fields["cc"],days,
                     uncertainty,uncertainty_model)
    write_qgis_products(folder,arrays,z1,gt,ogt,srs,xx,yy,fields["cc"],
                        uncertainty=uncertainty,uncertainty_model=uncertainty_model)
    direction_filtered(folder,arrays,z1,gt,ogt,srs,xx,yy,fields["cc"],days,cfg,
                       uncertainty,uncertainty_model)
    write_detection_subset(folder,arrays,z1,gt,ogt,srs,xx,yy,fields["cc"],days,cfg,
                           uncertainty,uncertainty_model)
    with (folder/"vectors.csv").open("w",newline="",encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["x_start","y_start","x_end","y_end"]+names+["ncc","peak_margin","fb_px"]+
                        list(uncertainty))
        for j,i in zip(*np.where(status==0)):
            x = gt[0]+(xx[i]+0.5)*res
            y = gt[3]-(yy[j]+0.5)*res
            writer.writerow([x,y,x+float(dx[j,i]),y+float(dy[j,i])]+
                            [float(a[j,i]) for a in arrays]+[float(fields[k][j,i]) for k in ("cc","margin","fb")]+
                            [float(a[j,i]) if np.isfinite(a[j,i]) else "" for a in uncertainty.values()])
    summary = dict(method=name,weights=weights,total_grid_points=int(status.size),
                   accepted=int((status==0).sum()),accepted_percent=float(100*(status==0).mean()),
                   statuses={label:int((status==code).sum()) for code,label in STATUS.items()},
                   dx_m=stats(dx),dy_m=stats(dy),dz_m=stats(dz),horizontal_m=stats(horiz),magnitude_3d_m=stats(mag),
                   accepted_ncc=stats(fields["cc"][status==0]),accepted_fb_px=stats(fields["fb"][status==0]),
                   output_geotransform=ogt,actual_spacing_m=step*res,template_pixels=2*half+1,
                   template_width_m=(2*half+1)*res,search_radius_px=search,elapsed_seconds=time.time()-start)
    summary["screening"] = screening_settings(cfg)
    stage_raster = diagnostics["feature_support_stage"]
    summary["boundary_recovery"] = dict(
        enabled=cfg.get("boundary_recovery", True),
        planning_azimuth_range=cfg.get("azimuth_filter"),
        attempted=int((stage_raster > 0).sum()),
        recovered=int(((stage_raster > 0) & (status == 0)).sum()),
        regular_accepted=int(((stage_raster == 0) & (status == 0)).sum()),
        initial_statuses={label: int((initial_status == code).sum()) for code, label in STATUS.items()},
        stages=[dict(code=code, name=label, weights=w,
                     attempted=int((stage_raster == code).sum()),
                     accepted=int(((stage_raster == code) & (status == 0)).sum()))
                for code, label, w in recovery_stages(weights)],
        scope="Missing-support cases on the configured sampling grid; thresholds unchanged")
    summary["uncertainty"] = uncertainty_model
    summary["accepted_integer_peaks"] = int(np.sum((status==0)&(diagnostics["subpixel_refined"]==0)))
    dump(folder/"summary.json",summary)
    return summary


def validate(cfg):
    cfg["uncertainty"] = resolve_uncertainty(cfg.get("uncertainty"))
    def finite_number(value):
        return isinstance(value, numbers.Real) and not isinstance(value, (bool, np.bool_)) and np.isfinite(value)

    for key in ("grid_spacing_m","template_size_m","max_horizontal_m","openness_radius_m"):
        if not finite_number(cfg[key]) or cfg[key] <= 0:
            raise ValueError(f"{key} must be positive and finite")
    if cfg["resolution_m"] is not None and (not finite_number(cfg["resolution_m"]) or cfg["resolution_m"] <= 0):
        raise ValueError("resolution_m must be positive and finite")
    for key in ("smooth_sigma_m", "min_texture_std", "max_fb_error_px"):
        if not finite_number(cfg[key]) or cfg[key] < 0:
            raise ValueError(f"{key} must be nonnegative and finite")
    for key in SCREENING_FILTERS:
        if type(cfg.get(key, True)) is not bool:
            raise ValueError(f"{key} must be true or false (not a quoted string)")
    if type(cfg.get("boundary_recovery", True)) is not bool:
        raise ValueError("boundary_recovery must be True or False")
    preset = cfg.get("screening_preset", "standard")
    if not isinstance(preset, str) or preset not in SCREENING_PRESETS:
        raise ValueError(f"screening_preset must be one of {tuple(SCREENING_PRESETS)}")
    ex = cfg["peak_exclusion_px"]
    if not finite_number(ex) or ex != int(ex) or ex < 0:
        raise ValueError("peak_exclusion_px must be a nonnegative integer")
    cfg["peak_exclusion_px"] = int(ex)
    limit = cfg.get("max_subpixel_offset_px", .75)
    if not finite_number(limit) or not 0 < limit <= 1:
        raise ValueError("max_subpixel_offset_px must be in (0, 1]")
    for key in ("azimuth_filter", "expected_azimuth_range"):
        angles = cfg.get(key)
        if angles is not None:
            if not isinstance(angles, (list, tuple)) or len(angles) != 2 or any(
                    not finite_number(v) or not 0 <= v <= 360 for v in angles):
                raise ValueError(f"{key} must be null or two angles in [0, 360]")
    if date.fromisoformat(cfg["date2"]) <= date.fromisoformat(cfg["date1"]):
        raise ValueError("date2 must be later than date1")
    for name,weights in cfg["methods"].items():
        if not name or Path(name).name != name or name in (".",".."):
            raise ValueError("Method names must be simple folder names")
        if not weights or any(not np.isfinite(w) or w <= 0 for w in weights.values()):
            raise ValueError("Feature weights must be positive")
    for key,upper in (("min_correlation", 1), ("min_peak_margin", 2)):
        if not finite_number(cfg[key]) or not 0 <= cfg[key] <= upper:
            raise ValueError(f"{key} must be finite and in [0, {upper}]")


def load_settings(settings_path=None):
    """Read one Python settings file; resolve paths beside it, not the shell cwd."""
    settings_path = (Path(settings_path) if settings_path is not None else
                     Path(__file__).with_name("user_settings.py")).resolve()
    namespace = runpy.run_path(str(settings_path))
    builder = namespace.get("build_config")
    if not callable(builder):
        raise ValueError("Settings file must define build_config(); copy user_settings.py")
    user = builder()
    if not isinstance(user, dict):
        raise ValueError("Settings build_config() must return a dictionary")
    cfg = resolve_config(user)
    for key in ("dem1", "dem2", "output", "stable_mask"):
        if cfg.get(key):
            cfg[key] = str((settings_path.parent / Path(cfg[key])).resolve())
    cfg["settings_file"] = str(settings_path)
    cfg["settings_sha256"] = hashlib.sha256(settings_path.read_bytes()).hexdigest()
    validate(cfg)
    return cfg


def run(settings_path=None):
    """Run using the default or a project-specific Python settings file."""
    return run_config(load_settings(settings_path))


def run_config(cfg):
    """Execute a resolved configuration; used by the CLI and numerical tests."""
    print("Effective screening controls (explicit values override the preset):",flush=True)
    print(json.dumps(screening_settings(cfg),indent=2),flush=True)
    print("Uncertainty/detection model:",flush=True)
    print(json.dumps(uncertainty_settings(cfg),indent=2),flush=True)
    out = Path(cfg["output"])
    out.mkdir(parents=True,exist_ok=True)
    dump(out/"config_resolved.json",cfg)
    print("Aligning elevations on a shared metric grid...",flush=True)
    (z1,z2),gt,srs,info = align(cfg,out)
    registration = {"applied":False,"reason":"No user-supplied stable terrain mask; grid alignment is not bias correction"}
    if cfg["stable_mask"]:
        mask, mask_info = load_stable_mask(cfg["stable_mask"], z1.shape, gt, srs,
                                          cfg.get("stable_mask_layer"))
        write_tif(out/"stable_mask_aligned.tif", mask.astype(np.float32), gt, srs,
                  ["1_stable_0_excluded"])
        z2,registration = coregister(z1,z2,mask,gt[1],cfg["max_coreg_shift_m"])
        registration["applied"] = True
        registration["stable_mask"] = mask_info
        write_tif(out/"aligned_dem2_coregistered.tif",z2,gt,srs,["elevation_2_coregistered"],["m"])
    write_tif(out/"eulerian_dem_difference.tif",z2-z1,gt,srs,["z2_minus_z1_same_xy"],["m"])
    wanted = set().union(*(set(w) for w in cfg["methods"].values()))
    print(f"Deriving features: {sorted(wanted)}",flush=True)
    f1,f2 = [features(z,gt[1],cfg,wanted) for z in (z1,z2)]
    if cfg["save_features"]:
        for i,f in enumerate((f1,f2),1):
            write_tif(out/f"features_epoch{i}.tif",list(f.values()),gt,srs,list(f))
    standardize_pair(f1,f2,allow_missing=cfg.get("boundary_recovery", True))
    report = dict(inputs=info,grid_shape=list(z1.shape),grid_geotransform=gt,
                  crs_wkt=srs.ExportToWkt(),registration=registration,
                  interval_days=(date.fromisoformat(cfg["date2"])-date.fromisoformat(cfg["date1"])).days,
                  software=dict(gdal=gdal.VersionInfo(),numpy=np.__version__,opencv=cv2.__version__),
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  uncertainty_module_sha256=hashlib.sha256(
                      Path(__file__).with_name("displacement_uncertainty.py").read_bytes()).hexdigest(),
                  survey_context=cfg.get("survey_context",{}),
                  screening=screening_settings(cfg),
                  boundary_recovery=cfg.get("boundary_recovery", True),
                  uncertainty=uncertainty_settings(cfg),
                  limitations=["Input elevations must use compatible vertical references and metre units",
                               "Stable-terrain bias correction requires a user-supplied stable mask",
                               "Accepted matches are quality-screened, not ground-truth validated",
                               "Direction is relative to projected grid north; distances are projected metres"],methods=[])
    dump(out/"run_report.json",report)
    for name,weights in cfg["methods"].items():
        report["methods"].append(track(z1,z2,f1,f2,gt,srs,cfg,name,weights,out))
        dump(out/"run_report.json",report)
    print(f"Finished: {out}",flush=True)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", type=Path,
                        help="Project Python settings file (default: user_settings.py beside modeler)")
    parser.add_argument("--show-settings", action="store_true",
                        help="Validate and print all effective settings without opening DEMs or writing files")
    parser.add_argument("--show-screening", action="store_true",
                        help="Print effective screening controls only")
    parser.add_argument("--show-uncertainty", action="store_true",
                        help="Print accuracy inputs and conversions only")
    args = parser.parse_args(argv)
    cfg = load_settings(args.settings)
    if args.show_settings or args.show_screening or args.show_uncertainty:
        if args.show_settings:
            print(json.dumps(cfg, indent=2, allow_nan=False))
        if args.show_screening:
            print(json.dumps(screening_settings(cfg), indent=2, allow_nan=False))
        if args.show_uncertainty:
            print(json.dumps(uncertainty_settings(cfg), indent=2, allow_nan=False))
    else:
        run_config(cfg)


if __name__ == "__main__":
    main()
