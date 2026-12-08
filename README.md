# Landslide DEM 3D Displacement — Version 2

Estimate three-component surface displacement from two elevation models acquired on different dates. The modeler tracks patterns in DEM-derived terrain layers, finds their horizontal movement, and samples elevation at the matched locations to calculate vertical displacement.

Designed for geologists and GIS users working with repeat LiDAR or structure-from-motion DEMs and DSMs. Outputs include displacement rasters, quality diagnostics, QGIS-ready points, and 3D vector lines.

Tested against 2D modeling tools like ImGRAFT or pycorr_iceflow and validated with manual tracked features on numerous DEMs. 

**Project design:** Chad Hults, Geologist, Earth Science Alliance. Version 2 was developed with OpenAI Codex GPT Astra 6 assistance.

## Code

Main script: **`Landslide_DEM_3D_Displacment_v2.py`**

Keep the following files together:

```text
Landslide_DEM_3D_Displacment_v2.py   Main modeler
displacement_uncertainty.py        Required accuracy/detection support module
user_settings.py                  All editable project inputs
environment.yml                   Python environment specification
README.md                         This guide
```

**Edit only `user_settings.py` for your project.** The main modeler and uncertainty module do not need project-specific edits. The uncertainty module is required even when uncertainty calculations are turned off. The filename above intentionally matches this release; use it exactly in commands and imports.

## Overview

Elevation models contain patterns that can be tracked between surveys: scarps, ridges, depressions, blocks, and other persistent surface features. Terrain derivatives emphasize different parts of that structure. Version 2 supports slope, multiscale relief, curvature, openness, and combinations of these layers.

For each accepted match, the modeler calculates:

- **dx:** eastward displacement, positive east, in metres.
- **dy:** northward displacement, positive north, in metres.
- **dz:** elevation at the matched later location minus elevation at the earlier location, positive upward, in metres.
- **Horizontal displacement:** `sqrt(dx² + dy²)`.
- **3D displacement:** `sqrt(dx² + dy² + dz²)`.
- **Average rates:** displacement divided by elapsed years, using 365.25 days per year.
- **Azimuth:** clockwise from projected grid north: 0° north, 90° east, 180° south, and 270° west.

The method estimates three components from two elevation surfaces. It does not register full 3D point clouds or resolve overhangs. Interpreting a vector as material movement requires the same physical feature to persist between surveys. Erosion, deposition, changing vegetation, snow, and differences in surface reconstruction can produce apparent motion or elevation change.

## How It Works (The Algorithm)

### 1. Align the elevation models

The script reads each raster's CRS, elevation band, NoData value, and scale/offset metadata. It transforms the overlapping area into a shared, north-up projected grid with identical cell size, extent, dimensions, and cell centres. Derivatives are calculated **after** this alignment.

The target CRS must use metres. By default, the earlier DEM's horizontal CRS is used. Set `TARGET_CRS` to a suitable local projected CRS if the source is geographic, uses feet, or needs a different projection. Different correctly tagged input CRSs can be transformed; a missing or incorrectly assigned CRS must be fixed before running the modeler. Assigning an EPSG code does not correct survey registration errors.

With `RESAMPLING = "auto"`, each input is resampled using:

- **Area averaging** when the working cell size is more than 1.25 times that input's nominal cell size in the target CRS.
- **Bilinear interpolation** otherwise.

This reduces unnecessary high-frequency detail when reducing resolution and provides continuous interpolation when grid alignment or reprojection is needed. You can explicitly select `"average"`, `"bilinear"`, or `"cubic"` for sensitivity testing. Cubic interpolation can overshoot elevations near abrupt changes. Increasing raster resolution does not create additional measured terrain detail.

Input overviews are bypassed. Numeric NoData values become invalid cells, and tracking requires valid support through the derivative and matching windows. Missing terrain is not filled to create matches. Band scale/offset metadata is unpacked, then the optional elevation multipliers and offsets are applied.

**Horizontal reprojection does not transform the vertical datum.** Both surveys must already use compatible elevation units and the same vertical reference. The script deliberately uses horizontal CRS transformations; it does not apply geoid grids or convert ellipsoidal heights to orthometric heights. A horizontal EPSG code alone does not establish a vertical datum.

### 2. Optionally correct a small registration bias

`STABLE_MASK` accepts a georeferenced raster or a polygon dataset identifying confirmed stable terrain. The script uses the stable area within the polygon or raster areas with a value of 1 to fit a small x/y/z translation before running tracking on the entire DEM overlap area. At least 500 suitable interior cells with valid elevations in both surveys are required.

- **Raster:** use a single band with exactly **1** for stable terrain and 0 or NoData elsewhere. It is aligned using nearest-neighbour resampling.
- **Polygon:** use a polygon Shapefile, GeoPackage, or another OGR-readable polygon dataset with a defined CRS. All features in the selected layer designate stable ground; polygon holes are excluded. The script reprojects the polygons into the working CRS and selects cells whose centres fall inside them.

For example:

```python
STABLE_MASK = "data/stable_ground.gpkg"
STABLE_MASK_LAYER = "stable_areas"
```

Set `STABLE_MASK_LAYER = None` for a raster or a vector file containing a single layer. For a vector dataset with multiple layers, specify the polygon layer's name. Attributes and selections in an open GIS session are not used; save only the stable polygons you intend to include. Empty, invalid, or nonpolygon geometries are rejected. Areas outside the working grid do not contribute.

Use `STABLE_MASK = None` to disable correction. The stable-area mask controls registration, not the extent of displacement tracking. `stable_mask_aligned.tif` records the selected cells as 1, with 0 elsewhere. The registration section of `run_report.json` records the input type, selected layer when applicable, and selected cell count; valid interior support is checked separately during fitting.

This robust gradient-based adjustment estimates translation only. It does not fit rotation, tilt, or spatially varying survey error. `MAX_COREG_SHIFT_M` limits the correction. Inspect the reported residuals and evaluate separate stable controls; residuals on the fitting mask are not independent validation. Without a mask, no registration correction is applied. A shared raster grid alone does not prove accurate co-registration.

### 3. Generate terrain derivatives

Gaussian smoothing can suppress small-scale surface noise before derivatives are calculated. `SMOOTH_SIGMA_M` is the Gaussian standard deviation in metres; zero disables this initial smoothing. Broad TPI filters still operate when TPI layers are requested. Smoothing affects the tracking features; vertical displacement is sampled from the unsmoothed aligned elevations.

### 4. Track the terrain pattern

At each output location, a template from the earlier derivative layer is compared with candidate positions in a larger search area in the later layer. OpenCV normalized cross-correlation (`TM_CCOEFF_NORMED`) measures local pattern similarity.

For multiple layers, the script calculates a correlation surface for each usable band and combines those score surfaces using the specified weights. It selects a common peak; it does not calculate separate displacement vectors and average them. Features are robustly standardized, and normalized cross-correlation (NCC) locally normalizes each comparison. Constant or insufficiently textured bands are omitted, with the remaining weights renormalized. Each tested template and candidate chip must have complete valid support. With `BOUNDARY_RECOVERY = True`, missing data elsewhere in the search area need not reject that candidate; shorter-range feature subsets can also be used near edges, as described below.

The best integer-pixel peak is refined with a three-point parabolic fit along each axis. When enabled, reverse tracking starts at the fractional matched endpoint and tests whether the feature returns close to its original location. The configured noise filters determine which matches are retained.

### 5. Calculate vertical displacement and rates

The vertical component follows the matched feature:

```text
dz = later_DEM(x + dx, y + dy) - earlier_DEM(x, y)
```

The later elevation is bilinearly sampled at the matched endpoint. This is different from subtracting elevations at the same map location. The latter is exported separately as `eulerian_dem_difference.tif` and describes fixed-location surface elevation change.

All annual rates represent the average between the supplied acquisition dates. They do not describe acceleration or short-term movement within that interval. An assumed acquisition date makes the rates provisional, even when displacement is unchanged.

## Features

- Shared-grid transformation with explicit resampling and elevation-unit controls.
- Single-layer and weighted multiband terrain tracking.
- Subpixel refinement and optional forward/backward consistency screening.
- Individual noise-filter switches, adjustable thresholds, and screening presets.
- Optional horizontal and vertical detection thresholds using each survey's reported RMSE or 95% accuracy.
- Separate direction-selected products while preserving all quality-accepted vectors.
- GeoTIFF, CSV, PointZ, and LineZ outputs with run settings and diagnostics.

## Installation & Environment Setup

Use a Conda environment that provides compatible GDAL, NumPy, SciPy, and OpenCV libraries. From an Anaconda or Miniforge prompt, change into the folder containing this release and run:

```shell
conda env create -f environment.yml
conda activate landslide_dem_v2
python Landslide_DEM_3D_Displacment_v2.py --help
```

The environment specification uses Python 3.11 or newer and installs GDAL through conda-forge and headless OpenCV through pip. Headless OpenCV is sufficient because the modeler does not open a graphical interface. QGIS can be used to view the results, not to run the main processing.

The overlap is processed in memory, not in tiles. Large rasters, fine working cells, and numerous derivatives require substantial RAM. `MAX_GRID_CELLS` defaults to 40 million cells and is a guard, not a memory estimate. Start with a small `BOUNDS` area if resources or settings are uncertain.

## Usage

### Prepare the inputs

Provide two single-band elevation rasters with correctly assigned horizontal CRSs, valid NoData definitions, compatible vertical datums, and an overlapping footprint. GeoTIFF is a practical input format.

Use comparable physical surfaces: for example, two bare-earth DEMs or two similarly generated DSMs. DSM texture can help identify features, but changing vegetation, buildings, snow, or reconstruction artifacts can also create misleading patterns. Inspect both surveys before running this tracking script.

An example folder arrangement is:

```text
project/
  Landslide_DEM_3D_Displacment_v2.py
  displacement_uncertainty.py
  user_settings.py
  data/
    earlier_dsm.tif
    later_dsm.tif
  outputs/
```

### Edit settings file

Open **`user_settings.py`** and edit its clearly marked **USER INPUTS** block. This is the only file to edit for survey paths, dates, processing parameters, derivative methods, filters, direction limits, and accuracy inputs.
(Best practice is to rename the user_settings.py file and run the 3D modeler script with the --settings "projects/project_a/user_settings.py" option)

Start with these entries, then review the rest of the block:

```python
DEM1_PATH = "data/earlier_dsm.tif"
DEM2_PATH = "data/later_dsm.tif"
OUTPUT_DIR = "outputs/my_run"
DATE_DEM1 = "2022-07-01"
DATE_DEM2 = "2024-07-01"
```

**The supplied paths and dates are placeholders. Before processing data, replace them with your actual DEM paths and acquisition dates, choose an output folder, review the remaining settings, and save the file. The example DEM files are not included, so the modeler cannot process data using the unchanged placeholder paths.**

Relative DEM, output, and stable-mask paths resolve beside the selected settings file, regardless of the terminal's working directory. Absolute paths also work. Use forward slashes in Python paths, or a raw string for Windows backslashes. Use `True`, `False`, and `None` as Python values. Leave the code below **END USER INPUTS** unchanged.

### Run using your configured user_settings.py file

After editing and saving `user_settings.py`, open a terminal in the folder containing the modeler. Preview the effective settings with:

```shell
python Landslide_DEM_3D_Displacment_v2.py --show-settings
```

This command checks setting values and prints them without opening DEMs or writing files. A successful preview does **not** confirm that the source files exist or contain suitable data. You can also use `--show-screening` or `--show-uncertainty` for focused previews.

When your settings are ready, run the analysis:

```shell
python Landslide_DEM_3D_Displacment_v2.py
```

With no `--settings` argument, the modeler reads the file named **`user_settings.py` beside the main script**. This is an automatic filename selection, not a ready-to-run survey configuration. The command uses the source paths and other inputs you saved in that file.

Enter a new `OUTPUT_DIR` for each experiment. Reusing a folder overwrites named products and can leave other method folders from earlier experiments. The modeler automatically saves `config_resolved.json` in the output folder as a record of the settings actually used.

### Keep separate settings for different projects

To keep settings for another project, copy `user_settings.py` to a descriptive filename, such as `project_a_settings.py`. Edit that copy with the project's actual source paths, dates, output folder, and processing settings, then save it. Use `--settings` to tell the unchanged main modeler which settings file to read:

```shell
python Landslide_DEM_3D_Displacment_v2.py --settings project_a_settings.py --show-settings
python Landslide_DEM_3D_Displacment_v2.py --settings project_a_settings.py
```

Settings copies can live in other folders. For example:

```shell
python Landslide_DEM_3D_Displacment_v2.py --settings "projects/project_a/user_settings.py"
```

The `--settings` argument is resolved from the terminal's working directory, while paths **inside** that file resolve from the settings file's folder. When you specify a project file, the modeler reads that file instead of `user_settings.py`; the two are not merged. Both ways of running require a configured settings file with valid source paths. Each run records the selected settings path and its SHA-256 hash in `config_resolved.json`.

A settings file beside the modeler can also be run directly with `python user_settings.py`, or previewed with `python user_settings.py --show-settings`. It calls the same main modeler using itself as the settings source. For copies stored elsewhere, use the modeler's `--settings` command above.

The supplied settings start with standard screening, no directional selection, and uncertainty disabled. Set your own directional range only when supported by the site's geology.

### Main survey and processing inputs

The supplied settings select the coarser nominal input cell size, an 11 m window, a 10 m search, and 4 m output spacing. These are editable trial values, not automatic recommendations for every dataset. Some internal defaults differ; the resolved configuration records what was actually used.

| Setting in `user_settings.py` | Purpose and guidance |
|---|---|
| `DEM1_PATH`, `DEM2_PATH` | Earlier and later single-band elevation raster paths. |
| `DATE_DEM1`, `DATE_DEM2` | Acquisition dates as `YYYY-MM-DD`; the second must be later. |
| `OUTPUT_DIR` | Output folder for this experiment. |
| `TARGET_CRS` | Local projected CRS in metres, such as an appropriate EPSG identifier; `None` uses the earlier DEM's horizontal CRS. |
| `RESOLUTION_M` | Shared working cell size. `None` selects the coarser nominal input resolution in the target CRS. |
| `GRID_SPACING_M` | Distance between output sample centres. Rounded to whole working cells. |
| `TEMPLATE_SIZE_M` | Width of the tracked terrain patch. Converted to an odd number of working pixels. |
| `MAX_HORIZONTAL_M` | Search radius and, when enabled, radial horizontal-displacement cap. Allow room beyond expected movement for the peak to be inside the search. |
| `SMOOTH_SIGMA_M` | Initial Gaussian feature-smoothing sigma in metres; trial roughly 0.5–2 working cells of sigma, then inspect retained detail. |
| `RESAMPLING` | `"auto"` by default; see alignment above. |
| `TPI_SCALES_M` | Broad Gaussian scales available for TPI-like layers, e.g. `[3, 10]`. |
| `OPENNESS_RADIUS_M` | Maximum neighbourhood radius for openness; default 10 m. |
| `METHODS` | Named methods, each containing a dictionary of derivative weights. One output folder is made per method. |
| `DIRECTION_FILTER`, `MIN_AZIMUTH`, `MAX_AZIMUTH` | Set the switch to `True` to write additional direction-selected products within these limits. |
| `Z_SCALE_1`, `Z_SCALE_2` | Multipliers converting unpacked elevation values to metres; default 1. |
| `Z_OFFSET_1`, `Z_OFFSET_2` | Known elevation offsets in metres, applied after scaling; default 0. A constant offset is not a general vertical-datum transformation. |
| `STABLE_MASK` | Stable-ground raster or polygon dataset path; `None` disables translation fitting. |
| `STABLE_MASK_LAYER` | Polygon layer name for a multi-layer vector dataset; `None` for a raster or a single-layer vector dataset. |
| `BOUNDS` | Optional `[xmin, ymin, xmax, ymax]` processing area in the target CRS. |
| `BOUNDARY_RECOVERY` | Retry missing-support locations using valid candidate chips and, when necessary, shorter-range features from the selected method. Default `True`; see Boundary Recovery. |
| `SAVE_FEATURES` | Save physical-unit derivative bands for inspection. |
| `MAX_GRID_CELLS` | Maximum aligned-grid cell count; default 40,000,000. |

Larger templates can give stronger patterns but combine features with different movement. Smaller templates can resolve finer spatial variation but have less texture and may match several locations. Search radius controls where matches can be found; it is separate from template width.

**Output spacing is not independent measurement resolution.** A 4 m output grid using 10.5 m windows has overlapping measurements. Output centres correspond to the earlier survey's template centres. Actual pixel window size and spacing are recorded in each method's `summary.json`. For controlled comparisons, optional `GRID_ANCHOR_PX = [row, column]` preserves the sampling-grid phase in aligned-image pixels.

## Derivative Layers and Multiband Tracking

| Feature key | What it represents | Practical considerations |
|---|---|---|
| `slope` | Slope angle in degrees from the smoothed surface gradient. | Emphasizes changes in terrain steepness. Broad uniform slopes may provide little unique texture. |
| `tpi_3`, `tpi_10` | Smoothed elevation minus a broader Gaussian-smoothed elevation, in metres. The suffix gives the broad sigma in metres. | Emphasizes relief at different scales. These are TPI-like relief layers, not circular-neighbourhood mean TPI. |
| `curvature` | Laplacian of smoothed elevation, in inverse metres. | Highlights concavity, convexity, and edges; can amplify noise. This is a curvature proxy, not profile or plan curvature. |
| `openness` | Positive openness averaged along eight directions, in degrees. | Describes surrounding terrain enclosure and exposure; depends on radius and support. |
| `negative_openness` | Negative openness calculated from the same eight-direction neighbourhood, in degrees. | Provides complementary emphasis on depressions and raised features. |
| `gradient_x`, `gradient_y` | Signed eastward and northward surface gradients, in m/m. | Retains directional slope structure. Raw aspect angles are not used because of their 0°/360° discontinuity. |

TPI keys must match `TPI_SCALES_M`; for example, add 5 to that list before requesting `tpi_5`. Broad derivatives require larger valid neighbourhoods, so they can reduce coverage near boundaries and gaps.

To compare six methods, replace `METHODS` in the USER INPUTS block with:

```python
METHODS = {
  "slope": {"slope": 1.0},
  "tpi": {"tpi_3": 0.5, "tpi_10": 0.5},
  "curvature": {"curvature": 1.0},
  "openness": {"openness": 0.5, "negative_openness": 0.5},
  "multiscale": {"slope": 0.5, "tpi_3": 0.25, "tpi_10": 0.25},
  "combined": {
    "slope": 0.35, "tpi_3": 0.20, "tpi_10": 0.15,
    "curvature": 0.15, "openness": 0.15
  }
}
```

This Python dictionary belongs in `user_settings.py`. Weights must be positive; their relative proportions control the combined score. The supplied settings run slope and combined methods. Run fewer methods for an initial check or all six for a controlled comparison.

No derivative is universally best. Combined layers can provide complementary patterns, but the layers share the same elevation data and are not independent measurements. Compare methods on common reference features, coverage, and spatially coherent movement. A higher correlation score alone does not establish higher displacement accuracy.

Initial testing against manually identified displaced features show that the combined method gave the best overall balance of agreement the manual tracking and retained coverage.

## Boundary Recovery

Set `BOUNDARY_RECOVERY = True` in your settings file to recover matches near clipped DEM edges and gaps in derivative coverage. Broad derivatives need surrounding terrain: a Gaussian TPI layer with a 10 m standard deviation requires approximately 40 m of valid support in each grid direction. Requiring that layer across an entire template-plus-search area can therefore exclude a wide band inside the DEM footprint.

Recovery first retains all matches that pass regular screening. It retries only locations rejected for missing support in the forward search or reverse search. It does not retry low-correlation or other quality failures simply to obtain a passing result.

For each retry, the modeler chooses among these feature sets using data availability, before evaluating correlation quality:

1. All layers requested for that method.
2. Those layers without the widest TPI layer, if this leaves any layers.
3. Only the requested local derivatives: slope, curvature, and/or gradient components, if available.

Duplicate or empty stages are omitted, and no unrequested derivative is added. Remaining weights retain their relative proportions. The first stage that supports the planning region is chosen; if none fully supports it, the shortest available stage is used. The planning region covers the search, limited by the radial cap when enabled. If `DIRECTION_FILTER = True`, its azimuth sector also guides this feature-set choice. `EXPECTED_AZIMUTH_RANGE` remains a review flag only.

Within the selected stage, only candidate chips containing valid data in every selected layer can compete. Missing pixels elsewhere in the search are excluded from scoring; they are not interpolated into observations. All supported candidates remain competitors, including those outside a selected directional sector. Directional output selection still occurs after tracking. The modeler does not switch to another stage after a quality failure.

The configured correlation, peak-margin, texture, search-edge, subpixel, horizontal-limit, and forward/backward checks still apply. Reverse matching uses the same selected layers. Subpixel refinement requires valid neighbouring scores and a valid interpolated endpoint chip. Turning recovery off requires full support throughout each search area in every requested layer.

Recovery improves the opportunity to measure edge movement; it cannot guarantee a vector at every location inside a DEM boundary. Templates still need valid terrain, endpoint elevations must exist, and genuine mismatches remain rejected. Sampling centres retain the configured grid and the template-plus-search margin at the aligned array's outer edges. NoData is not filled, and missing displacement vectors are not interpolated. Inspect feature-support stages alongside acceptance status because different recovered locations may use different terrain information.

## Noise Screening and Direction Filters

### Screening levels

Set `SCREENING_LEVEL` in `user_settings.py`:

| Preset | Minimum NCC | Minimum peak margin | Minimum texture standard deviation | Maximum return error, working pixels |
|---|---:|---:|---:|---:|
| `standard` | 0.60 | 0.05 | 0.03 | 0.75 |
| `low_peak_margin` | 0.60 | 0.02 | 0.03 | 0.75 |
| `relaxed` | 0.50 | 0.01 | 0.01 | 1.00 |
| `strict` | 0.75 | 0.08 | 0.05 | 0.50 |

All seven optional checks default to enabled. Presets adjust the four thresholds above; they do not change the window, search, smoothing, or direction settings. These levels are engineering starting points, not accuracy classes or statistical confidence levels.

In the settings file, `None` inherits the selected preset or internal default, `True` enables a check, and `False` disables it. A numeric threshold explicitly entered in USER INPUTS overrides the preset. For example, `SCREENING_LEVEL = "strict"` together with `MIN_CORRELATION = 0.60` uses 0.60 for correlation, while the other unspecified thresholds retain the strict preset's values. Inspect the printed effective settings before running.

### Individual checks

| Setting in `user_settings.py` | What the check does | Threshold guidance or effect of disabling |
|---|---|---|
| `FILTER_CORRELATION` | Rejects a weak best-match NCC score. | `MIN_CORRELATION`: 0.4 exploratory, 0.6 initial trial, and 0.7–0.8 stringent. Off still records the score. NCC is not a probability of correctness. |
| `FILTER_PEAK_MARGIN` | Rejects peaks that are too similar to another candidate peak. | `MIN_PEAK_MARGIN`: best NCC minus competing NCC; trial 0.01–0.03 permissive, 0.05 standard, and 0.08–0.10 stringent. |
| `FILTER_TEXTURE` | Omits template bands with little variation. | `MIN_TEXTURE_STD`: trial 0.01–0.05. Units are globally standardized feature values, not metres or degrees. Constant bands remain unusable when off. |
| `FILTER_SEARCH_BOUNDARY` | Rejects a peak on the edge of the search. | Usually retain this check. An edge peak suggests that the true optimum may lie beyond the search. Off permits an integer boundary match. |
| `FILTER_SUBPIXEL` | Rejects an unstable parabolic peak fit. | `MAX_SUBPIXEL_OFFSET_PX` defaults to 0.75 per axis. Off permits integer fallback when fitting fails; valid subpixel refinement still occurs. |
| `FILTER_FORWARD_BACKWARD` | Requires a screened reverse match that returns near the starting location. | `MAX_FB_ERROR_PX`: 0.5 strict, 0.75 initial trial, and 1–1.5 exploratory. Off skips reverse matching and records NaN for its diagnostics. |
| `FILTER_HORIZONTAL_LIMIT` | Rejects horizontal displacement exceeding `MAX_HORIZONTAL_M`. | Off removes the radial cap, but the finite square search remains. Diagonal candidates can then exceed the nominal radius. |

At 0.5 m working resolution, a 0.75-pixel forward/backward tolerance is 0.375 m. This measures consistency, not absolute accuracy; a wrong repetitive match may still be internally consistent.

`PEAK_EXCLUSION_PX` defaults to 2: competitors inside a 5 × 5 score-cell square around the best peak are excluded. Changing this neighbourhood changes the meaning of the margin. A zero margin threshold still requires a measurable competing peak; disable peak-margin screening to skip that requirement entirely.

Valid support within each compared chip, nonconstant-template protection, finite correlation, and valid endpoint elevations are mandatory. Turning optional checks off cannot make undefined calculations valid. There is no neighbourhood median filter on displacement vectors and no automatic filling of missing vectors.

### Direction and expected-motion settings

Set `DIRECTION_FILTER = True` and specify `MIN_AZIMUTH` and `MAX_AZIMUTH` to write additional `direction_filtered_` products after tracking. Limits are inclusive and measured clockwise from grid north. A range crossing north, such as `MIN_AZIMUTH = 350` and `MAX_AZIMUTH = 20`, is supported. Set `DIRECTION_FILTER = False` to disable selection.

The direction filter does not steer the correlation search or change the measured vector. Quality-accepted unrestricted outputs remain available. Zero or numerically negligible horizontal movement has undefined azimuth and is excluded from directional products. Directional agreement is not independent evidence that a match is correct.

Optional `EXPECTED_HORIZONTAL_M` and `EXPECTED_AZIMUTH_RANGE` create review flags without rejecting vectors. `DIRECTION_CHECK_MIN_M` sets the minimum horizontal movement for the direction **review flag**; its default is 0.5 m. This minimum does not apply to the directional selection.

### Diagnose gaps before relaxing filters

Inspect `quality.tif` band 4 and the counts in `summary.json`. A gap can reflect missing derivative support, weak texture, ambiguity, search limits, inconsistent reverse tracking, or changing terrain. Increase search distance when peaks reach its edge; evaluate smaller windows where deformation varies sharply; compare derivative choices where the pattern is weak. Change one setting at a time and assess both reference error and coverage. Relaxing a filter can recover real movement and introduce false matches.

## Horizontal and Vertical Accuracy Inputs

The optional uncertainty model estimates nominal 95% thresholds for resolving horizontal or vertical movement. It supplements match screening; it does not correct survey bias or prove that the matched objects are the same.

The same USER INPUTS block provides separate entries for each survey:

```python
UNCERTAINTY_MODE = "off"       # "off", "flag", or "subset"
DEM1_HORIZONTAL_ERROR_M = None
DEM1_HORIZONTAL_ERROR_TYPE = "RMSE"
DEM1_VERTICAL_ERROR_M = None
DEM1_VERTICAL_ERROR_TYPE = "RMSE"
DEM2_HORIZONTAL_ERROR_M = None
DEM2_HORIZONTAL_ERROR_TYPE = "RMSE"
DEM2_VERTICAL_ERROR_M = None
DEM2_VERTICAL_ERROR_TYPE = "RMSE"
MATCHING_SIGMA_M = None
UNCERTAINTY_SUBSET_RULE = "either"
```

Enter values in **metres** and select `"RMSE"` or `"95%"` independently for each entry. `None` means unknown, not zero. All four error values, their metric choices, and the uncertainty-mode controls are in `user_settings.py`.

| Reported quantity | Required interpretation |
|---|---|
| Horizontal RMSE | Radial XY RMSE: `sqrt(RMSEx² + RMSEy²)`, not one coordinate's RMSE. |
| Horizontal 95% | Circular horizontal 95% error radius, CE95. |
| Vertical RMSE | Vertical RMSEz. |
| Vertical 95% | Two-sided absolute vertical 95% error, LE95. |

**A combined XYZ error is not supported.** Do not enter it as either horizontal or vertical accuracy. If a survey report provides both RMSE and 95% accuracy for the same component, choose one; adding both would count the same uncertainty twice. Use accuracy relevant to the actual surface and processing, not an unrelated bare-earth class or specification.

### Calculation and assumptions

The conversions assume approximately unbiased, independent Gaussian survey errors and isotropic horizontal uncertainty:

```text
Horizontal per-axis sigma = radial RMSE / sqrt(2), or CE95 / 2.4477
Vertical sigma            = RMSEz, or LE95 / 1.9600

Difference sigma          = sqrt(sigma_epoch1² + sigma_epoch2²)
Horizontal LoD95          = 2.4477 × horizontal difference sigma
Vertical LoD95            = 1.9600 × vertical difference sigma
```

The optional `MATCHING_SIGMA_M` is an independently justified residual matching uncertainty, expressed as an isotropic **per-axis one-sigma** value in metres. It adds to horizontal variance and, through the later surface's local gradient at the matched endpoint, to vertical variance. Only this additional residual matching term is propagated through slope; the full reported horizontal survey error is not automatically added again as a slope term. Avoid double-counting errors already included in your survey budget.

Correlation scores and forward/backward errors are not automatically converted to a positional sigma. With matching uncertainty omitted, thresholds are provisional survey-only estimates. Shared control, correlated survey errors, local bias, spatially varying uncertainty, and non-Gaussian vegetation errors are not estimated by this scalar model.

### Modes and interpretation

- **`off`:** ordinary outputs, no uncertainty raster or uncertainty attributes.
- **`flag`:** add thresholds and detection flags while retaining all accepted vectors.
- **`subset`:** also export separate detected-motion products; ordinary outputs remain available.

Supply both surveys' values for every component used. A complete horizontal pair alone or vertical pair alone is allowed; a half-supplied pair is rejected when enabled. `UNCERTAINTY_SUBSET_RULE` selects `"horizontal"`, `"vertical"`, `"either"`, or `"both"`; the necessary survey pairs must be available even in flag mode.

Detection means horizontal length or absolute `dz` **exceeds** its threshold. Flags are 1 above, 0 not above, and NaN/NULL unknown. Below-threshold displacement is unresolved by this model, not zero movement. These are nominal pointwise component tests, not a joint 3D confidence limit or map-wide 95% guarantee. Selecting either component can produce a false-positive probability above 5%.

## Outputs

### Run-level files

| File | Contents |
|---|---|
| `aligned_dem1.tif`, `aligned_dem2.tif` | Shared-grid elevations, before feature smoothing. |
| `stable_mask_aligned.tif` | Stable-ground cells selected on the working grid: 1 stable, 0 excluded; written when a mask is supplied. |
| `aligned_dem2_coregistered.tif` | Later elevations after optional stable-terrain translation fitting. |
| `eulerian_dem_difference.tif` | Later minus earlier elevation at the same x/y; includes the correction if applied. |
| `features_epoch1.tif`, `features_epoch2.tif` | Optional named derivative bands before numerical standardization. |
| `config_resolved.json` | Effective run configuration. |
| `run_report.json` | Input/grid information, registration report, software details, code hashes, and method summaries. |

### Files in each method folder

| File | Contents |
|---|---|
| `displacement.tif` | Ten-band displacement and rate raster; see order below. |
| `quality.tif` | Four bands: forward NCC, peak margin, forward/backward error in working pixels, status code. |
| `match_diagnostics.tif` | Four bands: reverse-match status, forward subpixel-refinement flag, forward search-boundary flag, and feature-support stage. |
| `displacement_points.gpkg` | QGIS-ready PointZ geometry at the first survey's tracking centres, with displacement attributes. |
| `vectors_3d.gpkg` | LineZ geometry from the original surface location to the matched later location. |
| `vectors.csv` | Accepted vectors, coordinates, components, rates, and diagnostics. |
| `displacement_multiband_mperyr.tif` | Four-band summary raster: 3D magnitude, 3D annual rate, azimuth, NCC. |
| `summary.json` | Effective parameters, actual window/spacing, rejection counts, and displacement statistics. |
| `uncertainty_model.json` | Accuracy-model settings and assumptions, including disabled mode. |

`displacement.tif` band order:

| Band | Quantity | Units |
|---:|---|---|
| 1 | dx, eastward | m |
| 2 | dy, northward | m |
| 3 | dz, upward | m |
| 4 | Horizontal magnitude | m |
| 5 | 3D magnitude | m |
| 6 | Eastward rate | m/year |
| 7 | Northward rate | m/year |
| 8 | Vertical rate | m/year |
| 9 | 3D speed | m/year |
| 10 | Grid-north azimuth | degrees |

When enabled, `direction_filtered_` versions of the displacement raster, points, 3D lines, and four-band summary raster contain the directional selection. `detected_` products contain the uncertainty-selected subset; `direction_filtered_detected_` products combine the two selections. These are additional products, not replacements for unrestricted accepted vectors.

`uncertainty.tif` is written in flag or subset mode with six bands: `sigma_h_axis_m`, `sigma_z_m`, `lod_h95_m`, `lod_z95_m`, `detected_horizontal`, and `detected_vertical`. The same fields are added to vector attributes and CSVs. Optional `above_expected_displacement.tif` and `direction_review.tif` flag departures from expected movement.

### Status codes

| Code | Meaning |
|---:|---|
| 0 | Accepted by the enabled checks |
| 1 | NoData or insufficient border/support |
| 2 | Insufficient usable texture |
| 3 | Best peak on search boundary |
| 4 | Low or invalid correlation |
| 5 | Ambiguous peak or unavailable required margin |
| 6 | Invalid subpixel fit |
| 7 | Horizontal radial limit exceeded |
| 8 | Reverse match failed screening |
| 9 | Forward/backward return error too large |
| 10 | Invalid sampled elevation |

Each location reports its first rejection; counts are not independent diagnoses of every possible problem. Quality values can exist at rejected locations, so use status 0 when selecting valid measurements. NaN means unavailable or invalid, not zero. Use `match_diagnostics.tif` together with acceptance status to identify accepted integer-fallback matches, diagnose reverse failures, or inspect boundary recovery. Band 4 records the feature-support stage: 0 = regular matching, 1 = recovery with all requested layers, 2 = recovery without the widest TPI layer, and 3 = recovery using only requested local derivatives. A stage code records an attempt, not acceptance; require `quality.tif` band 4 = 0 for accepted vectors. The `boundary_recovery` section of `summary.json` records stage names, weights, attempted counts, accepted counts, and the initial rejection counts.

## Displaying Displacement in QGIS

1. Add `displacement_points.gpkg`, or a selected point product, as a vector layer. No raster-to-point conversion is required.
2. For plan-view arrows, use `dx_m` and `dy_m` as Cartesian components, or `Horizontal` with `Azimuth` as a polar vector measured clockwise from north. Use map-unit scaling appropriate to the display.
3. Use `HorizRate` for horizontal annual speed. `Magnitude` and `Rate` store **3D** length and speed and should not be substituted for horizontal arrow length.
4. Inspect `Corr` with the quality rasters and run settings. Displaying a high-NCC subset does not replace ambiguity or consistency checks.
5. For a 3D view, load `vectors_3d.gpkg` and use geometry Z as absolute elevation. The geometry has its actual measured length; any display exaggeration is only a visualization choice.

Point attributes include `Magnitude`, `Rate`, `Azimuth`, `Corr`, `dx_m`, `dy_m`, `dz_m`, `Horizontal`, `HorizRate`, `vx_m_yr`, `vy_m_yr`, `vz_m_yr`, `Z_Start`, `Z_End`, `X_End`, and `Y_End`. GeoPackages preserve long field names and Z geometry. The stored CRS describes horizontal coordinates; the height datum must be understood from survey provenance, rather than assumed from the horizontal CRS.

For signed values such as `dz_m`, use a diverging scale centred on zero: negative red (`#b2182b`), zero off-white (`#f7f7f7`), and positive green (`#1b7837`). Label signs and units. Choose limits appropriate to the data. Magnitude is nonnegative and should use a sequential scale.

For tools that require a four-band raster, supply `displacement_multiband_mperyr.tif`, **not** the ten-band `displacement.tif`. Rates are exported in metres per year.

## Validation and Best Practices

Start with an area containing recognizable persistent features and, where possible, independently confirmed stable terrain. Compare automated vectors to reference displacements before selecting production settings. Manual lines should run from the earlier feature position to the later position in the same projected CRS. Record uncertainty in the manual measurements as well.

For fair derivative comparisons, keep working resolution, sampling centres, window, search, and filters fixed. Compare horizontal vector error, vertical error, and retained coverage. Also compare the common set of accepted references; evaluating different subsets can make a method appear more accurate simply because it discarded difficult locations. Keep independent references aside when tuning thresholds. Manual interpretation of the same DSMs is an agreement check, not independent survey truth.

The modeler does not automatically read manual tracking lines or certify an accuracy level. Quantitative field accuracy and a defensible detection limit depend on survey quality, registration, and independently justified error estimates.

Retain the resolved configuration, reports, source-survey metadata, and reference comparison with each result.

## Troubleshooting

| Symptom | What to check |
|---|---|
| Missing CRS or target-unit error | Correct source CRS metadata; select a local projected target in metres. |
| Systematic vertical difference | Verify height datum, units, scale/offset, and survey registration before interpreting `dz`. |
| No overlap or few valid cells | Check actual valid footprints, NoData, bounds, and the support needed by derivatives and search windows. |
| Gaps in moving terrain | Inspect rejection status; test search size, template width, derivative choice, and one screening threshold at a time. |
| High NCC but implausible vectors | Inspect competing peaks, reverse consistency, repetitive patterns, and changing surface features. |
| Excessive memory use | Reduce bounds, use a coarser working grid, or request fewer features. Increasing output spacing reduces matching work but not the full aligned-grid memory. |
| Incorrect rates | Check acquisition dates; annual rates are interval averages. |
| GDAL/OpenCV import or DLL errors | Confirm the intended Conda environment is active and the `python` command uses that environment. |

## Interpretation Limits

Accepted vectors are screened surface correspondences, not guaranteed material trajectories. Subpixel output is not proof of subpixel accuracy. A direction filter expresses a prior geological expectation, and a denser vector field is not automatically a better measurement.

Projected distances and azimuths refer to the map grid. Precision work requiring true north or ground distances also needs projection convergence and scale considerations. Unknown vertical reference, uncorrected registration bias, changing surface cover, and unresolved correspondence error can dominate the inferred vertical motion.

Use the modeler to produce inspectable, reproducible displacement estimates, and support geological conclusions with the survey metadata, diagnostics, and independent observations.
