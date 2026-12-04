"""All project inputs: edit this file, then run the main modeler.

Copy and rename this file for each project and pass its path with --settings [custom name].
Relative data and output paths resolve beside the selected settings file.
See README.md for parameter guidance.
"""
from pathlib import Path

# =============================================================================
# USER INPUTS -- edit only this block for your project
# =============================================================================
# Paths may be absolute or relative to THIS settings file. Forward slashes are necessary
# and work on Windows; for backslashes, use raw strings, e.g. r"C:\project\data.tif".
DEM1_PATH = "data/earlier_dsm.tif"
DEM2_PATH = "data/later_dsm.tif"
OUTPUT_DIR = "outputs/my_run"  # Use a new folder for each experiment.

# Acquisition dates are placeholders. Replace them with your survey dates.
DATE_DEM1 = "2022-07-01"
DATE_DEM2 = "2024-07-01"
SURVEY_NOTES = "Replace with survey provenance and any assumed dates."

# A local projected horizontal CRS in metres is required.
# None uses the earlier DEM's horizontal CRS
# Otherwise enter an appropriate horizontal identifier as "EPSG:...".
TARGET_CRS = None


# VERTICAL ADJUSTMENTS AND CO-REGISTRATION

# VERTICAL DATUMS MUST MATCH BUT UNITS CAN BE ADJUSTED HERE
# These apply AFTER the raster band's stored scale/offset has been unpacked.
# Z_SCALE is use to adjust raster values too meters.
Z_SCALE_1 = 1.0  # Elevation multiplier from another unit to metres.
Z_SCALE_2 = 1.0

# Z_OFFSET is used to co-register the DEMs if the value of an adjustment is known.
Z_OFFSET_1 = 0.0  # Known elevation offsets in metres; not a geoid conversion.
Z_OFFSET_2 = 0.0

# Working resolution and tracking geometry, all in metres. These are trial
# settings, not universal recommendations. Finer output spacing does not make
# overlapping template measurements spatially independent.
RESOLUTION_M = None  # None selects the coarser nominal input cell size.
GRID_SPACING_M = 4.0 # A practical start is 1/4 to 1/2 of TEMPLATE_SIZE_M, in whole working cells.
TEMPLATE_SIZE_M = 11  # Rounded to an odd number of working pixels.
MAX_HORIZONTAL_M = 10.0  # Search radius and optional radial displacement cap.
RESAMPLING = "auto"  # "auto", "average", "bilinear", or "cubic".
# "auto": average when the working cell size exceeds 1.25 times the input's
# nominal cell size in the target CRS; otherwise bilinear. Applied separately
# to each DEM. Explicit options: "average", "bilinear", or "cubic".

BOUNDS = None  # Optional [xmin, ymin, xmax, ymax] in the target CRS.
GRID_ANCHOR_PX = None  # Optional [row, column] to preserve sampling-grid phase.

# STABLE GROUND MASKING

# STABLE_MASK identifies terrain that you know remained stationary between surveys.
# The modeler can use that terrain to estimate and correct a small registration
# offset between the two DEMs before tracking displacement.
# Accepts a single-band raster, polygon Shapefile, or polygon GeoPackage.
# Raster: exactly 1 = stable; 0/NoData = excluded.
# Polygon: all features in the chosen layer identify stable ground; holes are
# excluded. Cell centres inside the polygons are selected on the working grid.
# The input must have a defined CRS; reprojection is automatic.
# Use confirmed stable terrain, not moving material. None disables correction.
STABLE_MASK = None  # raster or polygon e.g. "D:\3Dmodeling\maskname.tif"
# None selects the sole layer. Leave None for a raster.
STABLE_MASK_LAYER = None # e.g. for a geopackage
MAX_COREG_SHIFT_M = 1.0

# DERIVATIVE LAYERS FOR MODELING CHOICES

# TPI keys must match the scales below, in metres.
TPI_SCALES_M = [3, 10]
OPENNESS_RADIUS_M = 10.0
# Each named method produces its own output folder. All weights must be > 0.
# Add/remove methods here; examples for all six are in README.md.
# Weights specify relative contributions. Using values that total 1.0 makes them easy to interpret as percentages.
# To exclude a layer, remove its entry rather than setting its weight to zero.
# In the default example, a slope only model will be run seperately from a combined model
METHODS = {
    "slope": {"slope": 1.0},
    "combined": {"slope": 0.35, "tpi_3": 0.20, "tpi_10": 0.15,
                 "curvature": 0.15, "openness": 0.15},
}
# Retry missing-support locations using valid candidate windows and, when needed,
# shorter-range layers already listed in METHODS. Noise thresholds stay unchanged.
# True improves edge coverage; False requires the full search area in every band.
# Neither setting fills NoData or guarantees a match at the DEM boundary.
BOUNDARY_RECOVERY = True
SAVE_FEATURES = True  #saves the terrain-derivative rasters
MAX_GRID_CELLS = 40_000_000  # Memory guard; the overlap is processed in RAM.

# DIRECTION FILTER -- selects vectors for additional output files.
# True writes direction_filtered_ products containing only accepted vectors
# within MIN_AZIMUTH through MAX_AZIMUTH, inclusive. False disables these products.
# The normal displacement_ and detected_displacement_ outputs remain available
# without directional selection. Angles are clockwise from projected grid north.
# A range such as 350 to 20 crosses north. Choose a range supported by the geology.
# With boundary recovery enabled, this range also guides feature-subset selection;
# supported matching candidates in all directions still compete.
DIRECTION_FILTER = False
MIN_AZIMUTH = 0.0
MAX_AZIMUTH = 360.0

# EXPECTED-MOTION REVIEW FLAGS -- identify vectors to inspect; retain all vectors.
# EXPECTED_HORIZONTAL_M flags horizontal displacement above this value (metres).
# EXPECTED_AZIMUTH_RANGE flags directions outside [minimum, maximum], clockwise
# from projected grid north. None disables the corresponding review flag.
# DIRECTION_CHECK_MIN_M is the minimum horizontal displacement (metres) for
# evaluating the direction review flag; smaller movements are left unflagged.
# These settings do not select outputs or change the direction filter above.
EXPECTED_HORIZONTAL_M = None
EXPECTED_AZIMUTH_RANGE = None  # [minimum, maximum], clockwise from grid north.
DIRECTION_CHECK_MIN_M = 0.5  # Applies only to the expected-direction review flag.

# Screening levels: "standard", "low_peak_margin", "relaxed", "strict".
# NCC stands for normalized cross-correlation
#                  NCC   peak margin  texture std  return error (pixels)
# standard         0.60     0.05         0.03          0.75
# low_peak_margin  0.60     0.02         0.03          0.75
# relaxed          0.50     0.01         0.01          1.00
# strict           0.75     0.08         0.05          0.50
# All presets enable all seven optional screening checks. These are starting
# trials, NOT universal accuracy standards or guaranteed reliability levels.
# Choose with known features and independent controls; report lost coverage too.
SCREENING_LEVEL = "standard"

# Individual switches: None = inherit preset, True = on, False = off.
# Correlation is still computed and exported when its rejection check is off.
FILTER_CORRELATION = None

# Peak margin compares the best score with the strongest competing score.
# High correlation alone can be ambiguous: 0.80 minus 0.79 is only 0.01.
FILTER_PEAK_MARGIN = None

# Off disables the user texture threshold, but constant-template protection
# remains mandatory because NCC is undefined for a constant pattern.
FILTER_TEXTURE = None

# Off allows a maximum at the search edge, using its integer-pixel position.
# Boundary peaks cannot support the normal two-sided subpixel interpolation.
FILTER_SEARCH_BOUNDARY = None

# Off does NOT turn off all subpixel estimation. Valid fits are still used;
# an unstable fit instead falls back to the integer peak rather than rejection.
FILTER_SUBPIXEL = None

# Off skips reverse matching. Forward/backward error is then NaN (not tested),
# never zero. Keeping this check on helps detect inconsistent correspondence.
FILTER_FORWARD_BACKWARD = None

# Off removes only the radial horizontal cap. The finite SQUARE search remains:
# a diagonal candidate may exceed max_horizontal_m in total horizontal length.
# Keep this on when max_horizontal_m is intended to be a radial movement limit.
FILTER_HORIZONTAL_LIMIT = None

# Numeric overrides: None = inherit preset; enter a number to override it.
# MIN_CORRELATION sets the minimum accepted normalized correlation score.
# Trial guidance: 0.4 exploratory, 0.6 baseline, 0.7-0.8 stringent. Higher values
# can remove genuine changes; lower values can retain unrelated matches.
# Valid range is 0 to 1. Set FILTER_CORRELATION=False to disable rejection fully.
MIN_CORRELATION = None

# Trial peak margins: 0.01-0.03 permissive, 0.05 baseline, 0.08-0.10 stringent.
# Zero removes positive-separation screening. Units are NCC score difference,
# not a ratio or probability. A permissive trial value is 0.02.
# A zero threshold still requires a measurable competing peak. Use
# FILTER_PEAK_MARGIN=False to skip that test entirely; missing margin is NaN.
MIN_PEAK_MARGIN = None

# Competitors inside this square radius around the peak are ignored: 2 pixels
# means a 5x5 score-cell square. Keep 2 for initial comparisons. Enlarging it can
# hide nearby alternative peaks. Its physical size changes with working pixels.
PEAK_EXCLUSION_PX = None

# Trial return errors: 0.5 pixel stringent, 0.75 baseline, 1-1.5 exploratory.
# Physical tolerance = MAX_FB_ERROR_PX * resolution_m: 0.75 at 0.5 m = 0.375 m.
# This checks repeatability, not absolute accuracy; repetitive wrong matches can
# still return consistently. It is inactive when FILTER_FORWARD_BACKWARD=False.
MAX_FB_ERROR_PX = None

# Template texture in globally standardized feature units, not metres/degrees.
# 0.03 is the baseline; 0.01-0.05 offers a modest trial range. Inspect the terrain
# before lowering this threshold. Constant-template guards always remain on.
MIN_TEXTURE_STD = None

# Maximum fitted subpixel correction in either axis, in working pixels.
# Default 0.75; keep it initially. Valid values are greater than 0 and at most 1.
# A failed fit rejects only when FILTER_SUBPIXEL=True; otherwise integer fallback.
MAX_SUBPIXEL_OFFSET_PX = None

# Gaussian feature smoothing: sigma in metres; 0 disables initial smoothing.
# For initial trials consider about 0.5-2 WORKING CELLS of sigma, converted to m.
# Smoothing can suppress survey noise but also erase small geological features.
# This does not smooth the final displacement field or fill missing vectors.
SMOOTH_SIGMA_M = 0.5

# SURVEY UNCERTAINTY FILTER

# For each component, it combines the two surveys’ errors to calculate a nominal 95% detection threshold.
# It compares horizontal displacement with the horizontal threshold and absolute vertical displacement with the vertical threshold.

# Optional uncertainty / 95% level-of-detection estimates:
# "off" = retain the normal outputs, without an uncertainty model (default).
# "flag" = add uncertainty fields/rasters; retain all accepted vectors.
# "subset" = write additional products containing vectors that exceed the uncertainty thresholds under UNCERTAINTY_SUBSET_RULE; retain normal outputs.
# These estimates supplement correspondence screening; they do not validate it.
UNCERTAINTY_MODE = "off"

# Enter survey accuracy values in METRES, not centimetres (divide cm by 100).
# None means UNKNOWN, never zero. Do not invent values to enable this feature.
# Select "RMSE" OR "95%" independently for EACH value. If a report gives both
# for the same component, choose one; they are not separate errors to add.
# HORIZONTAL: RMSE means radial RMSEr = sqrt(RMSEx**2 + RMSEy**2), not one-axis
# RMSE and NOT a combined XYZ RMSE. "95%" means circular horizontal CE95.
# VERTICAL: RMSE means RMSEz; "95%" means two-sided absolute vertical LE95.
# Check the survey report's definitions; a generic "3D accuracy" cannot be used.
# Use accuracy representative of these DSM surfaces and processing, not an
# unrelated bare-earth class. Empirical vegetation percentiles may not satisfy
# the Gaussian conversion assumed here.
DEM1_HORIZONTAL_ERROR_M = None
DEM1_HORIZONTAL_ERROR_TYPE = "RMSE" # "RMSE" OR "95%"
DEM1_VERTICAL_ERROR_M = None
DEM1_VERTICAL_ERROR_TYPE = "RMSE"
DEM2_HORIZONTAL_ERROR_M = None
DEM2_HORIZONTAL_ERROR_TYPE = "RMSE"
DEM2_VERTICAL_ERROR_M = None
DEM2_VERTICAL_ERROR_TYPE = "RMSE"

# Enabled uncertainty needs BOTH dates for each supplied component. A complete
# horizontal pair alone or vertical pair alone is allowed; a partial pair is
# rejected. Unknown components remain unknown, not zero. The conversion assumes
# approximately unbiased, independent Gaussian survey errors and isotropic
# horizontal errors: CE95 ~= 1.7308 * radial RMSE; LE95 ~= 1.96 * vertical RMSE.
# Values are converted to sigma before errors from the two dates are combined.
# Shared datum/systematic errors and covariance are not estimated here.

# EXTRA subset selection: "either" (horizontal OR vertical detected),
# "horizontal", "vertical", or "both" (requires both detected). Default "either"
# does not discard horizontal motion merely because vertical motion is small.
# The selected rule must have the needed survey pairs even in "flag" mode.
# A vector below a threshold is unresolved by this model, NOT proof of no motion.
# These are pointwise component tests, not joint 3D or map-wide 95% confidence.
UNCERTAINTY_SUBSET_RULE = "either"

# Optional residual MATCHING error: isotropic, PER-AXIS 1-sigma in metres.
# Estimate independently from suitable controls, before directional selection.
# This contributes to horizontal uncertainty and to vertical uncertainty through
# terrain slope. None leaves matching error unmodeled: survey-only thresholds
# are incomplete if matching error matters. NCC and reverse error are NOT
# automatically converted into sigma. Do not double-count matching error if it
# is already included in your supplied error budget.
MATCHING_SIGMA_M = None

# Mandatory finite-data, NoData, constant-pattern, and valid-elevation checks
# cannot be disabled. Optional switches do not authorize undefined arithmetic.
# Nonfinite correlation scores always reject with status 4, even if the
# user-selected correlation threshold is switched off.
# Change one setting at a time and compare the same reference features. A denser
# point map or larger mean NCC does not by itself establish a better result.

# =============================================================================
# END USER INPUTS
# =============================================================================

def build_config() -> dict:
    """Translate the inputs into model settings without reading or writing data."""
    if not isinstance(DIRECTION_FILTER, bool):
        raise ValueError("DIRECTION_FILTER must be True or False")
    for name, value in (("DEM1_PATH", DEM1_PATH), ("DEM2_PATH", DEM2_PATH),
                        ("OUTPUT_DIR", OUTPUT_DIR)):
        if not isinstance(value, (str, Path)) or not str(value).strip():
            raise ValueError(f"{name} must be a nonempty file/folder path")
    cfg = dict(
        dem1=DEM1_PATH, dem2=DEM2_PATH, output=OUTPUT_DIR,
        date1=DATE_DEM1, date2=DATE_DEM2, target_crs=TARGET_CRS,
        z_scale_1=Z_SCALE_1, z_scale_2=Z_SCALE_2,
        z_offset_1=Z_OFFSET_1, z_offset_2=Z_OFFSET_2,
        resolution_m=RESOLUTION_M, grid_spacing_m=GRID_SPACING_M,
        template_size_m=TEMPLATE_SIZE_M, max_horizontal_m=MAX_HORIZONTAL_M,
        resampling=RESAMPLING, bounds=BOUNDS, grid_anchor_px=GRID_ANCHOR_PX,
        stable_mask=STABLE_MASK, stable_mask_layer=STABLE_MASK_LAYER,
        max_coreg_shift_m=MAX_COREG_SHIFT_M,
        tpi_scales_m=TPI_SCALES_M, openness_radius_m=OPENNESS_RADIUS_M,
        methods=METHODS, save_features=SAVE_FEATURES, max_grid_cells=MAX_GRID_CELLS,
        boundary_recovery=BOUNDARY_RECOVERY,
        smooth_sigma_m=SMOOTH_SIGMA_M, screening_preset=SCREENING_LEVEL,
        expected_horizontal_m=EXPECTED_HORIZONTAL_M,
        expected_azimuth_range=EXPECTED_AZIMUTH_RANGE,
        direction_check_min_m=DIRECTION_CHECK_MIN_M,
        azimuth_filter=[MIN_AZIMUTH, MAX_AZIMUTH] if DIRECTION_FILTER else None,
        survey_context={"notes": SURVEY_NOTES},
    )
    overrides = dict(
        filter_texture=FILTER_TEXTURE, filter_correlation=FILTER_CORRELATION,
        filter_peak_margin=FILTER_PEAK_MARGIN,
        filter_search_boundary=FILTER_SEARCH_BOUNDARY,
        filter_subpixel=FILTER_SUBPIXEL,
        filter_forward_backward=FILTER_FORWARD_BACKWARD,
        filter_horizontal_limit=FILTER_HORIZONTAL_LIMIT,
        min_correlation=MIN_CORRELATION, min_peak_margin=MIN_PEAK_MARGIN,
        peak_exclusion_px=PEAK_EXCLUSION_PX, max_fb_error_px=MAX_FB_ERROR_PX,
        min_texture_std=MIN_TEXTURE_STD,
        max_subpixel_offset_px=MAX_SUBPIXEL_OFFSET_PX,
    )
    cfg.update({key: value for key, value in overrides.items() if value is not None})
    cfg["uncertainty"] = dict(
        mode=UNCERTAINTY_MODE, subset_rule=UNCERTAINTY_SUBSET_RULE,
        matching_sigma_m=MATCHING_SIGMA_M,
        dem1=dict(horizontal=dict(value_m=DEM1_HORIZONTAL_ERROR_M,
                                  metric=DEM1_HORIZONTAL_ERROR_TYPE),
                  vertical=dict(value_m=DEM1_VERTICAL_ERROR_M,
                                metric=DEM1_VERTICAL_ERROR_TYPE)),
        dem2=dict(horizontal=dict(value_m=DEM2_HORIZONTAL_ERROR_M,
                                  metric=DEM2_HORIZONTAL_ERROR_TYPE),
                  vertical=dict(value_m=DEM2_VERTICAL_ERROR_M,
                                metric=DEM2_VERTICAL_ERROR_TYPE)),
    )
    return cfg


if __name__ == "__main__":
    import sys
    import Landslide_DEM_3D_Displacment_v2 as tracker
    tracker.main(["--settings", str(Path(__file__).resolve()), *sys.argv[1:]])
