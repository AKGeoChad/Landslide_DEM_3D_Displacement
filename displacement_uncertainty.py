"""Optional, explicitly conditional uncertainty assessment for tracked DSM vectors.

These are pointwise 95% zero-motion significance thresholds under a specified
Gaussian model, not a guarantee of field accuracy or 95% detection power. They
do not replace correspondence screening. In particular, NCC and forward/backward
error are not automatically converted to a positional standard uncertainty.

Horizontal input RMSE means RADIAL RMSE = sqrt(RMSEx**2 + RMSEy**2), not a
per-axis RMSE or a combined XYZ accuracy. Horizontal 95% means CE95 and vertical
95% means LE95. Conversions require unbiased Gaussian errors; an empirical
vegetated-terrain 95th percentile need not satisfy that assumption. Use accuracy
appropriate to the DSM surface, not automatically a bare-earth accuracy class.

The two epochs are assumed independent. Shared control, residual bias, spatial
correlation and DSM construction errors are not inferred. An independently
estimated total residual error must not be added again to its survey components.
No automatic 3D magnitude threshold is provided: that requires the joint XYZ
covariance, including horizontal/vertical dependence.

This module performs no I/O and never changes displacement values.
"""
from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
import math
import numbers

import numpy as np


HORIZONTAL_95_FACTOR = math.sqrt(-2.0 * math.log(0.05))
VERTICAL_95_FACTOR = 1.959963984540054
UNCERTAINTY_FIELDS = (
    "sigma_h_axis_m", "sigma_z_m", "lod_h95_m", "lod_z95_m",
    "detected_horizontal", "detected_vertical",
)
DEFAULT_UNCERTAINTY = {
    "mode": "off",
    "subset_rule": "either",
    "dem1": {
        "horizontal": {"value_m": None, "metric": "rmse"},
        "vertical": {"value_m": None, "metric": "rmse"},
    },
    "dem2": {
        "horizontal": {"value_m": None, "metric": "rmse"},
        "vertical": {"value_m": None, "metric": "rmse"},
    },
    # Optional isotropic PER-AXIS 1-sigma residual correspondence uncertainty.
    # None means unmodelled, not zero; 0 explicitly assumes no matching error.
    "matching_sigma_m": None,
}


def _checked_mapping(value, allowed, path):
    if not isinstance(value, Mapping):
        raise ValueError(f"{path} must be an object")
    extra = set(value) - set(allowed)
    if extra:
        raise ValueError(f"Unknown {path} keys: {', '.join(sorted(map(str, extra)))}")
    return value


def _number(value, path, allow_zero=False):
    if value is None:
        return None
    if (not isinstance(value, numbers.Real) or isinstance(value, (bool, np.bool_))
            or not math.isfinite(value) or value < 0 or (value == 0 and not allow_zero)):
        qualifier = "nonnegative" if allow_zero else "positive"
        raise ValueError(f"{path} must be a finite {qualifier} number in metres or null")
    return float(value)


def _choice(value, choices, path):
    if not isinstance(value, str) or value.strip().lower() not in choices:
        raise ValueError(f"{path} must be one of {', '.join(choices)}")
    return value.strip().lower()


def resolve_uncertainty(user=None):
    """Deep-copy, expand and validate the nested ``uncertainty`` configuration.

    In enabled modes each supplied axis needs values for both dates. The chosen
    subset rule must be evaluable, even in flag mode, so a later mode change does
    not silently create an empty or misleading subset. Off permits partial values
    to be saved while still rejecting malformed numbers, enums and unknown keys.
    """
    result = deepcopy(DEFAULT_UNCERTAINTY)
    supplied = {} if user is None else _checked_mapping(user, result, "uncertainty")
    for key in ("mode", "subset_rule", "matching_sigma_m"):
        if key in supplied:
            result[key] = deepcopy(supplied[key])
    for epoch in ("dem1", "dem2"):
        if epoch not in supplied:
            continue
        axes = _checked_mapping(supplied[epoch], result[epoch], f"uncertainty.{epoch}")
        for axis, values in axes.items():
            values = _checked_mapping(values, result[epoch][axis], f"uncertainty.{epoch}.{axis}")
            result[epoch][axis].update(deepcopy(values))

    result["mode"] = _choice(result["mode"], ("off", "flag", "subset"), "uncertainty.mode")
    result["subset_rule"] = _choice(
        result["subset_rule"], ("horizontal", "vertical", "either", "both"),
        "uncertainty.subset_rule")
    result["matching_sigma_m"] = _number(
        result["matching_sigma_m"], "uncertainty.matching_sigma_m", allow_zero=True)
    complete = {}
    for axis in ("horizontal", "vertical"):
        present = []
        for epoch in ("dem1", "dem2"):
            item = result[epoch][axis]
            path = f"uncertainty.{epoch}.{axis}"
            item["value_m"] = _number(item["value_m"], path + ".value_m")
            metric = _choice(item["metric"], ("rmse", "95%", "95"), path + ".metric")
            item["metric"] = "95%" if metric == "95" else metric
            present.append(item["value_m"] is not None)
        complete[axis] = all(present)
        if result["mode"] != "off" and any(present) and not all(present):
            raise ValueError(f"Enabled uncertainty requires {axis} accuracy for both dem1 and dem2")
    if result["mode"] != "off":
        if not any(complete.values()):
            raise ValueError("Enabled uncertainty requires at least one complete horizontal or vertical accuracy pair")
        rule = result["subset_rule"]
        required = ("horizontal", "vertical") if rule == "both" else (() if rule == "either" else (rule,))
        if any(not complete[axis] for axis in required):
            raise ValueError(f"uncertainty.subset_rule '{rule}' requires complete accuracy pairs for {', '.join(required)}")
    return result


def _sigma(item, axis):
    value = item["value_m"]
    if value is None:
        return None
    if axis == "horizontal":
        return value / (math.sqrt(2.0) if item["metric"] == "rmse" else HORIZONTAL_95_FACTOR)
    return value / (1.0 if item["metric"] == "rmse" else VERTICAL_95_FACTOR)


def _finite_or_none(value):
    return float(value) if value is not None and math.isfinite(value) else None


def uncertainty_settings(cfg):
    """Return JSON-safe input settings, conversions and explicit model assumptions.

    ``cfg`` is the whole tracker configuration; the nested object is optional.
    This metadata is also the report returned for mode='off'.
    """
    settings = resolve_uncertainty(cfg.get("uncertainty"))
    converted = {
        epoch: {
            "horizontal_sigma_axis_m": _sigma(settings[epoch]["horizontal"], "horizontal"),
            "vertical_sigma_m": _sigma(settings[epoch]["vertical"], "vertical"),
        }
        for epoch in ("dem1", "dem2")
    }
    pair = {}
    for label in ("horizontal_sigma_axis_m", "vertical_sigma_m"):
        values = [converted[epoch][label] for epoch in ("dem1", "dem2")]
        pair[label] = _finite_or_none(math.hypot(*values)) if all(v is not None for v in values) else None
    matching = settings["matching_sigma_m"]
    assumptions = [
        "Pointwise 95% confidence under independent, unbiased Gaussian epoch errors; systematic bias must be assessed separately.",
        "Horizontal errors are isotropic with independent east and north components; input horizontal RMSE is radial, not per-axis or XYZ RMSE.",
        "Horizontal 95% inputs mean CE95 and vertical 95% inputs mean LE95 under this Gaussian model; empirical vegetation percentiles may not be convertible.",
        "Reported accuracy must represent the DSM surface and processing used; point-cloud or bare-earth specifications may omit DSM errors.",
        "Correlated errors, shared survey control, residual registration bias, surface change and spatial variation are not estimated from these scalar inputs.",
        "Do not add independent total residual errors to the survey components they already include.",
        "No automatic 3D magnitude threshold; horizontal and vertical estimates may be correlated.",
        "Subset rules 'either' and 'both' combine separate component tests, not a joint 95% or 3D significance test; 'either' can have a false-positive probability above 5%.",
        "Below threshold means not statistically resolved by this model, not stationary or zero displacement.",
        "Thresholds control nominal pointwise false positives under the model, not 95% detection probability or map-wide error rate.",
    ]
    if matching is None:
        scope = "survey_only_provisional"
        assumptions.append("Matching uncertainty is unspecified, not zero: thresholds use survey inputs only and are not a complete displacement detection limit.")
    else:
        scope = "survey_plus_specified_correspondence_provisional"
        assumptions.extend([
            "matching_sigma_m is an independent isotropic per-axis standard uncertainty of residual correspondence, not a correlation score or forward/backward tolerance.",
            "Matching variance is added to horizontal component variance; only correspondence error is propagated through the bilinear endpoint slope into vertical variance.",
            "Full absolute horizontal survey error is not added again to endpoint vertical error; geolocation offsets may cancel in matched-feature heights and vertical survey RMSE may already include slope effects.",
        ])
        if matching == 0:
            assumptions.append("Zero matching_sigma_m explicitly assumes no correspondence error; it is not an empirical accuracy determination.")
    return {
        "configuration": settings,
        "enabled": settings["mode"] != "off",
        "mode": settings["mode"],
        "subset_rule": settings["subset_rule"],
        "confidence_level": 0.95,
        "threshold_scope": scope,
        "matching_uncertainty_specified": matching is not None,
        "converted_epoch_standard_uncertainties": converted,
        "survey_pair_standard_uncertainties": pair,
        "horizontal_95_factor_per_axis": HORIZONTAL_95_FACTOR,
        "vertical_95_factor": VERTICAL_95_FACTOR,
        "assumptions": assumptions,
    }


def _endpoint_gradient_magnitude(z2, gt, xx, yy, dx, dy, accepted):
    """Bilinear interpolant slope at each endpoint without a whole-DEM gradient.

    Four finite supporting cell values are required, including at integer cell
    centres. At the outermost centre the final interior cell supplies a one-sided
    slope. No slope is inferred across NoData or outside the raster.
    """
    z2 = np.asarray(z2)
    if z2.ndim != 2:
        raise ValueError("z2 must be a two-dimensional aligned DSM")
    xx, yy = np.asarray(xx), np.asarray(yy)
    if xx.ndim != 1 or yy.ndim != 1 or (len(yy), len(xx)) != dx.shape:
        raise ValueError("xx and yy must be one-dimensional tracking column/row indices matching the displacement shape")
    transform = np.asarray(gt, dtype=float)
    if transform.shape != (6,) or not np.all(np.isfinite(transform)):
        raise ValueError("gt must contain six finite geotransform values")
    a, b, c, d = transform[1], transform[2], transform[4], transform[5]
    det = a*d-b*c
    if not math.isfinite(det) or det == 0:
        raise ValueError("gt must have a finite invertible horizontal transform")
    result = np.full(dx.shape, np.nan, dtype=np.float64)
    if min(z2.shape) < 2:
        return result
    with np.errstate(over="ignore", invalid="ignore"):
        columns = xx[np.newaxis, :] + (d*dx-b*dy)/det
        rows = yy[:, np.newaxis] + (-c*dx+a*dy)/det
    inside = (accepted & np.isfinite(columns) & np.isfinite(rows)
              & (columns >= 0) & (columns <= z2.shape[1]-1)
              & (rows >= 0) & (rows <= z2.shape[0]-1))
    target = np.flatnonzero(inside)
    if not target.size:
        return result
    pc, pr = columns.ravel()[target], rows.ravel()[target]
    c0 = np.minimum(np.floor(pc).astype(np.intp), z2.shape[1]-2)
    r0 = np.minimum(np.floor(pr).astype(np.intp), z2.shape[0]-2)
    fc, fr = pc-c0, pr-r0
    v00, v01 = z2[r0, c0].astype(float), z2[r0, c0+1].astype(float)
    v10, v11 = z2[r0+1, c0].astype(float), z2[r0+1, c0+1].astype(float)
    support = np.isfinite(v00) & np.isfinite(v01) & np.isfinite(v10) & np.isfinite(v11)
    with np.errstate(over="ignore", invalid="ignore"):
        derivative_col = (1-fr)*(v01-v00) + fr*(v11-v10)
        derivative_row = (1-fc)*(v10-v00) + fc*(v11-v01)
        gx = (d*derivative_col-c*derivative_row)/det
        gy = (-b*derivative_col+a*derivative_row)/det
        gradient = np.hypot(gx, gy)
    gradient[~support | ~np.isfinite(gradient)] = np.nan
    result.ravel()[target] = gradient
    return result


def evaluate_uncertainty(dx, dy, dz, z2, gt, xx, yy, cfg):
    """Evaluate six uncertainty bands at accepted tracked vectors.

    Flags are float arrays: 1=above the model threshold, 0=not above, NaN=unknown
    or rejected correspondence. All three displacement components must be finite
    to identify a valid tracker vector. Strict ``>`` is used at the threshold.
    Missing horizontal or vertical accuracy does not silently become zero.
    """
    report = uncertainty_settings(cfg)
    if not report["enabled"]:
        return {}, report
    dx, dy, dz = (np.asarray(a, dtype=np.float64) for a in (dx, dy, dz))
    if dx.ndim != 2 or dx.shape != dy.shape or dx.shape != dz.shape:
        raise ValueError("dx, dy and dz must be two-dimensional arrays of the same shape")
    accepted = np.isfinite(dx) & np.isfinite(dy) & np.isfinite(dz)
    fields = {name: np.full(dx.shape, np.nan, dtype=np.float64) for name in UNCERTAINTY_FIELDS}
    settings = report["configuration"]
    matching = settings["matching_sigma_m"]
    pair = report["survey_pair_standard_uncertainties"]
    h_sigma, z_sigma = pair["horizontal_sigma_axis_m"], pair["vertical_sigma_m"]
    if h_sigma is not None:
        h_total = math.hypot(h_sigma, matching or 0.0)
        h_limit = HORIZONTAL_95_FACTOR*h_total
        if math.isfinite(h_total) and math.isfinite(h_limit):
            fields["sigma_h_axis_m"][accepted] = h_total
            fields["lod_h95_m"][accepted] = h_limit
            fields["detected_horizontal"][accepted] = np.hypot(dx[accepted], dy[accepted]) > h_limit
    gradient_unsupported = 0
    if z_sigma is not None:
        z_total = np.full(dx.shape, z_sigma, dtype=np.float64)
        if matching is not None and matching > 0:
            gradient = _endpoint_gradient_magnitude(z2, gt, xx, yy, dx, dy, accepted)
            gradient_unsupported = int(np.count_nonzero(accepted & ~np.isfinite(gradient)))
            with np.errstate(over="ignore", invalid="ignore"):
                z_total = np.hypot(z_total, matching*gradient)
        with np.errstate(over="ignore", invalid="ignore"):
            z_limit = VERTICAL_95_FACTOR*z_total
        valid_z = accepted & np.isfinite(z_total) & np.isfinite(z_limit)
        fields["sigma_z_m"][valid_z] = z_total[valid_z]
        fields["lod_z95_m"][valid_z] = z_limit[valid_z]
        fields["detected_vertical"][valid_z] = np.abs(dz[valid_z]) > z_limit[valid_z]
    count = int(np.count_nonzero(accepted))
    report["counts"] = {
        "accepted_vectors": count,
        "horizontal_evaluated": int(np.count_nonzero(np.isfinite(fields["detected_horizontal"]))),
        "vertical_evaluated": int(np.count_nonzero(np.isfinite(fields["detected_vertical"]))),
        "horizontal_detected": int(np.count_nonzero(fields["detected_horizontal"] == 1)),
        "vertical_detected": int(np.count_nonzero(fields["detected_vertical"] == 1)),
        "vertical_endpoint_gradient_unsupported": gradient_unsupported,
        "selected_by_subset_rule": int(np.count_nonzero(detection_mask(fields, cfg))),
    }
    report["counts"]["horizontal_unknown"] = count-report["counts"]["horizontal_evaluated"]
    report["counts"]["vertical_unknown"] = count-report["counts"]["vertical_evaluated"]
    report["vertical_slope_method"] = (
        "analytic gradient of bilinear interpolant at matched endpoint; four finite supporting cells required"
        if matching is not None and matching > 0 and z_sigma is not None
        else "not evaluated; correspondence uncertainty unspecified, zero, or vertical survey pair unavailable")
    return fields, report


def detection_mask(fields, cfg):
    """Select known positive flags by rule; unknown never satisfies a required flag.

    ``fields`` must be the nonempty band dictionary from an enabled evaluation.
    'Either' can pass when one known component is detected and the other is unknown.
    This helper creates a separate subset mask; it never changes measured vectors.
    """
    settings = resolve_uncertainty(cfg.get("uncertainty"))
    if "detected_horizontal" not in fields or "detected_vertical" not in fields:
        raise ValueError("detection_mask requires uncertainty fields from an enabled evaluation")
    horizontal = np.asarray(fields["detected_horizontal"]) == 1
    vertical = np.asarray(fields["detected_vertical"]) == 1
    if horizontal.shape != vertical.shape:
        raise ValueError("Horizontal and vertical detection flags must have the same shape")
    rule = settings["subset_rule"]
    if rule == "horizontal":
        return horizontal
    if rule == "vertical":
        return vertical
    return horizontal & vertical if rule == "both" else horizontal | vertical
