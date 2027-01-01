"""Error-function chloride model, unit conversions and projection to the cover depth.

The model is the solution of Fick's second law in one dimension for a half-space
with a constant chloride content at the surface:

    C(x, t) = Cs - (Cs - Ci) * erf( x / (2 * sqrt(Da * t)) )

Units (the same as the companion Coastal Service-Life Estimator): depth in mm, time
in years, diffusion coefficient in mm2/year internally and m2/s at the interface,
chloride content in percent by mass (of concrete or of binder, used consistently).
"""
import numpy as np
from scipy.special import erfc, erfcinv

DAYS_PER_YEAR = 365.25
SECONDS_PER_YEAR = DAYS_PER_YEAR * 24 * 3600
M2_TO_MM2 = 1.0e6


def m2s_to_mm2yr(d_m2_per_s):
    return np.asarray(d_m2_per_s, dtype=float) * M2_TO_MM2 * SECONDS_PER_YEAR


def mm2yr_to_m2s(d_mm2_per_year):
    return np.asarray(d_mm2_per_year, dtype=float) / (M2_TO_MM2 * SECONDS_PER_YEAR)


def profile(depth_mm, da_mm2_per_year, cs, ci, exposure_years):
    """Chloride content at each depth after a given exposure time, constant Da."""
    x = np.asarray(depth_mm, dtype=float)
    return ci + (cs - ci) * erfc(x / (2.0 * np.sqrt(da_mm2_per_year * exposure_years)))


def _check_m(m):
    if not 0.0 <= m < 1.0:
        raise ValueError("The ageing exponent m must be at least 0 and less than 1.")


def diffusion_integral(age_years, d_ref, m=0.0, ref_age_years=1.0, start_age_years=0.0):
    """Integral of D(t) = d_ref * (ref_age / t)^m from the start of exposure to the given age, in mm2.

    With m = 0 this is d_ref * (age - start_age). Ages before the start of exposure give zero.
    """
    _check_m(m)
    age = np.maximum(np.asarray(age_years, dtype=float), start_age_years)
    p = 1.0 - m
    return d_ref * ref_age_years ** m * (age ** p - start_age_years ** p) / p


def instantaneous_from_average(da_average, m, ref_age_years, start_age_years=0.0):
    """Instantaneous coefficient at ref_age from the average over start_age..ref_age.

    A profile fit gives the average (apparent) coefficient over the exposure period.
    This returns the d_ref for which D(t) = d_ref * (ref_age / t)^m has that average.
    """
    if ref_age_years <= start_age_years:
        raise ValueError("The reference age must be later than the start of exposure.")
    duration = ref_age_years - start_age_years
    return da_average * duration / diffusion_integral(ref_age_years, 1.0, m, ref_age_years, start_age_years)


def chloride_at(depth_mm, age_years, cs, ci, d_ref, m=0.0, ref_age_years=1.0, start_age_years=0.0):
    """Chloride content at a depth and age. With m = 0, d_ref is the constant Da."""
    total = np.asarray(diffusion_integral(age_years, d_ref, m, ref_age_years, start_age_years), dtype=float)
    with np.errstate(divide="ignore"):
        arg = np.where(total > 0, depth_mm / (2.0 * np.sqrt(np.where(total > 0, total, 1.0))), np.inf)
    return ci + (cs - ci) * erfc(arg)


def time_to_threshold(depth_mm, threshold, cs, ci, d_ref, m=0.0, ref_age_years=1.0, start_age_years=0.0):
    """Age in years at which chloride at the depth reaches the threshold.

    Returns infinity when the threshold is not below Cs (it is never reached in this
    model) and the start of exposure when the threshold is not above Ci.
    """
    _check_m(m)
    if threshold >= cs:
        return float("inf")
    if threshold <= ci:
        return float(start_age_years)
    needed = (depth_mm / (2.0 * erfcinv((threshold - ci) / (cs - ci)))) ** 2   # mm2
    p = 1.0 - m
    return float((start_age_years ** p + needed * p / (d_ref * ref_age_years ** m)) ** (1.0 / p))
