"""Least-squares fit of the apparent diffusion coefficient Da and the surface chloride Cs."""
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import t as student_t

from .model import mm2yr_to_m2s, profile


class FitError(ValueError):
    """The profile cannot be fitted, or the fit cannot be trusted."""


def _start_values(x, c, ci, years):
    """Rough Cs and Da to start the search: Cs a little above the largest value, Da from
    the depth at which the profile has fallen halfway (erf(0.477) = 0.5)."""
    cs0 = ci + 1.2 * (c.max() - ci)
    half = ci + 0.5 * (cs0 - ci)
    below = np.nonzero(c < half)[0]
    x_half = x[below[0]] if below.size else x[-1]
    return max((x_half / 0.954) ** 2 / years, 1e-6), cs0


def fit_profile(depth_mm, chloride, exposure_years, ci, drop_first=True, warn_below=6):
    """Fit C(x) = Cs - (Cs - Ci) * erf(x / (2 sqrt(Da t))) to one profile.

    depth_mm is the depth at the middle of each layer. With drop_first the shallowest
    layer is left out. Returns a dict; Da is given in mm2/year and in m2/s.
    """
    x = np.asarray(depth_mm, dtype=float)
    c = np.asarray(chloride, dtype=float)
    if x.shape != c.shape or x.ndim != 1:
        raise FitError("Depth and chloride must be two columns of the same length.")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(c))):
        raise FitError("The profile has missing or non-numeric values.")
    if not (np.isfinite(exposure_years) and exposure_years > 0):
        raise FitError("The exposure time must be greater than zero.")
    if np.any(x <= 0):
        raise FitError("Depths must be greater than zero (use the middle of each layer, in mm).")
    order = np.argsort(x)
    x, c = x[order], c[order]
    n_total = x.size
    if drop_first:
        x, c = x[1:], c[1:]
    n = x.size
    if n < 3:
        raise FitError(f"Too few points: {n} left to fit two parameters; at least 3 are needed"
                       + (" after leaving out the outermost layer." if drop_first else "."))
    if c.max() <= ci:
        raise FitError("No point is above the background chloride content, so there is nothing to fit.")
    if np.polyfit(x, c, 1)[0] >= 0:
        raise FitError("Chloride does not decrease with depth; the error-function model does not apply.")

    def model(depth, da, cs):
        return profile(depth, da, cs, ci, exposure_years)

    p0 = _start_values(x, c, ci, exposure_years)
    try:
        popt, pcov = curve_fit(model, x, c, p0=p0, bounds=([1e-9, ci + 1e-12], [np.inf, np.inf]),
                               x_scale=p0, ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=2000)
    except (RuntimeError, ValueError) as exc:
        raise FitError(f"The fit did not converge: {exc}") from exc
    if not np.all(np.isfinite(pcov)):
        raise FitError("The fit did not converge to a unique answer (the covariance could not be estimated).")

    da, cs = popt
    da_se, cs_se = np.sqrt(np.diag(pcov))
    resid = c - model(x, da, cs)
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((c - c.mean()) ** 2))
    dof = n - 2
    tq = student_t.ppf(0.975, dof)
    warnings = []
    if n < warn_below:
        warnings.append(f"only {n} points were fitted; the intervals are wide and approximate")
    if 2.0 * np.sqrt(da * exposure_years) > 3.0 * x.max():
        warnings.append("the profile is almost flat over the sampled depth; Da is poorly determined")
    return {
        "exposure_years": float(exposure_years), "ci": float(ci),
        "n_total": int(n_total), "n_used": int(n), "dropped_first": bool(drop_first),
        "da_mm2_per_year": float(da), "da_m2_per_s": float(mm2yr_to_m2s(da)),
        "da_se_m2_per_s": float(mm2yr_to_m2s(da_se)),
        "da_lo_m2_per_s": float(mm2yr_to_m2s(da - tq * da_se)),
        "da_hi_m2_per_s": float(mm2yr_to_m2s(da + tq * da_se)),
        "cs": float(cs), "cs_se": float(cs_se),
        "cs_lo": float(cs - tq * cs_se), "cs_hi": float(cs + tq * cs_se),
        "r2": 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan"),
        "resid_sd": float(np.sqrt(ss_res / dof)),
        "warnings": warnings,
    }
