# Method

This note describes what the code does, in the author's own words. It does not reproduce the test standards; read ASTM C1556 and NT BUILD 443 for the test procedure and their reporting rules. Defaults are in `config/parameters.yaml` and are starting values only.

## 1. Symbols and units

| Symbol | Meaning | Unit |
|---|---|---|
| `x` | depth from the exposed surface (middle of a layer) | mm |
| `t` | time; exposure time in the fit, concrete age in the projection | years (input also in days) |
| `C`, `Cs`, `Ci`, `Cth` | chloride content; at the surface; initial; threshold | % by mass of concrete or of binder, one basis throughout |
| `Da` | apparent diffusion coefficient | m2/s reported; mm2/year inside the code |
| `m` | ageing exponent | none |

Conversions: 1 year = 365.25 days = 31 557 600 s, and 1 m2 = 10^6 mm2, so 1e-12 m2/s = 31.5576 mm2/year. These are the conventions of the companion Coastal Service-Life Estimator.

## 2. Model

Fick's second law in one dimension, `dC/dt = D * d2C/dx2`, for a half-space that starts at `Ci` everywhere and is held at `Cs` at the surface, has the solution

```
C(x, t) = Cs - (Cs - Ci) * erf( x / (2 * sqrt(Da * t)) )
```

## 3. Fit (`chloridefit/fit.py`)

1. Sort the points by depth. If the first layer is to be left out, remove the shallowest point.
2. Stop with a message if fewer than 3 points remain, if a value is missing, if the exposure time is not positive, if no point is above `Ci`, or if a straight line through the points does not slope downward.
3. Starting values: `Cs` a little above the largest measured value; `Da` from the depth at which the profile has fallen about halfway, using `erf(0.477) = 0.5`.
4. Minimise the sum of squared differences between measured and calculated chloride over `Da` and `Cs` with `scipy.optimize.curve_fit` (bounded, `Da > 0`, `Cs > Ci`). `Ci` and `t` are fixed inputs, not fitted.
5. Stop with a message if the search fails or the covariance matrix cannot be estimated.

Reported: `Da`, `Cs`, their standard errors (square roots of the diagonal of the covariance matrix, which `curve_fit` scales by the residual variance), approximate 95 % intervals (estimate ± t(0.975, n−2) × standard error), `R2 = 1 − SSres/SStot`, the residual standard deviation `sqrt(SSres/(n−2))`, and the number of points used. Warnings are printed when fewer points than `warn_below_points` were fitted and when `2*sqrt(Da*t)` is more than three times the deepest sampled depth (the profile is then nearly flat and `Da` is poorly determined).

All points have equal weight. The intervals are a linear approximation and can be too narrow; with few points they are wide.

## 4. Projection (`chloridefit/model.py`)

Ages are concrete ages; exposure starts at age `t0` (`exposure_start_age_days`, 0 unless changed).

**Constant coefficient.** `C(cover, t)` from the equation in section 2 with `t − t0` as the exposure time. The age at which the threshold is reached is

```
t = t0 + Tneed / Da,     Tneed = ( cover / (2 * erfcinv( (Cth − Ci)/(Cs − Ci) )) )^2
```

If `Cth ≥ Cs` the threshold is never reached in this model and the tool says so.

**Time-dependent coefficient.** Two formulations are in common use and they are not interchangeable: (a) the *instantaneous* coefficient follows `D(t) = Dref*(tref/t)^m` and is integrated over the exposure; (b) the *apparent average* coefficient itself is written as `Da(t) = Da,ref*(tref/t)^m` and put straight into the error function. This tool uses (a), the form used by the companion tool:

```
T(t) = ∫ from t0 to t of Dref*(tref/s)^m ds = Dref * tref^m * ( t^(1−m) − t0^(1−m) ) / (1 − m),   0 ≤ m < 1
C(x, t) = Cs − (Cs − Ci) * erf( x / (2*sqrt(T(t))) )
t(Cth) = [ t0^(1−m) + Tneed*(1 − m) / (Dref * tref^m) ]^(1/(1−m))
```

`T(t)/(t − t0)` is the effective average coefficient over the exposure. Because `D` depends on time only, replacing `Da*t` by `T(t)` is an exact solution of the diffusion equation, not an approximation.

**Which coefficient is `Da`?** A profile fit returns the average over that profile's exposure, not an instantaneous value. With `--da-kind average` (the default) the tool solves `T(tref) = Da*(tref − t0)` for `Dref`; for `t0 = 0` this is `Dref = Da*(1 − m)`. With `--profile`, `tref` is the age at the end of the profile's exposure. With `--da-kind instantaneous`, `Da` is used as `Dref` directly. An exponent `m` taken from the literature must be one derived for formulation (a); exponents derived for (b) have a different meaning.

`m` is never assumed. It depends on the binder and the exposure, and one profile cannot determine it; two or more profiles of the same concrete at different ages are needed to estimate it. The decline is not stopped at any age.

## 5. Checks in `tests/`

The tests recover known `Da` and `Cs` from noise-free generated profiles, check the unit conversion, substitute the time-to-threshold back into the model, compare the integral of `D(t)` with a numerical integration, confirm that `m = 0` gives the constant case, and run the command line on the example files. They show that the code does what this note says. They are not a validation against measurements.
