# Chloride Profile Fitter

A free, open-source tool that takes a measured chloride profile of concrete (chloride content against depth) and fits the two numbers that describe it: the apparent chloride diffusion coefficient `Da` and the surface chloride content `Cs`. It follows the curve-fitting approach described in ASTM C1556 and NT BUILD 443. It can then use the fitted values to estimate the chloride content at the reinforcement at later ages and the time for it to reach a chosen threshold.

> **Status: prototype, version 0.1.** This is research software. It does not replace the test standard, a durability specialist or the engineer's judgment, and it must not be used to certify a structure or a mix. See [Limitations](#limitations).

This tool is a companion to the author's [Coastal Service-Life Estimator](https://github.com/mdshahajalal118/coastal-service-life-estimator). That tool needs a diffusion coefficient and a surface chloride content as inputs; this tool turns measured profiles into those inputs. Both use the same units and symbols.

## Example

The files in `examples/` are **made up for demonstration**. They were generated from the model itself with a small random error added (`examples/make_examples.py`); they are not measurements, and recovering the values they were generated with says nothing about how the tool performs on real concrete.

**1. Fit one profile** (ten 5 mm layers, 10 years of exposure, outermost layer left out):

```
python -m chloridefit.cli fit examples/profile.csv --out results/example_fit.csv
```

```
Profile: examples/profile.csv
Exposure time: 10.000 years (3652.5 days)   Background chloride Ci: 0.020
Points used: 9 of 10 (outermost layer left out)
Da = 9.893e-13 m2/s = 31.22 mm2/year   standard error 3.3e-14 m2/s   approx. 95% interval 9.12e-13 to 1.07e-12 m2/s
Cs = 0.600   standard error 0.009   approx. 95% interval 0.579 to 0.622
R2 = 0.9979   Residual standard deviation = 0.0070
```

**2. Fit several profiles in one run** (`python -m chloridefit.cli batch examples/batch_profiles.csv --out results/example_batch.csv`):

| profile_id | exposure (years) | points used | Da (m2/s) | std. error (m2/s) | Da (mm2/year) | Cs | std. error | R2 | note |
|---|---|---|---|---|---|---|---|---|---|
| P1-splash | 5.000 | 9 | 2.05e-12 | 6.29e-14 | 64.64 | 0.743 | 0.010 | 0.9982 | |
| P2-spray | 12.000 | 9 | 7.95e-13 | 2.99e-14 | 25.10 | 0.460 | 0.008 | 0.9973 | |
| P3-lab-35d | 0.096 | 7 | 6.59e-12 | 1.92e-13 | 208.01 | 0.862 | 0.014 | 0.9990 | |
| P4-flat | - | - | - | - | - | - | - | - | NOT FITTED: Chloride does not decrease with depth; the error-function model does not apply. |

`P4-flat` was written to fail, to show that a profile the model cannot describe is reported and not fitted.

**3. Project chloride at the reinforcement** (65 mm cover, fitted values from the first profile, ageing exponent 0.3 chosen only to show the option):

```
python -m chloridefit.cli project --profile examples/profile.csv --cover 65 --m 0.3 --out results/example_projection.csv
```

```
Projection at cover 65 mm: Da = 9.893e-13 m2/s, Cs = 0.600, Ci = 0.020, threshold = 0.05, exposure starts at age 0 days
 age_years  chloride_constant_da  chloride_time_dependent
        10                0.0254                   0.0254
        25                0.0780                   0.0543
        50                0.1620                   0.1004
        75                0.2185                   0.1353
Time for chloride at the cover to reach the threshold, constant Da: 17.9 years
Time to reach the threshold with D(t) = Dref*(tref/t)^m, m = 0.3: 22.9 years
  (Da taken as the average over exposure up to age 10 years; Dref = 6.925e-13 m2/s at tref = 10 years. m is your input and must be justified for the binder and exposure; the tool has no default.)
```

(The command first prints the fit shown under 1.) Values you already have can be given directly: `python -m chloridefit.cli project --da 1.0e-12 --cs 0.6 --ci 0.02 --cover 65`.

## Installation

Python 3.10 or later.

```
pip install -r requirements.txt
python -m pytest -q
```

## How it works

**Fit.** The model is the error-function solution of Fick's second law for one-dimensional diffusion into a deep body with a constant chloride content at the surface:

```
C(x, t) = Cs - (Cs - Ci) * erf( x / (2 * sqrt(Da * t)) )
```

`x` is depth, `t` the exposure time, `Ci` the initial (background) chloride content. `Da` and `Cs` are found by non-linear least squares (`scipy.optimize.curve_fit`). By default the outermost layer is left out of the fit, as the test methods do. The standard errors come from the covariance matrix of the fit, and the approximate 95 percent intervals are the estimate plus or minus the Student t value (n - 2 degrees of freedom) times the standard error. The tool refuses to fit when fewer than three points remain, when chloride does not decrease with depth, when no point is above `Ci`, or when the search does not converge.

**Projection, constant Da.** The same equation is evaluated at the cover depth. The time to reach a threshold `Cth` has a closed form:

```
t = t0 + ( cover / (2 * erfcinv( (Cth - Ci) / (Cs - Ci) )) )^2 / Da
```

where `t0` is the age at which exposure began.

**Projection, time-dependent coefficient (optional).** With `--m` the instantaneous coefficient falls with age as `D(t) = Dref * (tref / t)^m`. The term `Da * t` in the error function is replaced by the integral of `D` over the exposure:

```
T(t) = integral from t0 to t of D(s) ds = Dref * tref^m * ( t^(1-m) - t0^(1-m) ) / (1 - m)
C(x, t) = Cs - (Cs - Ci) * erf( x / (2 * sqrt(T(t))) )
```

which is the same as using the average of `D(t)` over the exposure period. A coefficient fitted from a profile is itself such an average, over the exposure of that profile. The tool therefore treats a fitted `Da` as the average up to the end of that exposure (`tref`) and works out the `Dref` that gives this average, so that the projection passes through the measured profile. Use `--da-kind instantaneous` if your `Da` is the instantaneous value at `tref`. **The ageing exponent `m` is an input you must justify** for your binder and exposure; the tool has no default and the 0.3 in the example is not a recommendation. With `m = 0` the result is the constant-`Da` result.

More detail, including units, is in [docs/METHOD.md](docs/METHOD.md).

## Inputs

Profile CSV (lines starting with `#` are comments):

| Column | Meaning |
|---|---|
| `depth_mm` | depth at the middle of each ground layer, mm |
| `chloride_pct` | chloride content of that layer, percent by mass of concrete or of binder |
| `profile_id` | optional; needed for `batch`, one id per profile |
| `exposure_days` or `exposure_years` | optional; exposure time, one value per profile |
| `background_chloride_pct` | optional; initial chloride content `Ci`, one value per profile |

The exposure time and `Ci` can also be given as header lines (`# exposure_days: 35`, `# background_chloride_pct: 0.02`) or on the command line (`--exposure-days`, `--exposure-years`, `--ci`). The command line takes priority, then the columns, then the header, then (for `Ci` only) `config/parameters.yaml`. A year is 365.25 days.

`Cs`, `Ci` and the threshold must all be on the same basis as the profile. The tool does not convert between percent by mass of concrete and percent by mass of binder.

| Option of `project` | Meaning |
|---|---|
| `--profile` or `--da` and `--cs` | fit a profile first, or give `Da` (m2/s) and `Cs` directly |
| `--cover` | cover depth to the reinforcement, mm |
| `--threshold` | chloride content taken as the limit at the steel |
| `--ages` | concrete ages in years, comma-separated |
| `--m`, `--ref-age-years`, `--da-kind` | ageing exponent, the age `tref` that `Da` refers to, and whether `Da` is an average or an instantaneous value |
| `--start-age-days` | age of the concrete when exposure began |

## Parameters

Defaults are in `config/parameters.yaml`: the background chloride used when none is given, whether the first layer is dropped, and the threshold and ages used in the examples. **They are starting values so that the examples run, not values from a standard.** Confirm or replace each one before relying on a result.

## Limitations

- **Not validated.** The tool has only been checked against profiles generated from its own model. It has not been compared with measured profiles or with other software.
- **Constant surface chloride.** The model assumes `Cs` is reached at once and stays constant. In structures it builds up over years and varies with exposure, so a fitted `Cs` describes the profile at the time of sampling only.
- **One-dimensional diffusion into a deep, uncracked body.** Corners, thin members, cracks and reinforcement in the path are not modelled.
- **No convection zone.** Wetting and drying, wash-out and carbonation disturb the outer layers. Leaving out the first layer is a crude remedy; a profile whose peak lies deeper needs more layers removed by the user or a different model.
- **No chloride binding, no separate treatment of free and bound chloride, no temperature effect.** `Da` is an apparent value that lumps these together for the conditions of the test.
- **Projection is an extrapolation.** It keeps `Cs` fixed and depends strongly on `m`, which a single profile cannot provide. The model lets `D(t)` fall without limit; some service-life models stop the decline after a set age, which gives shorter times.
- **Uncertainty is approximate.** The intervals come from a linear approximation, treat every point as equally precise and ignore errors in depth, exposure time and `Ci`. They are not carried into the projection.
- **The threshold is an input**, not a property the tool knows. Published values vary widely with the steel, the binder and the method of measurement.
- **Laboratory and field values differ.** A `Da` from a short immersion test on young concrete is not the `Da` of a structure after decades.

## References

- ASTM C1556, *Standard Test Method for Determining the Apparent Chloride Diffusion Coefficient of Cementitious Mixtures by Bulk Diffusion*. Consult the current edition.
- NT BUILD 443, *Concrete, Hardened: Accelerated Chloride Penetration*. Nordtest.
- ASTM C1152/C1152M, *Standard Test Method for Acid-Soluble Chloride in Mortar and Concrete*.
- Crank, J. (1975). *The Mathematics of Diffusion*, 2nd ed. Oxford University Press.
- Collepardi, M., Marcialis, A., and Turriziani, R. (1972). Penetration of chloride ions into cement pastes and concretes. *Journal of the American Ceramic Society*, 55(10).
- Mangat, P. S., and Molloy, B. T. (1994). Prediction of long term chloride concentration in concrete. *Materials and Structures*, 27.
- Thomas, M. D. A., and Bamforth, P. B. (1999). Modelling chloride diffusion in concrete: effect of fly ash and slag. *Cement and Concrete Research*, 29(4).
- Life-365 Consortium. *Life-365 Service Life Prediction Model*, user's manual. Consult the current edition.

## About

Written by Mohammad Shahjalal, Ph.D. student in Industrial Engineering, Lamar University. The first version was written with AI coding assistance.

## Licence

MIT Licence (see [LICENSE](LICENSE)).
