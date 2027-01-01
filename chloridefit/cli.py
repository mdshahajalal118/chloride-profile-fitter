"""Command-line interface.

    python -m chloridefit.cli fit examples/profile.csv
    python -m chloridefit.cli batch examples/batch_profiles.csv
    python -m chloridefit.cli project --profile examples/profile.csv --cover 50 --m 0.3
    python -m chloridefit.cli project --da 1.0e-12 --cs 0.6 --ci 0.02 --cover 50
"""
import argparse

import pandas as pd

from . import __version__
from .data import CONFIG_PATH, background_chloride, exposure_years, load_config, read_profiles
from .fit import FitError, fit_profile
from .model import (DAYS_PER_YEAR, chloride_at, instantaneous_from_average, m2s_to_mm2yr,
                    mm2yr_to_m2s, time_to_threshold)

BATCH_COLUMNS = ["exposure_years", "ci", "n_used", "da_m2_per_s", "da_se_m2_per_s", "da_mm2_per_year",
                 "cs", "cs_se", "r2", "resid_sd"]


def _fit_group(group, meta, args, cfg):
    years = exposure_years(group, meta, args.exposure_days, args.exposure_years)
    ci = background_chloride(group, meta, cfg, args.ci)
    drop = cfg["drop_first_layer"] if args.first_layer is None else args.first_layer == "drop"
    return fit_profile(group["depth_mm"], group["chloride_pct"], years, ci,
                       drop_first=drop, warn_below=cfg["warn_below_points"])


def _one_profile(args, cfg):
    """Fit the single profile named by the arguments and return the result."""
    df, meta = read_profiles(args.profile)
    if "profile_id" in df.columns:
        ids = list(df["profile_id"].unique())
        if args.profile_id is None and len(ids) > 1:
            raise ValueError("The file holds several profiles. Choose one with --profile-id or use the 'batch' command.")
        if args.profile_id is not None:
            if args.profile_id not in ids:
                raise ValueError(f"No profile with id '{args.profile_id}' in the file.")
            df = df[df["profile_id"] == args.profile_id]
    return _fit_group(df, meta, args, cfg)


def _print_fit(r):
    left_out = " (outermost layer left out)" if r["dropped_first"] else ""
    print(f"Exposure time: {r['exposure_years']:.3f} years ({r['exposure_years'] * DAYS_PER_YEAR:.1f} days)"
          f"   Background chloride Ci: {r['ci']:.3f}")
    print(f"Points used: {r['n_used']} of {r['n_total']}{left_out}")
    print(f"Da = {r['da_m2_per_s']:.3e} m2/s = {r['da_mm2_per_year']:.2f} mm2/year   "
          f"standard error {r['da_se_m2_per_s']:.1e} m2/s   "
          f"approx. 95% interval {r['da_lo_m2_per_s']:.2e} to {r['da_hi_m2_per_s']:.2e} m2/s")
    print(f"Cs = {r['cs']:.3f}   standard error {r['cs_se']:.3f}   "
          f"approx. 95% interval {r['cs_lo']:.3f} to {r['cs_hi']:.3f}")
    print(f"R2 = {r['r2']:.4f}   Residual standard deviation = {r['resid_sd']:.4f}")
    for w in r["warnings"]:
        print(f"Warning: {w}.")


def cmd_fit(args):
    r = _one_profile(args, load_config(args.config))
    print(f"Profile: {args.profile}")
    _print_fit(r)
    if args.out:
        pd.DataFrame([{k: v for k, v in r.items() if k != "warnings"}]).to_csv(args.out, index=False)
        print(f"\nSaved to {args.out}")


def cmd_batch(args):
    cfg = load_config(args.config)
    df, meta = read_profiles(args.profile)
    if "profile_id" not in df.columns:
        raise ValueError("Batch mode needs a 'profile_id' column.")
    rows = []
    for pid, group in df.groupby("profile_id", sort=False):
        try:
            r = _fit_group(group, meta, args, cfg)
            rows.append({"profile_id": pid, **{k: r[k] for k in BATCH_COLUMNS}, "note": "; ".join(r["warnings"])})
        except (FitError, ValueError) as exc:
            rows.append({"profile_id": pid, "note": f"NOT FITTED: {exc}"})
    table = pd.DataFrame(rows, columns=["profile_id"] + BATCH_COLUMNS + ["note"])
    shown = table.copy()
    for col in ("da_m2_per_s", "da_se_m2_per_s"):
        shown[col] = shown[col].map(lambda v: "-" if pd.isna(v) else f"{v:.2e}")
    shown["n_used"] = shown["n_used"].map(lambda v: "-" if pd.isna(v) else f"{int(v)}")
    pd.set_option("display.width", 250, "display.max_colwidth", 120)
    print(shown.round({"exposure_years": 3, "ci": 3, "da_mm2_per_year": 2, "cs": 3, "cs_se": 3, "r2": 4, "resid_sd": 4})
          .to_string(index=False, na_rep="-"))
    print(f"\nFitted {int(table['cs'].notna().sum())} of {len(table)} profiles.")
    if args.out:
        table.to_csv(args.out, index=False)
        print(f"Saved to {args.out}")


def _years(age):
    return "never (threshold is not below Cs)" if age == float("inf") else f"{age:.1f} years"


def cmd_project(args):
    cfg = load_config(args.config)
    start = (cfg["exposure_start_age_days"] if args.start_age_days is None else args.start_age_days) / DAYS_PER_YEAR
    if args.profile:
        r = _one_profile(args, cfg)
        print(f"Fitted from {args.profile}:")
        _print_fit(r)
        da, cs, ci = r["da_mm2_per_year"], r["cs"], r["ci"]
        ref = start + r["exposure_years"] if args.ref_age_years is None else args.ref_age_years
        kind = args.da_kind or "average"
    else:
        if args.da is None or args.cs is None:
            raise ValueError("Give either --profile, or both --da (m2/s) and --cs.")
        da, cs = float(m2s_to_mm2yr(args.da)), args.cs
        ci = cfg["background_chloride_pct"] if args.ci is None else args.ci
        ref, kind = args.ref_age_years, args.da_kind or "average"
    if cs <= ci:
        raise ValueError("Cs must be greater than the background chloride Ci.")
    threshold = cfg["chloride_threshold_pct"] if args.threshold is None else args.threshold
    ages = [float(a) for a in args.ages.split(",")] if args.ages else cfg["projection_ages_years"]

    print(f"\nProjection at cover {args.cover:g} mm: Da = {mm2yr_to_m2s(da):.3e} m2/s, Cs = {cs:.3f}, "
          f"Ci = {ci:.3f}, threshold = {threshold:g}, exposure starts at age {start * DAYS_PER_YEAR:g} days")
    table = pd.DataFrame({"age_years": ages})
    table["chloride_constant_da"] = chloride_at(args.cover, ages, cs, ci, da, start_age_years=start)
    t_const = time_to_threshold(args.cover, threshold, cs, ci, da, start_age_years=start)
    t_aged = None
    if args.m is not None:
        if ref is None:
            raise ValueError("With --m and a user-supplied Da, give --ref-age-years (the age that Da refers to).")
        d_ref = instantaneous_from_average(da, args.m, ref, start) if kind == "average" else da
        table["chloride_time_dependent"] = chloride_at(args.cover, ages, cs, ci, d_ref, args.m, ref, start)
        t_aged = time_to_threshold(args.cover, threshold, cs, ci, d_ref, args.m, ref, start)
    print(table.round(4).to_string(index=False))
    print(f"Time for chloride at the cover to reach the threshold, constant Da: {_years(t_const)}")
    if t_aged is not None:
        meaning = (f"Da taken as the average over exposure up to age {ref:g} years" if kind == "average"
                   else f"Da taken as the instantaneous value at age {ref:g} years")
        print(f"Time to reach the threshold with D(t) = Dref*(tref/t)^m, m = {args.m:g}: {_years(t_aged)}")
        print(f"  ({meaning}; Dref = {mm2yr_to_m2s(d_ref):.3e} m2/s at tref = {ref:g} years. "
              "m is your input and must be justified for the binder and exposure; the tool has no default.)")
    if args.out:
        table.to_csv(args.out, index=False)
        print(f"\nSaved to {args.out}")


def _fit_options(p):
    p.add_argument("--exposure-days", type=float, help="exposure time in days (overrides the file)")
    p.add_argument("--exposure-years", type=float, help="exposure time in years (overrides the file)")
    p.add_argument("--ci", type=float, help="initial (background) chloride content, same basis as the profile")
    p.add_argument("--first-layer", choices=["drop", "keep"], help="leave out or keep the outermost layer (default: config)")
    p.add_argument("--config", default=str(CONFIG_PATH))
    p.add_argument("--out", help="save the result to this CSV file")


def main(argv=None):
    p = argparse.ArgumentParser(prog="chloridefit", description="Fit the apparent chloride diffusion coefficient and "
                                "surface chloride from a measured profile, and project chloride at the reinforcement.")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)

    f = sub.add_parser("fit", help="fit Da and Cs to one chloride profile")
    f.add_argument("profile", help="CSV with columns depth_mm, chloride_pct")
    f.add_argument("--profile-id", help="which profile to fit when the file holds several")
    _fit_options(f)
    f.set_defaults(func=cmd_fit)

    b = sub.add_parser("batch", help="fit every profile in a CSV with a profile_id column")
    b.add_argument("profile", help="CSV with columns profile_id, depth_mm, chloride_pct")
    _fit_options(b)
    b.set_defaults(func=cmd_batch)

    j = sub.add_parser("project", help="chloride at the cover depth over time and time to reach a threshold")
    j.add_argument("--profile", help="fit this profile CSV first and use its Da and Cs")
    j.add_argument("--profile-id", help="which profile to use when the file holds several")
    j.add_argument("--da", type=float, help="apparent diffusion coefficient, m2/s (when no --profile)")
    j.add_argument("--cs", type=float, help="surface chloride content (when no --profile)")
    j.add_argument("--cover", type=float, required=True, help="cover depth to the reinforcement, mm")
    j.add_argument("--threshold", type=float, help="chloride threshold, same basis as Cs (default: config)")
    j.add_argument("--ages", help="comma-separated concrete ages in years (default: config)")
    j.add_argument("--m", type=float, help="ageing exponent in D(t) = Dref*(tref/t)^m; 0 <= m < 1; no default")
    j.add_argument("--ref-age-years", type=float, help="age tref that Da refers to (default with --profile: end of its exposure)")
    j.add_argument("--da-kind", choices=["average", "instantaneous"],
                   help="whether Da is the average over exposure up to tref (a profile fit; default) or the instantaneous value at tref")
    j.add_argument("--start-age-days", type=float, help="age of the concrete when exposure began (default: config)")
    _fit_options(j)
    j.set_defaults(func=cmd_project)

    args = p.parse_args(argv)
    try:
        args.func(args)
    except (FitError, ValueError, FileNotFoundError) as exc:
        raise SystemExit(f"Error: {exc}")


if __name__ == "__main__":
    main()
