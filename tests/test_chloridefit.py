"""Tests for the model, the fit and the command line.

Run from the project folder with:  python -m pytest -q
"""
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chloridefit import model  # noqa: E402
from chloridefit.cli import main  # noqa: E402
from chloridefit.fit import FitError, fit_profile  # noqa: E402

DEPTHS = np.arange(2.5, 50.0, 5.0)
DA = float(model.m2s_to_mm2yr(1.0e-12))
EXAMPLE = str(ROOT / "examples" / "profile.csv")
BATCH = str(ROOT / "examples" / "batch_profiles.csv")


def test_unit_conversion():
    # 1e-12 m2/s = 1e-6 mm2/s; one year of 365.25 days has 31 557 600 s.
    assert DA == pytest.approx(31.5576, rel=1e-12)
    assert float(model.mm2yr_to_m2s(DA)) == pytest.approx(1.0e-12, rel=1e-12)


def test_profile_limits():
    assert model.profile(0.0, DA, 0.6, 0.02, 10.0) == pytest.approx(0.6)
    assert model.profile(1.0e4, DA, 0.6, 0.02, 10.0) == pytest.approx(0.02)
    # at x = 2*sqrt(Da*t) the content is Ci + (Cs - Ci) * erfc(1)
    assert model.profile(2 * math.sqrt(DA * 10), DA, 0.6, 0.02, 10.0) == pytest.approx(0.02 + 0.58 * math.erfc(1.0))


@pytest.mark.parametrize("drop_first", [True, False])
def test_fit_recovers_known_values(drop_first):
    c = model.profile(DEPTHS, DA, 0.60, 0.02, 10.0)
    r = fit_profile(DEPTHS, c, 10.0, 0.02, drop_first=drop_first)
    assert r["da_m2_per_s"] == pytest.approx(1.0e-12, rel=1e-6)
    assert r["da_mm2_per_year"] == pytest.approx(DA, rel=1e-6)
    assert r["cs"] == pytest.approx(0.60, rel=1e-6)
    assert r["r2"] == pytest.approx(1.0, abs=1e-9)
    assert r["n_used"] == len(DEPTHS) - (1 if drop_first else 0)


def test_fit_recovers_short_laboratory_exposure():
    depths = np.arange(1.0, 17.0, 2.0)
    years = 35 / model.DAYS_PER_YEAR
    c = model.profile(depths, float(model.m2s_to_mm2yr(6.0e-12)), 0.9, 0.0, years)
    r = fit_profile(depths[::-1], c[::-1], years, 0.0)       # order of rows must not matter
    assert r["da_m2_per_s"] == pytest.approx(6.0e-12, rel=1e-6)
    assert r["cs"] == pytest.approx(0.9, rel=1e-6)


def test_dropping_a_disturbed_outer_layer_helps():
    c = model.profile(DEPTHS, DA, 0.60, 0.02, 10.0)
    c[0] -= 0.15
    assert fit_profile(DEPTHS, c, 10.0, 0.02, drop_first=True)["cs"] == pytest.approx(0.60, rel=1e-6)
    assert fit_profile(DEPTHS, c, 10.0, 0.02, drop_first=False)["cs"] < 0.58


def test_noise_gives_intervals_that_contain_the_estimate():
    rng = np.random.default_rng(1)
    c = model.profile(DEPTHS, DA, 0.60, 0.02, 10.0) + rng.normal(0, 0.01, DEPTHS.size)
    r = fit_profile(DEPTHS, c, 10.0, 0.02)
    assert r["da_lo_m2_per_s"] < r["da_m2_per_s"] < r["da_hi_m2_per_s"]
    assert r["cs_se"] > 0 and r["resid_sd"] > 0 and 0.9 < r["r2"] < 1.0


def test_fit_errors():
    c = model.profile(DEPTHS, DA, 0.60, 0.02, 10.0)
    with pytest.raises(FitError, match="Too few points"):
        fit_profile(DEPTHS[:3], c[:3], 10.0, 0.02, drop_first=True)
    with pytest.raises(FitError, match="does not decrease"):
        fit_profile(DEPTHS, c[::-1], 10.0, 0.02)
    with pytest.raises(FitError, match="exposure time"):
        fit_profile(DEPTHS, c, 0.0, 0.02)
    with pytest.raises(FitError, match="background"):
        fit_profile(DEPTHS, c, 10.0, 0.9)
    with pytest.raises(FitError, match="missing"):
        fit_profile(DEPTHS, np.where(DEPTHS > 40, np.nan, c), 10.0, 0.02)


@pytest.mark.parametrize("m,start", [(0.0, 0.0), (0.0, 0.5), (0.4, 0.0), (0.4, 28 / 365.25)])
def test_time_to_threshold_reproduces_the_threshold(m, start):
    t = model.time_to_threshold(50.0, 0.05, 0.6, 0.02, DA, m, 1.0, start)
    assert t > start
    assert float(model.chloride_at(50.0, t, 0.6, 0.02, DA, m, 1.0, start)) == pytest.approx(0.05, rel=1e-9)


def test_constant_case_closed_form():
    # erfc(z) = (0.05 - 0.02) / (0.6 - 0.02); t = (x / (2 z))^2 / Da
    from scipy.special import erfcinv
    z = float(erfcinv(0.03 / 0.58))
    assert model.time_to_threshold(50.0, 0.05, 0.6, 0.02, DA) == pytest.approx((50.0 / (2 * z)) ** 2 / DA, rel=1e-12)


def test_time_dependent_reduces_to_constant_when_m_is_zero():
    ages = np.array([5.0, 20.0, 75.0])
    a = model.chloride_at(50.0, ages, 0.6, 0.02, DA, start_age_years=0.1)
    b = model.chloride_at(50.0, ages, 0.6, 0.02, DA, 0.0, 7.0, 0.1)
    assert np.allclose(a, b, rtol=1e-12)
    assert np.allclose(a, model.profile(50.0, DA, 0.6, 0.02, ages - 0.1), rtol=1e-12)
    assert model.instantaneous_from_average(DA, 0.0, 10.0, 0.1) == pytest.approx(DA)


def test_average_and_instantaneous_coefficients_agree():
    m, ref, start = 0.35, 10.0, 0.2
    d_ref = model.instantaneous_from_average(DA, m, ref, start)
    # the integral of D(t) over the exposure equals average * duration (checked numerically too)
    assert float(model.diffusion_integral(ref, d_ref, m, ref, start)) == pytest.approx(DA * (ref - start), rel=1e-12)
    t = np.linspace(start, ref, 200001)
    d = d_ref * (ref / t) ** m
    assert float(np.sum((d[1:] + d[:-1]) / 2 * np.diff(t))) == pytest.approx(DA * (ref - start), rel=1e-6)
    # so the chloride at the end of that exposure is the same as with the constant average
    assert float(model.chloride_at(30.0, ref, 0.6, 0.02, d_ref, m, ref, start)) == pytest.approx(
        float(model.profile(30.0, DA, 0.6, 0.02, ref - start)), rel=1e-12)
    # and ageing slows ingress after the reference age
    assert model.time_to_threshold(80.0, 0.05, 0.6, 0.02, d_ref, m, ref, start) > \
        model.time_to_threshold(80.0, 0.05, 0.6, 0.02, DA, start_age_years=start)


def test_projection_edge_cases():
    assert model.time_to_threshold(50.0, 0.7, 0.6, 0.02, DA) == float("inf")
    assert model.time_to_threshold(50.0, 0.01, 0.6, 0.02, DA, start_age_years=0.3) == 0.3
    assert float(model.chloride_at(50.0, 0.0, 0.6, 0.02, DA)) == pytest.approx(0.02)
    for bad in (-0.1, 1.0):
        with pytest.raises(ValueError, match="ageing exponent"):
            model.time_to_threshold(50.0, 0.05, 0.6, 0.02, DA, bad)


def test_cli_fit_and_units_of_exposure(tmp_path, capsys):
    out = tmp_path / "fit.csv"
    main(["fit", EXAMPLE, "--out", str(out)])
    text = capsys.readouterr().out
    assert "Points used: 9 of 10" in text and "m2/s" in text
    years = pd.read_csv(out).iloc[0]
    main(["fit", EXAMPLE, "--exposure-days", "3652.5", "--out", str(out)])
    days = pd.read_csv(out).iloc[0]
    assert days["da_m2_per_s"] == pytest.approx(years["da_m2_per_s"], rel=1e-9)
    assert 0.8e-12 < years["da_m2_per_s"] < 1.2e-12 and 0.55 < years["cs"] < 0.65


def test_cli_batch(tmp_path, capsys):
    out = tmp_path / "batch.csv"
    main(["batch", BATCH, "--out", str(out)])
    assert "Fitted 3 of 4 profiles." in capsys.readouterr().out
    table = pd.read_csv(out)
    assert list(table["profile_id"]) == ["P1-splash", "P2-spray", "P3-lab-35d", "P4-flat"]
    assert table["note"].iloc[3].startswith("NOT FITTED") and table["cs"].notna().sum() == 3


def test_cli_project(tmp_path, capsys):
    out = tmp_path / "proj.csv"
    main(["project", "--da", "1e-12", "--cs", "0.6", "--ci", "0.02", "--cover", "50", "--ages", "10,50",
          "--m", "0", "--ref-age-years", "1", "--out", str(out)])
    assert "constant Da: 10.5 years" in capsys.readouterr().out
    table = pd.read_csv(out)
    assert table["chloride_constant_da"].iloc[0] == pytest.approx(float(model.profile(50.0, DA, 0.6, 0.02, 10.0)))
    assert np.allclose(table["chloride_constant_da"], table["chloride_time_dependent"])
    main(["project", "--profile", EXAMPLE, "--cover", "65", "--m", "0.3"])
    assert "m is your input" in capsys.readouterr().out


def test_cli_errors(tmp_path):
    with pytest.raises(SystemExit, match="several profiles"):
        main(["fit", BATCH])
    with pytest.raises(SystemExit, match="ref-age-years"):
        main(["project", "--da", "1e-12", "--cs", "0.6", "--cover", "50", "--m", "0.3"])
    bare = tmp_path / "bare.csv"
    bare.write_text("depth_mm,chloride_pct\n2.5,0.5\n7.5,0.4\n12.5,0.3\n17.5,0.2\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="No exposure time"):
        main(["fit", str(bare)])
    bare.write_text("depth,cl\n1,2\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="depth_mm"):
        main(["fit", str(bare)])
