"""Writes the example files. They are MADE-UP DEMONSTRATION DATA, not measurements.

Each profile is the error-function model with chosen Da, Cs and Ci plus a small random
error (fixed seed). In profile.csv the outermost layer is lowered on purpose to imitate
a disturbed surface layer. Run from the project folder:  python examples/make_examples.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from chloridefit.model import m2s_to_mm2yr, profile  # noqa: E402

HERE = Path(__file__).resolve().parent
NOTE = "# MADE-UP DEMONSTRATION DATA generated from the model plus a small random error. Not a real measurement.\n"
rng = np.random.default_rng(118)


def synthetic(depths, da_m2_per_s, cs, ci, years, noise=0.008):
    c = profile(depths, m2s_to_mm2yr(da_m2_per_s), cs, ci, years) + rng.normal(0.0, noise, len(depths))
    return np.round(np.maximum(c, 0.0), 3)


depths = np.arange(2.5, 50.0, 5.0)          # 5 mm layers, mid-depths 2.5 ... 47.5 mm
c = synthetic(depths, 1.0e-12, 0.60, 0.02, 10.0)
c[0] = round(c[0] - 0.09, 3)                # disturbed outer layer
with open(HERE / "profile.csv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write(NOTE + "# Depth at the middle of each layer; chloride in % by mass of concrete.\n")
    fh.write("# exposure_years: 10\n# background_chloride_pct: 0.02\ndepth_mm,chloride_pct\n")
    fh.writelines(f"{x:g},{v:.3f}\n" for x, v in zip(depths, c))

cases = [("P1-splash", 2.0e-12, 0.75, 5.0), ("P2-spray", 8.0e-13, 0.45, 12.0), ("P3-lab-35d", 6.0e-12, 0.90, 35 / 365.25)]
with open(HERE / "batch_profiles.csv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write(NOTE + "# P4-flat is deliberately not a diffusion profile, to show the error message.\n")
    fh.write("profile_id,exposure_years,background_chloride_pct,depth_mm,chloride_pct\n")
    for pid, da, cs, years in cases:
        d = np.arange(1.0, 17.0, 2.0) if years < 1 else depths
        for x, v in zip(d, synthetic(d, da, cs, 0.02, years)):
            fh.write(f"{pid},{years:.4g},0.02,{x:g},{v:.3f}\n")
    for x, v in zip(depths[:6], (0.05, 0.06, 0.05, 0.07, 0.06, 0.08)):
        fh.write(f"P4-flat,8,0.02,{x:g},{v:.3f}\n")
