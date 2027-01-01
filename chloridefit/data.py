"""Reading profile files and the configuration file.

A profile file is a CSV with the columns depth_mm and chloride_pct. Optional columns:
profile_id, exposure_days or exposure_years, background_chloride_pct. The exposure time
and background chloride can instead be given in comment lines at the top, for example

    # exposure_days: 35
    # background_chloride_pct: 0.02
"""
import re
from pathlib import Path

import pandas as pd
import yaml

from .model import DAYS_PER_YEAR

ROOT = Path(__file__).resolve().parent.parent
CONFIG_PATH = ROOT / "config" / "parameters.yaml"
HEADER_KEYS = ("exposure_days", "exposure_years", "background_chloride_pct")
_HEADER = re.compile(r"^#\s*(\w+)\s*:\s*([-+0-9.eE]+)\s*$")


def load_config(path=CONFIG_PATH):
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def read_profiles(path):
    """Return the table of points and the values given in the comment header."""
    meta = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            found = _HEADER.match(line.strip())
            if found and found.group(1) in HEADER_KEYS:
                meta[found.group(1)] = float(found.group(2))
    df = pd.read_csv(path, comment="#", dtype={"profile_id": str})
    for col in ("depth_mm", "chloride_pct"):
        if col not in df.columns:
            raise ValueError(f"Profile file needs a '{col}' column.")
    return df, meta


def _single(group, col):
    values = group[col].dropna().unique()
    if len(values) > 1:
        raise ValueError(f"Column '{col}' must have one value per profile.")
    return float(values[0]) if len(values) else None


def exposure_years(group, meta, days=None, years=None):
    """Exposure time in years. Order of priority: command line, column, file header."""
    if days is not None and years is not None:
        raise ValueError("Give the exposure time in days or in years, not both.")
    for d, y in ((days, years),
                 tuple(_single(group, c) if c in group.columns else None for c in ("exposure_days", "exposure_years")),
                 (meta.get("exposure_days"), meta.get("exposure_years"))):
        if y is not None:
            return float(y)
        if d is not None:
            return float(d) / DAYS_PER_YEAR
    raise ValueError("No exposure time given. Use --exposure-days or --exposure-years, "
                     "an exposure_days or exposure_years column, or a '# exposure_days: N' header line.")


def background_chloride(group, meta, config, value=None):
    """Background chloride Ci. Order of priority: command line, column, file header, config."""
    if value is not None:
        return float(value)
    if "background_chloride_pct" in group.columns:
        found = _single(group, "background_chloride_pct")
        if found is not None:
            return found
    return float(meta.get("background_chloride_pct", config["background_chloride_pct"]))
