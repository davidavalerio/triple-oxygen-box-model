"""The README's result tables against outputs/: every number printed there must be the
stored one, rounded. reproduce.py points REPORTED_OUTPUTS at the reported results, so that
a regenerated value within its tolerance is not also held to the README's rounding."""
import json
import os
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = pathlib.Path(os.environ.get("REPORTED_OUTPUTS", ROOT / "outputs"))
STEPS = json.loads((OUT / "steps.json").read_text())
SWEEP = json.loads((OUT / "uncertainty-corrected.json").read_text())["variants"]
# The results table's rows, by how each label starts.
ROWS = {"Rebuilt with Figure 9": "printed", "Marine production as": "stated", "1, 2:": "chem_flux",
        "7:": "bio_flux_literal", "9:": "production", "4, 5:": "net_flux", "8:": "photorespiration",
        "3:": "truncation", "10:": "respiration", "6:": "source_water", "All corrections, flux scaled": "scaled_flux"}


def rows():
    for line in (ROOT / "README.md").read_text().splitlines():
        if line.startswith("|"):
            cells = [c.strip().strip("*") for c in line.strip("|").split("|")]
            yield cells[0], cells[1:]


def row(start):
    found = [c for label, c in rows() if label.startswith(start)]
    assert len(found) == 1, f"{len(found)} rows start with {start!r}"
    return found[0]


def agrees(cell, values, half):
    printed = [float(x.replace("−", "-")) for x in re.findall(r"[−-]?\d+(?:\.\d+)?", cell)]
    assert len(printed) == len(values), cell
    for p, v in zip(printed, values):
        assert abs(p - v) <= half + 1e-9, f"{cell}: {p} printed, {v} stored"


@pytest.mark.parametrize("start", ROWS)
def test_results_table(start):
    s = next(s for s in STEPS["steps"] if s["id"] == ROWS[start])
    cells = row(start)
    for i, fr in enumerate(("RU", "HU")):
        agrees(cells[2 * i], [s[fr][0]], 0.0005)
        agrees(cells[2 * i + 1], [100 * s[f"crossing_{fr}"]], 0.5)


def test_printed_points():
    cells = row("Figure 9's printed points")
    assert STEPS["printed_points_crossing"]["RU"] is None and cells[1] == "not reached by 50 %"
    agrees(cells[3], [100 * STEPS["printed_points_crossing"]["HU"]], 0.5)


@pytest.mark.parametrize("start, key, scale, half", [
    ("Model minus air", "gap_to_air_at_zero_percentiles_5_50_95", 1, 0.0005),
    ("Draws already at", "starts_below_air", 100, 0.5),
    ("Draws that do not reach", "above throughout", 100, 0.5),
    ("Share needed, in the draws", "f_met_percentiles_5_50_95", 100, 0.5)])
def test_uncertainty_table(start, key, scale, half):
    columns = [SWEEP[v]["summary"][fr][key] for v in ("measured flux", "scaled flux") for fr in ("RU", "HU")]
    for cell, v in zip(row(start), columns, strict=True):
        agrees(cell, [scale * x for x in (v if isinstance(v, list) else [v])], half)
