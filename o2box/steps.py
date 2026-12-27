"""From the thesis as printed to the corrected model, one change at a time.

For each step: D17 of tropospheric O2 against the marine Mehler-like fraction f
(share of total marine gross O2 production), in the Rice and Hebrew frames, and
the f at which each frame meets its own air measurement.

The "r2_" steps are the second round of corrections, each added to the one before
and starting from bio_flux_literal; they are compared with Fischer et al.'s (2021) average for air.

Usage: uv run python -m o2box.steps   (writes outputs/steps.json)
"""
from __future__ import annotations

import json
import pathlib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

from . import thesis
from .budget import THETAS, budget, global_fractions, global_theta
from .model import bulk_2021, run
from .update import (FLUX_MODERN, FLUX_SCALED, SECOND_ROUND, CalibrationError, Inputs,
                     corrected_chemistry, run_corrected)

ROOT = pathlib.Path(__file__).resolve().parent.parent
AIR = {"RU": -0.441, "HU": -0.507}   # Wostbrock et al. 2020; Luz and Barkan 2011
# Second round: Fischer et al.'s (2021) average of four studies, for the Rice frame.
AIR2 = {"RU": -0.432, "HU": -0.507}
F = np.round(np.arange(0, 0.951, 0.05), 3)


def _theta(f, frame, b):
    return global_theta(global_fractions(budget(f, b, "of_total")), THETAS["thesis"][frame])


def _point(args):
    step, f, frame, ctx = args
    if step in ("printed", "stated"):
        b = thesis.BUDGET_AS_PRINTED if step == "printed" else thesis.BUDGET_AS_STATED
        return run(thesis.params(_theta(f, frame, b)))["D17_O2t"]
    if step.startswith("chem_"):
        chem = ctx[step]
        th = _theta(f, frame, thesis.BUDGET_AS_STATED)
        return run(replace(chem, **bulk_2021(th, thesis.ISOEVAP_FINAL)))["D17_O2t"]
    if step.startswith("bio_"):
        inp = Inputs(dark_eps="literal" if step.endswith("literal") else "pinned")
        try:
            return run_corrected(f, frame, ctx["chem_flux"], inp)["D17_O2t"]
        except CalibrationError:
            return float("nan")
    if step.startswith("r2_"):
        _, inp, chem = R2[step]
        try:
            return run_corrected(f, frame, ctx[chem], inp)["D17_O2t"]
        except CalibrationError:
            return float("nan")
    raise KeyError(step)


def _second_round():
    """Cumulative steps from the first round's corrected model to SECOND_ROUND."""
    s, inp, out = SECOND_ROUND, Inputs(dark_eps="literal"), {}
    for sid, label, chem, change in (
        ("r2_production", "Mehler-like uptake counted inside measured marine production", "chem_flux",
         dict(mehler=s.mehler)),
        ("r2_net_flux", "Stratospheric flux held as a net flux, 4.27e15 (Adnew et al. 2025); measured CO2-water exponent",
         "chem_flux", dict(net_flux=True, flux_target=FLUX_MODERN, theta_co2_h2o=s.theta_co2_h2o)),
        ("r2_photorespiration", "Photorespiration by C2-cycle stoichiometry", "chem_flux", dict(budget=s.budget)),
        ("r2_truncation", "O(1D) reaching CO2 corrected for the missing doubly heavy ozone", "chem_r2", {}),
        ("r2_respiration", "Rice-frame dark respiration theta 0.5196 (mean of Ar-free measurements)", "chem_r2",
         dict(theta=s.theta)),
        ("r2_source_water", "Leaf water built from precipitation: the second round in full, measured flux", "chem_r2",
         dict(source_water=s.source_water, theta_transp=s.theta_transp)),
        ("r2_scaled_flux", "The same, with the flux scaled to the model's 267 ppm of CO2", "chem_r2",
         dict(flux_target=FLUX_SCALED)),
    ):
        inp = replace(inp, **change)
        out[sid] = (label, inp, chem)
    assert replace(inp, flux_target=FLUX_MODERN) == SECOND_ROUND
    return out


R2 = _second_round()
STEPS = [
    ("printed", "Thesis as printed: 2021 chemistry and biosphere, marine production as Figure 9 used it (14C x 1.07)"),
    ("stated", "Marine production as the thesis text states it (14C / 0.37)"),
    ("chem_co2", "Chemistry corrected, stratosphere retuned to D17 of CO2 = 1.55 permil (the thesis's target)"),
    ("chem_flux", "Chemistry corrected, stratosphere retuned to the D17 flux of CO2 = 4.01e15 (Table 3's other target)"),
    ("bio_flux", "Corrected biosphere (pathway-specific isotope effects, budget-consistent land share and production), dark respiration 18-epsilon holding each box's bulk"),
    ("bio_flux_literal", "As above, with dark respiration's 18-epsilon from the literature instead of pinned to the bulk"),
] + [(k, v[0]) for k, v in R2.items()]


def refine(step, frame, ctx, ys, target):
    """First crossing of target on the grid, refined by bisection to 0.1 point."""
    g = [y - target for y in ys]
    for i in range(len(F) - 1):
        a, b = g[i], g[i + 1]
        if np.isfinite(a) and np.isfinite(b) and (a == 0 or a * b < 0):
            lo, hi, glo = float(F[i]), float(F[i + 1]), a
            for _ in range(6):
                mid = (lo + hi) / 2
                gm = _point((step, mid, frame, ctx)) - target
                if not np.isfinite(gm):  # calibration fails inside the bracket
                    raise RuntimeError(f"{step} {frame}: calibration fails at f={mid:.4f} inside the crossing")
                if gm * glo <= 0:
                    hi = mid
                else:
                    lo, glo = mid, gm
            return (lo + hi) / 2
    return None


def printed_crossings():
    """Where Figure 9's printed points cross each frame's air value, read off the
    figure itself (None when the printed points do not reach it)."""
    pts = json.loads((ROOT / "reference" / "digitized.json").read_text())["fig9"]
    out = {}
    for fr in ("RU", "HU"):
        ys = [p["D17"] for p in sorted(pts[fr], key=lambda p: -p["theta"])]  # 0 % first
        out[fr] = thesis.crossing([0, .1, .2, .3, .4, .5], ys, AIR[fr])
    return out


def main():
    base = thesis.params(thesis.THETA_TABLE3)
    ctx = {"chem_co2": corrected_chemistry(base, "co2"), "chem_flux": corrected_chemistry(base, "flux"),
           "chem_r2": corrected_chemistry(base, "flux", truncation=True)}
    jobs = [(s, float(f), fr, ctx) for s, _ in STEPS for fr in ("RU", "HU") for f in F]
    with ProcessPoolExecutor() as ex:
        vals = list(ex.map(_point, jobs, chunksize=4))
    it = iter(vals)
    out = {"f": F.tolist(), "air": AIR, "air_second_round": AIR2, "printed_points_crossing": printed_crossings(),
           "chemistry": {k: {"kmif": v.kmif, "tnf": v.tnf} for k, v in ctx.items()}, "steps": []}
    for s, label in STEPS:
        rec = {"id": s, "label": label}
        air = AIR2 if s.startswith("r2_") else AIR
        for fr in ("RU", "HU"):
            ys = [next(it) for _ in F]
            rec[fr] = ys
            rec[f"crossing_{fr}"] = refine(s, fr, ctx, ys, air[fr])
        out["steps"].append(rec)
        print(f"{s:18s} RU {rec['crossing_RU']}  HU {rec['crossing_HU']}  "
              f"f=0: RU {rec['RU'][0]:.3f} HU {rec['HU'][0]:.3f}")
    (ROOT / "outputs").mkdir(exist_ok=True)
    (ROOT / "outputs" / "steps.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
