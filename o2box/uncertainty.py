"""How far the inferred Mehler-like fraction moves within the inputs' uncertainties.

Each draw varies the pathway thetas and 18-epsilons, the budget shares, the
stratosphere-to-troposphere D17 flux and the two air measurements together, then
finds the marine Mehler-like fraction f at which each frame meets its own air
value: the first crossing on a grid of f, refined by bisection. In the corrected
formulation every point holds the measured d18O of air and the sampled
stratospheric flux. A draw that does not meet air by a share of 95 % is classed "below throughout"
or "above throughout"; whether the curve starts below air is recorded apart.

The variants "2021", "pinned" and "literal" are the first round; "2021" is the
thesis's own formulation, so it uses the drawn thetas and budget but not the
drawn 18-epsilons or flux. The inputs "second_round" run update.SECOND_ROUND, at
the measured stratospheric flux and at that flux scaled to the model's CO2, and also
draw the source water, humidity and land production. Held fixed throughout: the
marine photosynthetic enrichment, 14C production, the CO2-water exponent, the
d18O of air, and the chemistry apart from the transport factor.

Percentiles of f count only draws that meet air; the shares beside them say how
many do.

Usage: uv run python -m o2box.uncertainty [draws] [thesis|updated|second_round]
(writes outputs/uncertainty-<inputs>.json)
"""
from __future__ import annotations

import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

from . import thesis
from .budget import BudgetInputs, budget, global_fractions, global_theta
from .model import run
from .update import (FLUX_MODERN, FLUX_SCALED, SECOND_ROUND, CalibrationError, Inputs,
                     corrected_chemistry, run_corrected, theta_transpiration)

ROOT = pathlib.Path(__file__).resolve().parent.parent
F = np.round(np.arange(0, 0.951, 0.095), 3)

# Central values and one-sigma (normal) or ranges (uniform), as the thesis had them.
CENTRAL = {
    "theta": Inputs().theta,
    "theta_sd": {"COX": 0.001, "AOX": 0.001, "PR": 0.002, "MRt": 0.002, "MRm": 0.004, "DOC": 0.003},
    "eps": Inputs().eps,
    "eps_sd": {"PR": 1.0, "MRt": 2.0, "MRm": 2.0, "DOC": 3.0, "COX": 2.0, "AOX": 3.0},
    "air": {"RU": (-0.441, 0.012), "HU": (-0.507, 0.010)},
    "f_mrt": (0.05, 0.15), "aox_share": (0.05, 0.15), "c14_gop": (0.30, 0.45),
    "flux": (3.6e15, 4.4e15), "f_doc": (0.0, 0.0),
}


# Updated from the literature review (the results page's companion page,
# "Post-2021 Inputs for the Thesis Model", has the sources):
# Rice-frame respiration theta is the mean of the three Ar-free measurements of
# marine and lake respiration (Ash et al. 2020; Sutherland et al. 2022, two
# strains); Rice-frame air is the Ar-free consensus (Fischer et al. 2021); the
# Hebrew air value spans that laboratory's own two measurements (2005 and 2011,
# on the common scale of Sharp and Wostbrock 2021); DOC photo-oxidation enters
# with the terrestrial-DOC slope and effect (Sutherland et al. 2022) at up to 3 %
# of marine uptake, the photochemical capacity estimate (Andrews et al. 2000).
UPDATED = dict(CENTRAL)
UPDATED["theta"] = {fr: dict(v) for fr, v in CENTRAL["theta"].items()}
UPDATED["theta"]["RU"]["COX"] = 0.5196
UPDATED["theta"]["RU"]["DOC"] = UPDATED["theta"]["HU"]["DOC"] = 0.4993
UPDATED["theta_sd"] = dict(CENTRAL["theta_sd"], DOC=0.0026)
UPDATED["eps"] = dict(CENTRAL["eps"], DOC=9.0)
UPDATED["eps_sd"] = dict(CENTRAL["eps_sd"], DOC=1.0)
UPDATED["air"] = {"RU": (-0.432, 0.010), "HU": ("uniform", -0.507, -0.453)}
UPDATED["f_doc"] = (0.0, 0.03)
# Second round: the net flux spans Boering et al. (2004) to Adnew et al. (2025)
# plus its uncertainty; precipitation and its 17O excess span the values in use
# (Farquhar et al. 1993; Luz and Barkan 2010; Blunier et al. 2012); humidity runs
# from Blunier et al.'s 57 % to the thesis's 80 %; land production from 10 % below
# the thesis's value to the low end of recent estimates.
SECOND = dict(UPDATED, flux=(3.6e15, 4.4e15), d18_precip=(-9.0, -6.0), xs=(0.0, 0.045),
              humidity=(0.57, 0.80), fc_t=(8.5e15, 11.0e15))
INPUT_SETS = {"thesis": CENTRAL, "updated": UPDATED, "second_round": SECOND}
VARIANTS = {"second_round": ("measured flux", "scaled flux")}
FIRST_ROUND = ("2021", "pinned", "literal")


def _air(rng, spec):
    return rng.uniform(spec[1], spec[2]) if spec[0] == "uniform" else rng.normal(*spec)


def draw(rng, c=CENTRAL):
    """One set of inputs. The Rice-frame AOX and photorespiration thetas are the
    Hebrew measurements plus the thesis's frame offset (one draw of it, 0.004 +-
    0.001), as the thesis derived them; Rice COX (measured at Rice) is drawn on
    its own; the Mehler terms and DOC are shared by both frames."""
    sd, th0 = c["theta_sd"], c["theta"]
    hu = {k: v + rng.normal(0, sd[k]) for k, v in th0["HU"].items()}
    offset = rng.normal(0.004, 0.001)
    ru = dict(hu, COX=th0["RU"]["COX"] + rng.normal(0, sd["COX"]),
              AOX=hu["AOX"] + offset, PR=hu["PR"] + offset)
    for k in ("MRt", "MRm", "DOC"):
        hu[k] = ru[k] = th0["RU"][k] + rng.normal(0, sd[k])
    eps = {k: max(1.0, v + rng.normal(0, c["eps_sd"][k])) for k, v in c["eps"].items()}
    b = BudgetInputs(f_mrt=rng.uniform(*c["f_mrt"]), aox_share=rng.uniform(*c["aox_share"]),
                     c14_gop=rng.uniform(*c["c14_gop"]), f_doc=rng.uniform(*c["f_doc"]))
    d = {"theta": {"RU": ru, "HU": hu}, "eps": eps, "budget": b,
         "air": {fr: _air(rng, c["air"][fr]) for fr in ("RU", "HU")},
         "flux": rng.uniform(*c["flux"])}
    if "humidity" in c:
        d["budget"] = replace(b, photorespiration="c2", fc_t=rng.uniform(*c["fc_t"]))
        d["source_water"] = (rng.uniform(*c["d18_precip"]), rng.uniform(*c["xs"]))
        d["theta_transp"] = theta_transpiration(rng.uniform(*c["humidity"]))
    return d


def _inputs(d, variant):
    """The corrected model's inputs for one draw."""
    if "source_water" not in d:
        return Inputs(theta=d["theta"], eps=d["eps"], budget=d["budget"], flux_target=d["flux"],
                      dark_eps=variant)
    scale = FLUX_SCALED / FLUX_MODERN if variant == "scaled flux" else 1.0
    return replace(SECOND_ROUND, theta=d["theta"], eps=d["eps"], budget=d["budget"],
                   flux_target=d["flux"] * scale, source_water=d["source_water"],
                   theta_transp=d["theta_transp"])


def _value(d, frame, variant, chem, f):
    """D17 of tropospheric O2 at Mehler-like share f; NaN where the corrected
    model cannot hold both calibrations."""
    if variant == "2021":  # the thesis's formulation and chemistry, budget as stated
        th = global_theta(global_fractions(budget(f, d["budget"], "of_total")), d["theta"][frame])
        return run(thesis.params(th))["D17_O2t"]
    try:
        return run_corrected(f, frame, chem, _inputs(d, variant))["D17_O2t"]
    except CalibrationError:
        return float("nan")


def _solve(args):
    """Curve on the grid, then the first crossing of air refined by bisection."""
    d, frame, variant, chem = args
    air = d["air"][frame]
    ys = [_value(d, frame, variant, chem, float(f)) for f in F]
    g = [y - air for y in ys]
    res = {"curve": ys, "starts_below": bool(np.isfinite(g[0]) and g[0] <= 0)}
    for i in range(len(F) - 1):
        a, b = g[i], g[i + 1]
        if np.isfinite(a) and np.isfinite(b) and (a == 0 or a * b < 0):
            lo, hi, glo = float(F[i]), float(F[i + 1]), a
            for _ in range(6):  # to within 0.15 percentage points
                mid = (lo + hi) / 2
                gm = _value(d, frame, variant, chem, mid) - air
                if not np.isfinite(gm):  # calibration fails inside the bracket
                    res.update(cls="calibration fails at crossing", f=None)
                    return res
                if gm * glo <= 0:
                    hi = mid
                else:
                    lo, glo = mid, gm
            f = (lo + hi) / 2
            if variant != "2021":  # the leaf water the calibration needed there
                try:
                    res["leaf_water_permil"] = run_corrected(f, frame, chem,
                                                             _inputs(d, variant))["leaf_water_permil"]
                except CalibrationError:
                    res.update(cls="calibration fails at crossing", f=None)
                    return res
            res.update(cls="met", f=f)
            return res
    finite = [x for x in g if np.isfinite(x)]
    if len(finite) < len(g):
        res.update(cls="incomplete", f=None)  # no crossing found, and part of the curve is missing
        return res
    res.update(cls="below throughout" if finite and max(finite) <= 0 else "above throughout", f=None)
    return res


CLASSES = ("met", "below throughout", "above throughout", "calibration fails at crossing",
           "incomplete")


def main(n=200, inputs="thesis", seed=2021):
    chem = corrected_chemistry(thesis.params(thesis.THETA_TABLE3), "flux", truncation=inputs == "second_round")
    rng = np.random.default_rng(seed)
    draws = [draw(rng, INPUT_SETS[inputs]) for _ in range(n)]
    out = {"f": F.tolist(), "n": n, "inputs": inputs, "variants": {}}
    with ProcessPoolExecutor() as ex:
        for variant in VARIANTS.get(inputs, FIRST_ROUND):
            jobs = [(d, fr, variant, chem) for d in draws for fr in ("RU", "HU")]
            sols = list(ex.map(_solve, jobs, chunksize=1))
            res = [{"RU": sols[2 * i], "HU": sols[2 * i + 1]} for i in range(n)]
            summary = {}
            for fr in ("RU", "HU"):
                cls = [r[fr]["cls"] for r in res]
                fs = [r[fr]["f"] for r in res if r[fr]["cls"] == "met"]
                summary[fr] = {k: cls.count(k) / n for k in CLASSES}
                summary[fr]["D17_at_zero_percentiles_5_50_95"] = np.percentile(
                    [r[fr]["curve"][0] for r in res], [5, 50, 95]).tolist()
                summary[fr]["gap_to_air_at_zero_percentiles_5_50_95"] = np.percentile(
                    [r[fr]["curve"][0] - d["air"][fr] for r, d in zip(res, draws)], [5, 50, 95]).tolist()
                summary[fr]["draws_with_uncalibrated_points"] = sum(
                    not np.all(np.isfinite(r[fr]["curve"])) for r in res) / n
                summary[fr]["starts_below_air"] = sum(r[fr]["starts_below"] for r in res) / n
                if fs:
                    summary[fr]["f_met_percentiles_5_50_95"] = np.percentile(fs, [5, 50, 95]).tolist()
                lw = [r[fr]["leaf_water_permil"] for r in res if r[fr].get("leaf_water_permil") is not None]
                if lw:
                    summary[fr]["leaf_water_at_met_percentiles_5_50_95"] = np.percentile(lw, [5, 50, 95]).tolist()
            both = [r for r in res if r["RU"]["cls"] == r["HU"]["cls"] == "met"]
            summary["both_met_within_0.10"] = sum(abs(r["RU"]["f"] - r["HU"]["f"]) <= 0.10 for r in both) / n
            out["variants"][variant] = {"summary": summary, "draws": res}
            print(variant, json.dumps(summary, indent=1), flush=True)
    (ROOT / "outputs").mkdir(exist_ok=True)
    write(out, ROOT / "outputs" / f"uncertainty-{inputs}.json")


def _round(x):
    if isinstance(x, float):
        return round(x, 5) if np.isfinite(x) else None
    if isinstance(x, dict):
        return {k: _round(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_round(v) for v in x]
    return x


def write(out, path):
    """Summaries indented; each draw on one line, values to 0.00001."""
    out = _round(out)
    lines = ["{", f' "f": {json.dumps(out["f"])},', f' "n": {out["n"]},',
             f' "inputs": {json.dumps(out["inputs"])},', ' "variants": {']
    vs = list(out["variants"].items())
    for i, (name, v) in enumerate(vs):
        draws = ",\n".join("    " + json.dumps(d, default=str) for d in v["draws"])
        lines.append(f'  {json.dumps(name)}: {{"summary": {json.dumps(v["summary"])}, "draws": [\n{draws}\n  ]}}'
                     + ("," if i < len(vs) - 1 else ""))
    lines += [" }", "}"]
    path.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200, sys.argv[2] if len(sys.argv) > 2 else "thesis")
