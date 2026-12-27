"""Reproduction tests: the rebuilt model against the near-final code, the Young et
al. (2014) Fortran, conservation of isotopes, steady state, and every number the
thesis prints (reference/thesis.json)."""
import json
import pathlib
import re
from dataclasses import replace
from functools import lru_cache

import numpy as np
import pytest

from o2box import thesis
from o2box.budget import BudgetInputs, budget
from o2box.model import Model, Params, Pathway, diagnostics, run, run_steady
from o2box.update import (FLUX_MODERN, SECOND_ROUND, Inputs, corrected_chemistry, corrected_params,
                          run_corrected)

ROOT = pathlib.Path(__file__).resolve().parent.parent
REF = json.loads((ROOT / "reference" / "thesis.json").read_text())
DIGI = json.loads((ROOT / "reference" / "digitized.json").read_text())


# Runs named in reference/thesis.json
@lru_cache(maxsize=None)
def named_run(name):
    if name == "final":
        return run(thesis.params(thesis.THETA_TABLE3))
    if name == "near_final":  # the near-final script as it stands
        return run(Params())
    if name == "fig6_script":
        return run(thesis.params(0.5189, thesis.ISOEVAP_LEGACY))
    m = re.fullmatch(r"(final|near_final)_theta_([0-9.]+)(?:_ft_([0-9.]+))?", name)
    if m:
        iso = thesis.ISOEVAP_FINAL if m[1] == "final" else thesis.ISOEVAP_LEGACY
        kw = {"ft": float(m[3])} if m[3] else {}
        return run(thesis.params(float(m[2]), iso, **kw))
    raise KeyError(name)


def check(item):
    q = item["quantity"]
    if q == "fig9_D17_at_printed_theta":
        pts = DIGI["fig9"]["RU"] + DIGI["fig9"]["HU"]
        assert len(pts) == 12
        got = [run(thesis.params(p["theta"]))["D17_O2t"] for p in pts]
        return max(abs(g - p["D17"]) for g, p in zip(got, pts))
    if q in ("fig9_theta_RU", "fig9_theta_HU"):
        fr = q[-2:]
        f9 = figure9_as_printed()
        printed = [p["theta"] for p in DIGI["fig9"][fr]]
        assert len(printed) == len(f9[fr]["theta"]) == 6
        if fr == "HU":  # the recorded conflict: a constant offset of about 0.00024
            diffs = [a - b for a, b in zip(f9[fr]["theta"], printed)]
            assert all(0.00015 < x < 0.0003 for x in diffs), diffs
        return max(abs(a - b) for a, b in zip(f9[fr]["theta"], printed))
    if q == "fig9_crossings":
        f = np.linspace(0, 0.9, 181)
        r = thesis.figure9(f)
        ru = thesis.crossing(f, r["RU"]["D17"], -0.441)
        hu = thesis.crossing(f, r["HU"]["D17"], -0.507)
        lo, hi = item["printed"]
        return max(0.0, lo - min(ru, hu), max(ru, hu) - hi)
    if q == "fig9_printed_points_crossings":  # straight lines between the printed points
        xs, out = [0, .1, .2, .3, .4, .5], []
        for fr, air in (("RU", -0.441), ("HU", -0.507)):
            ys = [p["D17"] for p in sorted(DIGI["fig9"][fr], key=lambda p: -p["theta"])]
            out.append(thesis.crossing(xs, ys, air))
        if None in out:
            return float("inf")
        lo, hi = item["printed"]
        return max(0.0, lo - min(out), max(out) - hi)
    return abs(named_run(item["run"])[q] - item["printed"])


@lru_cache(maxsize=None)
def figure9_as_printed():
    return thesis.figure9()


@pytest.mark.parametrize("item", REF["items"], ids=[i["id"] for i in REF["items"]])
def test_printed_value(item):
    miss = check(item)
    if item.get("expect", "match") == "match":
        assert miss <= item["tol"], f"{item['id']}: off by {miss:.4g} (tolerance {item['tol']})"
    else:  # a recorded conflict: fail if it has quietly started to match
        assert miss > item["tol"], f"{item['id']} now matches; update reference/thesis.json"


def test_matches_near_final_script():
    """The rebuilt model with the near-final script's inputs gives that script's output."""
    leg = json.loads((ROOT / "legacy-outputs" / "base.json").read_text())["values"]
    d = run(Params())
    for k, v in leg["isotopes"]["Per mil"].items():
        assert abs(d[k] - v) < 1e-6, k
    for k, v in leg["fracflux"]["Mole fraction/flux"].items():
        assert abs(d[k] / v - 1) < 1e-5, k


def test_stratosphere_matches_young_fortran():
    """With Young et al.'s own rate constants, the stratospheric equations give the
    same derivatives as the Fortran's ODES1 at the state in young2014/state.txt.
    Needs Young et al.'s input file, which young2014/compare.py copies from Drive."""
    if not (ROOT / "young2014" / "doleboxIDLinput.dat").exists():
        pytest.skip("run young2014/compare.py first (copies Young et al.'s input from Drive)")
    vals = [float(l.split()[0].replace("D", "E"))
            for l in (ROOT / "young2014" / "doleboxIDLinput.dat").read_text().splitlines() if l.strip()]
    K = np.zeros(56)
    K[1:] = vals[17:72]
    K[5:9] *= vals[72]  # alpha MIF
    state = np.array([float(x) for x in (ROOT / "young2014" / "state.txt").read_text().split()])
    yd_f = np.array([float(x) for x in (ROOT / "young2014" / "ydot.txt").read_text().split()])
    p = replace(Params(), k41=vals[15])
    yd = Model(p, K=K).rhs(state[:24])
    # species 0-14 (stratosphere); their equations do not involve the biosphere
    # or geosphere boxes, which Young's model has and this one does not
    for i in range(15):
        assert abs(yd[i] - yd_f[i]) <= 1e-8 * abs(yd_f[i]), i


NO_FRACTIONATION = dict(kmif=1.0, theta_evap=0.528, isoevap=1.0, alpha_co2_h2o=1.0,
                        uptake_t=(Pathway("none", 1, 1.0, 0.528),),
                        uptake_m=(Pathway("none", 1, 1.0, 0.528),))


def test_conservation_corrected_chemistry():
    """No fractionating process anywhere: every Delta'17O must be zero. O(1D) itself
    is left out: the network has no ozone with two heavy atoms, which leaves O(1D)
    4.8 permil low in both isotopes. With the first round's two fixes that stays
    under 0.01 permil elsewhere only at the thesis's transport factor of 0.027."""
    d = run(replace(Params(), co2_two_oxygens=True, o3_o1d_heavy_full=True, **NO_FRACTIONATION))
    for k, v in d.items():
        if k.startswith("D17") and k != "D17_O1Ds":
            assert abs(v) < 0.01, (k, v)


def test_conservation_at_tuned_transport_factor():
    """At the corrected chemistry's transport factor (about 0.3) the O(1D) offset puts
    -0.07 permil into stratospheric CO2 unless o1d_truncation corrects for it."""
    p = replace(Params(), co2_two_oxygens=True, o3_o1d_heavy_full=True, tnf=0.3, **NO_FRACTIONATION)
    assert run(p)["D17_CO2s"] < -0.05
    for k, v in run(replace(p, o1d_truncation=True)).items():
        if k.startswith("D17") and k != "D17_O1Ds":
            assert abs(v) < 0.001, (k, v)


def test_conservation_fails_for_2021_chemistry():
    """Records the finding: the 2021 chemistry makes a Delta'17O of about +1.4 permil
    in stratospheric CO2, and -0.1 permil in tropospheric O2, with no fractionation."""
    d = run(replace(Params(), **NO_FRACTIONATION))
    assert d["D17_CO2s"] > 1.0 and d["D17_O2t"] < -0.09


def test_steady_state_reached():
    """Same answer at 100,000 and 1,000,000 years, and with a 100x tighter solver tolerance."""
    from scipy.integrate import odeint
    p = thesis.params(thesis.THETA_TABLE3)
    m = Model(p)
    ys = m.integrate(times=[0, 1e5, 1e6])
    tight = odeint(m.rhs, m.initial_state(), [0, 1e6], rtol=1.5e-10, mxstep=10**6)[-1]
    a, b, c = (diagnostics(y, p) for y in (ys[1], ys[2], tight))
    for k in ("D17_O2t", "d18_O2t", "D17_CO2s", "D17_O3s"):
        assert abs(a[k] - b[k]) < 1e-5, k
        assert abs(b[k] - c[k]) < 1e-5, k


# The second round of corrections

@lru_cache(maxsize=None)
def second_round_chemistry():
    return corrected_chemistry(thesis.params(thesis.THETA_TABLE3), "flux", truncation=True)


def test_steady_solver_matches_integration():
    chem = second_round_chemistry()
    for p in (Params(), chem, corrected_params(0.8, "HU", chem, Inputs(dark_eps="literal"), 1.04)):
        a, b = run(p), run_steady(p)
        for k in a:
            assert abs(a[k] - b[k]) < 1e-6 * max(1, abs(a[k])), k


def test_source_water_against_separate_runs():
    """The two-step leaf water against runs made with separate code before it was in
    the model (December 10, 2026), in the Rice frame at zero Mehler-like uptake."""
    chem = corrected_chemistry(thesis.params(thesis.THETA_TABLE3), "flux")
    base = Inputs(dark_eps="literal")
    net = replace(base, net_flux=True, flux_target=FLUX_MODERN, theta_co2_h2o=0.5230)
    for inp, xs, want in ((base, None, -0.3667), (base, 0.0, -0.4382), (base, 0.040, -0.4096),
                          (net, None, -0.3774), (net, 0.033, -0.4200)):
        inp = replace(inp, source_water=None if xs is None else (-7.9, xs))
        assert abs(run_corrected(0.0, "RU", chem, inp)["D17_O2t"] - want) < 1e-4, (xs, want)


def test_leaf_water_may_fall_below_ocean_water():
    """Holding each box's bulk 18-epsilon at a 70 % Mehler-like share needs leaf water
    just below ocean water; the first round's solver stopped there and called it a
    failure to calibrate."""
    chem = corrected_chemistry(thesis.params(thesis.THETA_TABLE3), "flux")
    out = run_corrected(0.70, "RU", chem, Inputs())
    assert -1.2 < out["leaf_water_permil"] < -0.6 and abs(out["D17_O2t"] + 0.328) < 5e-4


def test_calibrations_held():
    chem = second_round_chemistry()
    for f in (0.0, 0.5, 0.9):
        out = run_corrected(f, "HU", chem, SECOND_ROUND)
        assert abs(out["d18_O2t"] - SECOND_ROUND.d18_target) < 1e-3
        assert abs(out["xJ_net"] / FLUX_MODERN - 1) < 5e-4


@pytest.mark.parametrize("definition", ["of_total", "of_base", "within"])
def test_budget_closes(definition):
    """Uptake equals production in each box, and "within" leaves marine production alone."""
    b = BudgetInputs(photorespiration="c2", f_doc=0.03)
    fl = budget(0.4, b, definition)
    assert sum(fl["terrestrial"].values()) == pytest.approx(fl["gop_t"])
    assert sum(fl["marine"].values()) == pytest.approx(fl["gop_m"])
    assert fl["terrestrial"]["PR"] == pytest.approx(4.676e15, rel=1e-3)  # 1.5 Vo
    if definition == "within":
        assert fl["gop_m"] == pytest.approx(b.fc_m / b.c14_gop)
        assert fl["marine"]["MRm"] == pytest.approx(0.4 * fl["gop_m"])
