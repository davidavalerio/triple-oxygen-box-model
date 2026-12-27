"""The corrected formulation and the update runs.

Corrected chemistry: the two isotope-bookkeeping errors fixed (model.Params
co2_two_oxygens and o3_o1d_heavy_full) and the stratosphere retuned the thesis's
own way (alpha MIF to the D17 of stratospheric O3, the transport normalization
factor to the D17 of stratospheric CO2).

Corrected biosphere: each uptake pathway in its own box with its own 18-epsilon
and theta, weighted by the flux budget of budget.py (marine Mehler-like uptake in
the marine box only); the share of production on land and the size of global
production follow the budget instead of staying fixed; photosynthetic O2 carries
the leaf-water and marine photosynthetic enrichments with their own exponents.
Dark respiration's 18-epsilon in each box is set so that the box's flux-weighted
mean equals the bulk value the thesis used (Luz et al. 2014), because that bulk is
an observation of the real biosphere, whatever its Mehler-like share; the
leaf-water enrichment is then retuned to hold the d18O of tropospheric O2 on
target. A second variant ("literal") takes dark respiration's 18-epsilon from the
literature instead and lets the retuned leaf water absorb the difference.

Second round (December 2026, after two outside reviews): leaf water built from
precipitation instead of ocean water, a net instead of a one-way stratospheric
flux, the measured CO2-water exponent, photorespiration by C2-cycle
stoichiometry, Mehler-like uptake counted inside measured marine production, and
Ar-free dark respiration. Each is a field of Inputs or BudgetInputs whose default
is the first round; SECOND_ROUND sets them all, and goes with
corrected_chemistry(..., truncation=True).
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import brentq

from .budget import BudgetInputs, budget
from .model import Params, Pathway, Source, run, run_steady

ALPHA_T_BULK = 1 / 1.01695   # thesis: terrestrial uptake, net of leaf-water/air equilibrium
ALPHA_M_BULK = 1 / 1.025     # thesis: marine uptake, surface and deep ocean (Luz et al. 2014)
ISOPHOTO = 1.003389          # thesis: marine photosynthetic O2 enrichment
THETA_PHOTO = 0.525          # thesis script (defined, unused in 2021)


@dataclass(frozen=True)
class Inputs:
    """Per-pathway isotope effects and the budget. eps in permil (18-epsilon as
    1000(1 - 18alpha)); theta per laboratory frame."""
    theta: dict = field(default_factory=lambda: {
        "RU": {"COX": 0.520, "AOX": 0.518, "PR": 0.513, "MRt": 0.525, "MRm": 0.496, "DOC": 0.499},
        "HU": {"COX": 0.516, "AOX": 0.514, "PR": 0.509, "MRt": 0.525, "MRm": 0.496, "DOC": 0.499},
    })
    eps: dict = field(default_factory=lambda: {
        "PR": 21.4,      # 2:1 Rubisco oxygenase (21.3) and glycolate oxidase (21.5), thesis
        "MRt": 10.8,     # Helman et al. 2005, spinach thylakoids (thesis section 5.3)
        "MRm": 9.6,      # Helman et al. 2005, Synechocystis (thesis section 5.3)
        "DOC": 10.0,     # placeholder until a measured value is set
        "COX": 19.0,     # literal variant only
        "AOX": 27.0,     # literal variant only
    })
    aox_over_cox_eps: float = 27.0 / 19.0   # kept when dark respiration is scaled
    budget: BudgetInputs = BudgetInputs()   # DOC photo-oxidation share is budget.f_doc
    d18_target: float = 23.761  # Wostbrock et al. 2020 (thesis target)
    flux_target: float = 4.01e15  # stratosphere-to-troposphere D17 flux of CO2 (thesis Table 3)
    dark_eps: str = "pinned"    # "pinned" or "literal"
    mehler: str = "of_total"    # how budget() counts marine Mehler-like uptake
    net_flux: bool = False      # hold flux_target as a net flux (as measured), not one-way
    theta_co2_h2o: float | None = None   # CO2-water exponent; None is the reference slope
    # Source water of land plants: (d18O of precipitation, its 17O excess), permil,
    # or None for ocean water; and the exponent from there to leaf water, None for
    # the chemistry's theta_evap.
    source_water: tuple | None = None
    theta_transp: float | None = None


def theta_transpiration(h: float) -> float:
    """Landais et al. (2006), for relative humidity h of 0.3 to 1."""
    return 0.522 - 0.008 * h


# Net stratosphere-to-troposphere D17 flux of CO2, permil mol/yr. As measured, in
# air of about 2001 (Adnew et al. 2025: 51.3 +- 1.6 permil Pg C/yr); and that flux
# scaled to the model's 267 ppm of CO2 from the 370 ppm Adnew et al. compute it at. The scaling is
# arithmetic made here on the rule that the flux is proportional to CO2 (Blunier
# et al. 2012), not a published value. Which one the O2 in air has integrated is open.
FLUX_MODERN = 4.27e15
FLUX_SCALED = FLUX_MODERN * 267 / 370

# Precipitation weighted by plant production, -7.9 permil, and the humidity at the
# leaf surface that goes with it, 0.65 (Farquhar et al. 1993; Blunier et al. 2012
# get 0.57-0.62); 17O excess of the meteoric line, +0.033 permil (Luz and Barkan
# 2010: slope 0.528, intercept 0.033 +- 0.003).
# Rice-frame COX theta is the mean of the three Ar-free measurements (Ash et al.
# 2020; Sutherland et al. 2022, two strains).
_th = Inputs().theta
SECOND_ROUND = Inputs(
    theta={"RU": dict(_th["RU"], COX=0.5196), "HU": _th["HU"]},
    dark_eps="literal", mehler="within", net_flux=True, flux_target=FLUX_MODERN,
    theta_co2_h2o=0.5229, source_water=(-7.9, 0.033), theta_transp=theta_transpiration(0.65),
    budget=BudgetInputs(photorespiration="c2"),
)


def corrected_chemistry(base: Params = Params(), target: str = "co2",
                        truncation: bool = False) -> Params:
    """Fix the chemistry and retune alpha MIF to the D17 of stratospheric O3 (29
    permil) and the transport normalization factor to one of the thesis's two
    stratospheric CO2 targets: target "co2", its D17 (1.55 permil, the thesis's
    choice), or target "flux", the D17 flux of CO2 from stratosphere to
    troposphere (4.01e15 permil mol/yr, Table 3). A one-box stratosphere cannot
    meet both: with the exchange rate fixed at 1/yr, a D17 of 1.55 permil implies
    a flux near 7.4e15, as the thesis's Table 3 shows."""
    p = replace(base, co2_two_oxygens=True, o3_o1d_heavy_full=True, o1d_truncation=truncation)
    key, goal = ("D17_CO2s", 1.55) if target == "co2" else ("xJ", 4.01e15)
    for _ in range(4):  # the two tunings interact weakly; alternate until settled
        kmif = brentq(lambda k: run(replace(p, kmif=k), 2e5)["D17_O3s"] - 29.0, 1.01, 1.15, xtol=1e-6)
        p = replace(p, kmif=kmif)
        tnf = brentq(lambda t: run(replace(p, tnf=t), 2e5)[key] / goal - 1, 1e-4, 2.0, xtol=1e-7)
        p = replace(p, tnf=tnf)
    return p


def _box(fluxes: dict, frame: str, inp: Inputs, bulk_alpha: float) -> tuple:
    th = inp.theta[frame]
    tot = sum(fluxes.values())
    w = {k: v / tot for k, v in fluxes.items() if v > 0}
    eps = {k: inp.eps[k] for k in w if k not in ("COX", "AOX")}
    dark = w.get("COX", 0) + w.get("AOX", 0)
    if inp.dark_eps == "pinned":
        target = 1000 * (1 - bulk_alpha)
        other = sum(w[k] * eps[k] for k in eps)
        r = inp.aox_over_cox_eps
        e_cox = (target - other) / (w.get("COX", 0) + r * w.get("AOX", 0))
        eps["COX"], eps["AOX"] = e_cox, r * e_cox
    else:
        eps["COX"], eps["AOX"] = inp.eps["COX"], inp.eps["AOX"]
    return tuple(Pathway(k, w[k], 1 - eps[k] / 1000, th[k]) for k in w)


def corrected_params(f_mrm: float, frame: str, chem: Params, inp: Inputs = Inputs(),
                     isoevap: float = 1.0044) -> Params:
    fl = budget(f_mrm, inp.budget, inp.mehler)
    marine = fl["marine"]
    gop_t, gop = fl["gop_t"], fl["gop"]
    theta = chem.theta_evap if inp.theta_transp is None else inp.theta_transp
    if inp.source_water is None:
        leaf = Source(isoevap, theta)
    else:
        d18, xs = inp.source_water
        leaf = Source(isoevap, theta, 1 + d18 / 1000, xs)
    return replace(
        chem,
        theta_co2_h2o=inp.theta_co2_h2o,
        leaf=leaf,
        ft=gop_t / gop,
        gppx=gop / (chem.k21 * chem.o2_b0),  # the model's production at gppx = 1
        uptake_t=_box(fl["terrestrial"], frame, inp, ALPHA_T_BULK),
        uptake_m=_box(marine, frame, inp, ALPHA_M_BULK),
        source_t=leaf,
        source_m=Source(ISOPHOTO, THETA_PHOTO),
        isoevap=isoevap,
    )


class CalibrationError(RuntimeError):
    """No leaf-water enrichment and transport factor meet both targets."""


def run_corrected(f_mrm: float, frame: str, chem: Params, inp: Inputs = Inputs(),
                  flux_target: float | None = None) -> dict:
    """Run with two calibrations held at every point: the leaf-water enrichment
    set so d18O of tropospheric O2 equals its measured value, and the transport
    factor set so the stratosphere-to-troposphere D17 flux of CO2 equals its
    estimate (both move as the biosphere changes). Solved together, by Broyden's
    method in the logarithms of the two unknowns; leaf water may fall below ocean
    water. Raises CalibrationError when the two cannot be met together."""
    flux = inp.flux_target if flux_target is None else flux_target
    key = "xJ_net" if inp.net_flux else "xJ"

    def miss(x):
        out = run_steady(corrected_params(f_mrm, frame, replace(chem, tnf=float(np.exp(x[1]))), inp,
                                          float(np.exp(x[0]))))
        # scaled so that 1 is the tolerance: 0.0005 permil, and 0.02 % of the flux
        return np.array([(out["d18_O2t"] - inp.d18_target) / 5e-4, (out[key] / flux - 1) / 2e-4]), out

    x = np.array([np.log(1.0044), np.log(chem.tnf)])
    g, out = miss(x)
    J = np.empty((2, 2))
    for j, h in enumerate((0.002, 0.05)):
        dx = np.zeros(2)
        dx[j] = h
        J[:, j] = (miss(x + dx)[0] - g) / h
    for _ in range(30):
        if np.abs(g).max() <= 1:
            out["leaf_water_permil"] = 1000 * (np.exp(x[0]) - 1)
            out["tnf"] = float(np.exp(x[1]))
            return out
        try:
            dx = np.clip(np.linalg.solve(J, -g), (-0.05, -1.0), (0.05, 1.0))
        except np.linalg.LinAlgError:
            break
        x = x + dx
        g_new, out = miss(x)
        if not np.all(np.isfinite(g_new)):
            break
        J += np.outer(g_new - g - J @ dx, dx) / (dx @ dx)
        g = g_new
    raise CalibrationError(f"no solution near leaf water {1000 * (np.exp(x[0]) - 1):.1f} permil")
