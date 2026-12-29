"""Run the repo's Python port of Young et al. (2014) in Young's own configuration
and compare it with the original Fortran.

The Fortran (doleboxcoO1D_IDL.f) and its input file (Input-Files/doleboxIDLinput.dat)
are Young et al.'s and are not in this repository; this script copies them here
(untracked) from the folder named by YOUNG_2014_DIR, and says so if they are not
the versions used for the saved results. The Fortran is compiled and run with its own input: 20,000 years, alpha MIF 1.09, respiration
exponent 0.528, respiration alpha 0.9770279689. One line is removed from the copy
so that a current compiler can run it: a stray `write(17,475) rxnrate(i)` that
writes a real number with an integer format (outside the reporting loop; it
writes nothing used).

The port (legacy/.../Young-2014-Python-Model-Implementation.py) differs from the
Fortran in four inputs, which are set back here: alpha MIF (1.065 -> 1.09), the
respiration exponent (0.520 -> 0.528), the respiration alpha (1/1.00525/1.0182
-> 0.9770279689) and the run length (1,000,000 -> 19,999.71 years, the Fortran's
last report). It also carries one transcription error, corrected here: K9, O3
photolysis to O2 + O, entered as 1000 per year where the Fortran has 10,000.

Needs gfortran. Run in the legacy environment:
  YOUNG_2014_DIR=<folder> uv run --no-project --python 3.11.16 --with-requirements tools/legacy-requirements.txt \
      python young2014/compare.py
"""
import hashlib
import json
import os
import pathlib
import subprocess
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
PORT = ROOT / "legacy/Model-Implementations/Young-2014-Python-Implementation/Young-2014-Python-Model-Implementation.py"

if not os.environ.get("YOUNG_2014_DIR"):
    sys.exit("Set YOUNG_2014_DIR to the folder holding Young et al.'s doleboxcoO1D_IDL.f and Input-Files/")
YOUNG_DIR = pathlib.Path(os.environ["YOUNG_2014_DIR"])
for name, digest in (
        ("doleboxcoO1D_IDL.f", "0c7ca7646b5c4d24b95e94d1e3b90b2cf01e7a894b7b96210bdd7c88bbd2924f"),
        ("Input-Files/doleboxIDLinput.dat", "758b648e42073a705aadbf740316ed29d11b0d545f032d532a4d2161f7869383")):
    if hashlib.sha256((YOUNG_DIR / name).read_bytes()).hexdigest() != digest:
        print(f"WARNING: {name} is not the version the saved results were made with")
src_f = (YOUNG_DIR / "doleboxcoO1D_IDL.f").read_text().splitlines()
stray = [i for i, l in enumerate(src_f) if l.strip() == "write(17,475) rxnrate(i)"]
assert len(stray) == 1
del src_f[stray[0]]
(HERE / "doleboxcoO1D_IDL.f").write_text("\n".join(src_f) + "\n")
(HERE / "doleboxIDLinput.dat").write_text((YOUNG_DIR / "Input-Files" / "doleboxIDLinput.dat").read_text())
start = next(i for i, l in enumerate(src_f) if l.startswith("      SUBROUTINE ODES1"))
end = next(i for i in range(start + 1, len(src_f)) if src_f[i].startswith("      END"))
(HERE / "odes1.f").write_text("\n".join(src_f[start:end + 1]) + "\n")

subprocess.run(["gfortran", "-O2", "-std=legacy", "-w", "-o", "dolebox", "doleboxcoO1D_IDL.f"],
               cwd=HERE, check=True)
subprocess.run(["./dolebox"], cwd=HERE, check=True, capture_output=True)
last = (HERE / "doleboxO1Ddeltas.dat").read_text().split("\n")
last = [l for l in last if l.strip()][-1].split()
t_f = float(last[0])
vals = [float(x) for x in last[1:]]
names = ["O_s", "O1D_s", "O2_s", "CO2_s", "O3_s", "O2_t", "CO2_t", "O2_b", "O2_g"]
fortran = {}
for i, n in enumerate(names):
    fortran[f"d18_{n}"], fortran[f"d17_{n}"], fortran[f"D17_{n}"] = vals[i], vals[9 + i], vals[18 + i]

src = PORT.read_text()
subs = [
    ("KMIF = 1.065", "KMIF = 1.090"),
    ("tresp = 0.520", "tresp = 0.528"),
    ("alphar = 1 / isowater * alphari", "alphar = 0.9770279689"),
    ("t = np.arange(0, 10e5, 0.1)", f"t = np.array([0.0, {t_f}])"),
    # The port transcribes K(9), O3 photolysis to O2 + O, as 1000 per year; the
    # Fortran input gives 10.0000000E+03, ten times larger. K10-K13 follow from K9.
    ("K9 = 1000 #", "K9 = 10000 #"),
    # The Fortran input carries K15-K18 (O3 photolysis to O(1D), by isotopologue)
    # as 5256.105 and 10511.90 per year; the port derives them as K14/3 and 2K14/3
    # (5256 and 10512). A difference of 2e-5, set to the Fortran's values here so
    # that the equations can be compared exactly.
    ("K15 = K14 * (1/3)", "K15 = 5.256105e+03"),
    ("K16 = K14 * (2/3)", "K16 = 1.05119e+04"),
    ("K17 = K14 * (1/3)", "K17 = 5.256105e+03"),
    ("K18 = K14 * (2/3)", "K18 = 1.05119e+04"),
]
for old, new in subs:
    assert src.count(old) == 1, old
    src = src.replace(old, new)
lines = []
for line in src.splitlines():
    s = line.strip()
    if "ExcelWriter" in s or s.startswith("writer.save") or ".to_excel(" in s or s.startswith("print("):
        line = line[: len(line) - len(line.lstrip())] + "pass"
    lines.append(line)
ns = {"__name__": "__main__"}
import matplotlib
matplotlib.use("Agg")
exec(compile("\n".join(lines), str(PORT), "exec"), ns)

port = {}
for n, key in [("O2_t", "O2t"), ("CO2_s", "CO2s"), ("CO2_t", "CO2t"), ("O3_s", "O3s"), ("O2_s", "O2s")]:
    for kind in ("d18", "d17", "D17"):
        port[f"{kind}_{n}"] = float(np.asarray(ns[f"{kind}_{key}"]).ravel()[0])

rows = {k: {"fortran": fortran[k], "port": v, "difference": v - fortran[k]} for k, v in port.items()}
worst = max(abs(r["difference"]) for r in rows.values())
out = {"years": t_f, "worst_difference_permil": worst, "values": rows}
(HERE / "comparison.json").write_text(json.dumps(out, indent=1))
for k, r in rows.items():
    print(f"{k:10s} fortran {r['fortran']:10.4f}  port {r['port']:10.4f}  diff {r['difference']:+.4f}")
print("worst difference (permil):", round(worst, 4))

# Term-by-term check: evaluate both sets of equations at one state of the Fortran
# run (its first report, about 10 years in) with every species scaled by a fixed
# random factor between 0.5 and 1.5, so that no species sits at quasi-steady
# state and each derivative is of the size of its gross fluxes rather than a
# near-zero residual.
# ydot_check.f calls the Fortran's own ODES1 subroutine (copied unchanged into odes1.f).
subprocess.run(["gfortran", "-O0", "-std=legacy", "-w", "-o", "ydot_check", "ydot_check.f", "odes1.f"],
               cwd=HERE, check=True)
outlines = [l for l in (HERE / "doleboxO1Dout.dat").read_text().split("\n") if l.strip() and l.split()[0][0].isdigit()]
state = np.array([float(x) for x in outlines[0].split()[1:28]])
state = state * np.random.default_rng(2021).uniform(0.5, 1.5, state.size)
(HERE / "state.txt").write_text("\n".join(f"{v:.17e}" for v in state) + "\n")
subprocess.run(["./ydot_check"], cwd=HERE, check=True)
yd_f = np.array([float(x) for x in (HERE / "ydot.txt").read_text().split()])
yd_p = np.asarray(ns["f"](np.array(state), 0.0), float)
order = ["O", "X", "O1D", "Q", "X1D", "Q1D", "O2s", "OXs", "OQs", "CO2s", "COXs", "COQs", "O3",
         "OOX", "OOQ", "O2t", "OQt", "OXt", "CO2t", "COQt", "COXt", "O2b", "OQb", "OXb",
         "O2g", "OQg", "OXg"]
# Relative difference of each derivative (1e-30 avoids dividing by zero for the
# fixed biosphere pool, whose derivative is zero in both).
terms = {}
for i, name in enumerate(order):
    scale = max(abs(yd_f[i]), abs(yd_p[i]), 1e-30)
    terms[name] = {"fortran": yd_f[i], "port": float(yd_p[i]),
                   "relative_difference": float(abs(yd_f[i] - yd_p[i]) / scale)}
out["equations_at_fortran_state"] = {"years": float(outlines[0].split()[0]), "species": terms}
(HERE / "comparison.json").write_text(json.dumps(out, indent=1))
worst_eq = max(terms.items(), key=lambda kv: kv[1]["relative_difference"])
print(f"\nequations at year {outlines[0].split()[0]}: largest relative difference "
      f"{worst_eq[1]['relative_difference']:.1e} ({worst_eq[0]})")
