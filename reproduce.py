# /// script
# requires-python = ">=3.13"
# dependencies = ["numpy==2.5.5", "pillow==13.0.0"]
# ///
"""Reproduce every reported result from a clean copy, and compare it with what is reported.

    uv run reproduce.py

The files this repository ships are copied into an empty temporary folder, without
any generated result, and everything is run there: with an empty home folder, an
empty download cache, and Python and its packages installed afresh from the lock
files. The results are then compared with the ones kept here, which are never
written to. REPRODUCING.md explains the comparison; the outcome is written to
reproduction-report.md. The exit code is 0 only if everything attempted agrees.

The comparison with the Fortran of Young et al. (2014) runs only for a reader who
has that code: YOUNG_2014_DIR=<its folder> uv run reproduce.py
"""
import hashlib
import json
import os
import pathlib
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent
SUMS = "reference/SHA256SUMS"
LEGACY = ("legacy/Model-Implementations/Valerio-2021-Split-Biosphere-Model/"
          "Close-to-Final-Split-Biosphere-Model")
LEGACY_RUNS = {"base": f"{LEGACY}/Valerio-2021-Close-to-Final-Split-Biosphere-Model.py"} | {
    f"fig{n}": f"{LEGACY}/Valerio-2021-Close-to-Final-Plots/Valerio-2021-Figure-{n}.py" for n in range(6, 11)}
OLD_PYTHON = ["run", "--no-project", "--python", "3.11.16",
              "--with-requirements", "tools/legacy-requirements.txt", "python"]
YOUNG = os.environ.get("YOUNG_2014_DIR")
YOUNG_FILES = ("young2014/comparison.json", "young2014/state.txt", "young2014/ydot.txt")

# How far a regenerated number may sit from the reported one (REPRODUCING.md says why).
RELATIVE = 1e-6                      # any number at all; the only allowance for most
PERMIL = 5e-5                        # isotope compositions
PERCENT = 0.02                       # the 2021 scripts' percent differences from a target composition
SHARE = 0.002                        # Mehler-like shares, found by bisection in steps of 0.0008 or 0.0015
LEAF_WATER = 0.02                    # permil; read at such a share
FORTRAN = 1e-5                       # permil; the Fortran prints seven digits
FORTRAN_EQUATIONS = 1e-8             # relative differences between the two sets of equations
PIXEL, PIXELS = 32, 0.01             # a pixel differs past 32 of 255 levels; at most 1 % may


def shipped():
    """The files a reader receives: what Git tracks or, in a downloaded archive, everything there."""
    if (ROOT / ".git").exists():
        out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True, capture_output=True, text=True).stdout
        return [f for f in out.split("\0") if f]
    skip = {".venv", "__pycache__", ".pytest_cache", ".DS_Store", "reproduction-report.md"}
    return [str(p.relative_to(ROOT)) for p in ROOT.rglob("*")
            if p.is_file() and not skip & set(p.relative_to(ROOT).parts)]


def changed_references():
    """Reported results and inputs that are not the ones listed in reference/SHA256SUMS."""
    listed = dict(reversed(line.split("  ", 1)) for line in (ROOT / SUMS).read_text().splitlines())
    return [f for f, digest in listed.items() if not (ROOT / f).exists()
            or hashlib.sha256((ROOT / f).read_bytes()).hexdigest() != digest]


def tolerance(path):
    """The absolute difference allowed for a value, by what it is; 0 leaves only RELATIVE."""
    last = path.rsplit("/", 1)[-1]
    if path.startswith("/fortran"):
        return (FORTRAN if "/values/" in path or last.startswith("worst") else
                FORTRAN_EQUATIONS if last == "relative_difference" else 0)
    if "crossing" in path or last == "f" or last.startswith("f_met"):
        return SHARE
    if last.startswith("leaf_water"):
        return LEAF_WATER
    if "/Percent diff/" in path:
        return PERCENT
    return PERMIL if re.fullmatch(r"[dD]1[78].*|RU|HU|curve|gap_to_air.*", last) else 0


def differences(old, new, path=""):
    """(path, difference, allowed, share of the value) for every number, and for anything else that is not the same."""
    number = (int, float)
    if isinstance(old, dict) and isinstance(new, dict) and set(old) == set(new):
        for k in old:
            yield from differences(old[k], new[k], f"{path}/{k}")
    elif isinstance(old, list) and isinstance(new, list) and len(old) == len(new):
        for i, (a, b) in enumerate(zip(old, new)):
            yield from differences(a, b, f"{path}/{i}" if isinstance(a, (dict, list)) else path)
    elif isinstance(old, number) and isinstance(new, number):
        d = abs(old - new)
        ok = d <= tolerance(path) or d <= RELATIVE * abs(old) or (old != old and new != new)
        yield path, d, ok, d / abs(old) if old else 0.0
    else:
        yield path, None, old == new, None


def compare(name, new_root):
    """One reported file against its regenerated copy: (agrees, what was found)."""
    old, new = ROOT / name, new_root / name
    if not new.exists():
        return False, "not regenerated"
    if old.read_bytes() == new.read_bytes():
        return True, "identical"
    if old.suffix in (".png", ".jpg"):
        a, b = (np.asarray(Image.open(p).convert("RGBA")).astype(int) for p in (old, new))
        if a.shape != b.shape:
            return False, f"size {a.shape[1]}×{a.shape[0]} became {b.shape[1]}×{b.shape[0]}"
        share = float((np.abs(a - b).max(2) > PIXEL).mean())
        return share <= PIXELS, f"{share:.3%} of pixels differ visibly"
    prefix = "/fortran" if name.startswith("young2014/") else ""
    if old.suffix == ".json":
        a, b = json.loads(old.read_text()), json.loads(new.read_text())
        for d in (a, b):
            d.pop("seconds", None) if isinstance(d, dict) else None
    elif old.suffix == ".log":  # what a 2021 script printed: its words, and its numbers but the time it took
        a, b = ([[float(x) if i % 2 else x for i, x in enumerate(re.split(r"(-?\d+(?:\.\d+)?(?:e[+-]?\d+)?)", line))]
                 for line in p.read_text().splitlines() if '"seconds"' not in line] for p in (old, new))
    else:
        a, b = ([float(x) for x in p.read_text().split()] for p in (old, new))
    found = list(differences(a, b, prefix))
    bad = [f"{p or name} by {d:.2g}" if d is not None else (p or name) for p, d, ok, _ in found if not ok]
    if bad:
        return False, f"{len(bad)} of {len(found)} values differ: " + "; ".join(bad[:5])
    moved = [(p, d, share) for p, d, _, share in found if d and "difference" not in p]
    if not moved:
        return True, "same values"
    most = []
    if d := max((d for p, d, _ in moved if tolerance(p)), default=0):
        most.append(f"{d:.1g}")
    if share := max((share for p, _, share in moved if not tolerance(p)), default=0):
        most.append(f"{share:.1g} of its value")
    return True, f"{len(moved)} of {len(found)} values moved, by at most {' or, for fluxes and fractions, '.join(most)}"


def checked(name, new_root):
    try:
        return compare(name, new_root)
    except (OSError, ValueError) as e:
        return False, f"could not be read: {e}"


def main():
    start, uv = time.time(), shutil.which("uv")
    (ROOT / "reproduction-report.md").unlink(missing_ok=True)  # an earlier run's
    if not uv:
        sys.exit("uv is needed: https://docs.astral.sh/uv/")
    if YOUNG and not shutil.which("gfortran"):
        sys.exit("YOUNG_2014_DIR is set, and the comparison needs gfortran")
    if changed := changed_references():
        sys.exit("These are not the reported results or inputs (reference/SHA256SUMS): " + ", ".join(changed))

    top = pathlib.Path(tempfile.mkdtemp(prefix="reproduce-"))
    work = top / "copy"
    results = [f for f in shipped() if f.startswith(("outputs/", "legacy-outputs/"))] + ["reference/digitized.json"]
    if YOUNG:
        results += YOUNG_FILES
    for f in shipped():
        if f not in results:
            (work / f).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / f, work / f)
    (work / "legacy-outputs").mkdir()
    env = {"HOME": str(top / "home"), "PATH": "/usr/bin:/bin", "LANG": "C.UTF-8",
           "OPENBLAS_NUM_THREADS": "1",  # the sweeps already use every core
           "UV_CACHE_DIR": str(top / "cache"), "UV_PYTHON_INSTALL_DIR": str(top / "python"),
           "UV_PYTHON_PREFERENCE": "only-managed", "REPORTED_OUTPUTS": str(ROOT / "outputs"), "MPLCONFIGDIR": str(top / "matplotlib")}
    (top / "home").mkdir()
    if YOUNG:
        env |= {"YOUNG_2014_DIR": str(pathlib.Path(YOUNG).expanduser().resolve()),
                "PATH": f"{pathlib.Path(shutil.which('gfortran')).parent}:/usr/bin:/bin"}

    steps, warnings = [], []

    def step(label, *args, log=None):
        t = time.time()
        r = subprocess.run([uv, *args], cwd=work, env=env, capture_output=True, text=True)
        ok = r.returncode == 0
        steps.append((label, ok, time.time() - t))
        warnings.extend(line for line in r.stdout.splitlines() if line.startswith("WARNING: "))
        if log:
            (work / log).write_text(r.stdout)
        print(f"{'done  ' if ok else 'FAILED'} {time.time() - t:5.0f} s  {label}", flush=True)
        if not ok:
            print((r.stdout + r.stderr)[-3000:], flush=True)
        return ok

    print(f"Working in {top}", flush=True)
    now = ["run", "--locked", "python"]
    if step("Install Python and the locked packages", "sync", "--locked") and \
            step("Install the 2021 scripts' own Python and packages", *OLD_PYTHON, "-c", "import pandas"):
        with ThreadPoolExecutor(min(8, os.cpu_count() or 1)) as pool:
            side = [pool.submit(step, f"Rerun the 2021 script: {k}", *OLD_PYTHON, "tools/run_legacy.py", v, k,
                                log=f"legacy-outputs/{k}.log")
                    for k, v in LEGACY_RUNS.items()]
            side.append(pool.submit(step, "Read the points off the thesis figures", *now, "tools/digitize.py"))
            if YOUNG:
                side.append(pool.submit(step, "Compare with the Fortran of Young et al. (2014)",
                                        *OLD_PYTHON, "young2014/compare.py"))
        for label, args in (("Add the corrections one at a time", ["o2box.steps"]),
                            ("Uncertainty, corrected inputs", ["o2box.uncertainty", "200", "corrected"]),
                            ("Uncertainty, updated inputs", ["o2box.uncertainty", "200", "updated"]),
                            ("Uncertainty, thesis inputs", ["o2box.uncertainty", "200", "thesis"])):
            step(label, *now, "-m", *args)
        with ThreadPoolExecutor(3) as pool:
            pool.submit(step, "Draw the figures", *now, "-m", "o2box.figures")
            pool.submit(step, "Draw the schematic", *now, "-m", "o2box.schematic")
            pool.submit(step, "Run the tests", *now, "-m", "pytest", "-q", "--junitxml=tests.xml")

    rows = [(f, *checked(f, work)) for f in results]
    tests, skipped, failed = 0, [], []
    if (work / "tests.xml").exists():
        for case in ET.parse(work / "tests.xml").iter("testcase"):
            tests += 1
            if (s := case.find("skipped")) is not None:
                skipped.append(f"{case.get('name')}: {s.get('message')}")
            if case.find("failure") is not None or case.find("error") is not None:
                failed.append(case.get("name"))
    good = tests > 0 and not failed and all(ok for _, ok, _ in steps) and all(ok for _, ok, _ in rows)
    not_run = list(skipped)
    if not YOUNG:
        not_run.append("The comparison with the Fortran of Young et al. (2014), which is not distributed "
                       "here: the saved results in `young2014/` were not regenerated")

    commit = "none (not a Git copy)"
    if (ROOT / ".git").exists():
        def git(*a):
            return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        commit = git("rev-parse", "HEAD") + (", with uncommitted changes" if git("status", "--porcelain", "-uno") else "")
    verdict = "Everything attempted was reproduced" if good else "Not reproduced"
    agree = sum(ok for _, ok, _ in rows)
    lines = [
        "# Reproduction Report", "",
        f"**{verdict}{', with parts not attempted' if good and not_run else ''}.** {agree} of {len(rows)} reported "
        f"files agree with their regenerated copies, and {tests - len(skipped) - len(failed)} of {tests} tests passed.", "",
        f"- **Date:** {time.strftime('%Y-%m-%d %H:%M %Z')}, in {(time.time() - start) / 60:.0f} minutes",
        f"- **Commit:** {commit}",
        f"- **Machine:** {platform.platform()}, {platform.machine()}, {os.cpu_count()} cores",
        f"- **Tools:** {subprocess.run([uv, '--version'], capture_output=True, text=True).stdout.strip()}",
        *(f"- **Warning:** {w.removeprefix('WARNING: ')}" for w in warnings), "",
        "## Not Attempted", "", *([f"- {s}" for s in not_run] or ["Nothing."]), "",
        "## Failed", "",
        *([f"- Step: {s}" for s, ok, _ in steps if not ok] + [f"- Test: {t}" for t in failed]
          + [f"- Result: `{f}`: {what}" for f, ok, what in rows if not ok] or ["Nothing."]), "",
        "## Results Compared", "", "| Reported File | Agrees | Found |", "|---|---|---|",
        *[f"| `{f}` | {'Yes' if ok else '**No**'} | {what.replace('|', '/')} |" for f, ok, what in rows], "",
        "## Steps", "", "| Step | Finished | Seconds |", "|---|---|---:|",
        *[f"| {s} | {'Yes' if ok else '**No**'} | {t:.0f} |" for s, ok, t in steps], "",
        "## What This Shows", "",
        ("The shipped code and data give the reported numbers and figures again on this machine, within the "
         "tolerances in REPRODUCING.md." if good else "The reported results were not all obtained again on this "
         "machine; what failed is listed above.") + " A passing run does not show that the model is right, that its inputs are the best ones, "
        "or that an independent study would find the same. Numbers in the README's sentences, outside its tables, "
        "are not checked.", ""]
    (ROOT / "reproduction-report.md").write_text("\n".join(lines))
    print("\n".join(lines[2:3]) + f"\nReport: {ROOT / 'reproduction-report.md'}")
    if good:
        shutil.rmtree(top)
    else:
        print(f"The copy is kept in {top}")
    sys.exit(not good)


if __name__ == "__main__":
    main()
