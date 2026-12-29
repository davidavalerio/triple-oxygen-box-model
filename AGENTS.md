# triple-oxygen-box-model

Reproduction and update of the box model in David Valerio's 2021 Rice M.S. thesis, "Large contribution of light-dependent oxygen uptake to global O2 cycling" (hdl 1911/111345). Cairn task PERS-542.

## Layout

- `o2box/` is the model. `model.py` holds the reaction network, carried over term for term from the near-final 2021 script, with every input in `Params`; `budget.py` the O2 flux budget behind Figure 9; `thesis.py` the thesis runs with the inputs that reproduce what was printed; `update.py` the corrected chemistry and biosphere (`CORRECTED` sets every correction, together with `corrected_chemistry(..., "flux", truncation=True)`; `Inputs()` alone carries only the pathway isotope effects, for `steps.py`); `steps.py` the change-by-change comparison; `uncertainty.py` the uncertainty sweep; `figures.py` the figures; `schematic.py` the drawing of the model with its corrections marked.
- `reference/` holds what the rebuild must hit: `thesis.json` (every printed number, its tolerance, and whether it is expected to match or is a recorded conflict), `digitized.json` (points read off the thesis figures by `tools/digitize.py`) and the original figure images.
- `legacy/` is the 2019–2021 code as it was left, untouched. `tools/run_legacy.py` runs a legacy script unchanged except for how much it writes, in its own environment (`tools/legacy-requirements.txt`, compiled from `legacy-requirements.in`); `legacy-outputs/` keeps those runs.
- `young2014/` holds `compare.py`, which copies the Young et al. (2014) Fortran from the folder named by `YOUNG_2014_DIR` (it is not redistributed here, by David's decision: readers are pointed to Ed Young; on the mini, `Young2014/Young et al. 2014 Model Code` in the personal Drive's `5-Education/3-Rice/3-Research/`), removes one stray line so a current compiler runs it, and runs it beside the legacy Python port, with the derivative check and its saved results.
- `outputs/` is generated: figures and JSON from `o2box.figures`, `o2box.schematic`, `o2box.steps` and `o2box.uncertainty`.

- `reproduce.py` reproduces everything from a clean copy and compares it with the files here; `REPRODUCING.md` is its explanation for readers, with the tolerances and the sources of the inputs. `.github/workflows/reproduce.yml` runs it on every pull request.

## Running

`uv run reproduce.py` before shipping a change, with `YOUNG_2014_DIR` set. The parts, for work in between: `uv sync`, then `uv run pytest` (reproduction tests, about a minute), `uv run python -m o2box.steps`, `uv run python -m o2box.uncertainty 200 corrected`, `updated` or `thesis` (under a minute for `corrected`, two minutes for the others), `uv run python -m o2box.figures` and `uv run python -m o2box.schematic`. The Fortran comparison needs gfortran (Homebrew `gcc`).

## Rules

- The update is one piece of work. The README, figures, and code comments describe the model as it was in 2021 and as it is now, never the stages in between or earlier versions of the update.
- A change to the model keeps `uv run pytest` passing; a printed thesis value that starts or stops matching is updated in `reference/thesis.json` with its note, never by loosening a tolerance silently.
- A change that is meant to move a result regenerates `outputs/`, updates the README's tables, and rewrites the checksums: `cut -c67- reference/SHA256SUMS | tr '\n' '\0' | xargs -0 shasum -a 256 > sums && mv sums reference/SHA256SUMS`. A tolerance in `reproduce.py` is never widened to make a run pass without the reason going into `REPRODUCING.md`.
- A new input goes into the table in `REPRODUCING.md` with its source.
- `legacy/` and `reference/thesis-figures/` are records: never edited.
- The results pages live in the personal Drive at `5-Education/3-Rice/3-Research/Model Revival/`, which has its own AGENTS.md.
