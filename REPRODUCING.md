# Reproducing the Results

```
uv run reproduce.py
```

This needs a Mac or Linux computer, an internet connection, and [uv](https://docs.astral.sh/uv/) (tested with 0.12.18). uv fetches the right versions of Python and every package; nothing else has to be installed. It takes about 7 minutes on a 12-core Mac, and longer with fewer cores.

The command copies the files of this repository into an empty temporary folder, leaves out every generated result, and runs everything there: the six 2021 scripts, the reading of points off the thesis figures, the change-by-change comparison, the three uncertainty analyses, the figures, and the tests. It then compares each regenerated file with the reported one and writes `reproduction-report.md`, which lists what agreed, what did not, and what was not attempted. The reported results are never overwritten, and the command stops at the start if one of them does not match its checksum in `reference/SHA256SUMS`.

## What Counts as Agreement

| Result | Allowed Difference | Reason |
|---|---|---|
| Isotope compositions (‰) | 0.00005 | A tenth of the rounding of the README's third decimal |
| Mehler-like shares | 0.002 | Shares are found by repeated halving, whose last step is 0.0008 or 0.0015, so a difference in the fifteenth digit can move one by a step |
| Leaf water at such a share (‰) | 0.02 | It moves with the share |
| Everything else (fluxes, mole fractions, rates) | 1 part in 1,000,000 | Near the solver's own tolerance |
| The 2021 scripts' percent differences from a target | 0.02 | What the first line allows, on the smallest target |
| Fortran comparison (‰) | 0.00001 | The Fortran prints seven digits |
| Relative difference between the two sets of equations | 0.00000001 | The agreement the tests require |
| Figures | 1 % of pixels visibly different | Computers smooth the edges of lines and letters differently |

Classes and counts (whether a draw meets air, for example) must be the same. The tests check the rebuilt model against the thesis with their own tolerances, recorded number by number in `reference/thesis.json`, and check every number in the README's result tables against `outputs/`. Numbers in the README's sentences are not checked automatically.

The uncertainty analysis draws its inputs from a random generator started at 2021, so every run uses the same 200 draws.

## What Cannot Be Reproduced From This Repository Alone

**The comparison with the Fortran of Young et al. (2014).** That code is its authors' and is not distributed here; to get it, ask Edward D. Young (UCLA), the corresponding author of [the paper](https://www.sciencedirect.com/science/article/abs/pii/S0016703714001914). Without it, the report lists the comparison and one test as not attempted, and the results in `young2014/` stand as saved. A reader who has the code can include it, with gfortran installed:

```
YOUNG_2014_DIR=<folder> uv run reproduce.py
```

The folder holds `doleboxcoO1D_IDL.f` and `Input-Files/doleboxIDLinput.dat`; `young2014/compare.py` has the checksums of the versions used.

**The thesis's own final runs.** The final 2021 scripts were not kept. What is here are the near-final scripts, unchanged, and the inputs that turn them into the printed results.

## Where the Inputs Come From

The model uses no external dataset. Its inputs are numbers from the thesis and the literature, set in `o2box/`, and points read off the thesis's own figures (`reference/thesis-figures/`) by `tools/digitize.py`. The thesis (`thesis.pdf`) gives the sources of the 2021 values, those of the uptake exponents in its Table 4. The values added since, and the ranges drawn in the uncertainty analysis with corrected inputs:

| Input | Value | Range Drawn | Source |
|---|---|---|---|
| Respiration θ, Rice frame | 0.5196 | ± 0.001 | Mean of three argon-free measurements: [Ash et al. 2020](https://doi.org/10.1021/acsearthspacechem.9b00230); [Sutherland et al. 2022](https://doi.org/10.1093/pnasnexus/pgac233), two strains |
| Mehler-like uptake ¹⁸ε, marine (‰) | 9.6 | ± 2 | [Helman et al. 2005](https://doi.org/10.1104/pp.105.063768) |
| Mehler uptake ¹⁸ε, land (‰) | 10.8 | ± 2 | Helman et al. 2005, pea |
| Photorespiration ¹⁸ε (‰) | 21.4 | ± 1 | 2 : 1 mean of Rubisco oxygenase (21.3) and glycolate oxidase (21.5), Helman et al. 2005, as in the thesis |
| Dark respiration ¹⁸ε, cytochrome oxidase (‰) | 19 | ± 2 | Within the 17.1–19.4 of [Guy et al. 1989](https://doi.org/10.1007/bf00392616) and the 17.1–19.5 Helman et al. 2005 measured in cyanobacteria and lake bacteria |
| Dark respiration ¹⁸ε, alternative oxidase (‰) | 27 | ± 3 | Near the middle of the published range: 23.5–25.5 (Guy et al. 1989), 27.1–27.9 in duckweed ([Angert et al. 2003](https://doi.org/10.1029/2002GB001933)), and 26.9 in etiolated to 32.1 in green soybean cotyledons ([Ribas-Carbo et al. 2000](https://doi.org/10.1046/j.1365-3040.2000.00607.x)) |
| Photo-oxidation of dissolved organic carbon | θ 0.4993, ¹⁸ε 9 ‰, none | ± 0.0026, ± 1, 0–3 % of marine uptake | Sutherland et al. 2022; share from [Andrews et al. 2000](https://doi.org/10.4319/lo.2000.45.2.0267) |
| Air, Rice frame (‰) | −0.432 | ± 0.010 | [Fischer et al. 2021](https://doi.org/10.1029/2020PA004159) |
| Air, Hebrew frame (‰) | −0.507 | −0.507 to −0.453 | That laboratory's 2005 and 2011 values, on the scale of [Sharp and Wostbrock 2021](https://doi.org/10.2138/rmg.2021.86.05) |
| δ¹⁸O of air (‰) | 23.761 | Held | [Wostbrock et al. 2020](https://doi.org/10.1016/j.chemgeo.2019.119432) |
| Net stratospheric Δ′¹⁷O flux of CO₂ (‰ mol yr⁻¹) | 4.27 × 10¹⁵ | 3.6–4.4 × 10¹⁵ | Adnew et al. 2025; low end Boering et al. 2004 |
| The same, scaled to 267 ppm CO₂ | 3.08 × 10¹⁵ | In proportion | Arithmetic made here, on the proportionality of Blunier et al. 2012; not a published value |
| CO₂–water exponent | 0.5229 | Held | Barkan and Luz 2012 |
| Precipitation δ¹⁸O at plants (‰) | −7.9 | −9 to −6 | Farquhar et al. 1993; Blunier et al. 2012 |
| Precipitation ¹⁷O excess (‰) | 0.033 | 0–0.045 | Luz and Barkan 2010 |
| Humidity at the leaf | 65 % | 57–80 % | Farquhar et al. 1993; Blunier et al. 2012; the thesis |
| Transpiration exponent | 0.522 − 0.008 × humidity | With humidity | Landais et al. 2006 |
| Marine ¹⁴C production over gross O₂ production | 0.37 | 0.30–0.45 | [Juranek and Quay 2013](https://doi.org/10.1146/annurev-marine-121211-172430), who give 2.7 mol O₂ per mol C from the 24-hour incubations compiled by Marra (2002); range chosen here |
| Land production (mol C yr⁻¹) | 9.4 × 10¹⁵ | 8.5–11 × 10¹⁵ | The thesis; range chosen here |

`o2box/uncertainty.py` holds every range, those of the thesis's own inputs included. A ± is one standard deviation of a normal distribution; a range is drawn evenly. Where a source gives a smaller error than the spread drawn, the wider spread was chosen here.

## What a Successful Run Shows

It shows that this code and these inputs give the reported numbers again on another computer. It does not show that the model describes the atmosphere correctly, that its inputs are the best available, or that an independent study would reach the same result. The README's [Results](README.md#results) say what remains open.
