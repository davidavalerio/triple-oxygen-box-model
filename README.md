# Triple-Oxygen Box Model

Code for the box model in [Valerio 2021, "Large contribution of light-dependent oxygen uptake to global O₂ cycling"](https://hdl.handle.net/1911/111345) (M.S. thesis, Rice University; advisor Laurence Yeung), rebuilt from the near-final scripts so that it reproduces the thesis, then corrected and rerun with the literature since 2021. The corrected model does not support the thesis's main finding; see [Results](#results).

The model is a four-box chemical reaction network (stratosphere, troposphere, terrestrial and marine biosphere/hydrosphere) for the oxygen triple-isotope composition (Δ′¹⁷O) of tropospheric O₂, modified from [Young et al. (2014)](https://www.sciencedirect.com/science/article/abs/pii/S0016703714001914). The thesis argued that marine flavodiiron ("Mehler-like") O₂ uptake equal to 40–50 % of marine gross O₂ production brings the model into agreement with air measured in two laboratory reference frames.

## Reproduction

The thesis's final scripts were never pushed. The near-final scripts (in `legacy/`, untouched) turn out to be the final model with two inputs changed: leaf-water enrichment of 4.4 ‰ (as the thesis text states) instead of 5 ‰, and a global uptake θ of 0.5189. With those, the rebuilt model (`o2box/`) reproduces Table 3, Figure 7 (to 0.0003 ‰ at every marked point) and Figure 9 (all twelve points, to 0.0003 ‰ at the printed θ). Some numbers in the Results text come from the near-final 5 ‰ calibration instead. Figure 9's θ values follow from the flux budget only if marine production is ¹⁴C production × 1.07 rather than ¹⁴C production ÷ 0.37 as the text says. `reference/thesis.json` lists every printed number, how it was matched, and the conflicts that no single set of inputs resolves (the printed δ′¹⁷O of tropospheric O₂, three of Figure 8's end points, a constant 0.00024 θ offset in Figure 9's Hebrew points, and Figure 9's printed points, which meet Hebrew air at 45 % and do not reach Rice air by 50 %, where the rebuilt model puts the Rice crossing at 52 %).

The rebuilt model gives the near-final script's output to 10⁻⁸ ‰. Its stratospheric equations give the same derivatives as Young et al.'s Fortran to 2 × 10⁻⁹ (relative), and the repo's earlier Python port of that Fortran, once one transcription error is fixed (K9 entered as 1000 for 10,000 per year), matches a 20,000-year Fortran run to 0.00005 ‰ (`young2014/compare.py`; the Fortran itself is not redistributed here, and Edward D. Young at UCLA is the person to ask for it).

## Corrections

Every correction is a switch, so the thesis version still runs as it was.

![Schematic of the four-box model, after Figure 5 of the thesis, showing each correction where it acts: in the stratosphere, how CO₂ and heavy ozone react with O(¹D); in mixing, the Δ′¹⁷O flux of CO₂; in CO₂–water exchange, the exponent; on land, precipitation as the source of leaf water, pathway-specific O₂ uptake, and photorespiration; in the ocean, Mehler-like O₂ counted inside measured production, pathway-specific O₂ uptake, and dark-respiration θ](outputs/schematic.png)

*The model after Figure 5 of the thesis. Numbers match the table.*

| | Correction | 2021 | Now |
|---:|---|---|---|
| 1 | CO₂ + O(¹D) | Branching of ⅓ : ⅔, which assumes two exchangeable oxygens, with CO₂ counted as having one | CO₂ counted as having two |
| 2 | Heavy ozone + O(¹D) | OOQ + O(¹D) → O₂ + OQ at half the rate of O₃ + O(¹D) → 2 O₂ | The same rate |
| 3 | Heavy O(¹D) | 4.8 ‰ too low, because the network has no doubly heavy ozone (as in Young et al.) | Corrected where it meets CO₂ |
| 4 | Stratospheric Δ′¹⁷O flux of CO₂ | 7.4 × 10¹⁵ ‰ mol yr⁻¹ one way, the result of tuning to the Δ′¹⁷O of stratospheric CO₂ | Net flux, which is what is measured, held at 4.27 × 10¹⁵ (Adnew et al. 2025) |
| 5 | CO₂–water equilibrium exponent | 0.528, the reference slope | 0.5229 (Barkan and Luz 2012) |
| 6 | Source of leaf water | Enriched directly from ocean water, with a transpiration exponent of 0.5154 for 80 % humidity | Precipitation at −7.9 ‰ with a +0.033 ‰ ¹⁷O excess (Luz and Barkan 2010), then transpiration at 0.5168, for the 65 % humidity at the leaf surface that goes with the −7.9 ‰ (Farquhar et al. 1993) |
| 7 | O₂ uptake | One bulk ¹⁸ε for each box, about 24 ‰ in the ocean, and a fixed land share | Each pathway with its own ¹⁸ε and θ (Mehler-like uptake at its measured 9.6 ‰), and a land share and global production that follow the flux budget |
| 8 | Photorespiration | Included the extra electrons for ATP | O₂ stoichiometry of the C₂ cycle |
| 9 | Marine production | Mehler-like O₂ added on top of measured production | Counted inside it, since ¹⁴C production ÷ 0.37 comes from gross O₂ production (Juranek and Quay 2013) |
| 10 | Rice-frame dark respiration θ | 0.520 | 0.5196, the mean of three Ar-free measurements |

Corrections 1 and 2 are errors that entered in 2021 and are absent from Young et al.'s original. With every fractionation switched off, the 2021 chemistry still makes +1.4 ‰ Δ′¹⁷O in stratospheric CO₂ and −0.1 ‰ in tropospheric O₂. With 1 to 3 in place, every species but O(¹D) itself is within 0.001 ‰ of zero (`tests/`).

## Results

Δ′¹⁷O of tropospheric O₂ with no marine Mehler-like uptake, and the share of marine gross O₂ production that uptake would need to take to meet air. The corrections are added one at a time, each row keeping those above it. The thesis rows are compared with the air the thesis used, −0.441 ‰ (Rice); the corrected rows with −0.432 ± 0.010 ‰, the average of four studies given by Fischer et al. (2021). Hebrew air is −0.507 ‰ throughout (`outputs/steps.json`).

| Version | Rice, No Mehler-Like Uptake | Share to Meet Air, Rice | Hebrew, No Mehler-Like Uptake | Share to Meet Air, Hebrew |
|---|---:|---:|---:|---:|
| **Thesis** | | | | |
| Figure 9's printed points | | not reached by 50 % | | 45 % |
| Rebuilt with Figure 9's inputs | −0.354 | 52 % | −0.442 | 48 % |
| Marine production as the text states | −0.345 | 37 % | −0.435 | 35 % |
| **Corrections Added** | | | | |
| 1, 2: chemistry, tuned to the thesis's flux target of 4.01 × 10¹⁵ | −0.357 | 31 % | −0.447 | 30 % |
| 7: pathway-specific uptake | −0.367 | 76 % | −0.443 | 89 % |
| 9: marine production | −0.367 | 63 % | −0.443 | 85 % |
| 4, 5: net flux and CO₂–water exponent | −0.377 | 56 % | −0.454 | 77 % |
| 8: photorespiration | −0.382 | 47 % | −0.458 | 64 % |
| 3: heavy O(¹D) | −0.382 | 47 % | −0.458 | 64 % |
| 10: respiration θ | −0.387 | 43 % | −0.458 | 64 % |
| 6: source of leaf water. **All corrections, measured flux** | **−0.417** | **16 %** | **−0.488** | **28 %** |
| **All corrections, flux scaled to the model's CO₂** | **−0.372** | **61 %** | **−0.443** | **90 %** |

![Modeled Δ′¹⁷O of tropospheric O₂ against Mehler-like uptake, in the thesis and corrected](outputs/corrected.png)

**The thesis's 40–50 % is no longer supported, and the model cannot supply a replacement.** The thesis gave Mehler-like uptake too large an isotope effect, and much of the gap it was filling comes from plant source water, which the model had left out. With everything corrected and the stratospheric flux as measured, the model with no Mehler-like uptake at all is 0.015 ‰ from air in the Rice frame, inside the uncertainty of the inputs.

**The largest open question is the stratospheric flux.** The measured flux belongs to air of about 2001, at 370 ppm CO₂ (Adnew et al. 2025). The model's atmosphere has 267 ppm, the flux is expected to scale with CO₂ (Blunier et al. 2012), and O₂ takes over a thousand years to turn over, so air may still mostly record the lower flux. Scaled that way (3.08 × 10¹⁵, arithmetic made here and not a published value), a gap of 0.060 ‰ remains. This one choice moves the Mehler-like share needed in the Rice frame from 16 % to 61 %.

Over 200 draws of the uncertain inputs (`outputs/uncertainty-corrected.json`), 5th–50th–95th percentiles:

| | Measured Flux, Rice | Measured Flux, Hebrew | Scaled Flux, Rice | Scaled Flux, Hebrew |
|---|---:|---:|---:|---:|
| Model minus air with no Mehler-like uptake (‰) | −0.026, 0.020, 0.057 | −0.050, −0.007, 0.038 | 0.019, 0.060, 0.095 | −0.006, 0.036, 0.076 |
| Draws already at or below air with none | 28 % | 60 % | 0 % | 9 % |
| Draws that do not reach air by a 95 % share | 2 % | 4 % | 12 % | 16 % |
| Share needed, in the draws that cross air | 5, 30, 58 % | 3, 24, 67 % | 18, 59, 89 % | 11, 49, 88 % |

Hebrew air is drawn between that laboratory's two values, −0.453 and −0.507 ‰. The marine photosynthetic enrichment, ¹⁴C production, the CO₂–water exponent, and the δ¹⁸O of air are held fixed.

Evidence from outside the model bears on the share too. Flavodiiron-bearing phytoplankton, at the highest flux fractions measured in culture, could supply roughly 6–27 % of marine uptake; that is a scaling estimate, not a physiological ceiling. The model cannot tell apart explanations that each fit air.

**Still open:** which flux to hold; the production-weighted ¹⁸O and ¹⁷O excess of plant source water, for which no published global value was found; respiration θ in nature, where soils and slow growth point below the culture values; and the Rice-frame slopes for alternative oxidase and photorespiration, which are 2005 Hebrew measurements shifted by an assumed 0.004 (the Mehler slopes are not shifted at all).

## Running

```
uv sync
uv run pytest                              # reproduction tests, about a minute
uv run python -m o2box.steps               # change-by-change comparison, about 30 s
uv run python -m o2box.uncertainty 200 corrected   # uncertainty sweep, under a minute
uv run python -m o2box.figures
uv run python -m o2box.schematic
```

The sweeps with `updated` or `thesis` in place of `corrected` take about two minutes each. The legacy scripts need the pandas 1.x of their era and run in their own environment (`tools/run_legacy.py` has the command).

To reproduce everything reported here from a clean copy, and compare it with what is reported:

```
uv run reproduce.py
```

[REPRODUCING.md](REPRODUCING.md) says what it checks, how closely, where the inputs come from, and what cannot be reproduced from this repository alone.

## License

- **Code:** MIT, in [LICENSE](LICENSE).
- **Text, figures, and results** (this README, `REPRODUCING.md`, `outputs/`, `legacy-outputs/`, and the data files in `reference/`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), credited to David A. Valerio.
- **The thesis** (`thesis.pdf`, `reference/thesis-figures/`): copyright David A. Valerio, all rights reserved.
- **`legacy/Model-Implementations/Young-2014-Python-Implementation/`** is a Python version of the Fortran of Young et al. (2014) and is not covered by the licenses above.

[CITATION.cff](CITATION.cff) has the citation.

## Credits

Model and thesis by David A. Valerio. The 2026 rebuild, tests, and corrections were written by Claude Opus 5.5 and Claude Opus 5.6 (Anthropic) under his direction, with sensitivity runs by Claude Fable 5.2. The plan, model, and code were reviewed by Claude Fable 5.2, GPT 6.2 Astra, GPT 6.3 Astra, and Gemini 4 Carbon; the literature review and citation check were run by Claude Opus 5.5 and GPT 6.2 Sol.
