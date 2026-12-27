# valerio2021

Code for the box model in [Valerio 2021, "Large contribution of light-dependent oxygen uptake to global O₂ cycling"](https://hdl.handle.net/1911/111345) (M.S. thesis, Rice University; advisor Laurence Yeung), rebuilt from the near-final scripts so that it reproduces the thesis, then corrected and rerun with the literature since 2021. The corrected model does not support the thesis's main finding; see [Results](#results).

The model is a four-box chemical reaction network (stratosphere, troposphere, terrestrial and marine biosphere/hydrosphere) for the oxygen triple-isotope composition (Δ′¹⁷O) of tropospheric O₂, modified from [Young et al. (2014)](https://www.sciencedirect.com/science/article/abs/pii/S0016703714001914). The thesis argued that marine flavodiiron ("Mehler-like") O₂ uptake equal to 40–50 % of marine gross O₂ production brings the model into agreement with air measured in two laboratory reference frames.

## Reproduction

The thesis's final scripts were never pushed. The near-final scripts (in `legacy/`, untouched) turn out to be the final model with two inputs changed: leaf-water enrichment of 4.4 ‰ (as the thesis text states) instead of 5 ‰, and a global uptake θ of 0.5189. With those, the rebuilt model (`o2box/`) reproduces Table 3, Figure 7 (to 0.0003 ‰ at every marked point) and Figure 9 (all twelve points, to 0.0003 ‰ at the printed θ). Some numbers in the Results text come from the near-final 5 ‰ calibration instead. Figure 9's θ values follow from the flux budget only if marine production is ¹⁴C production × 1.07 rather than ¹⁴C production ÷ 0.37 as the text says. `reference/thesis.json` lists every printed number, how it was matched, and the conflicts that no single set of inputs resolves (the printed δ′¹⁷O of tropospheric O₂, three of Figure 8's end points, a constant 0.00024 θ offset in Figure 9's Hebrew points, and Figure 9's printed points, which meet Hebrew air at 45 % and do not reach Rice air by 50 %, where the rebuilt model puts the Rice crossing at 52 %).

The rebuilt model gives the near-final script's output to 10⁻⁸ ‰. Its stratospheric equations give the same derivatives as Young et al.'s Fortran to 2 × 10⁻⁹ (relative), and the repo's earlier Python port of that Fortran, once one transcription error is fixed (K9 entered as 1000 for 10,000 per year), matches a 20,000-year Fortran run to 0.00005 ‰ (`young2014/compare.py`; the Fortran itself is not redistributed here).

## Corrections

The corrections came in two rounds in December 2026. The first is the rebuild; the second followed two outside reviews of it and a last check of the inputs against their sources. Every correction is a switch, so the thesis version still runs as it was.

![Schematic of the four-box model, after Figure 5 of the thesis, showing each correction where it acts: in the stratosphere, how CO₂ and heavy ozone react with O(¹D); in mixing, the Δ′¹⁷O flux of CO₂; in CO₂–water exchange, the exponent; on land, precipitation as the source of leaf water, pathway-specific O₂ uptake, and photorespiration; in the ocean, Mehler-like O₂ counted inside measured production, pathway-specific O₂ uptake, and dark-respiration θ](outputs/schematic.png)

*The model after Figure 5 of the thesis, with each correction marked where it acts: 1 for the first round, 2 for the second.*

**First round.** Two isotope-bookkeeping errors entered in 2021, both absent from Young et al.'s original. The thesis changed CO₂ + O(¹D) branching to ⅓ : ⅔, which assumes CO₂ has two exchangeable oxygen atoms, but kept Young's one-oxygen bookkeeping for CO₂; and it ran OOQ + O(¹D) → O₂ + OQ at half the rate of O₃ + O(¹D) → 2 O₂. With every fractionation switched off, the 2021 chemistry still makes +1.4 ‰ Δ′¹⁷O in stratospheric CO₂ and −0.1 ‰ in tropospheric O₂. The biosphere was corrected to give each uptake pathway its own ¹⁸ε as well as its own θ (the 2021 model applied each box's bulk ¹⁸ε, about 24 ‰ in the ocean, to the Mehler-like term, measured at 9.6 ‰), and to let the land share and the size of global production follow the flux budget.

**Second round.** Each of these was in the thesis or the first round:

| Correction | Before | Now |
|---|---|---|
| Source water of land plants | Leaf water enriched directly from ocean water | Precipitation at −7.9 ‰ on the meteoric line with a +0.033 ‰ ¹⁷O excess, then transpiration |
| Transpiration exponent | 0.5154, for 80 % humidity | 0.5168, for the 65 % at the leaf surface that Farquhar et al. (1993) used to get the −7.9 ‰ and the thesis's 4.4 ‰ |
| Stratospheric Δ′¹⁷O flux of CO₂ | One-way flux held at 4.01 × 10¹⁵ ‰ mol yr⁻¹ | Net flux, which is what is measured, held at 4.27 × 10¹⁵ (Adnew et al. 2025) |
| CO₂–water equilibrium exponent | 0.528, the reference slope | 0.5229 (Barkan and Luz 2012) |
| Marine production | Mehler-like O₂ added on top of ¹⁴C production ÷ 0.37 | Counted inside it, since that factor comes from gross O₂ production (Juranek and Quay 2013) |
| Photorespiration | Included the extra electrons for ATP | O₂ stoichiometry of the C₂ cycle |
| Heavy O(¹D) | 4.8 ‰ too low, because the network has no doubly heavy ozone (as in Young et al.) | Corrected where it meets CO₂; with no fractionation, all other species are now within 0.001 ‰ of zero at the tuned transport factor |
| Rice-frame dark respiration θ | 0.520 | 0.5196, the mean of three Ar-free measurements |
| Calibration solver | Could not take leaf water below ocean water | Can |

**Statements in the first version of this page that were wrong.** "No calibration past about 70 %" was the solver's limit, not the model's. The 26 and 40 ‰ leaf-water enrichments said to be needed to meet air came largely from adding Mehler-like O₂ on top of measured production; counted inside it, the need is 7–9 ‰. "Every value within 0.01 ‰ of zero" held only at the thesis's transport factor and left out O(¹D). The conclusion that the Mehler-like term "cannot close the budget" was too strong: see below.

## Results

Δ′¹⁷O of tropospheric O₂ with no marine Mehler-like uptake, and the share of marine gross O₂ production that uptake would need to take to meet air. Second-round rows add one correction at a time. Air is −0.441 ‰ (Rice) and −0.507 ‰ (Hebrew) in the first block, and −0.432 ± 0.010 ‰ for Rice in the second, the average of four studies given by Fischer et al. (2021) (`outputs/steps.json`).

| Version | Rice, No Mehler-Like Uptake | Share to Meet Air, Rice | Hebrew, No Mehler-Like Uptake | Share to Meet Air, Hebrew |
|---|---:|---:|---:|---:|
| **Thesis and First Round** | | | | |
| Figure 9's printed points | | not reached by 50 % | | 45 % |
| Rebuilt with Figure 9's inputs | −0.354 | 52 % | −0.442 | 48 % |
| Marine production as the text states | −0.345 | 37 % | −0.435 | 35 % |
| Chemistry corrected, tuned to the stratospheric Δ′¹⁷O flux | −0.357 | 34 % | −0.447 | 30 % |
| Biosphere corrected, bulk ¹⁸ε held to the thesis's values | −0.365 | not reached | −0.441 | not reached |
| Biosphere corrected, dark-respiration ¹⁸ε from the literature | −0.367 | 79 % | −0.443 | 89 % |
| **Second Round** | | | | |
| Mehler-like uptake inside measured production | −0.367 | 63 % | −0.443 | 85 % |
| Net flux; measured CO₂–water exponent | −0.377 | 56 % | −0.454 | 77 % |
| Photorespiration stoichiometry | −0.382 | 47 % | −0.458 | 64 % |
| O(¹D) correction | −0.382 | 47 % | −0.458 | 64 % |
| Ar-free respiration θ | −0.387 | 43 % | −0.458 | 64 % |
| Source water and humidity: **all corrections, measured flux** | **−0.417** | **16 %** | **−0.488** | **28 %** |
| **All corrections, flux scaled to the model's CO₂** | **−0.372** | **61 %** | **−0.443** | **90 %** |

![Modeled Δ′¹⁷O of tropospheric O₂ against Mehler-like uptake, first and second rounds](outputs/second_round.png)

**The thesis's 40–50 % is no longer supported, and the model cannot supply a replacement.** The thesis gave Mehler-like uptake too large an isotope effect, and much of the gap it was filling comes from plant source water, which the model had left out. With everything corrected and the stratospheric flux as measured, the model with no Mehler-like uptake at all is 0.015 ‰ from Ar-free air, inside the uncertainty of the inputs.

**The largest open question is the stratospheric flux.** The measured flux belongs to air of about 2001, at 370 ppm CO₂ (Adnew et al. 2025). The model's atmosphere has 267 ppm, the flux is expected to scale with CO₂ (Blunier et al. 2012), and O₂ takes over a thousand years to turn over, so air may still mostly record the lower flux. Scaled that way (3.08 × 10¹⁵, arithmetic made here and not a published value), a gap of 0.060 ‰ remains. This one choice moves the Mehler-like share needed in the Rice frame from 16 % to 61 %. (This page first scaled from 400 ppm, which gave 0.069 ‰ and 69 %.)

Over 200 draws of the uncertain inputs (`outputs/uncertainty-second_round.json`), 5th–50th–95th percentiles:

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
uv run python -m o2box.uncertainty 200 second_round   # uncertainty sweep, under a minute
uv run python -m o2box.figures
uv run python -m o2box.schematic
```

The legacy scripts need the pandas 1.x of their era and run in their own environment (`tools/run_legacy.py` has the command).

## Credits

Model and thesis by David A. Valerio. The 2026 rebuild, tests and update were written by Claude Opus 5.5 (Anthropic) under his direction; the plan was reviewed by Claude Fable 5.2, GPT 6.2 Astra and Gemini Carbon, and the literature review was run by Claude Opus 5.5 and GPT 6.2 Sol. The rebuild was reviewed by GPT 6.2 Astra and Gemini 4 Carbon, with sensitivity runs by Claude Fable 5.2 and a citation check by Claude Opus 5.5; the second round of corrections was written by Claude Opus 5.6 and reviewed by GPT 6.3 Astra.
