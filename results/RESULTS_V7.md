# V7 — comparative mechanism refinement and identifiability

All V1–V6 artifacts are retained. This retrospective refinement does not establish universal quantum advantage. The numbers are **MAPE (%)**, a continuous prediction error, not classification accuracy; smaller is better. No cross-domain aggregate or statistical significance is claimed. A single target may appear in different protocols and optical bounds are correlated.

## Executed V7 results

| Protocol | N | Q MAPE | Matched C MAPE | Empirical control | Q/C/tie counts |
|---|---:|---:|---:|---:|---:|
| SLO parallel KIE | 11 | 14.85 | 15.96 | 17.51 | 5/6/0 |
| SLO parallel conditional D | 11 | 14.94 | 15.92 | 17.17 | 5/6/0 |
| SLO parallel absolute D | 11 | 24.89 | 25.39 | 26.93 | 6/5/0 |
| DM weighted LOTO conditional | 6 | 11.29 | 21.07 | 10.63 | 4/2/0 |
| DM weighted LOTO absolute | 6 | 7.46 | 20.50 | 6.12 | 6/0/0 |
| DNA fractionated population | 2 | 7.29 | 7.29 | — | 0/0/2 |
| DNA fractionated exchange | 2 | 9.81 | 9.81 | — | 0/0/2 |
| DNA H-only branch population | 2 | 48.40 | 10.27 | — | 0/2/0 |
| PTC equilibrium-fractionated inventory | 3 | 4.03 | 4.32 | 2.20 | 3/0/0 |
| Optical added-Trp bgA | 3 | 10.34 | 8.07 | — | 0/2/1 |
| Optical added-Trp raw | 3 | 10.48 | 8.21 | — | 0/2/1 |
| Optical occupancy bgA | 2 | 3.70 | 3.70 | 3.65 | 0/0/2 |
| Optical occupancy raw | 2 | 2.42 | 2.42 | 3.00 | 0/0/2 |
| RNA weighted rate | 4 | 14.51 | 14.51 | 15.08 | 0/0/4 |
| RNA weighted cutoff | 4 | 3.93 | 3.93 | 3.97 | 0/0/4 |

## What actually improved, relative to the preceding version?

- **SLO parallel PCET**: KIE 16.62 -> 14.85% and conditional D 15.20 -> 14.94%. The new C also improves (17.17 -> 15.96% KIE and 22.02 -> 15.92% conditional); the Q gap is modest. Absolute D 23.75 -> 24.89% is worse for Q but remains below matched C 25.39% and empirical 26.93%. Gate pair and H-flux weight selected on ten other variants; no target 40 C KIE used. The Q gate pair is a larger discrete physical model family than the classical pair. The comparison is not a computational speedup or proof of tunneling.
- **DM SLO**: weighted LOTO 11.29% conditional and 7.46% absolute versus 21.07% and 20.50% activated. Constant empirical 10.63% and 6.12% is better than Q. LOTO is a new interpolation protocol using five other 2017 temperatures, not the same budget as the earlier 2014→2017 cross-publication test. Keep the latter separately.
- **DNA**: calibrated fractionated population 7.29% ties; shared forward waiting-time exchange improves from 10.64% to 9.81% for both Q and C. Even with distinct PMF isotope shifts, a freely calibrated common offset and identical transferred tautomer weights imply exact odds equality. H-only branch population is worse (48.40% Q vs 10.27% C); the imported 80:20 NMR estimate and PMF cannot be generalized without a sequence-specific free energy. Two contexts and graph-read inputs are insufficient to decide the mechanism. This is not a native proton-transfer QM/MM or PIMD calculation.
- **PTC**: exact equilibrium isotopologue enumeration and heterogeneous stable modes, shared reactant fractionation, 4.03% Q vs 4.32% effective C. Prior Q 2.67% and empirical 2.20% remain more accurate; the more physical scenario does not guarantee better prediction. Both use illustrative parameters, one endpoint-fitted parameter per model. Only three graph-read interior targets were scored.
- **Optical**: new 2026 preprint (v1) dose-transfer test, one spiked calibration point, imported Q theory response worsens MAPE against Stern–Volmer control. Separate two-spiked-point occupancy model achieves 3.70% (bgA) and 2.42% (raw), equal Q/C. Distinct protocol with a larger calibration budget. With radiative suppression a and Kd K, the nonradiative model parameters Kc=K/(1-a), b=a/(1-a) produce exactly the same normalized yield for all concentrations and baseline yields. The quantum-informed label describes the radiative mechanism hypothesis, not an inherently unique quantum witness. This comparison does not independently validate the preprint's MD simulations.
- **RNA**: uncertainty-weighted instrument transfer improves 15.08 -> 14.51% and cutoff 3.97 -> 3.93%; exact tie since the common oscillator correction cancels. There is no molecular folding isotope experiment here.

Q has lower mean error than the declared paired C in 6 of 15 protocol rows, ties in 6 and is worse in 3. These counts are descriptive, not independent tests; the strongest effective controls sometimes outperform both models. Prior versions are not overwritten and the full V6/V7 comparison is in v7_results/all_protocols_v6_v7.csv. No cherry-picking or accuracy clipping.

## Reproduction and remaining work

Run `python benchmark_v6.py` and `python benchmark_v7.py` to regenerate the respective results, then `python -m unittest discover -s tests -v`. The V7 script consumes the V6 converged per-variant PCET predictions. The included V7 run used Python/NumPy/SciPy on a CPU; tests check parallel bounds, fractionation, exact optical and DNA equivalence, holdout leakage and RNA shared response. 64 tests passed locally.

Priority follow-on data: (1) sequence- and isotope-resolved DNA barriers, tautomer fractions and independent solvent/temperature series; (2) simultaneous MT yield, lifetime, polarization or multidimensional time-resolved spectroscopy, along with native PDB/MD dipole geometries; (3) PTC reactant/TS mass-weighted Hessians and exact raw isotope-inventory data; (4) independent SLO gate distributions/spectroscopy and enzyme variants; (5) molecular RNA folding rates under isotope substitution with experimentally characterized feedback and instrument response. Without such observables, forcing numerical separation would create a model-selection artifact rather than evidence.
