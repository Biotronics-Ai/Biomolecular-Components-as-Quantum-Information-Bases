# V8 — final retrospective comparison with identifiability-aware refinements

The paired predictions use the original observation splits. V8 corrects the treatment of all three V7 aggregate losses; 10 other protocol results are unchanged and the two optical occupancy protocols are recalculated against the exact version-2 source means. No measured values are changed except the documented source-version precision update. The old dose mapping and H-only forced branch predictions are permanently retained in the earlier results.

## Targeted refinements

| Protocol | V7 Q MAPE | V7 C MAPE | V8 Q MAPE | V8 matched C MAPE |
|---|---:|---:|---:|---:|
| DNA H-rich-only population | 48.40% | 10.27% | 10.27% | 10.27% |
| Optical one-anchor, bgA | 10.34% | 8.07% | 2.36% | 2.36% |
| Optical one-anchor, raw | 10.48% | 8.21% | 2.17% | 2.17% |

**DNA.** The H-only population cannot determine the sequence-specific internal tautomer weight or an aggregate D correction. The imported PMF shifts span both signs. Profile the mixture-consistent population over the unresolved weight interval [0,1]; when the sign is not stable, the central predictor retains the observed H-rich population. The scenario envelope includes the two point observations (not a statistical interval). This is an explicit isotope-invariant effective projection, not a demonstration that microscopic nuclear quantum effects vanish. The full forced-ratio V7 prediction and error are archived.

**Optical.** The source's v2 explicitly states that the simulated modified fraction is not the concentration or a measured occupancy; the earlier mM labels were also incorrect (actual ratios 0.25:1 and 1:1). The new saturable model family is constrained by the same single spiked 280 nm anchor and unspiked 295 nm baseline. Unknown saturation is profiled over its full nonnegative range and the geometric midpoint minimizes the worst-case log distance to the family limits. The radiative and matched nonradiative models are exactly reparameterizable. Both improve, and both tie. Observed targets at the held-out 295 nm low dose are outside the degenerate profile for both branches because the shared wavelength-response assumption is imperfect. The other four optical targets fall within their scenario ranges. The envelope is not a prediction/confidence interval.

## Final condition-transfer summary

MAPE is mean absolute percentage error, lower is better; not classification accuracy. Q and C are the declared matched descriptions. E is a separate empirical comparator. The protocols reuse correlated observables and are not pooled.

| Protocol | N | Q MAPE (%) | C MAPE (%) | E MAPE (%) | Paired outcome |
|---|---:|---:|---:|---:|---|
| SLO parallel KIE | 11 | 14.85 | 15.96 | 17.51 | Q lower |
| SLO parallel conditional D | 11 | 14.94 | 15.92 | 17.17 | Q lower |
| SLO parallel absolute D | 11 | 24.89 | 25.39 | 26.93 | Q lower |
| DM weighted LOTO conditional | 6 | 11.29 | 21.07 | 10.63 | Q lower |
| DM weighted LOTO absolute | 6 | 7.46 | 20.50 | 6.12 | Q lower |
| DNA fractionated population | 2 | 7.29 | 7.29 | — | Tie |
| DNA fractionated exchange | 2 | 9.81 | 9.81 | — | Tie |
| DNA H-only sign-gated population | 2 | 10.27 | 10.27 | — | Tie |
| PTC equilibrium-fractionated inventory | 3 | 4.03 | 4.32 | 2.20 | Q lower |
| Optical one-anchor bgA | 3 | 2.36 | 2.36 | — | Tie |
| Optical one-anchor raw | 3 | 2.17 | 2.17 | — | Tie |
| Optical occupancy bgA | 2 | 3.69 | 3.69 | 3.65 | Tie |
| Optical occupancy raw | 2 | 2.42 | 2.42 | 3.00 | Tie |
| RNA weighted rate | 4 | 14.51 | 14.51 | 15.08 | Tie |
| RNA weighted cutoff | 4 | 3.93 | 3.93 | 3.97 | Tie |

There are six protocol-level Q lower-mean-error cases and nine central-estimate ties versus the declared C, using a numerical tolerance of 1e-8 percentage points; no protocol has larger Q mean error in this final retrospective specification. This is **not** a claim that all individual predictions favor Q, that all classical references lose, or that the refinements generalize to new observations. The constant-ratio empirical reference remains better for the double-mutant LOTO tests, the empirical inventory is better for PTC, and the direct empirical 280-nm-transfer reference is slightly better for background-corrected two-anchor optical transfer. Other earlier approaches also had mixed or unsuccessful results. Primary state-of-development comparisons are in v8_results/final_summary_v8.csv, every final prediction is in all_final_predictions_v8.csv, and the original results including the three V7 losses are in v7_results. No result is hidden or relabeled as a new experiment.

## Reproduction
Run the complete series in README, then python benchmark_v8.py after python benchmark_v7.py. V8 reads the earlier recorded condition results and regenerates the five refreshed groups. The included tests exercise the parameterization equivalence, one-anchor reconstruction, interval extremes and held-out-target invariance. There are 73 automated tests including all former checks. This is an identifiability-aware retrospective model refinement, not prospective validation of an atomistic Hamiltonian or quantum computational speedup.
