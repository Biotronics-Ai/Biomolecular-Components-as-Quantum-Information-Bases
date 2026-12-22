# External-data benchmarking — actual local run

## Main results
These are held-out-condition predictions from externally reported experimental summaries; not independent wet-lab reproduction. Calibration and choice of tests were retrospective.

| Target | Observed | Prediction | Absolute error | Interpretation |
|---|---:|---:|---:|---|
| MT quantum yield, 295 nm | 14.7 ± 1.6% | 18.06% (280-nm calibrated gain) | 3.36 percentage points | Positive enhancement reproduced; central prediction outside reported ± range |
| MT quantum yield, 295 nm (no-change reference) | 14.7% | 10.9% | 3.80 pp | Effective gain improves slightly over no change |
| MT quantum yield, 295 nm (ideal bright gain 2) | 14.7% | 19.66% | 4.96 pp | Ideal twofold gain overpredicts |
| GGC D2O DNA exchange rate | 1657 ± 189 s^-1 | 2836 s^-1 (WKB) | 1179 s^-1 (71.15%) | Quantitative transfer fails |
| GGC D2O DNA exchange rate | 1657 s^-1 | 2078 s^-1 (empirical shared isotope ratio) | 421 s^-1 (25.39%) | Simpler control outperforms WKB |
| GGC D2O DNA exchange rate | 1657 s^-1 | 4663 s^-1 (mass prefactor) | 3006 s^-1 | Mass prefactor alone insufficient |
| Ribosome pure D2O, puromycin | ~0.1 s^-1 | 3.72e-6 s^-1 (WKB 0.5 Å) | ~0.10 s^-1 | Strong underprediction |
| Ribosome pure D2O, puromycin | ~0.1 s^-1 | 0.501 s^-1 (WKB 0.8 Å) | ~0.401 s^-1 | Strong overprediction |
| Ribosome mixed-solvent, 3 interior points | ~0.67, 0.42, 0.23 | 0.6699, 0.4219, 0.2441 (m=3) | MAE 0.00536 normalized units | Compatible with graph-read inventory data; not exclusive to m=3 |

Optical calibration yields effective gain 1.8014. Using the 280-nm MT and TuD and 295-nm TuD reported plus/minus scales as independent perturbation bounds gives 13.38–23.48% for the held-out MT prediction. This is a **range of sensitivity**, not a confidence interval. Invariant nonradiative rate is an assumption.

DNA calibrates a shared effective width 0.6738 Å, CGC barrier 0.5831 eV, GGC barrier 0.5539 eV with fixed kBT/h prefactor. With the declared plotting tolerances on H-rich rates and reported CGC D2O plus/minus, the predicted GGC rate varies from 2225 to 3505 s^-1, remaining higher than the reported GGC rate plus 189. The fixed-free-energy approximation predicts D-rich excited-state populations of 0.170% and 0.120%, vs graph reads ~0.160% and ~0.105% (CGC, GGC). This checks macroscopic consistency, not extra validation of tunnelling. Derived forward/reverse rates and 100-ps readout in the diagnostics table are not measured in this validation.

Ribosome mixed-solvent model normalized MAE for m=1,2,3,4 and exponential limit is 0.12250, 0.03544, 0.00536, 0.01277, 0.05387. Given approximate graph reading ±0.03, m=3 and m=4 are both compatible; the fitted number of protons cannot be independently established by these sparse readings. Multiple candidate curves are shown without selecting a tunnelling mechanism. The original publication's own proton inventory analysis already exists; the comparison is a reproduction with endpoints only, not a novel empirical discovery.

## What is supported and what is not
- External published measurements support direction-dependent optical and isotope-sensitive kinetic observables, which are the proposed operational readouts.
- Quantitative transfer of the existing idealized models is mixed; the WKB approximation with a single geometry does not pass the held-out DNA and ribosome rate checks.
- Neither optical yield nor isotope ratios alone prove quantum coherence, tunnelling contributions, entanglement, mutation fixation, native RNA folding, neuronal signalling or biological quantum information processing.
- Molecularly resolved independent calibration plus external data (radiative and nonradiative lifetime separation; sequence-specific QM/MM reaction potentials; converged nuclear quantum dynamics and isotope/viscosity controls) remains necessary for mechanism validation.
- The models were calibrated after publications were known. There are too few independent target conditions to claim generalization or compute meaningful significance tests. Error and sensitivity outputs are descriptive. The graphical/rounded inputs must be checked against exact source data before final submission.

Local test run: five tests passed, including a deliberate held-out-target leakage check. The code was executed, and all figures and CSVs were generated from the run.
