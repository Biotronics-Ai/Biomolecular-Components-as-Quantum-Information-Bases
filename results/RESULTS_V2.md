# V2 executed results — exact-scattering refinement

All observations were obtained from external articles. Conditions held out in specified fit routines are retrospective; model families were developed after inspection of published targets. No claim of prospective experimental confirmation or atomistic potential reconstruction is made.

## Main results

| Observable | Published target | V1 | V2 candidate | Error V1 → V2 |
|---|---:|---:|---:|---:|
| 295 nm MT quantum yield | 14.7 ± 1.6% | 18.058% | 18.049%, emission moment correction | 22.84% → 22.78% |
| GGC D2O exchange rate | 1657 ± 189 s^-1 | 2836.00 | 2106.12, isotope-split shared curvature | 71.15% → 27.10% |
| GGC D2O excited-state population (graph read) | ~0.105% | 0.120% | 0.11294% | 14.29% → 7.56% |
| Ribosomal D2O rate, 0.8 Å condition | ~0.1 s^-1 | 0.50065 | 0.13122, exact smooth | 400.65% → 31.22% |
| Ribosomal D2O rate, 0.5 Å condition | ~0.1 s^-1 | 0.00000372 | 0.00068770, exact smooth | 100.00% → 99.31% |
| 14PF MT K_Q (distinct study) | 21.59 ± 0.9 ns^-1 | no V1 | 23.84 (13PF reference) | 10.42% |

Values are shown with computational precision for reproducibility, not measurement significance. The simplest empirical DNA isotope-ratio reference predicts 2077.71 s^-1 (25.39% error), slightly better than the mechanistic candidates. The unchanged optical control is 10.9%, and the free tubulin K_Q reference is 7.46 ns^-1. No test observation was used to fit the corresponding prediction; not a preregistered model-selection exercise.

## Sensitivity and verification

- Optical source scattering limits give a central-input prediction of 16.11–19.99%, and propagation of the reported yield scales gives 12.40–26.40%. Band-width correction is negligible. The spectral correction uses experimental band summaries at both wavelengths.
- DNA: 64 input corners for the shared-curvature isotope-split formulation yield 1608–2702 s^-1; the observed plus/minus interval is 1468–1846 s^-1. Ranges are not statistical CIs. Central model still overestimates the observation. The population range is ~0.0917–0.1381%; graph reads are approximate.
- Ribosome: the smooth 0.8 Å FWHM model approaches the rounded D rate; the 0.5 Å model fails. The full fixed-width profile records the nonidentifiability. The width is not optimized against D2O.
- Proton inventory: endpoint-only m=1,2,3,4 MAEs are 0.1225, 0.0354, 0.0054, 0.0128. An alternate graph reading reverses the m=3 vs m=4 ordering, so no independent claim of the exact number of protons is supported.
- Independent numerical ODE vs analytical Eckart on eight H/D energy points: maximum relative difference 5.885e-10. Energy tail and quadrature tolerance checks, detailed balance, reconstruction, limiting expressions, and prior V1 tests pass. Numerical precision does not establish physical precision.
- Matched quantum–classical differential at the isotope-split GGC Q-calibrated effective potential: Q = 2106.12, C = 782.10, Q−C = 1324.01 s^-1 (ratio 2.693). This is conditional on the same potential, not an independent classical fit or an empirical isolation of tunnelling.

## Output files

See precision_results/predictions.csv (all candidates and controls, 45 rows), sensitivity.csv (270 input perturbations), parameters.json, numerical_schrodinger_checks.csv, matched_quantum_classical_differentials.csv, ribosome_width_profile.csv, inventory_metrics.csv, precision_validation.pdf/png, environment.json, tests.log. V1 outputs and README descriptions are retained separately for transparent comparison. All 15 tests were run locally. No GitHub CI run is claimed.
