# V3 — matched quantum/classical calibration and external temperature transfer

No new experimental measurements were collected. V1/V2 results are retained (RESULTS_V1.md, RESULTS_V2.md and corresponding outputs). V3 adds a reduced quantum vibrational overlap PCET benchmark and matched, separately fitted activated references, plus improved isotope occupancy and attempt-frequency sensitivity. The comparisons are retrospective, not prospectively blinded.

## Main paired results (MAPE over 6 later experimental temperatures)

| Protocol | Quantum rigid overlap | Equally calibrated classical activated | Empirical two-param Arrhenius |
|---|---:|---:|---:|
| 2014 → 2017, conditional on measured H | 10.66% | 29.98% | Not identifiable |
| 2014 → 2017, H and D absolute transfer | 25.03% | 40.79% | Not identifiable |
| 2017 leave-one-temperature-out, conditional | 10.70% | 20.70% | 13.27% |

Conditional relative reduction in MAPE = 64.4%; absolute = 38.6%. When 30 °C (same as 2014 calibration temperature) is excluded, the five remaining conditional target temperatures yield 11.79% vs 34.97%; absolute 27.77% vs 46.67%. The 2014 and 2017 articles have overlapping author teams, but report new measurements. Conditional prediction uses the measured H rate as a condition input; absolute prediction uses only 2014 H anchor, activation energy and KIE. Both competing models receive exactly the same inputs; their fitted isotope parameters are g=15.9272 (Q) and ΔE=3.76233 kcal/mol (C). Q rigid is algebraically identical to the empirical constant isotope ratio; no unique quantum-origin claim, nor universal classical-model superiority. The two-parameter empirical Arrhenius reference is explicitly retained.

Six finite-sampling Q candidate cases (fixed variance/wavenumber scenarios) yield conditional 10.73–11.85% MAPE. Independent Gaussian quadrature verifies the analytical overlap with max relative difference ~6.7e-15. The rigid model and matched activated model are each separately calibrated, not evaluated on a shared Q-fitted barrier.

- Conditional paired deterministic corners: Q wins 8192/8192; C minus Q MAPE range 4.71–21.85 pp.
- Absolute paired deterministic corners: Q wins 512/512; difference 13.17–18.97 pp.
- No probabilistic sampling or statistical significance claim; corners vary reported error scales jointly, rather than estimate confidence intervals.

## DNA and ribosome (matched calibration refinements)

DNA GGC observed 1657±189 s^-1. The common-curvature, one-coordinate Eckart model with explicit equilibrium isotope occupancy and harmonic attempt-frequency scaling predicts 2091.68 s^-1 (26.23% error); with a pure-solvent high-friction viscosity proxy predicts 2085.45 s^-1 (25.86%). The equal-input activated model predicts ~2077.78 (25.39% error); this is **still slightly better**, and 8/64 paired DNA corners favor Q. The two-coordinate variants and all other combinations are included. The D-population prediction (0.11294% vs ~0.105%) is shared by Q and C at equal thermodynamic inputs, not evidence for quantum transition accuracy.

Ribosome, fixed 0.8 Å FWHM, H-only calibration: exact Q with harmonic attempt-frequency prefactor predicts 0.092813 s^-1 (7.19% nominal error) vs C 0.565826 s^-1 (465.83% nominal error), D observed ~0.1 s^-1 (rounded source). The 0.5 Å Q scenario remains inaccurate (0.0004864 s^-1). Both widths retained; 8/8 rounding corners favor Q relative to C but do not identify the width. No width fitted to D. No molecular mechanism is certified by this one endpoint.

## Reproducibility
Run `python benchmark_v3.py` after installing requirements. `fair_results/` holds all predictions, metrics, all sensitivity cases, exact parameter records for DNA, numerical checks, test log, and figure. `python -m unittest discover -s tests -v` checks all 23 tests including independent quadrature, matched calibration reconstructions, occupancy normalization and LOTO target mutation. Tests executed locally; remote CI not run. Earlier V1/V2 script outputs remain included. Data provenance: data/sources.md.

Original DNA exact supplemental numeric data remain unavailable, and ribosome endpoints are rounded/graphical. No claim of statistical significance or universal predictive advantage. The 2017 SLO data are a separate observable on a protein catalyst, not new measurements of microtubules.
