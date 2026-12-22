# V6 — physical refinements and comparative predictive errors

All V1–V5 code, raw outputs and previous figures remain available. V6 adds new reduced calculations and published SLO/RNA observations, not newly collected experiments or atomistic QM/MM simulations. Errors are APE/MAPE; lower is better. No pooling across unrelated or reused measurements.

| Protocol | N | Q MAPE (%) | Classical MAPE (%) | Effective MAPE (%) | Q/C/tie counts |
|---|---:|---:|---:|---:|---:|
| DM conditional | 6 | 15.3244 | 29.9769 | 10.66 | 5/0/1 |
| DM absolute | 6 | 29.5856 | 40.7852 | 25.03 | 5/0/1 |
| SLO variants KIE | 11 | 17.5586 | 17.1684 | 32.03 | 2/9/0 |
| SLO variants conditional D | 11 | 22.7146 | 22.0202 | 22.34 | 2/9/0 |
| SLO variants absolute D | 11 | 32.4110 | 31.7267 | 29.94 | 3/8/0 |
| SLO nested KIE | 11 | 16.6160 | 17.1684 | 17.51 | 8/3/0 |
| SLO nested conditional D | 11 | 15.1984 | 22.0202 | 17.17 | 8/3/0 |
| SLO nested absolute D | 11 | 23.7478 | 31.7267 | 26.93 | 7/4/0 |
| DNA exchange | 2 | 93.1708 | 185.9776 | — | 2/0/0 |
| DNA population | 2 | 21.8177 | 10.2679 | 10.27 | 0/2/0 |
| DNA gated exchange | 2 | 10.6446 | 10.6486 | — | 2/0/0 |
| DNA gated population | 2 | 7.2926 | 7.2926 | — | 0/0/2 |
| PTC interior inventory | 3 | 24.7569 | 125.4998 | — | 3/0/0 |
| PTC endpoint | 1 | 64.2829 | 483.4105 | — | 1/0/0 |
| PTC coupled inventory | 3 | 2.6711 | 2.8317 | 2.20 | 3/0/0 |
| Optical yield | 1 | 22.8437 | 22.8442 | — | 1/0/0 |
| RNA P5ab rate | 4 | 15.0835 | 15.0835 | 15.08 | 0/0/4 |
| RNA P5ab rate cutoff 0.1 s | 4 | 3.9678 | 3.9678 | 3.97 | 0/0/4 |

## Interpretation

- SLO double mutant: stiff 1600 cm^-1 scenario beats activated but loses to V5 rigid constant-ratio prediction. Gate frequency not measured.
- New eleven-variant temperature transfer: fixed 400 cm^-1 Q slightly loses to activated C. Nested Q selects gate from other ten variants by log-KIE error and uses low-temperature target anchor only; conditional D MAPE 15.20% vs 22.02% activated, 17.17% empirical; absolute D 23.75% vs 31.73%, 26.93%. 8/11 and 7/11 wins relative to activated. WT and L754A entries reused prior studies; 40 C D rates derived from H/KIE. Absolute H estimator shared. 26/44 deterministic KIE corners favor Q. Strict classical gap integral KIE=1 is same-surface ablation, not equally calibrated predictor.
- DNA three-state PMF H-only model improves exchange against same-budget C but both errors large; Q worsens population. PMF-informed serial gated transfer yields 10.6446% vs 10.6486%, only 0.0041 pp difference; shared populations. Not a meaningful experimental advantage, and distinct local-ratio scenarios not measured in these hairpins. V5 results remain.
- PTC H-only hypothetical harmonic model beats mass-only gated C for central targets; D endpoint error still 64.28%. H+D-calibrated coupled inventory 2.67% vs C 2.83% and empirical 2.20%. Interior targets approximate. No robust unique Q advantage.
- Optical eight-site illustrative model 22.8437% vs 22.8442%, only ~0.00049 pp difference. Wave equivalence and lattice MSD are diagnostics, not native molecular accuracy.
- RNA handle transfer Q/C equality after common instrument response calibration; not molecular folding validation.
- Earlier illustrative models and Landauer limits retained, without inventing empirical scores.

## Reproduce

Run python benchmark_v6.py, then python diagnostics_v6.py and python -m unittest discover -s tests -v. The local run passed 53 tests. All primary and alternate scenarios are in v6_results/predictions_v6.csv, config.json and summary_v6.csv; numerical convergence and deterministic sensitivity in the same directory. See data/sources.md and V6_COVERAGE.md. No universal quantum predictive advantage or quantum computational speedup is inferred.
