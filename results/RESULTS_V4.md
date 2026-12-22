# V4 — DNA conformationally gated proton-transfer refinement

All V1–V3 calculations and results are retained. This extension changes only the DNA empirical benchmark. The two directions of transfer are separate retrospective conditional fits, not independent prospective experiments. GGC and CGC pure-D rate and population are withheld in the respective fold. All H-rich rates and graphical population estimates are approximate; exact reported D rates have reported plus/minus scales.

## Central comparison (298.15 K, one contribution, pure-solvent viscosity proxy)

| Withheld observable | Reported rate (s^-1) | Single-barrier activated | Gated Q overlap | Gated activated | Apparent wait transfer |
|---|---:|---:|---:|---:|---:|
| GGC D2O | 1657 ± 189 | 2077.78 (25.39%) | 1485.69 (10.34%) | 1485.69 (10.34%) | 1499.20 (9.52%) |
| CGC D2O | 909 ± 142 | 724.89 (20.25%) | 1008.61 (10.96%) | 1008.61 (10.96%) | 1000.75 (10.09%) |
| Descriptive mean relative error | — | 22.82% | 10.65% | 10.65% | 9.81% |

The single-barrier Eckart values are 2085.45 (25.86%) for GGC (V3), and 718.53 (20.95%) for the newly evaluated reverse CGC fold. The gated scenario reduces GGC error by 59.3% relative to the single-barrier activated baseline. Both central gated predictions lie within the corresponding reported plus/minus scales. The GGC population prediction 0.11294% and CGC 0.14876% arise from shared thermodynamics, compared with graph reads ~0.105% and ~0.160%, respectively.

The new first-passage model separates a context-specific conformational preparation time from an intrinsic isotope-dependent local waiting time. The fixed intrinsic D/H waiting ratio 10.15 is motivated by Slocombe et al. 2023's theoretical compressed G–T configuration, not directly measured or validated in these NMR hairpins. In particular the source found compression was facilitated by polymerase; the ratio is a scenario, not an independently established transferable parameter. The two fitted times in the calibration context and the target gate time use the same rate/population inputs in both gated models. The static mixture is weighted by ground-state occupancy. The effective forward rate p*k_ex is a two-state proxy; it does not resolve the multistate spectrum, reversible recrossing or physical microscopic times. The viscosity proxy is pure-solvent, not buffer or molecular friction.

**Interpretation:** quantum-informed gating improves on the previous single-barrier model, not on all classical descriptions. At one temperature and one site, the activated comparator with the same intrinsic endpoint factors is mathematically identical. For two sites the primary GGC errors are 10.12% Q and 10.06% C (reverse 10.71% and 10.65%). The empirical apparent-wait control is at least as accurate centrally. The mass-only gated scenario cannot fit the central rates with nonnegative waiting times. The fixed ratio=4 scenario is also infeasible for the 1-site viscosity case; larger ratios give similar results. No ratio/site count was optimized against the withheld target. All infeasible cases are included.

Paired sensitivity: the primary gated model improves on the single-barrier classical model at 82/128 GGC and 74/128 CGC corners, not all corners. These deterministic counts vary approximate input read tolerances and reported rate uncertainty scales; not independent trials, probabilities or confidence intervals. The experimental conditions do not uniquely identify the nuclear quantum origin of the rate.

## Reproduction

`python dna_gated.py` generates `gated_results/` including predictions and parameters, all ratio/site/viscosity combinations, infeasible cases, paired corners, JSON summary and vector/raster figure. The complete suite remains runnable locally; see tests. V3 protein and ribosome outcomes are unchanged: see RESULTS_V3.md. No new measurements were collected.
