# V5 — consolidated final predictive-accuracy audit

No model was refitted to its held-out target. The V4 models, raw outputs and negative cases remain unchanged. This audit recomputes the absolute percentage error (APE = 100 × |prediction/observation − 1|) and mean APE (MAPE) per homogeneous protocol. Positive C−Q error (percentage points) favors the indicated quantum model. Never convert error to 100−APE: errors may exceed 100%. No cross-domain pooled accuracy or pooled win count is appropriate because protocols and sensitivity scenarios reuse measurements. A numerical tie uses 1e−8 percentage points.

## Final matched predictions

| Observable / protocol | Q error (%) | C error (%) | Nominal result | Actual classical comparator |
|---|---:|---:|---|---|
| SLO cross-publication conditional, six temperatures | 10.66 | 29.98 | Q lower, 5 wins + 1 tie | activated, not gated |
| SLO cross-publication absolute, six temperatures | 25.03 | 40.79 | Q lower, 5 wins + 1 tie | activated, not gated |
| SLO within-2017 leave-one-temperature-out | 10.70 | 20.70 | Q lower on mean, 3 wins + 3 losses | activated, not gated |
| DNA GGC D exchange | 10.34 | 10.34 | tie | gated activated |
| DNA CGC D exchange | 10.96 | 10.96 | tie | gated activated |
| DNA GGC D excited-state population | 7.56 | 7.56 | tie (shared splitting) | gated activated |
| DNA CGC D excited-state population | 7.03 | 7.03 | tie (shared splitting) | gated activated |
| Ribosome 0.5 Å, fixed attempt prefactor | 99.31 | 700.00 | Q lower, poor absolute prediction | classical step, not gated |
| Ribosome 0.5 Å, mass-scaled prefactor | 99.51 | 465.83 | Q lower, poor absolute prediction | classical step, not gated |
| Ribosome 0.8 Å, fixed prefactor | 31.22 | 700.00 | Q lower | classical step, not gated |
| Ribosome 0.8 Å, mass-scaled prefactor | 7.19 | 465.83 | Q lower | classical step, not gated |
| MT 295 nm yield, equivalent classical branching | 22.78 | 22.78 | tie | effective classical branching, not gated; not a quantum witness |

The primary DNA case is n=1, solvent viscosity proxy, Kloc=10.15. All 48 gated rate scenario pairs: 8 infeasible (Kloc=4), 20 ties, 20 classical wins, **0 quantum wins**. The classical advantage is just about 0.043–0.063 percentage points, well below what the sparse graph-read data can establish robustly. Both kinetic architectures beat the earlier single-barrier transfer nominally in the primary fits. An apparent waiting-time control is also competitive. See RESULTS_V4.md. There is no unique quantum accuracy advantage in DNA.

SLO Q beats activated C at 5, 10, 15, 20 and 25 °C in both cross-publication protocols, ties at the 30 °C calibration temperature. LOTO Q wins at 5, 25 and 30 °C; activated C wins at 10, 15 and 20 °C. The empirical constant ratio exactly reproduces Q rigid; a separately fitted two-parameter empirical Arrhenius model has 13.27% LOTO MAPE. Thus Q vs activated superiority is not universal or evidence of unique quantum origin. All six finite-sampling Q variants and empirical alternatives remain in the target error CSV.

Ribosome ranks Q lower error in four assumptions on a single rounded experimental endpoint (not four independent observations). The 0.5 Å width is very inaccurate despite winning relative to the weak step reference. Width not fitted to D; 0.8 Å is a specified scenario, not an independently measured width. No gated SLO or ribosomal fit is identified by the existing calibration inputs. A gate plus intrinsic reaction wait cannot be separately extracted from one rate; a temperature-dependent gate needs independent constraints. We do not fabricate a gated classical prediction for these systems.

## Derived and shared readouts (not additional independent targets)

| Correlated observable | Q error (%) | C error (%) |
|---|---:|---:|
| SLO cross-publication KIE (both protocols) | 12.79 | 48.98 |
| SLO LOTO KIE | 10.87 | 20.77 |
| SLO shared absolute H rate | 16.76 | 16.76 |
| DNA GGC apparent forward rate | 3.56 | 3.56 |
| DNA GGC apparent reverse rate | 10.35 | 10.35 |
| DNA CGC apparent forward rate | 3.16 | 3.16 |
| DNA CGC apparent reverse rate | 10.97 | 10.97 |

The reported SLO KIE values are rounded ratios of the same H and D measurements; H-rate input in conditional/LOTO predictions is not scored. DNA apparent forward and reverse rate observations and predictions are calculated as p*k_ex and (1-p)*k_ex from the same approximate population and exchange observables. These comparisons are shown separately and not used to enlarge the sample size.

## Effective controls and models without independent empirical targets

- Optical yield: radiative gain predicts 18.0489% at 295 nm vs observed 14.7%. Same 280 nm calibration and spectral factor, equivalent classical nonradiative branching produces exactly the same result. The no-change comparator (not separately calibrated) gives 25.85% error; it is not the fair same-calibration branching model.
- MT static quenching: local transport invariance gives 10.42% vs free-tubulin 65.45%. Both are effective readouts and not quantum/classical paired dynamics.
- Ribosome proton inventory: all five effective classical inventory curves and all three interior observations retained. With the nominal graphical reading, m=3 minimizes MAE (0.00536 in normalized fraction); with alternate reading m=4 minimizes MAE (0.00578). No explicit Q model for this observable.
- Original illustrative optical, DNA, ribosomal and Landauer-bound models, all numerical verification (e.g. quadrature/Schrödinger checks), calibration reconstructions, deterministic uncertainty corners and sensitivity outputs remain in their original files. They do not supply additional independent empirical observations; no predictive accuracy assigned to them.

## Reproduce

Run the V1–V4 scripts as before, then:

```bash
python comparison_audit.py
python -m unittest discover -s tests -v
```

`comparison_results/` contains the complete condition-level paired predictions and their observed values, source file, status, model labels, errors and winners (`paired_target_errors.csv`), group metrics (`comparison_summary.csv`), where comparisons are and are not possible (`coverage.csv`), effective control predictions, summary counts, and three publication-ready vector/raster figures including derived-readout diagnostics. The original V4 source prediction files remain authoritative and complete. The optical branching alternative is evaluated explicitly here from the same existing gain calibration and spectral correction, not from new measurements. No gated comparator is mislabelled outside the DNA benchmark. See RESULTS_V1.md through RESULTS_V4.md for the earlier numerical results and uncertainty analyses.
