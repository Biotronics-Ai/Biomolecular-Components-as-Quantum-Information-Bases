# Biomolecular Components as Quantum Information Bases — reproducibility package

## Citation

If you use this framework, its source code, datasets, or computational results in research that leads to a publication, please cite the original work using the following reference:

[Biological Components as Quantum Information Bases](https://doi.org/10.5281/zenodo.25232741)

```bibtex
@misc{kavrik_2026_25232741,
  author       = {KAVRIK, Onur},
  title        = {Biomolecular Components as Quantum Information Bases},
  month        = oct,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {rg/10.5281/zenodo.25543172},
  url          = {https://doi.org/10.5281/zenodo.25543172},
}
```

V8 companion code for the working revision of the manuscript (QST-106869). This repository reproduces the original three illustrative reduced models and adds **retrospective external-data benchmarking** against reported fluorescence and kinetic measurements. It is a research prototype, not a validated atomistic simulation platform.

## Repository organization and results archive

The published repository consolidates numerical outputs, historical results reports and execution/test logs in a single `results/` directory. The final V8 interpretation remains in the root `RESULTS.md`; the earlier version reports are preserved as `results/RESULTS_V1.md` through `results/RESULTS_V7.md`. Version-specific subdirectories are retained rather than merging their individual CSV/JSON files, because they contain different model configurations, calibration budgets, observables and numerical protocols. Preserving these distinctions prevents overwriting identically named files, permits the results of each refinement to be audited independently, and retains both favorable and unfavorable comparisons.

| Archived path                        | Contents and purpose                                                                                                                                                                                                                                                                                                                               |
| ------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `results/` (original V1 outputs)   | Initial empirical predictions, metrics, parameters, deterministic sensitivities, and calculated kinetic readouts.                                                                                                                                                                                                                                  |
| `results/precision_results/` (V2)  | Numerical and physical-model refinements: square/Eckart transmission, matched quantum–classical differentials, independent numerical Schrödinger checks, sensitivity and ribosomal barrier-width profiles, inventory metrics and the precision-validation figure.                                                                                |
| `results/fair_results/` (V3)       | Equally calibrated quantum and classical predictions: SLO KIE and absolute-rate transfer, temperature holdouts, DNA and ribosomal comparisons, paired input sensitivity, overlap quadrature checks and comparison metrics. The term 'fair' denotes the specified matched calibration budgets, not superiority over every possible classical model. |
| `results/gated_results/` (V4)      | Conformationally gated DNA mismatch exchange: context-transfer predictions, matched activated and quantum models, local-isotope and viscosity scenarios, paired uncertainty corners and gated-validation figures. Retained separately to distinguish the gated kinetic architecture from the earlier single-barrier models.                        |
| `results/comparison_results/` (V5) | Consolidated prediction-level audit across prior reduced benchmarks: paired errors, coverage inventory, summary metrics, empirical/effective controls not representing quantum–classical pairs, correlated derived-readout comparisons, and diagnostic/accuracy figures. This is a comparison audit rather than a new experimental dataset.       |
| `results/v6_results/` (V6)         | Extended physical descriptions and condition-transfer predictions, convergence, ablations, sensitivity, equivalence diagnostics and all-protocol comparisons.                                                                                                                                                                                      |
| `results/v7_results/` (V7)         | Historical mechanism refinements, calibration folds, condition-level predictions, alternative scenarios and paired summaries, including unsuccessful transfer exercises.                                                                                                                                                                           |
| `results/v8_results/` (V8)         | Final combined predictions and paired mean-error summary, targeted V7-to-V8 refinements, identified-set profiles and the final comparison figures.                                                                                                                                                                                                 |
| Consolidated log in `results/`     | Historical execution and test evidence retained together for auditing; the log is not additional measured data.                                                                                                                                                                                                                                    |

The `data/` directory retains the source observations, parameters and provenance used by the scripts. The root `figures/` directory contains the original reduced-model illustration, while version-specific validation figures remain alongside their corresponding archived results. Retaining publication-ready PDF plots and raster previews enables inspection without rerunning the calculations; the underlying numerical files and scripts remain the authoritative reproducibility record.

### Archive paths versus reproduction paths

The archive layout above organizes committed outputs. The existing scripts still use their original working directories at the repository root (for example, `fair_results/`, `precision_results/`, `gated_results/`, `comparison_results/`, and `v6_results/`–`v8_results/`). Some scripts and tests read earlier outputs from those paths, and historical CSV source-path columns may also use the original layout. To reproduce the calculations without changing the original code, use the commands below: restore any archived directories needed for the initial test suite as local working copies, then run the scripts in order. Generated outputs can be archived under the corresponding `results/` subdirectories after verification. Do not flatten different versions into a single collection of identically named CSVs.

If the GitHub Actions workflow is used with the consolidated archive layout, add the same working-copy restoration command before its first test step, or run the complete reproduction sequence before testing. The existing workflow and scripts have not been rewritten for the archive layout.

## Quick start

Tested locally with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 (see `results/environment.json`). Linux/macOS/Windows, CPU only; no external downloads of data at runtime and no API credentials required.

```bash
python -m venv .venv
# Linux/macOS:
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
# Restore historical output directories as local working copies (without overwriting existing directories).
python -c "from pathlib import Path; from shutil import copytree; names=('precision_results','fair_results','gated_results','comparison_results','v6_results','v7_results','v8_results'); [copytree(Path('results')/n, Path(n)) for n in names if (Path('results')/n).is_dir() and not Path(n).exists()]"
python -m unittest discover -s tests -v
python reproduce_models.py
python validate.py
python optimize.py
python benchmark_v3.py
python dna_gated.py
python comparison_audit.py
python benchmark_v6.py
python diagnostics_v6.py
python benchmark_v7.py
python benchmark_v8.py
python -m unittest discover -s tests -v
```

Archived CSVs, figures and a consolidated historical execution/test log are included under results/. `python validate.py --output another_directory` generates a separate run. GitHub Actions workflow is included but was not executed remotely. The tests check physical bounds, calibration reconstruction, endpoint identities and target leakage (perturbing target observations must not change the corresponding predictions). No randomized sampling is used. V5 adds eight audit tests for complete condition coverage, paired wins/ties, population equivalence, meaningful comparator labels and unclipped errors (39 V1–V5 checks; 53 with V6; 64 with V7; 73 total with V8).

## V8 identifiability-aware final comparison

Run python benchmark_v8.py after V7. Three unsuccessful V7 transfer exercises are revisited without an increased observation budget: H-rich-only DNA population is sign-gated when an unresolved internal distribution permits opposite shifts; one-anchor optical transfer profiles the full saturation-scale range and uses a log-minimax midpoint. The optical source is corrected to v2 and two-anchor controls are refreshed against the exact source means. New raw source tables explicitly distinguish Trp:protein ratios from simulated modification fractions. The historical V7 losses, original source units and code are retained; do not use the old mislabeled concentration or direct fraction-to-dose mapping as a physical input. The final summary compares six lower-Q-mean-error protocols and nine ties, with separate empirical controls retained. This is retrospective, not proof of universal quantum superiority. See RESULTS.md, results/RESULTS_V7.md, results/v8_results/ and data/sources.md.

## V7 mechanism refinements (historical)

Run `python benchmark_v7.py` after the V6 benchmark. It reads the V6 converged channel predictions, adds nested two-subensemble PCET/activated comparisons, weighted DM LOTO, a new NMR-informed DNA branch scenario and calibrated waiting-time equivalence, equilibrium-fractionated PTC inventory, added-Trp optical transfer from a 2026 preprint, radiative/nonradiative saturation equivalence, and weighted RNA instrument control. All target predictions, folds, alternative scenarios and paired summaries are in `results/v7_results/`; see `RESULTS.md` and source provenance for interpretation. No new atomistic molecular calculation or experiment is claimed. The optical paper is a preprint and its prior numerical theory is imported, not reproduced. Both 280-nm calibration protocols are explicitly distinguished.

## V6 physical extensions

Run benchmark_v6.py then diagnostics_v6.py (CPU, optional OPENBLAS_NUM_THREADS=1). This extends rather than overwrites V1–V5. results/RESULTS_V6.md provides the preceding results. Full condition-level predictions including failures, all primary summaries and figures, PCET convergence, sensitivity corners, gap ablation, optical wave equivalence and dimensionless migration outputs appear in results/v6_results/. New source tables in data/ have exact published numbers or explicit computational-input provenance in sources.md.

- physical_v6.py: mass-resolved harmonic PCET, thermodynamic DNA network, multi-isotope partition correction with serial gate, coupled-mode enumeration, integrated optical density matrix and matching hopping.
- benchmark_v6.py: fixed/nested SLO variant and double-mutant transfer, DNA H-only and gated tests, PTC H-only and endpoint-conditioned inventory, illustrative optical yield, RNA instrument response.
- diagnostics_v6.py: all-protocol comparison, 44 deterministic SLO KIE corners and strict classical ablation.
- ROADMAP.md is the development plan, not a completed atomistic calculation. V6_COVERAGE.md lists implemented and unfinished work.

The strongest new result is SLO nested D-rate transfer; not all models improve. DNA gated and optical differences are negligible, RNA ties, PTC has a better empirical inventory control. Complete negative results are retained.

## V5 consolidated empirical accuracy

Run `python comparison_audit.py` after the earlier scripts. Outputs in `results/comparison_results/` include all final paired predictions with source, units, status and APE, summary metrics, a coverage inventory and effective controls, and three vector/raster figures including correlated-readout diagnostics. See `results/RESULTS_V5.md` for the preceding audit. Explicit gated activated comparison applies only to DNA; SLO/ribosome have non-gated activated references. The optical branching equality and non-quantum transport/inventory controls are shown separately. No model is refitted to its held-out observation; no cross-domain pooled score is claimed.

## V4 conformationally gated DNA transfer

Run `python dna_gated.py` (optional `--output PATH`) for both directions of retrospective sequence-context transfer, a local isotope-ratio sensitivity grid, same-topology activated and mass-only comparators, apparent forward waiting-time control, and paired uncertainty corners. See `results/gated_results/` and `results/RESULTS_V4.md`. The intrinsic ratio of 10.15 is an externally motivated theoretical scenario rather than a hairpin measurement. The new model improves over the single-barrier activated reference but ties the one-site gated activated model; the apparent waiting-time control also remains competitive. No claim of unique quantum superiority.

## V3 equally calibrated comparisons

Run `python benchmark_v3.py` (optional `--output PATH`) for 2014-to-2017 cross-publication isotope prediction, absolute transfer, leave-one-temperature-out, paired sensitivity, and matched DNA/ribosome references. `results/fair_results/` contains all outputs; see `results/RESULTS_V3.md` for the main comparison and qualifications. The reduced rigid-overlap quantum model is algebraically identical to an empirical constant ratio. A separately fitted activated reference receives the same calibration data; a two-parameter empirical Arrhenius comparator is included in LOTO. Both favorable and unfavorable outcomes are retained. The original three biomolecular domains remain and the SLO case adds a distinct protein-catalytic observable.

## V2 refined calculations

Run `python optimize.py` (optional `--output PATH`) for exact square/Eckart scattering, asymmetry and detailed-balance coupling, common scale/curvature transfer, optical emission-moment sensitivity, an additional external quenching benchmark, independent numerical Schrödinger checks, and matched quantum–classical differentials. The results are under `results/precision_results/` and summarized in `results/RESULTS_V2.md`; see `results/RESULTS_V1.md` for the original calculations. V2 compares all specified candidates and retains negative results. Model refinement is retrospective; this is not independent prospective validation.

## V1 inputs and outputs

| File                                    | Purpose                                                                          |
| --------------------------------------- | -------------------------------------------------------------------------------- |
| data/optical.csv                        | Published quantum yields (Table 1)                                               |
| data/dna.csv                            | NMR exchange rate and population observations, including labeled graph estimates |
| data/ribosome.csv                       | Rounded endpoint rates and approximate graphical mixed-solvent rates             |
| data/sources.md                         | DOI, source locations, conditions, extraction method, limitations                |
| reproduce_models.py                     | Original illustrative models and their computed figure                           |
| validate.py                             | Condition-specific calibration, prediction, controls, sensitivity, plots         |
| results/predictions.csv                 | All target-level estimates, errors, roles and units                              |
| results/metrics.csv                     | Within-domain held-out errors; no cross-domain pooled statistic                  |
| results/parameters.json                 | Fitted effective parameters and context                                          |
| results/dna_kinetic_readouts.csv        | Calculated two-state readouts (not independently tested)                         |
| results/sensitivity.csv                 | Deterministic input/tolerance sweeps (not confidence intervals)                  |
| results/empirical_validation.pdf        | Publication-ready vector plot                                                    |
| results/empirical_validation.png        | Raster preview                                                                   |
| Consolidated historical log in results/ | Recorded local executions and automated test outputs from the development stages |
| RESULTS.md                              | Numerical interpretation and validation limitations                              |

## Experimental benchmarks

- **Proteome:** calibrate an effective collective radiative gain from 280 nm fluorescence yields; predict 295 nm MT yield using the measured TuD yield and compare to no change and an ideal twofold bright gain. Same-study excitation wavelengths are not independent biological samples. Quantum yield alone cannot distinguish radiative from nonradiative changes.
- **Genome:** fit the same thermal-WKB model as the manuscript, with an effective height and width from CGC exchange measurements; freeze the width and infer GGC height from the H-rich input alone. Predict the held-out GGC D2O exchange rate. Compare against an isotope-invariant control, a mass-only prefactor control and an empirical shared isotope ratio. Compare fixed-free-energy population transfer separately. The reaction coordinate after this calibration is effective, not physically determined. Viscosity, zero-point energies, site isotope occupancy and multistate dynamics remain confounders.
- **Ribosome:** condition each previously specified WKB width (0.5 and 0.8 Å) on the rounded H2O rate, then predict the withheld D2O rate. Separately, compare equal-contribution proton inventory curves calibrated only on the two rounded endpoints with three interior graph-read points. Proton inventory is an established kinetic model, not a new tunnelling witness. The D2O endpoint is a test for WKB and calibration only for the independent inventory exercise.

The controls are deliberately specified limited effective references; they are not all physically possible classical models. All data are from external publications; calibration and test labels are condition-wise and retrospective, not prospective or cross-laboratory validation. The exact supplement/raw numeric data were not available for every observation; see provenance.

## GitHub release checklist

1. Verify all values against the cited publications and replace graph estimates with exact supplementary values when available; regenerate results.
2. Verify and approve the model/provenance/AI assistance disclosures. Choose a license for your own code (not selected on your behalf); third-party measurement facts remain attributable to the papers.
3. Upload these files to a public repository, commit/tag an immutable release (e.g. v8.0), and optionally archive it with a DOI. Verify the URL and tests on GitHub.
4. Use the actual immutable release link or DOI in the manuscript's Data and code availability statement. Do not publish a placeholder URL or claim new empirical measurements.
5. Keep the original illustrative results separate from empirical benchmarks; disclose the negative outcomes and do not call the molecular mechanism fully validated.

No new experimental measurements were collected and no synthetic values are presented as experimental data.
