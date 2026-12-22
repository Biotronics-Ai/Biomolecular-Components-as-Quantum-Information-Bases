# Coverage and release limitations

| Roadmap area | V6 implementation | Unfinished physical validation |
|---|---|---|
| SLO PCET | Harmonic vibronic sum, mass-dependent overlaps, Gaussian gate, 11-variant nested transfer, activated and empirical controls | Structure-specific calculated electronic coupling, reorganization and gate distributions; absolute H kinetics from PCET rather than shared extrapolation |
| DNA | Literature PMF-based reversible three-state kinetics, isotope interpolation, PMF-informed serial gate, two calibration budgets | Exact supplement, hairpin-specific PES, D-PIMD, RPMD/instanton, full NMR model including CGC Hoogsteen |
| Optical yield | Eight-site density matrix, equal-budget incoherent hopping, coupled-amplitude check | Native geometry, preparation spectrum, bath and independently measured lifetime |
| Optical migration | Analytic uniform lattice MSD vs hopping, prior external quenching benchmark retained | Native diffusion and quencher-calibrated prediction; no paired empirical score for new MSD |
| PTC | Stable vibrational corrections, multiple sites, serial gate, coupled Hessian mixed isotope enumeration, two calibration budgets | QM/MM Hessians and isotope fractionation, dynamical rates, exact source points |
| RNA | Actual P5ab critical rates; handle-withheld instrument-response equivalence | Molecular RNA landscape and folding mechanism; no unique quantum folding score |
| Landauer / original illustrative cases | Original outputs and verification retained | Independent heat, work, conformational or microscopic observables to assign prediction error |
| Reproducibility | Scripts, predictions, provenance, figures, checks and GitHub workflow | Remote CI, public repository URL and author verification |

The most accurate earlier models remain in historical results. V6 does not improve every V5 predictor; the H-only DNA network has a different calibration budget, the double-mutant PCET model is outperformed by the rigid overlap/constant ratio, and scenario sensitivity does not comprise independent observations.
