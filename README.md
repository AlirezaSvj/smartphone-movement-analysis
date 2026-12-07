# Beyond Keystroke Metrics

Code for *Beyond Keystroke Metrics: Measuring Tool-Mediated Motor Rhythms From Smartphone Micro-Oscillations Using 3D Motion Capture* (Abbasgholi Savojbolaghi, Hoegn, Conte, Straulino, Craighero, & Sartori).

The paper presents a pipeline that extracts continuous kinematic descriptors of the smartphone itself during typing. Two retroreflective markers on the phone's corners are tracked with an optical motion-capture system (BTS SMART-D); from their 3D trajectories the pipeline derives a motion signal and a tilt signal and extracts dominant frequency, RMS amplitude and robust peak-to-peak range from each (six descriptors). The contribution is the pipeline; the pilot study (N = 36, Digital Natives vs. Digital Immigrants) is a proof-of-concept illustration.

Processed data and supplementary materials (S1 code, S2 figures, S3 tables): OSF, https://doi.org/10.17605/OSF.IO/9D4R5

## Repository structure

```
.
├── MATLAB/                                   # Motion-capture processing pipeline
│   ├── 1 - final_working_data_exteraction_linear.m   # Signal construction, QC, filtering, feature extraction (linear interpolation; used in the paper)
│   ├── 1b - working_data_exteraction_MAKIMA.m        # Same, makima interpolation (sensitivity check)
│   ├── 1c - working_data_exteraction_pchip.m         # Same, pchip interpolation (sensitivity check)
│   ├── 2 - analyze_gap_stats.m                       # Missing-data statistics per window and per file
│   └── 3 - aggregated.m                              # Adds range, CV and motion/tilt ratio descriptors to the participant-level summary
├── BM_BLMM_v3_0.R                            # Bayesian linear mixed models (brms)
├── withinSubject_analyses_empirical_v3_1.R   # PCA, LDA and LOSO Random Forest, empirical data
├── withinSubject_analyses_synth_v3_1.R       # Same analyses on the synthetic negative-control data
├── batch_check.R                             # Acquisition-batch (70 vs 100 Hz) robustness check
├── participant_level_check.R                # Participant-level test of the within-person classifier
├── archive/                                  # Superseded v3.0 scripts, kept for provenance
├── CHANGELOG.md
└── LICENSE
```

## MATLAB pipeline

Reading the proprietary `.tdf` files requires the BTS Bioengineering toolbox (`tdfReadData3D`), which cannot be redistributed. Everything after file parsing (signal construction, quality control, interpolation, filtering, Welch spectral estimation and feature extraction) is implemented in the scripts. Raw `.tdf` recordings are not public (Ethics Protocol 141-a, University of Padua).

## R analyses

| Script | Input files (from OSF `data/`) |
|---|---|
| `BM_BLMM_v3_0.R` | `final_extracted_data.csv` |
| `withinSubject_analyses_empirical_v3_1.R` | `dfa_aggregated_extended.csv`, `final_extracted_data.csv` |
| `withinSubject_analyses_synth_v3_1.R` | `synth_aggregated.csv`, `synth_trial_level.csv` |
| `batch_check.R` | `final_extracted_data.csv` |
| `participant_level_check.R` | `final_extracted_data.csv` |

Copy the CSV files into the repository folder, set it as the R working directory, and run the scripts in any order. Figures are written to `figures/`. All Random Forest analyses are seeded.

Required packages: `brms`, `lme4`, `psych`, `DescTools`, `MASS`, `caret`, `randomForest`, `dplyr`, `tidyr`, `ggplot2`, `MVN` (>= 6.0), `biotools`, `patchwork`. `brms` needs a working Stan toolchain. The Bayesian models take several hours; the other scripts take minutes.

Notes: participant ID is stored as `file` and typing condition as `environment` (G = Google Search, W = WhatsApp). Trial-level data are in raw units.

## Authors

- Alireza Abbasgholi Savojbolaghi: MATLAB pipeline, synthetic data generation, recovery metrics
- Aaron Hoegn: R statistical analyses

## License

GNU General Public License v3.0. See `LICENSE`.
