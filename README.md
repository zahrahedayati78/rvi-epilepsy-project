# RVI Epilepsy Project

This project investigates cortical thickness deviations in **temporal lobe epilepsy (TLE)** and **genetic generalized epilepsy (GGE)** and their spatial correspondence with psychiatric reference patterns from ENIGMA.

The analysis combines **CovBat harmonization**, **generalized additive models (GAMs)** fitted to healthy controls, and the **Regional Vulnerability Index (RVI)**. It examines regional deviations, case–control differences, age groups, and sex × diagnosis interactions.

## Notebooks and scripts

All analysis files are located in `notebooks/`.

| File | Description |
| --- | --- |
| `02_covbat_cortical .R` | Data quality control and CovBat harmonization, accounting for age, sex, ICV, and diagnostic subtype. |
| `01_GAM_statistics_after_covbat.ipynb` | Main statistical workflow: normative GAMs, individual deviations, RVI, regional comparisons, subgroup analyses, and repeated-split validation. |
| `02_GAM_figures_short.ipynb` | Generates cortical maps, RVI raincloud plots, colorbars, and interaction plots from saved statistical results. |
| `RVI_GAM_TLE_70_30_checked.ipynb` and `RVI_GAM_GGE_70_30_checked.ipynb` | Earlier cohort-specific GAM analyses, retained for reference. |
| `RVI-TLE.ipynb` and `RVI-IGG.ipynb` | Earlier analyses using linear age adjustment and RVI. |

The current workflow follows **CovBat → statistical analysis → visualization**.

## Resources

- [ENIGMA Toolbox](https://enigma-toolbox.readthedocs.io/) — psychiatric reference maps and cortical mapping utilities.
- [CovBat](https://github.com/andy1764/CovBat_Harmonization) — harmonization of site-related mean, variance, and covariance effects.
- [pyGAM](https://pygam.readthedocs.io/) — generalized additive modelling.
- [BrainSpace](https://brainspace.readthedocs.io/) — cortical surface visualization.

## Data availability

Participant-level data and the cortical surface meshes required for visualization are not included in this repository.
