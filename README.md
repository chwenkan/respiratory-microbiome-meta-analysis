# Respiratory microbiome meta-analysis

This repository contains the analysis code used for the manuscript:

**A large-scale meta-analysis of the respiratory microbiome reveals site-specific signatures of health and disease**

## Overview

This study curated and uniformly analysed 67,759 respiratory 16S rRNA sequencing samples from 329 projects, spanning 10 anatomical sites and 82 respiratory diseases. The repository includes code for metadata processing, differential abundance analysis, batch-effect assessment, cross-cohort marker selection using WeDiCS, machine-learning validation, and construction of the site-specific Respiratory Microbiome Health Index (sRMHI).
## Main figure scripts

| Figure | Script |
|---|---|
| Fig. 1 | `Fig1_data_summary.R` |
| Fig. 2 | `Fig2_site_specific_microbiome.R` |
| Fig. 3 | `Fig3_project_effects_and_reproducibility.R` |
| Fig. 4 | `Fig4_wedics_marker_selection.R` |
| Fig. 5 | `Fig5_shared_sputum_dysbiosis.R` |
| Fig. 6 | `Fig6_srmhi_validation.R` |

## Software requirements

The analyses were performed using R v4.4.2. Major R packages include:

- `phyloseq`
- `vegan`
- `ANCOMBC`
- `ALDEx2`
- `GUniFrac`
- `DESeq2`
- `MMUPHin`
- `randomForest`
- `pROC`
- `glmnet`
- `ggplot2`
- `ComplexHeatmap`
- `tidyverse`
