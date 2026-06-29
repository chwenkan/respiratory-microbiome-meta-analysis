# Respiratory microbiome meta-analysis

This repository contains the analysis code used for the manuscript:

**A large-scale meta-analysis of the respiratory microbiome reveals site-specific signatures of health and disease**

## Overview

This study curated and uniformly analysed 67,759 respiratory 16S rRNA sequencing samples from 329 projects, spanning 10 anatomical sites and 82 respiratory diseases. The repository includes code for metadata processing, differential abundance analysis, batch-effect assessment, cross-cohort marker selection using WeDiCS, machine-learning validation, and construction of the site-specific Respiratory Microbiome Health Index (sRMHI).
## Main figure scripts

| Figure | Script |
|---|---|
| Fig. 1 | `Figure1.R` |
| Fig. 2 | `Figure2.R` |
| Fig. 3 | `Figure3.R` |
| Fig. 4 | `Figure4.R` |
| Fig. 5 | `Figure5.R` |
| Fig. 6 | `Figure6.R` |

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
