# Mitochondrial OXPHOS Expression and Survival in Early-Stage ccRCC

Tests whether mitochondrial gene expression, scored at the pathway level,
identifies elevated mortality risk in early-stage (AJCC I-II) clear cell
renal cell carcinoma (ccRCC) independent of clinical staging, and whether
increasing model complexity improves discrimination at this sample size.

## Summary

Using TCGA-KIRC data (n = 528 total; n = 320, 56 events, early-stage
subset), a 1,108-gene mitochondrial panel (MitoCarta3.0) was scored at the
category and sub-pathway level and evaluated across a Cox, elastic net, and
DeepSurv model ladder under nested cross-validation. OXPHOS, the
pre-registered hypothesis, was not significant and was the least
consistently selected category under elastic net penalization. 
A Metabolism sub-pathway (Electron carriers) was the most consistently 
selected feature across folds, an exploratory finding. Increasing model 
or feature complexity did not improve discrimination.

## Repository structure

```

├── README.md
├── renv.lock                        # Locked package versions
├── kirc_survival_analysis.qmd       # Main analysis (sources the script below)
├── mito_kirc_data_preprocess.R      # Preprocessing: filtering, VST, MitoCarta3.0 panel

```

## Environment

Managed with [`renv`](https://rstudio.github.io/renv/).

```r
install.packages("renv")
renv::restore()
```

## Data access

Raw TCGA-KIRC RNA-seq and clinical data are not redistributed here. Obtain
the cohort from the [UCSC Xena data portal](https://xenabrowser.net/),
GDC TCGA-KIRC cohort (RNA-seq counts and phenotype/clinical matrix).

## Running the pipeline

Render or run `kirc_survival_analysis.qmd`; it sources
`mito_kirc_data_preprocess.R` directly, so no separate preprocessing step is
required.

```r
quarto::quarto_render("kirc_survival_analysis.qmd")
```