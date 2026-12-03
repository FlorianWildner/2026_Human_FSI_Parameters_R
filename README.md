# Human FSI intrinsic electrophysiology — analysis code

Analysis pipeline: intrinsic electrophysiological properties of
fast-spiking interneurons in human cortex, comparing cells identified
in situ by **DCF+** and **WFA+** labeling, with unsupervised
validation of the fast-spiking phenotype, anatomical PV/SST
characterization, cortical depth, and spontaneous synaptic input.

## Contents

| Path | Content |
|---|---|
| `FSIN_intrinsic.Rmd` | Full pipeline (this repository's main file) |
| `data/` | Input CSVs (not included, see *Data availability*) |
| `output/` | Generated figures and tables (created at runtime) |
| `WFA_IMRAIS.R` | Additional analysis of imaging data |

## Pipeline overview

The document runs top to bottom; each section depends on all previous ones.

0. **Setup, data load, QC** — cell inclusion criteria (RMP ≤ −50 mV,
   sag fit R² ≥ 0.7), recording-quality comparison (VC_Rs, RMP)
1. **Primary analysis: DCF+ vs WFA+** — patient metadata (Table 1),
   per-parameter linear mixed models (LMM, patient as random intercept)
   tested by likelihood-ratio test with Benjamini-Hochberg FDR correction;
   residual diagnostics; log-scale sensitivity checks; Kenward-Roger and
   patient-level permutation (5,000×) robustness checks; covariate-adjusted
   re-tests; exploratory analysis of clinical covariates (age, sex, area,
   pathology, recruiting site) with Cohen's f² effect sizes
2. **Dimensionality** — PCA (scree, Kaiser criterion, loadings)
3. **Unsupervised clustering** — hierarchical clustering (Manhattan /
   Ward D2), silhouette model selection (k = 2 primary), cluster
   validation (LOOCV assignment agreement, bootstrap Jaccard stability,
   per-cell stability, donor spread), cluster-vs-group association
   (chi-square, Fisher's exact), FSI-restricted sensitivity re-analysis
4. **UMAP embedding** — clusters and identification on the embedding,
   per-cell stability map, parameter gradients
5. **Donor metadata** on the embedding (patient, sex, site, area,
   pathology, age)
6. **Anatomy** — PV/SST costaining labels, UMAP overlays,
   PV+-restricted confirmatory analysis, cortical depth
7. **sEPSCs** — spontaneous synaptic events: primary (frequency),
   exploratory (amplitude, kinetics), PV+-restricted and
   cluster-based comparisons

## Requirements

- R ≥ 4.3
- Key packages: `tidyverse`, `lme4`, `lmerTest`, `emmeans`, `MuMIn`,
  `performance`, `cluster`, `dendextend`, `pheatmap`, `umap`, `scico`,
  `ggpubr`, `rstatix`, `gghalves`, `future.apply`, `janitor`,
  `FactoMineR`, `factoextra`, `e1071`
- The permutation test (section 1.3) is parallelized and takes
  ~10 minutes on a typical desktop.

## How to run

```sh
git clone <repo>
mkdir data   # place the input CSVs (see Data availability)
Rscript -e 'rmarkdown::render("analysis.Rmd")'
```

All figures and tables are written to `output/<YYMMDD>/`.

## Data availability

The raw per-cell electrophysiological and anatomical data **cannot be
shared publicly** because the ethics approval for this human tissue
dataset does not permit publication of single-cell-level data in a 
public repository.
Researchers interested in the data should contact the corresponding
author.

## Reproducibility notes

- All results are seeded where randomness is involved (UMAP, bootstrap,
  permutation, jitter positions).
- The document is designed to run **top to bottom in a fresh R session**

## Contact

Florian Wildner — florian.wildner@charite.de 
