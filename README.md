
# methylatlas

[Open Methyl Atlas](https://bio215-rq2026.shinyapps.io/methyl-atlas/)

A site classifier for the [Predict DNA Methylation States
dataset](https://www.kaggle.com/competitions/predict-dna-methylation).
Version 1.0.0 uses a frozen 120-round gradient-boosted model. The target
is the supplied binary state of selected CpGs. A score cannot estimate a
person’s methylation fraction, age, disease status or response to an
intervention.

## Installation

This repository contains the R package source and four synthetic inputs.
The trained weights and source records are excluded. For a live prediction
without a local model, use the [Shiny application](https://bio215-rq2026.shinyapps.io/methyl-atlas/).

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("RUIQING6/methylatlas", upgrade = "never")
```

## Prediction with an authorised local model

Use an existing, authorised copy of `frozen.rds` from the coursework build.
The package checks the SHA-256 digest before reading the file. The reference
environment used R 4.5.0, xgboost 1.7.9.1 and stringi 1.8.7. The synthetic
examples illustrate the interface and have no ground-truth labels.

```r
library(methylatlas)
options(methylatlas.model_path = file.choose())  # Select frozen.rds
path <- system.file("extdata", "example.csv", package = "methylatlas")
sites <- read.csv(path, colClasses = "character", na.strings = character())
classify_sites(sites)
score_sites(sites)
```

Use one row per site with these four headers.

| Field | Allowed values |
|----|----|
| seq | 2,000 A/C/G/T characters in the source orientation, CG at positions 1,000 and 1,001. Lower case accepted. |
| Relation_to_UCSC_CpG_Island | Island, N_Shore, S_Shore, N_Shelf, S_Shelf |
| UCSC_RefGene_Group | Body, TSS200, TSS1500, 1stExon, `5'UTR` or `3'UTR`, separated by semicolons |
| Regulatory_Feature_Group | Gene_Associated, NonGene_Associated, Promoter_Associated or Unclassified, with optional suffix \_Cell_type_specific |

Blank or NA annotations are accepted and have predictive consequences.
Use the original annotation source. Unknown terms and invalid sequences
stop the batch. Optional unique Id values start with alphanumeric
characters or underscore and may contain internal dots or hyphens. Omit
Id to generate row numbers. Supplied labels and extra columns are
ignored.

## Locked evaluation

The primary classifier returns an integer vector in input order. The
score table includes Id, probability_methylated and predicted_class.
Class 1 begins at 0.55744773149490356, chosen by development out-of-fold
F1. Whole-chromosome development covered chromosomes 1–8. On 3,510
eligible sites on chromosomes 9 and 10, AUROC was 0.9916, trapezoidal
AUPRC 0.9862 (positive fraction 0.3829), accuracy 0.9581 and F1 0.9443.
The official test file has no reference labels. Transfer across new
samples and tissues remains unverified.

See [data and model terms](DATA_RIGHTS.md).
