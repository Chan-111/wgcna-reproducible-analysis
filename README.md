# Reproducible WGCNA analysis

This repository contains the R scripts used for weighted gene co-expression network analysis and module-preservation analysis.

## Files

- `WGCNA_analysis.R`: signed WGCNA network construction, module detection, module–trait correlations, GS–MM analysis, and result export.
- `module_preservation.R`: reproducibility check by randomly splitting 54 samples into two groups of 27 and calculating module-preservation statistics.

## Software and packages

Record the exact software versions before analysis. The original scripts require:

- R (record `R.version.string`)
- WGCNA (record `packageVersion("WGCNA")`)
- tidyverse (used by `WGCNA_analysis.R`)
- BiocManager (used for installation)

The analysis environment did not include `Rscript` when this package was prepared, so the exact installed package versions could not be recovered from the supplied files. After installing R and WGCNA, run:

```r
cat(R.version.string, "\n")
cat("WGCNA ", as.character(packageVersion("WGCNA")), "\n")
cat("tidyverse ", as.character(packageVersion("tidyverse")), "\n")
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
```

## Main analysis parameters

`WGCNA_analysis.R` uses:

- signed network and signed TOM (`networkType = "signed"`, `TOMType = "signed"`)
- candidate soft-thresholding powers 1–20
- selected soft-thresholding power: 16
- minimum module size: 20 genes
- module merging cut height: 0.25
- dynamic-tree depth split: `deepSplit = 2`
- numeric module labels: enabled
- PAM stage does not respect the dendrogram: `pamRespectsDendro = FALSE`
- sample clustering: average linkage, cut-height reference 15
- low-variability filter: gene standard deviation > 0.5
- module–trait correlations: Pearson correlation with pairwise complete observations (`use = "p"`)

`module_preservation.R` uses:

- deterministic random seed: 12345
- random split: 27 vs 27 samples
- signed network
- 200 permutations
- preservation thresholds: strong >10, moderate >2 and ≤10, weak/no preservation ≤2

## Input files

Place the required input files in the working directory before running:

- `expression_matrix.txt` for `WGCNA_analysis.R` (genes in rows, samples in columns)
- `fpkm_filtered.csv` and `module_colors.csv` for `module_preservation.R`

The scripts currently contain placeholders for sample metadata (`Accession`, `Stage`, and `allSamples`). Define these objects from the study metadata before execution.

## Reproducibility notes

Run each script from its project directory and preserve the generated PDFs, CSV/TXT files, RData objects, and `sessionInfo.txt`. For a fully reproducible release, commit the input-data schema (or de-identified input data), exact package versions, and the final selected parameters together with these scripts.
