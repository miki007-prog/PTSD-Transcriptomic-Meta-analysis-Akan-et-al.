# PTSD Peripheral-Blood Transcriptomics Meta-Analysis

R code and input data for a nine-cohort meta-analysis of peripheral-blood gene expression in post-traumatic stress disorder (PTSD).

## Files

- `scripts/preprocessing/`: nine cohort preprocessing scripts (five RNA-seq, four microarray).
- `scripts/meta_analysis.R`: gene-level meta-analyses A, B and F.
- `scripts/sensitivity/`: statistical checks, pathway analysis and helper functions.
- `data/counts/`: five RNA-seq count matrices.
- `data/reference/`: NCBI gene annotation and gene-name reference.
- `tests/check_setup.R`: checks files and R syntax without running the analyses.

## Run the analysis

From the repository root, with the R packages listed below installed:

```sh
# Check inputs and scripts
Rscript tests/check_setup.R

# Preprocess the nine cohorts
Rscript scripts/preprocessing/GSE109409.R
Rscript scripts/preprocessing/GSE164877.R
Rscript scripts/preprocessing/GSE199841.R
Rscript scripts/preprocessing/GSE217320.R
Rscript scripts/preprocessing/GSE64814_RNAseq.R
Rscript scripts/preprocessing/GSE64814_microarray.R
Rscript scripts/preprocessing/GSE67663.R
Rscript scripts/preprocessing/GSE81761.R
Rscript scripts/preprocessing/GSE97356.R

# Meta-analysis
Rscript scripts/meta_analysis.R

# Statistical audit and pathway analysis
Rscript scripts/sensitivity/stage1_statistical_audit.R
Rscript scripts/sensitivity/stage2_ranked_pathways.R
```

Preprocessing produces cohort models in `models/`; the subsequent steps write to `meta_analysis/` and `results/`. Stage 2 requires Stage 1 results. Additional GEO inputs and MSigDB gene sets are downloaded by the scripts. Generated outputs are not included.

## Data

The RNA-seq counts come from public GEO studies: [GSE109409](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109409), [GSE164877](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164877), [GSE217320](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217320), [GSE64813](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64813) and [GSE97356](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97356). The `GSE64814_RNAseq.R` script uses the GSE64813 count matrix.

NCBI produced these counts using its [RNA-seq count pipeline](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html); they may differ from counts reported in the original studies. The files in `data/reference/` preserve the NCBI annotation and Gene reference used in the analysis; newer reference downloads may differ.

The count matrices contain public GEO sample IDs that can be linked to study records. The MIT license applies to the original R code only; NCBI/GEO data remain subject to their original terms.

## R packages

**Bioconductor:** GEOquery, limma, edgeR, oligo, affy, fgsea, BiocParallel.

**CRAN:** R.utils, dplyr, stringi, stringr, data.table, metafor, digest.

Package versions are not fixed in this repository.
