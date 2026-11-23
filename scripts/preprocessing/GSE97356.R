# Preprocess the GSE97356 RNA-seq cohort.
# Compare current PTSD (n=81) with never-PTSD controls (n=201).
# Exclude past PTSD (n=42, in remission) to keep controls PTSD-naive.

if (!file.exists("scripts/preprocessing/GSE97356.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(limma)
library(edgeR)
library(GEOquery)
library(dplyr)

# Get file and prepare COUNT matrix

count_mtx <- read.table(file = 'data/counts/GSE97356_raw_counts_GRCh38.p13_NCBI.tsv', header = T, sep = '\t')
rownames(count_mtx) <- count_mtx$GeneID

GSE97356_file <- getGEO('GSE97356')
GSE97356_file <- GSE97356_file[[1]]


# Curate pheno data + create design matrix

GSE97356_pheno <- GSE97356_file@phenoData@data
GSE97356_pheno_curated <- GSE97356_pheno

# Exclude remitted PTSD cases before recoding.
past_samples <- rownames(GSE97356_pheno_curated)[GSE97356_pheno_curated$`ptsd:ch1` == 'Past']
GSE97356_pheno_curated <- GSE97356_pheno_curated[!rownames(GSE97356_pheno_curated) %in% past_samples, ]
count_mtx <- count_mtx[, !colnames(count_mtx) %in% past_samples]  # GeneID col is preserved

stopifnot(all(rownames(GSE97356_pheno_curated) %in% colnames(count_mtx)))  # alignment guard

# Recode Current as PTSD and Never as control.
GSE97356_pheno_curated$`ptsd:ch1` <- factor(
  ifelse(GSE97356_pheno_curated$`ptsd:ch1` == 'Current', 'PTSD', 'Control'),
  levels = c('Control', 'PTSD')
)

# Build the design matrix.
design <- model.matrix(~ GSE97356_pheno_curated$`ptsd:ch1`)
rownames(design) <- rownames(GSE97356_pheno_curated)


# Annotation file prep

columns <- c('GeneID', 'Symbol', 'chromosome', 'GeneType')
GeneInfo <- read.columns(file = 'data/reference/Human.GRCh38.p13.annot.tsv',
                         required.col = columns,
                         sep = '\t',
                         stringsAsFactors = F)


# Create DGEList

dge <- DGEList(counts = count_mtx, annotation.columns = 'GeneID')
keep <- filterByExpr(dge, design)
dge <- dge[keep, , keep.lib.sizes = F]

# Normalize count data.
dge <- calcNormFactors(dge)


# Differential expression

# Alignment check
all(rownames(dge$samples) == rownames(design))
v <- voom(dge, design, plot = T)

# Alignment check
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design)
fitE <- eBayes(fit)
GSE97356_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)


# Attach per-gene standard errors.
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- as.numeric(rownames(SE))
colnames(SE) <- c('SE', 'GeneID')

GSE97356_Top_table_no_covars <- inner_join(GSE97356_Top_table_no_covars, SE, by = 'GeneID')


# Annotate result genes.
GSE97356_Top_table_no_covars <- inner_join(GSE97356_Top_table_no_covars, GeneInfo, by = 'GeneID')
rownames(GSE97356_Top_table_no_covars) <- GSE97356_Top_table_no_covars$GeneID
colnames(GSE97356_Top_table_no_covars) <- c(colnames(GSE97356_Top_table_no_covars)[1:10], 'Gene Symbol', 'GeneType')

# Arrange result columns.
colnames(GSE97356_Top_table_no_covars) <- c('ID', colnames(GSE97356_Top_table_no_covars)[-1])
GSE97356_Top_table_no_covars <- GSE97356_Top_table_no_covars[, c(2:9, 1, 10, 11)]


# Save results
save(GSE97356_Top_table_no_covars, file = 'models/rnaseq_GSE97356_models.RData')


# EXPERIMENTAL: history covariate sensitivity (disabled)
# This block is intentionally inactive (if (FALSE)).
# It was exploratory and must not run as part of the production pipeline.
# Structural issue: with the three groups mapped to two predictors, coef=2 estimates
# Current vs Past (not Current vs Never), which is not the intended meta-analysis contrast.
# See session notes 2026-06-14 for full analysis.

if (FALSE) {

  # Create history covariate: any lifetime PTSD exposure (Past or Current) vs Never
  GSE97356_pheno_curated$history <- gsub(pattern = '.*: ', replacement = '', GSE97356_pheno_curated$characteristics_ch1)
  GSE97356_pheno_curated$history <- sapply(GSE97356_pheno_curated$history, function(element) {
    if (element == 'Past' | element == 'Current') return('history')
    else return('no_history')
  })
  GSE97356_pheno_curated$history <- factor(GSE97356_pheno_curated$history)

  new_design <- model.matrix(~ GSE97356_pheno_curated$`ptsd:ch1` + GSE97356_pheno_curated$history)
  rownames(new_design) <- rownames(GSE97356_pheno_curated)

  all(rownames(dge$samples) == rownames(new_design))
  v_exp <- voom(dge, new_design, plot = T)

  all(rownames(v_exp$targets) == rownames(v_exp$design))
  fit_exp <- lmFit(v_exp, new_design)
  fitE_exp <- eBayes(fit_exp)
  GSE97356_Top_table_history_covar <- limma::topTable(fit = fitE_exp, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)

  SE_exp <- sqrt(fitE_exp$s2.post) * fit_exp$stdev.unscaled
  SE_exp <- as.data.frame(SE_exp[, 2])
  SE_exp$GeneID <- as.numeric(rownames(SE_exp))
  colnames(SE_exp) <- c('SE', 'GeneID')

  GSE97356_Top_table_history_covar <- inner_join(GSE97356_Top_table_history_covar, SE_exp, by = 'GeneID')
  GSE97356_Top_table_history_covar <- inner_join(GSE97356_Top_table_history_covar, GeneInfo, by = 'GeneID')

}
