# Preprocess the GSE109409 RNA-seq cohort.

if (!file.exists("scripts/preprocessing/GSE109409.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(GEOquery)
library(limma)
library(edgeR)
library(oligo)
library(stringi)
library(dplyr)

# Set TRANSCRIPTOMICS_GSE109409_TEST_ONLY=1 to avoid replacing production models.

test_only <- identical(Sys.getenv("TRANSCRIPTOMICS_GSE109409_TEST_ONLY"), "1")
test_model_path <- file.path(tempdir(), "rnaseq_GSE109409_models_test.RData")
if (test_only) {
  pdf(file.path(tempdir(), "gse109409_test_plots.pdf"))
}

# Read counts and GEO metadata

count_mtx <- read.table(
  file = 'data/counts/GSE109409_raw_counts_GRCh38.p13_NCBI.tsv',
  header = TRUE, sep = '\t', row.names = 'GeneID', check.names = FALSE,
  comment.char = ''
)

gse109409_cache <- 'experiments/fdr_sensitivity/cache/GSE109409_series_matrix.txt.gz'
GSE109409_raw <- if (file.exists(gse109409_cache)) {
  getGEO(filename = gse109409_cache, getGPL = FALSE)
} else {
  getGEO('GSE109409')
}
GSE109409_file <- if (inherits(GSE109409_raw, 'ExpressionSet')) {
  GSE109409_raw
} else {
  GSE109409_raw[[1]]
}

# Build phenotype and design matrix
GSE109409_pheno <- GSE109409_file@phenoData@data

GSE109409_pheno_curated <- GSE109409_pheno

GSE109409_pheno_curated$`cohort:ch1` <- factor(GSE109409_pheno_curated[, 'cohort:ch1'])

GSE109409_pheno_curated$characteristics_ch1.8 <- sub(".*: ", "", GSE109409_pheno_curated$characteristics_ch1.8) 
GSE109409_pheno_curated$characteristics_ch1.8 <- factor(GSE109409_pheno_curated$characteristics_ch1.8,
                                                        levels = c('Negative_PTSD', 'Positive_PTSD'))

GSE109409_pheno_curated$characteristics_ch1.10 <- sub(".*: ", "", GSE109409_pheno_curated$characteristics_ch1.10) 
GSE109409_pheno_curated$characteristics_ch1.10 <- factor(GSE109409_pheno_curated$characteristics_ch1.10)

GSE109409_pheno_curated$characteristics_ch1.7 <- sub(".*: ", "", GSE109409_pheno_curated$characteristics_ch1.7)
GSE109409_pheno_curated$characteristics_ch1.7 <- as.numeric(GSE109409_pheno_curated$characteristics_ch1.7)
# Approximate reported age ranges by their midpoints.
GSE109409_pheno_curated$characteristics_ch1.11 <- sub(".*: ", "", GSE109409_pheno_curated$characteristics_ch1.11) 
result <- apply(as.data.frame(GSE109409_pheno_curated[, 21]), MARGIN = 1, function(column) {
  if (column == '18-24') {
    return('21')
  } else if (column == '25-30') {
    return('27.5')
  } else if (column == '31-36') {
    return('33.5')
  } else if (column == '37-42') {
    return('39.5')
  } else if (column == '43-50') {
    return('46.5') 
  } else if (column == '51-60') {
    return('55.5')
  } else {
    return('error')
  }
})
GSE109409_pheno_curated$characteristics_ch1.11 <- as.numeric(result)
# Approximate deployment-time ranges by their midpoints.
GSE109409_pheno_curated$characteristics_ch1.4 <- sub(".*: ", "", GSE109409_pheno_curated$characteristics_ch1.4)
result <- apply(as.data.frame(GSE109409_pheno_curated[, 14]), MARGIN = 1, function(row) {
  if (row == '10to12') {
    return(11)
  }
  else if (row == '15to16') {
    return(15.5)
  }
  else if (row == '4to7') {
    return(5.5)
  }
  else if (row == '5to9') {
    return(7)
  }
  else { 
    return('error')}
  
})
GSE109409_pheno_curated$characteristics_ch1.4 <- result

# Adjust for brigade, sex, age, and post-deployment time.

design <- model.matrix(~ GSE109409_pheno_curated$characteristics_ch1.8 +
                         GSE109409_pheno_curated$`cohort:ch1` +
                         GSE109409_pheno_curated$characteristics_ch1.10 +
                         GSE109409_pheno_curated$characteristics_ch1.11 + 
                         GSE109409_pheno_curated$characteristics_ch1.4) # Controls are the reference level.

rownames(design) <- rownames(GSE109409_pheno_curated)


colnames(design) <- c('(Intercept)', 'diagnosis', 'brigade2', 'gender_male', 'age', 'postdeployment_time')


# Load gene annotation

columns <- c('GeneID', 'Symbol', 'chromosome', 'GeneType')
GeneInfo <- read.columns(file = 'data/reference/Human.GRCh38.p13.annot.tsv',
                         required.col = columns, 
                         sep = '\t', 
                         stringsAsFactors = F)

# Build and filter the expression object


group <- vector(length = nrow(design))
group <- apply(design, MARGIN = 1, FUN = function(row) {
  if (row[2] == 1) {
    group[row] <- 'PTSD'
  } 
  else {
    group[row] <- 'control'
  }
  
}
)


dge <- DGEList(
  counts = count_mtx,
  group = group,
  genes = data.frame(GeneID = rownames(count_mtx))
)
keep <- filterByExpr(dge, design)
dge <- dge[keep, , keep.lib.sizes = F]

dge <- calcNormFactors(dge)

# Adjusted differential expression

# Check sample order.
all(rownames(dge$samples) == rownames(design))
v <- voom(dge, design, plot = T)

# Check sample order.
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design)
fitE = eBayes(fit)
GSE109409_Top_table_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)

# Attach per-gene standard errors.
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- as.character(rownames(SE))
colnames(SE) <- c('SE', 'GeneID') # fix ugly colname 

GSE109409_Top_table_covars <- inner_join(GSE109409_Top_table_covars, SE, by = 'GeneID') # The join drops row names.
# Verify the SE join before using saved models.

# Annotate genes
GeneInfo$GeneID <- as.character(GeneInfo$GeneID)
GSE109409_Top_table_covars <- inner_join(GSE109409_Top_table_covars, GeneInfo, by = 'GeneID') # The join drops row names.
rownames(GSE109409_Top_table_covars) <- GSE109409_Top_table_covars$GeneID # Restore gene IDs as row names.
colnames(GSE109409_Top_table_covars) <- c(colnames(GSE109409_Top_table_covars)[1:10], 'Gene Symbol', 'GeneType')

colnames(GSE109409_Top_table_covars) <- c('ID', colnames(GSE109409_Top_table_covars)[-1]) 
GSE109409_Top_table_covars <- GSE109409_Top_table_covars[, c(2:9, 1, 10, 11)]


# Unadjusted differential expression

design <- model.matrix(~ GSE109409_pheno_curated$characteristics_ch1.8)
rownames(design) <- rownames(GSE109409_pheno_curated)


dge <- DGEList(
  counts = count_mtx,
  group = group,
  genes = data.frame(GeneID = rownames(count_mtx))
)
keep <- filterByExpr(dge, design)
dge <- dge[keep, , keep.lib.sizes = F]

dge <- calcNormFactors(dge)


# Check sample order.
all(rownames(dge$samples) == rownames(design))
v <- voom(dge, design, plot = T)

# Check sample order.
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design)
fitE = eBayes(fit)
GSE109409_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)

# Attach per-gene standard errors.
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- as.character(rownames(SE))
colnames(SE) <- c('SE', 'GeneID') # fix ugly colname 

GSE109409_Top_table_no_covars <- inner_join(GSE109409_Top_table_no_covars, SE, by = 'GeneID') # The join drops row names.

# Annotate genes
GeneInfo$GeneID <- as.character(GeneInfo$GeneID)
GSE109409_Top_table_no_covars <- inner_join(GSE109409_Top_table_no_covars, GeneInfo, by = 'GeneID') # The join drops row names.
rownames(GSE109409_Top_table_no_covars) <- GSE109409_Top_table_no_covars$GeneID # Restore gene IDs as row names.
colnames(GSE109409_Top_table_no_covars) <- c(colnames(GSE109409_Top_table_no_covars)[1:10], 'Gene Symbol', 'GeneType')


colnames(GSE109409_Top_table_no_covars) <- c('ID', colnames(GSE109409_Top_table_no_covars)[-1]) 
GSE109409_Top_table_no_covars <- GSE109409_Top_table_no_covars[, c(2:9, 1, 10, 11)]

# Save model tables
output_model_path <- if (test_only) test_model_path else 'models/rnaseq_GSE109409_models.RData'
save(GSE109409_Top_table_covars, GSE109409_Top_table_no_covars, file = output_model_path)
if (test_only) {
  dev.off()
  message(
    'TEST_ONLY success: samples=', ncol(count_mtx),
    '; adjusted_rows=', nrow(GSE109409_Top_table_covars),
    '; unadjusted_rows=', nrow(GSE109409_Top_table_no_covars),
    '; output=', output_model_path
  )
}
