# Preprocess the GSE64814 RNA-seq cohort.

if (!file.exists("scripts/preprocessing/GSE64814_RNAseq.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(limma)
library(edgeR)
library(GEOquery)
library(dplyr)


# Get file and prepare COUNT matrix

# GSE64814 contains RNA-seq and microarray datasets.
current_geo <- 'GSE64814'
GSE64814_file <- getGEO(current_geo)
GSE64814_file1 <- GSE64814_file[[1]] # RNA seq part 


count_mtx <- read.table(file = 'data/counts/GSE64813_raw_counts_GRCh38.p13_NCBI.tsv', header = T, sep = '\t')
rownames(count_mtx) <- count_mtx$GeneID


# Curate pheno data + create design matrix

GSE64814_pheno_curated <- GSE64814_file1@phenoData@data

# Filter those who are post deployment
GSE64814_pheno_curated <- GSE64814_pheno_curated[GSE64814_pheno_curated$`time-point:ch1` == 'Post-deployment', ]

# Keep count columns matching the selected phenotype samples.
count_mtx <- count_mtx[, colnames(count_mtx) %in% rownames(GSE64814_pheno_curated)]  # gene id column was deleted
# return back gene id column
count_mtx <- cbind(rownames(count_mtx), count_mtx)
colnames(count_mtx) <- c('GeneID', colnames(count_mtx)[-1])


# Derive PTSD group labels.
GSE64814_pheno_curated$diagnosis <- sapply(GSE64814_pheno_curated$`condition:ch1`, function(element) {
  if (element == 'Case (PTSD)') return('PTSD')
  else return('Control')
})
# Encode PTSD group as a factor.
GSE64814_pheno_curated$diagnosis <- factor(GSE64814_pheno_curated$diagnosis, 
                                           levels = c('Control', 'PTSD'))


# Build the design matrix.
design <- model.matrix(~ diagnosis, data = GSE64814_pheno_curated)
rownames(design) <- rownames(GSE64814_pheno_curated)



# annotation file prep
columns <- c('GeneID', 'Symbol', 'chromosome', 'GeneType')
GeneInfo <- read.columns(file = 'data/reference/Human.GRCh38.p13.annot.tsv',
                         required.col = columns, 
                         sep = '\t', 
                         stringsAsFactors = F)
GeneInfo$GeneID <- as.character(GeneInfo$GeneID)
# create DGEList

# create dge itself 
dge <- DGEList(counts = count_mtx, annotation.columns = 'GeneID')
keep <- filterByExpr(dge, design)
dge <- dge[keep, , keep.lib.sizes = F]

# Normalize count data.
dge <- calcNormFactors(dge)

# Diff. expression without covariates

# alignment check
all(rownames(dge$samples) == rownames(design))
v <- voom(dge, design, plot = T)

# Fit differential expression models.

# alignment check
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design) # model
fitE = eBayes(fit)
GSE64814_RNAseq_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)



# add SE to Toptable
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- as.character(rownames(SE))
colnames(SE) <- c('SE', 'GeneID') # fix ugly colname 

GSE64814_RNAseq_Top_table_no_covars <- inner_join(GSE64814_RNAseq_Top_table_no_covars, SE, by = 'GeneID') # append to top table, rownames are lost!
# ^ ive checked, its good



# Annotate result genes.
GSE64814_RNAseq_Top_table_no_covars <- inner_join(GSE64814_RNAseq_Top_table_no_covars, GeneInfo, by = 'GeneID') # rownames are lost!
rownames(GSE64814_RNAseq_Top_table_no_covars) <- GSE64814_RNAseq_Top_table_no_covars$GeneID # add rownames back just to be sure # return rownames!
colnames(GSE64814_RNAseq_Top_table_no_covars) <- c(colnames(GSE64814_RNAseq_Top_table_no_covars)[1:10], 'Gene Symbol', 'GeneType') # clean colnames

# Arrange result columns.
colnames(GSE64814_RNAseq_Top_table_no_covars) <- c('ID', colnames(GSE64814_RNAseq_Top_table_no_covars)[-1]) 
GSE64814_RNAseq_Top_table_no_covars <- GSE64814_RNAseq_Top_table_no_covars[, c(2:9, 1, 10, 11)]



# Save results
save(GSE64814_RNAseq_Top_table_no_covars, file = 'models/rnaseq_GSE64814_models.RData')