# Preprocess the GSE164877 RNA-seq cohort.

if (!file.exists("scripts/preprocessing/GSE164877.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(GEOquery)
library(limma)
library(edgeR)
library(dplyr)

# Get file and prepare COUNT matrix


count_mtx <- read.table(file = 'data/counts/GSE164877_raw_counts_GRCh38.p13_NCBI.tsv', header = T, sep = '\t')
rownames(count_mtx) <- count_mtx$GeneID

GSE164877_file <- getGEO('GSE164877')
GSE164877_file <- GSE164877_file[[1]]

# Curate pheno data + create design matrix

GSE164877_pheno <- GSE164877_file@phenoData@data

GSE164877_pheno_curated <- GSE164877_pheno

# turn PCL scores into numeric (#RACE AND GENDER IS THE SAME)
GSE164877_pheno_curated$`pcl:ch1` <- as.numeric(GSE164877_pheno_curated$`pcl:ch1`)


# create PTSD column
GSE164877_pheno_curated$diagnosis <- sapply(GSE164877_pheno_curated$`pcl:ch1`, function(element) {
  if (element >= 44) return('PTSD')
  else if (element < 44) return('control')
  else return('error')
})
# PTSD into factor
GSE164877_pheno_curated$diagnosis <- factor(GSE164877_pheno_curated$diagnosis,
                                            levels = c('control', 'PTSD'))


# Build the design matrix.
# diagnosis + PCL score
design <- model.matrix(~ GSE164877_pheno_curated$diagnosis + GSE164877_pheno_curated$`pcl:ch1`) # the patients are in the same order as pheno, ive checked
rownames(design) <- rownames(GSE164877_pheno_curated) # hence, we can fill rownames

# annotation file prep
columns <- c('GeneID', 'Symbol', 'chromosome', 'GeneType')
GeneInfo <- read.columns(file = 'data/reference/Human.GRCh38.p13.annot.tsv',
                         required.col = columns, 
                         sep = '\t', 
                         stringsAsFactors = F)

# create DGEList

# create dge itself 
dge <- DGEList(counts = count_mtx, annotation.columns = 'GeneID')
keep <- filterByExpr(dge, design)
dge <- dge[keep, , keep.lib.sizes = F]

# Normalize count data.
dge <- calcNormFactors(dge)

# Differential expression WITH COVARS

# alignment check
all(rownames(dge$samples) == rownames(design))
# limma 3.66 changed voom()'s adaptive.span default to TRUE; FALSE preserves
# the fixed-span behavior used to generate the saved model tables.
v <- voom(dge, design, plot = T, adaptive.span = FALSE)

# Fit differential expression models.

# alignment check
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design) # model
fitE = eBayes(fit)
GSE164877_Top_table_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)



# add SE to Toptable
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- as.numeric(rownames(SE))
colnames(SE) <- c('SE', 'GeneID') # fix ugly colname 

GSE164877_Top_table_covars <- inner_join(GSE164877_Top_table_covars, SE, by = 'GeneID') # append to top table, rownames are lost!
# ^ ive checked, its good



# Annotate result genes.
GSE164877_Top_table_covars <- inner_join(GSE164877_Top_table_covars, GeneInfo, by = 'GeneID') # rownames are lost!
rownames(GSE164877_Top_table_covars) <- GSE164877_Top_table_covars$GeneID # add rownames back just to be sure # return rownames!
colnames(GSE164877_Top_table_covars) <- c(colnames(GSE164877_Top_table_covars)[1:10], 'Gene Symbol', 'GeneType') # clean colnames

# Arrange result columns.
colnames(GSE164877_Top_table_covars) <- c('ID', colnames(GSE164877_Top_table_covars)[-1]) 
GSE164877_Top_table_covars <- GSE164877_Top_table_covars[, c(2:9, 1, 10, 11)]

# Differential expression WITHOUT COVARS

# change design matrix 
design <- model.matrix(~ GSE164877_pheno_curated$diagnosis) # the patients are in the same order as pheno, ive checked
rownames(design) <- rownames(GSE164877_pheno_curated) # hence, we can fill rownames

# alignment check
all(rownames(dge$samples) == rownames(design))
v <- voom(dge, design, plot = T, adaptive.span = FALSE)

# Fit differential expression models.

# alignment check
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design) # model
fitE = eBayes(fit)
GSE164877_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)



# add SE to Toptable
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- as.numeric(rownames(SE))
colnames(SE) <- c('SE', 'GeneID') # fix ugly colname 

GSE164877_Top_table_no_covars  <- inner_join(GSE164877_Top_table_no_covars , SE, by = 'GeneID') # append to top table, rownames are lost!
# ^ ive checked, its good



# Annotate result genes.
GSE164877_Top_table_no_covars  <- inner_join(GSE164877_Top_table_no_covars , GeneInfo, by = 'GeneID') # rownames are lost!
rownames(GSE164877_Top_table_no_covars ) <- GSE164877_Top_table_no_covars $GeneID # add rownames back just to be sure # return rownames!
colnames(GSE164877_Top_table_no_covars ) <- c(colnames(GSE164877_Top_table_no_covars )[1:10], 'Gene Symbol', 'GeneType') # clean colnames

# Arrange result columns.
colnames(GSE164877_Top_table_no_covars) <- c('ID', colnames(GSE164877_Top_table_no_covars)[-1]) 
GSE164877_Top_table_no_covars <- GSE164877_Top_table_no_covars[, c(2:9, 1, 10, 11)]



# Save the results
save(GSE164877_Top_table_covars, GSE164877_Top_table_no_covars, file = 'models/rnaseq_GSE164877_models.RData')
