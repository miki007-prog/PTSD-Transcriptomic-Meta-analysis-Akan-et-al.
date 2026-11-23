# Preprocess the GSE217320 RNA-seq cohort.

if (!file.exists("scripts/preprocessing/GSE217320.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(GEOquery)
library(limma)
library(oligo)
library(edgeR)
library(stringi)
library(dplyr)

# Get file and prepare matrix

count_mtx <- read.table(file = 'data/counts/GSE217320_raw_counts_GRCh38.p13_NCBI.tsv', header = T, sep = '\t')
rownames(count_mtx) <- count_mtx$GeneID

GSE217320_file <- getGEO('gse217320')
GSE217320_file <- GSE217320_file[[1]]


# Curate pheno data + create design matrix
GSE217320_pheno <- GSE217320_file@phenoData@data

GSE217320_pheno_curated <- GSE217320_pheno

# Convert model covariates to factors.
GSE217320_pheno_curated$`diagnosis:ch1` <- factor(GSE217320_pheno[, 'diagnosis:ch1'], 
                                                  levels = c('Control', 'PTSD'))
GSE217320_pheno_curated$`tissue:ch1` <- factor(GSE217320_pheno[, 'tissue:ch1'])
GSE217320_pheno_curated$`treatment:ch1` <- factor(GSE217320_pheno[, 'treatment:ch1']) # drug treatment 

# Build the design matrix.
design <- model.matrix(~ GSE217320_pheno_curated$`diagnosis:ch1` + GSE217320_pheno_curated$`tissue:ch1` + GSE217320_pheno_curated$`treatment:ch1`) # design matrix aligns with pheno data, controls = 0, OK.
rownames(design) <- rownames(GSE217320_pheno_curated)

# fix colnames of design matrix
colnames(design) <- c('(Intercept)', 'diagnosis', 'tissue', '0 nM HCort', '100 nM HCort', '1000 nM HCort', '2.5 nM DEX', '5 nM DEX', '50 nM DEX')

# filter for those counts which are also in count_mtx
design <- design[rownames(design) %in% colnames(count_mtx), ]

# filter not blood 
design <- as.data.frame(design) # to make easier
design <- design[design$tissue == 0, ] # where neuron equals 0, meaning it is blood
# filter those who have treatment
design <- design[design$`100 nM HCort` != 1 &
                   design$`1000 nM HCort` != 1 & 
                   design$`2.5 nM DEX` != 1 &
                   design$`5 nM DEX` != 1 &
                   design$`50 nM DEX` != 1, ] # where it is 1 means no treatment

# delete not neede columns (tissue + treatments) as we dont need it anymore
design <- design[, -(3:ncol(design))]


# annotation file prep

columns <- c('GeneID', 'Symbol', 'chromosome', 'GeneType')
GeneInfo <- read.columns(file = 'data/reference/Human.GRCh38.p13.annot.tsv',
                         required.col = columns, 
                         sep = '\t', 
                         stringsAsFactors = F)

    






# filter not needed samples in count matrix
count_mtx <- count_mtx[, colnames(count_mtx) %in% rownames(design)] # choose those samples which we need (in design)
# alignment check
all(colnames(count_mtx) == rownames(design))
count_mtx <- cbind(rownames(count_mtx), count_mtx) # return back GeneID 
colnames(count_mtx) <- c('GeneID', colnames(count_mtx)[-1]) # rename back to GeneID column that was lost 



# create a DGEList and scale normalize

# create groups for dge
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

# create dge itself 
dge <- DGEList(counts = count_mtx, group = group)
keep <- filterByExpr(dge, design)
dge <- dge[keep, , keep.lib.sizes = F]


# Normalize count data.
dge <- calcNormFactors(dge)



# NO COVARS differential expression  voom + annotation

# alignment check
all(rownames(dge$samples) == rownames(design))
# limma 3.66 changed voom()'s adaptive.span default to TRUE; FALSE preserves
# the fixed-span behavior used to generate the saved model table.
v <- voom(dge, design, plot = T, adaptive.span = FALSE)

# Fit differential expression models.

# alignment check
all(rownames(v$targets) == rownames(v$design))
fit <- lmFit(v, design) # model
fitE = eBayes(fit)
GSE217320_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)



# add SE to Toptable
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$GeneID <- rownames(SE)
colnames(SE) <- c('SE', 'GeneID') # fix ugly colname 

GSE217320_Top_table_no_covars <- inner_join(GSE217320_Top_table_no_covars, SE, by = 'GeneID') # append to top table, rownames are lost!
# i have checked SEs they all are corresponding (checked 5 independent SEs)



# Annotate result genes.
GeneInfo$GeneID <- as.character(GeneInfo$GeneID)
GSE217320_Top_table_no_covars <- inner_join(GSE217320_Top_table_no_covars, GeneInfo, by = 'GeneID') # rownames are lost!
rownames(GSE217320_Top_table_no_covars) <- GSE217320_Top_table_no_covars$GeneID # add rownames back just to be sure # return rownames!
colnames(GSE217320_Top_table_no_covars) <- c(colnames(GSE217320_Top_table_no_covars)[1:10], 'Gene Symbol', 'GeneType') # clean colnames


# Arrange result columns.
colnames(GSE217320_Top_table_no_covars) <- c('ID', colnames(GSE217320_Top_table_no_covars)[-1]) 
GSE217320_Top_table_no_covars <- GSE217320_Top_table_no_covars[, c(2:9, 1, 10, 11)]

# Save results
save(GSE217320_Top_table_no_covars, file = 'models/rnaseq_GSE217320_models.RData')
