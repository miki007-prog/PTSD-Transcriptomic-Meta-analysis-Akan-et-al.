# Preprocess the GSE64814 microarray cohort.

if (!file.exists("scripts/preprocessing/GSE64814_microarray.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(GEOquery)
library(dplyr)
library(limma)
library(oligo)
library(R.utils)

# Get files

# GSE64814 contains RNA-seq and microarray datasets.
current_geo <- 'GSE64814'
GSE64814_file <- getGEO(current_geo)
GSE64814_file2 <- GSE64814_file[[2]] # Array

# Supplement raw data download
GSE64814_supp <- getGEOSuppFiles(current_geo) # tarred, zip

# untar data
GSE648141_supp <- untar('GSE64814/GSE64814_RAW.tar', exdir = 'raw_data_GSE64814')

# unzip data 
files <- list.files('raw_data_GSE64814')
paths <- paste0('raw_data_GSE64814/', files)
sapply(paths, gunzip)


# read with oligo
cel_files <- list.celfiles('raw_data_GSE64814/', full.names = T)

GSE64814_rawdata <- read.celfiles(cel_files)




# Preprocess
# preprocess with oligo
Eset_GSE64814 <- rma(GSE64814_rawdata) # bg correction and normalization etc
Eset_GSE64814_expression <- Eset_GSE64814@assayData$exprs


 
# Curate pheno data + FILTER SAMPLES
# obtain pheno data
GSE64814_pheno <- GSE64814_file2@phenoData@data
GSE64814_pheno_curated <- GSE64814_pheno # create copy

# Clean microarray data.
# clean the last colname (timepoint)
colnames(GSE64814_pheno_curated) <- c(colnames(GSE64814_pheno_curated)[-length(colnames(GSE64814_pheno_curated))], 'time_point')
colnames(GSE64814_pheno_curated) <- gsub(pattern = "condition:ch1", x = colnames(GSE64814_pheno_curated), replacement = 'diagnosis')

# Filter probes.
# take only those geos which are on baseline (due to study design)
patients_list <- GSE64814_pheno_curated[GSE64814_pheno_curated['time_point'] == 'post-deployment', 'geo_accession']

# fix colnames of eset to plain sample names
colnames(Eset_GSE64814_expression) <- gsub(pattern = '_.*', replacement = '', x = colnames(Eset_GSE64814_expression))

all(colnames(Eset_GSE64814_expression) == rownames(GSE64814_pheno_curated)) # make sure that eset and pheno patients are aligned, optional

# use only samples from patients_list
Eset_GSE64814_expression <- Eset_GSE64814_expression[, patients_list] # for expression values 
GSE64814_pheno_curated <- GSE64814_pheno_curated[patients_list, ] # for phenotype
all(colnames(Eset_GSE64814_expression) == rownames(GSE64814_pheno_curated)) # check that order is the same

# categorical into factor 
GSE64814_pheno_curated$diagnosis <- factor(GSE64814_pheno_curated$diagnosis, 
                                           levels = c('control', 'case (PTSD)')) # we dont need the last one




# Differential expression

# Unadjusted differential expression.
# design matrix 
GSE64814_design_mtx_no_covars <- model.matrix( ~ diagnosis, data = GSE64814_pheno_curated)

# alignment check
all(rownames(GSE64814_design_mtx_no_covars) == colnames(Eset_GSE64814_expression))
# model fit
fit <- lmFit(Eset_GSE64814_expression, GSE64814_design_mtx_no_covars)
fitE = eBayes(fit)

# toptable
GSE64814_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)
GSE64814_Top_table_no_covars$ID <- rownames(GSE64814_Top_table_no_covars) # create ID from rownames (probe ids) so we do not mix up

# add SE to Toptable
SE <- as.data.frame(sqrt(fitE$s2.post) * fit$stdev.unscaled)
SE$ID <- rownames(SE) # create ID variable based on rownames
SE <- SE[, c(2, ncol(SE))] # choose only needed variable + ID
colnames(SE) <- c('SE', 'ID')
# append the SE to toptable based on ID
GSE64814_Top_table_no_covars <- inner_join(GSE64814_Top_table_no_covars, SE, 
                                        by = 'ID')

# Annotate !

# Prepare annotation data for probes
GSE64814_probes <- GSE64814_file2@featureData@data # extract probe information
# fix the gene id column
GSE64814_probes$gene_assignment <- gsub(pattern =".*// (.*?) //.*", replacement = "\\1", GSE64814_probes$gene_assignment)
# fix gene name column
colnames(GSE64814_probes)[10] <-  'Gene Symbol'

# make ID character
GSE64814_probes$ID <- as.character(GSE64814_probes$ID)

# Annotate
GSE64814_Top_table_no_covars <- inner_join(GSE64814_Top_table_no_covars, GSE64814_probes[, c('ID', 'Gene Symbol')], 
                                           by = 'ID')
# filter when no gene symbol
GSE64814_Top_table_no_covars <- GSE64814_Top_table_no_covars[GSE64814_Top_table_no_covars$`Gene Symbol` != '---', ] # empty genes are denoted as --- in the dataset


# Save Matrix and Model + Eset
save(GSE64814_Top_table_no_covars, GSE64814_design_mtx_no_covars, Eset_GSE64814, file = 'models/GSE64814_array_models.RData')