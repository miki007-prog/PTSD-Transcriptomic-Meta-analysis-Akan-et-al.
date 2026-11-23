# Preprocess the GSE81761 microarray cohort.

if (!file.exists("scripts/preprocessing/GSE81761.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(limma)
library(utils)
library(dplyr)
library(stringi)
library(GEOquery)
library(affy)

# GSE81761 until preprocess

# Prepare files
# Expression set download
current_geo <- 'GSE81761'
GSE81761_file <- getGEO(current_geo)
GSE81761_file <- GSE81761_file[[1]]

# Supplement raw data download
GSE81761_supp <- getGEOSuppFiles(current_geo) # tarred, zip

# untar data
GSE81761_supp <- untar('GSE81761/GSE81761_RAW.tar', exdir = 'raw_data_GSE81761')

# unzip data (optional)
#files <- list.files('raw_data_GSE81761')
#paths <- paste0('raw_data_GSE81761/', files)
# sapply(paths, gunzip)

# read with affy
files <- list.files('raw_data_GSE81761') # relist the files
cel_paths <- paste0('raw_data_GSE81761/', files) # recreate the paths

GSE81761_rawdata <- affy::ReadAffy(filenames = cel_paths, compress = T) # read the expr values 

# Curate pheno data
# obtain pheno data
GSE81761_pheno <- GSE81761_file@phenoData@data
GSE81761_pheno_curated <- GSE81761_pheno # create copy

# clean the colnames
colnames(GSE81761_pheno_curated)[colnames(GSE81761_pheno_curated) %in% 
                                   c('age:ch1', "case/control:ch1", "ethnicity:ch1", 
                                     "ptsd subgroup:ch1", "race:ch1", "Sex:ch1", "timepoint:ch1")] <- c('age', 'diagnosis', 'ethnicity', 
                                                                                                        'PTSD_subgroup', 'race', 'gender', 
                                                                                                        'timepoint')


# turn categorical into factor
GSE81761_pheno_curated$diagnosis <- factor(GSE81761_pheno_curated$diagnosis, 
                                           levels = c('No PTSD', 'PTSD'),
                                           labels = c('healthy_control', 'PTSD'))

GSE81761_pheno_curated$ethnicity <- factor(GSE81761_pheno_curated$ethnicity,
                                           levels = c('Hispanic', 'Not Hispanic'),
                                           labels = c('hispanic', 'not_hispanic'))

GSE81761_pheno_curated$PTSD_subgroup <- factor(GSE81761_pheno_curated$PTSD_subgroup,
                                               levels = c('No Follow Up Data', 'No PTSD', 'PTSD Improved', 'PTSD Not Improved'),
                                               labels = c('no_follow_up', 'healthy_control', 'PTSD_improved', 'PTSD_not_improved'))

GSE81761_pheno_curated$race <- factor(GSE81761_pheno_curated$race,
                                      levels = c('Asian', 'Black', 'Caucasian', 'Mixed Race', 'Native American', 'Native Hawaiian/Pacific Islander', 'Other/Unknown'),
                                      labels = c('asian', 'black', 'caucasian', 'mixed', 'native_american', 'native_hawaiian', 'other'))

GSE81761_pheno_curated$gender <- factor(GSE81761_pheno_curated$gender,
                                        levels = c('Male', 'Female'),
                                        labels = c('male', 'female'))
GSE81761_pheno_curated$timepoint <- factor(GSE81761_pheno_curated$timepoint,
                                           levels = c('Baseline', 'Follow Up', 'Follow-Up'),
                                           labels = c('baseline', 'follow_up', 'follow_up'))

# age to numeric
GSE81761_pheno_curated$age <- as.numeric(GSE81761_pheno_curated$age)



# Preprocess

# preprocess with expresso
Eset_GSE81761 <- affy::expresso(afbatch = GSE81761_rawdata,
                                bgcorrect.method = "rma",
                                normalize.method = "quantiles",
                                pmcorrect.method = "pmonly",
                                summary.method = "medianpolish")

Eset_GSE81761_expression <- affy::exprs(Eset_GSE81761)


GSE81761_probes <- GSE81761_file@featureData@data



# Filter patients due to design differences

# only those geos which are on baseline (due to study design)
patients_list <- GSE81761_pheno_curated[GSE81761_pheno_curated['timepoint'] == 'baseline', 'geo_accession']




# fix colnames of Eset_expr (they are weird)
colnames(Eset_GSE81761_expression) <- gsub("_.*", "", colnames(Eset_GSE81761_expression)) 

all(colnames(Eset_GSE81761_expression) == rownames(GSE81761_pheno_curated)) # make sure that eset and pheno patients are aligned, optional

# use only samples from patients_list
Eset_GSE81761_expression <- Eset_GSE81761_expression[, patients_list] # for expression values 
GSE81761_pheno_curated <- GSE81761_pheno_curated[patients_list, ] # for phenotype
all(colnames(Eset_GSE81761_expression) == rownames(GSE81761_pheno_curated)) # check that order is the same




# Differential expression with covars

# Adjusted differential expression.

# design matrix 
GSE81761_design_mtx_covars <- model.matrix( ~ diagnosis + age + gender + race, data = GSE81761_pheno_curated)

# model fit
fit <- lmFit(Eset_GSE81761_expression, GSE81761_design_mtx_covars)
fitE = eBayes(fit)

# toptable
GSE81761_Top_table_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)
GSE81761_Top_table_covars$ID <- rownames(GSE81761_Top_table_covars) # create ID from rownames so we do not mix up

# add SE to Toptable
SE <- as.data.frame(sqrt(fitE$s2.post) * fit$stdev.unscaled)
SE$ID <- rownames(SE) # create ID variable based on rownames
SE <- SE[, c(2, ncol(SE))] # choose only needed variable + ID
colnames(SE) <- c('SE', 'ID')

# append the SE to toptable based on ID
GSE81761_Top_table_covars <- inner_join(GSE81761_Top_table_covars, SE, 
                                         by = 'ID') 







# Annotate genes

# use inner join to join Gene Symbol column by ID (probenames) 
GSE81761_Top_table_covars <- inner_join(GSE81761_Top_table_covars, as.data.frame(GSE81761_probes[, c('ID', 'Gene Symbol')]), 
                                        by = 'ID') 

# Filter probes
# filter those without Gene Symbol
GSE81761_Top_table_covars <- GSE81761_Top_table_covars[GSE81761_Top_table_covars$`Gene Symbol` != '', ]
# filter those with NA instead of Gene Symbol
GSE81761_Top_table_covars <- GSE81761_Top_table_covars[!is.na(GSE81761_Top_table_covars$`Gene Symbol`), ]
# return rownames 
rownames(GSE81761_Top_table_covars) <- GSE81761_Top_table_covars$ID

# check for NAs in toptable
sapply(GSE81761_Top_table_covars, function(column) {
  return(any(is.na(column)))
})


# DIFF. EXPR. WITHOUT COVARS

# Unadjusted differential expression.
# design matrix 
GSE81761_design_mtx_no_covars <- model.matrix( ~ diagnosis, data = GSE81761_pheno_curated)

# model fit
fit <- lmFit(Eset_GSE81761_expression, GSE81761_design_mtx_no_covars)
fitE = eBayes(fit)

# toptable
GSE81761_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)
GSE81761_Top_table_no_covars$ID <- rownames(GSE81761_Top_table_no_covars) # create ID from rownames so we do not mix up

# add SE to Toptable
SE <- as.data.frame(sqrt(fitE$s2.post) * fit$stdev.unscaled)
SE$ID <- rownames(SE) # create ID variable based on rownames
SE <- SE[, c(2, ncol(SE))] # choose only needed variable + ID
colnames(SE) <- c('SE', 'ID')

# append the SE to toptable based on ID
GSE81761_Top_table_no_covars <- inner_join(GSE81761_Top_table_no_covars, SE, 
                                        by = 'ID') 



# Annotate genes for without covars

# use inner join to join Gene Symbol column by ID (probenames) 
GSE81761_Top_table_no_covars <- inner_join(GSE81761_Top_table_no_covars, as.data.frame(GSE81761_probes[, c('ID', 'Gene Symbol')]), 
                                        by = 'ID') 

# Filter probes
# filter those without Gene Symbol
GSE81761_Top_table_no_covars <- GSE81761_Top_table_no_covars[GSE81761_Top_table_no_covars$`Gene Symbol` != '', ]
# filter those with NA instead of Gene Symbol
GSE81761_Top_table_no_covars <- GSE81761_Top_table_no_covars[!is.na(GSE81761_Top_table_no_covars$`Gene Symbol`), ]
# give rownames
rownames(GSE81761_Top_table_no_covars) <- GSE81761_Top_table_no_covars$ID

# check for NAs in toptable
sapply(GSE81761_Top_table_no_covars, function(column) {
  return(any(is.na(column)))
})


# SAVE design mtx and toptables
# save design matrices and toptables + expressionset to models folder
save(Eset_GSE81761, GSE81761_Top_table_covars, GSE81761_Top_table_no_covars, GSE81761_design_mtx_covars, GSE81761_design_mtx_no_covars, file = 'models/GSE81761_array_models.RData')