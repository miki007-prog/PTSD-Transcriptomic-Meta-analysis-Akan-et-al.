# Preprocess the GSE67663 microarray cohort.

if (!file.exists("scripts/preprocessing/GSE67663.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(limma)
library(utils)
library(dplyr)
library(stringi)



# get files
geo_expr <- GEOquery::getGEO("GSE67663")
geo_expr <- geo_expr[[1]]



# Download supplementary files.
GEOquery::getGEOSuppFiles('GSE67663') #tar format
untar("GSE67663/GSE67663_RAW.tar", exdir = "raw_data_GSE67663") # untar



# Annotate probes before background correction and normalization.

# get probe data
GSE67663_probes <- geo_expr@featureData@data # obtain probe data from previously downloaded geo file



# Curate pheno data

# obtain pheno data
GSE67663_pheno <- geo_expr@phenoData@data

# clean gender
GSE67663_pheno$gender <- gsub(pattern = '.*: ', replacement = '', GSE67663_pheno$characteristics_ch1)
# gender into factor
GSE67663_pheno$gender <- factor(GSE67663_pheno$gender)
# clean diagnosis with depression
GSE67663_pheno$diagnosis <- gsub(pattern = '.*: ', replacement = '', GSE67663_pheno$characteristics_ch1.2)
# diagnosis into factor
GSE67663_pheno$diagnosis <- factor(GSE67663_pheno$diagnosis,
                                   levels = c(0, 1),
                                   labels = c('Control', 'PTSD'))
# clean age
GSE67663_pheno$age <- gsub(pattern = '.*: ', replacement = '', GSE67663_pheno$characteristics_ch1.1)
# age into numeric
GSE67663_pheno$age <- as.numeric(GSE67663_pheno$age)


# Differential expression with covars

# Build the design matrix.
# diagnosis, gender, age
design <- model.matrix(~ GSE67663_pheno$diagnosis + 
                         GSE67663_pheno$gender + 
                         GSE67663_pheno$age)
colnames(design) <- c('(Intercept)', 'diagnosis', 'gender', 'age')
rownames(design) <- rownames(GSE67663_pheno) # give rownames

# Use the normalized expression matrix supplied by GEO.
x <- geo_expr@assayData$exprs


# alignment check

all(colnames(x) == rownames(design))
fit <- lmFit(x, design) # model
fitE = eBayes(fit)
GSE67663_Top_table_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)
GSE67663_Top_table_covars$ID <- rownames(GSE67663_Top_table_covars)


# add SE to Toptable
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$ID <- rownames(SE) # probe names into ID
colnames(SE) <- c('SE', 'ID') # fix ugly colname 

GSE67663_Top_table_covars <- inner_join(GSE67663_Top_table_covars, SE, by = 'ID') # append to top table, rownames are lost!




# Annotate result genes.
GSE67663_Top_table_covars <- inner_join(GSE67663_Top_table_covars, GSE67663_probes[, c('ID', 'Symbol')], by = 'ID') # rownames are lost!
rownames(GSE67663_Top_table_covars) <- GSE67663_Top_table_covars$ID # add rownames back just to be sure # return rownames!
colnames(GSE67663_Top_table_covars) <- c(colnames(GSE67663_Top_table_covars)[1:10], 'Gene Symbol') # clean colnames



# Unadjusted differential expression.

# change design matrix
GSE67663_design_no_covars <- model.matrix(~ GSE67663_pheno$diagnosis)
rownames(GSE67663_design_no_covars) <- rownames(GSE67663_pheno) # give rownames


# alignment check
all(colnames(x) == rownames(GSE67663_design_no_covars))
fit <- lmFit(x, GSE67663_design_no_covars) # model
fitE = eBayes(fit)
GSE67663_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T)
GSE67663_Top_table_no_covars$ID <- rownames(GSE67663_Top_table_no_covars)


# add SE to Toptable
SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled
SE <- as.data.frame(SE[, 2])
SE$ID <- rownames(SE) # probe names into ID
colnames(SE) <- c('SE', 'ID') # fix colname 

GSE67663_Top_table_no_covars <- inner_join(GSE67663_Top_table_no_covars, SE, by = 'ID') # append to top table, rownames are lost!




# Annotate result genes.
GSE67663_Top_table_no_covars <- inner_join(GSE67663_Top_table_no_covars, GSE67663_probes[, c('ID', 'Symbol')], by = 'ID') # rownames are lost
rownames(GSE67663_Top_table_no_covars) <- GSE67663_Top_table_no_covars$ID # return rownames
colnames(GSE67663_Top_table_no_covars) <- c(colnames(GSE67663_Top_table_no_covars)[1:10], 'Gene Symbol') # clean colnames

# Remove probes without gene symbols.
GSE67663_Top_table_covars <- GSE67663_Top_table_covars[GSE67663_Top_table_covars$`Gene Symbol` != '', ]
GSE67663_Top_table_no_covars <- GSE67663_Top_table_no_covars[GSE67663_Top_table_no_covars$`Gene Symbol` != '', ]

# Save results
save(GSE67663_Top_table_covars, GSE67663_Top_table_no_covars, file = 'models/GSE67663_array_models.RData')