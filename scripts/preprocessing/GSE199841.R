# Preprocess the GSE199841 microarray cohort.

if (!file.exists("scripts/preprocessing/GSE199841.R")) {
  stop("Run this script from the repository root.")
}
dir.create("models", showWarnings = FALSE, recursive = TRUE)

library(limma)
library(R.utils)
library(dplyr)
library(stringi)
library(GEOquery)

                                # Get+prepare data
                                
# Retrieve GEO data.
geo_expr <- GEOquery::getGEO("GSE199841")
geo_expr <- geo_expr[[1]]



# Download supplementary files.
GEOquery::getGEOSuppFiles('GSE199841') #tar format
untar("GSE199841/GSE199841_RAW.tar", exdir = "raw_data_GSE199841") # untar

# unzip supplement
files <- list.files('raw_data_GSE199841/')
paths <- paste0('raw_data_GSE199841/', files) # create paths for each file
sapply(paths, FUN = gunzip)



# Read raw microarray files.
files <- list.files('raw_data_GSE199841/')
paths <- paste0('raw_data_GSE199841/', files) # create paths for each file
x <- read.maimages(paths, source = 'agilent', green.only = T)



# Annotate probes before background correction and normalization.

# get probe data
GSE199841_probes <- geo_expr@featureData@data # obtain probe data from previously downloaded geo file
GSE199841_probes$`Gene Symbol` <- GSE199841_probes$GENE_SYMBOL

# join probe data with expression data 
x_genes_joined <- inner_join(x$genes, GSE199841_probes[, c('ID', 'Gene Symbol')], by = c('ProbeName' = 'ID')) # join to the copy of EListRaw
x_copy <- x
x_copy$genes <- x_genes_joined # EListRaw with additional columns from join (some can be removed but i left them)



                                # Preprocess

# Background correction and normalize
y <- backgroundCorrect(x_copy, method = 'normexp') 
y <- normalizeBetweenArrays(y, method="quantile")
# give rownames to y so that we do not lose them after
rownames(y$E) <- y$genes$ProbeName 



                                # Filter probes

# Exclude control, unexpressed and unannotated probes.

# Controls:
Control <- y$genes$ControlType!=0 # 1 or -1 is a control probe


# nonexpressed
IsExpr <- rowSums((x$E - x$Eb) > 0) >= 16 # n. of arrays for specific probe that are more than background (from limma)
# in this case, we need 16 as the smallest group is 16 PTSD cases


# no gene-symbol (should we use only gene symbol or also ensembl etc. ?) 
NoSymbol <- y$genes$`Gene Symbol` == ''


# filter 
yfilt <- y[!Control & IsExpr & !NoSymbol, ]



                                # Clean the phenotype data

# obtain pheno data
GSE199841_pheno <- geo_expr@phenoData


# Clean the column names (for some reason just using " <- " does not work with colnames of such file)
colnames(GSE199841_pheno) <- stri_replace_all_fixed(str = colnames(GSE199841_pheno),
                                                    pattern = 'age(years):ch1',
                                                    replacement = 'age')
colnames(GSE199841_pheno) <- stri_replace_all_fixed(str = colnames(GSE199841_pheno),
                                                    pattern = 'diagnostic group:ch1',
                                                    replacement = 'diagnosis')
colnames(GSE199841_pheno) <- stri_replace_all_fixed(str = colnames(GSE199841_pheno),
                                                    pattern = 'gender:ch1',
                                                    replacement = 'gender')


# turn categorical variables into factors
GSE199841_pheno@data$diagnosis <- factor(GSE199841_pheno@data$diagnosis, 
                                         levels = c('healthy control', 'PTSD patient')) # turn diagnosis into factor, make labels clear, order

GSE199841_pheno@data$gender <- factor(GSE199841_pheno@data$gender) # turn gender into factor


# age into numeric
GSE199841_pheno$age <- as.numeric(GSE199841_pheno$age)

# extract pheno data to a dataframe
GSE199841_pheno <- GSE199841_pheno@data

                                # Differential expression with covars

# Differential expression
# alignment check
colnames(yfilt$E) <-  gsub(".*/([^/_]+)_.*", "\\1", colnames(yfilt$E)) # clean colnames to compare with pheno data
all(rownames(GSE199841_pheno) == colnames(yfilt)) # made sure that patients are in same order

GSE199841_design_mtx_covars <- model.matrix(~ diagnosis + age, data = GSE199841_pheno) # no gender bc there is only 1 gender in data
fit <- lmFit(yfilt$E, GSE199841_design_mtx_covars)
fitE <-  eBayes(fit)
GSE199841_Top_table_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T, sort.by = 'none')


# Attach feature IDs, standard errors, and symbols in the fitted row order.
# Joining by probe ID misaligns standard errors when an ID occurs more than once.
GSE199841_Top_table_covars$ID <- rownames(yfilt$E)
GSE199841_Top_table_covars$SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled[, 2]
GSE199841_Top_table_covars$`Gene Symbol` <- yfilt$genes$`Gene Symbol`
GSE199841_Top_table_covars <- GSE199841_Top_table_covars[order(GSE199841_Top_table_covars$P.Value), ]
GSE199841_Top_table_covars <- GSE199841_Top_table_covars[, c('ID', 'logFC', 'CI.L', 'CI.R', 'AveExpr', 't', 'P.Value', 'adj.P.Val', 'B', 'SE', 'Gene Symbol')]


# Without covars
colnames(yfilt$E) <-  gsub(".*/([^/_]+)_.*", "\\1", colnames(yfilt$E)) # clean colnames to compare with pheno data
all(rownames(GSE199841_pheno) == colnames(yfilt)) # made sure that patients are in same order

GSE199841_design_mtx_no_covars <- model.matrix(~ diagnosis, data = GSE199841_pheno) # no gender bc there is only 1 gender in data
fit <- lmFit(yfilt$E, GSE199841_design_mtx_no_covars)
fitE <-  eBayes(fit)
GSE199841_Top_table_no_covars <- limma::topTable(fit = fitE, coef = 2, adjust.method = 'fdr', number = Inf, confint = T, sort.by = 'none')


# Attach feature IDs, standard errors, and symbols in the fitted row order.
# Joining by probe ID misaligns standard errors when an ID occurs more than once.
GSE199841_Top_table_no_covars$ID <- rownames(yfilt$E)
GSE199841_Top_table_no_covars$SE <- sqrt(fitE$s2.post) * fit$stdev.unscaled[, 2]
GSE199841_Top_table_no_covars$`Gene Symbol` <- yfilt$genes$`Gene Symbol`
GSE199841_Top_table_no_covars <- GSE199841_Top_table_no_covars[order(GSE199841_Top_table_no_covars$P.Value), ]
GSE199841_Top_table_no_covars <- GSE199841_Top_table_no_covars[, c('ID', 'logFC', 'CI.L', 'CI.R', 'AveExpr', 't', 'P.Value', 'adj.P.Val', 'B', 'SE', 'Gene Symbol')]



# Save results
save(y, GSE199841_Top_table_covars, GSE199841_Top_table_no_covars, GSE199841_design_mtx_covars, GSE199841_design_mtx_no_covars, file = 'models/GSE199841_array_models.RData')
