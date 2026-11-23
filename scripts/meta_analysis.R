# Nine-cohort gene-level meta-analysis: A, B and active F.

if (!file.exists("scripts/meta_analysis.R")) {
  stop("Run this script from the repository root.")
}
dir.create("meta_analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("results/metaanalysis", showWarnings = FALSE, recursive = TRUE)

analysis_f_current_path <- "results/metaanalysis/Analysis_F_sensitivity.csv"
analysis_f_legacy_path <- "results/metaanalysis/Analysis_F_legacy_non_wtc_gse217320_excluded_mrs_inclusive.csv"
if (file.exists(analysis_f_current_path) && !file.exists(analysis_f_legacy_path)) {
  file.copy(analysis_f_current_path, analysis_f_legacy_path)
}

# Meta-analysis setup


library(data.table)
library(stringr)
library(dplyr)
library(stringi)
library(metafor)

# Harmonize gene symbols

harmonize_gene_symbols_dt <- function(dataset, ncbi_dataset) {

  setDT(dataset)
  setDT(ncbi_dataset)
  
  # Ignore the NCBI placeholder for missing synonyms.
  ncbi_dataset[Synonyms == "-", Synonyms := NA]
  

  ncbi_dataset[, Synonyms := strsplit(Synonyms, "\\|")]
  

  synonyms_expanded <- ncbi_dataset[!is.na(Synonyms), .(
    `Gene Symbol` = unlist(Synonyms),
    Standard_Symbol = Symbol
  ), by = Symbol][, Symbol := NULL]  # Drop extra Symbol column
  
  # Match official symbols and listed synonyms.
  lookup_table <<- rbindlist(
    list(
      ncbi_dataset[, .(`Gene Symbol` = Symbol, Standard_Symbol = Symbol)],  # Direct matches
      synonyms_expanded  # Expanded synonyms
    ),
    fill = TRUE
  )
  

  dataset <- merge(dataset, lookup_table, by = "Gene Symbol", all.x = TRUE) # now for each 'Gene_Symbol' there is 'Standard_Symbol'

  dataset <- dataset[!is.na(Standard_Symbol), ]

  dataset <- dataset[, `Gene Symbol` := Standard_Symbol]

  dataset <- dataset[, Standard_Symbol := NULL] 
  
  
  # Synonym mapping can produce duplicate probe IDs.
  dataset <- dataset[!duplicated(dataset$ID)]  

  
  return(dataset)
}

# NCBI gene-symbol reference

ncbi_dataset <- read.delim('data/reference/Homo_sapiens.gene_info', sep = '\t', header = T)
ncbi_dataset <- ncbi_dataset[, c('GeneID', 'Symbol', 'Synonyms')]


# GSE199841 (array)


load('models/GSE199841_array_models.RData') 


GSE199841_covars <-  GSE199841_Top_table_covars 
no_covars_GSE199841 <- GSE199841_Top_table_no_covars

rm(GSE199841_Top_table_covars, GSE199841_Top_table_no_covars, 
   GSE199841_design_mtx_covars, GSE199841_design_mtx_no_covars,
   y) # remove initial objects

GSE199841_covars$platform <- 'array'
GSE199841_covars$GEO <- 'GSE199841'

no_covars_GSE199841$platform <- 'array'
no_covars_GSE199841$GEO <- 'GSE199841'

GSE199841_covars <- harmonize_gene_symbols_dt(GSE199841_covars, ncbi_dataset)


no_covars_GSE199841 <- harmonize_gene_symbols_dt(no_covars_GSE199841, ncbi_dataset)


# GSE64814 (array)


load('models/GSE64814_array_models.RData') 

no_covars_GSE64814 <- GSE64814_Top_table_no_covars

rm(GSE64814_Top_table_no_covars, GSE64814_design_mtx_no_covars, 
   Eset_GSE64814) # remove initial objects

no_covars_GSE64814$platform <- 'array'
no_covars_GSE64814$GEO <- 'GSE64814_2'
colnames(no_covars_GSE64814)[11] <- 'Gene Symbol' # fix the colname

no_covars_GSE64814 <- harmonize_gene_symbols_dt(no_covars_GSE64814, ncbi_dataset)

# GSE67663 (array)


load('models/GSE67663_array_models.RData')


GSE67663_covars <-  GSE67663_Top_table_covars 
no_covars_GSE67663 <- GSE67663_Top_table_no_covars

rm(GSE67663_Top_table_covars, GSE67663_Top_table_no_covars) # remove initial objects


GSE67663_covars$platform <- 'array'
GSE67663_covars$GEO <- 'GSE67663'

no_covars_GSE67663$platform <- 'array'
no_covars_GSE67663$GEO <- 'GSE67663'

GSE67663_covars <- harmonize_gene_symbols_dt(GSE67663_covars, ncbi_dataset)


no_covars_GSE67663 <- harmonize_gene_symbols_dt(no_covars_GSE67663, ncbi_dataset)

# GSE81761 (array)


load('models/GSE81761_array_models.RData')


GSE81761_covars <-  GSE81761_Top_table_covars 
no_covars_GSE81761 <- GSE81761_Top_table_no_covars

rm(GSE81761_Top_table_covars, GSE81761_Top_table_no_covars, 
   Eset_GSE81761, GSE81761_design_mtx_covars, 
   GSE81761_design_mtx_no_covars) # remove initial objects

GSE81761_covars$platform <- 'array'
GSE81761_covars$GEO <- 'GSE81761'

no_covars_GSE81761$platform <- 'array'
no_covars_GSE81761$GEO <- 'GSE81761'

GSE81761_covars <- harmonize_gene_symbols_dt(GSE81761_covars, ncbi_dataset)


no_covars_GSE81761 <- harmonize_gene_symbols_dt(no_covars_GSE81761, ncbi_dataset)

# GSE64814 (RNAseq)


load('models/rnaseq_GSE64814_models.RData') 

seq_no_covars_GSE64814 <- GSE64814_RNAseq_Top_table_no_covars

rm(GSE64814_RNAseq_Top_table_no_covars) # remove initial objects

seq_no_covars_GSE64814$platform <- 'RNAseq'
seq_no_covars_GSE64814$GEO <- 'GSE64814_1'

seq_no_covars_GSE64814 <- harmonize_gene_symbols_dt(seq_no_covars_GSE64814, ncbi_dataset)

# GSE109409 (RNA-seq)

load('models/rnaseq_GSE109409_models.RData')


seq_GSE109409_covars <-  GSE109409_Top_table_covars
seq_no_covars_GSE109409 <- GSE109409_Top_table_no_covars

rm(GSE109409_Top_table_covars, GSE109409_Top_table_no_covars) # remove initial objects

seq_GSE109409_covars$platform <- 'RNAseq'
seq_GSE109409_covars$GEO <- 'GSE109409'

seq_no_covars_GSE109409$platform <- 'RNAseq'
seq_no_covars_GSE109409$GEO <- 'GSE109409'

seq_GSE109409_covars <- harmonize_gene_symbols_dt(seq_GSE109409_covars, ncbi_dataset)


seq_no_covars_GSE109409 <- harmonize_gene_symbols_dt(seq_no_covars_GSE109409, ncbi_dataset)

# GSE164877 (RNAseq)

load('models/rnaseq_GSE164877_models.RData')


seq_GSE164877_covars <-  GSE164877_Top_table_covars
seq_no_covars_GSE164877 <- GSE164877_Top_table_no_covars

rm(GSE164877_Top_table_covars, GSE164877_Top_table_no_covars) # remove initial objects

seq_GSE164877_covars$platform <- 'RNAseq'
seq_GSE164877_covars$GEO <- 'GSE164877'

seq_no_covars_GSE164877$platform <- 'RNAseq'
seq_no_covars_GSE164877$GEO <- 'GSE164877'

seq_GSE164877_covars <- harmonize_gene_symbols_dt(seq_GSE164877_covars, ncbi_dataset)


seq_no_covars_GSE164877 <- harmonize_gene_symbols_dt(seq_no_covars_GSE164877 , ncbi_dataset)


# GSE217320 (RNAseq)

load('models/rnaseq_GSE217320_models.RData')


seq_no_covars_GSE217320 <- GSE217320_Top_table_no_covars

rm(GSE217320_Top_table_no_covars) # remove initial objects

seq_no_covars_GSE217320$platform <- 'RNAseq'
seq_no_covars_GSE217320$GEO <- 'GSE217320'

seq_no_covars_GSE217320 <- harmonize_gene_symbols_dt(seq_no_covars_GSE217320, ncbi_dataset)

# GSE97356 (RNAseq)

load('models/rnaseq_GSE97356_models.RData')


seq_no_covars_GSE97356 <- GSE97356_Top_table_no_covars

rm(GSE97356_Top_table_no_covars) # remove initial objects

seq_no_covars_GSE97356$platform <- 'RNAseq'
seq_no_covars_GSE97356$GEO <- 'GSE97356'

seq_no_covars_GSE97356 <- harmonize_gene_symbols_dt(seq_no_covars_GSE97356, ncbi_dataset)

# Fit each gene across cohorts

gene_meta_analysis <- function(data) {
  required <- c("Gene Symbol", "avgLog2FC", "maxSE")
  missing <- setdiff(required, names(data))
  if (length(missing)) {
    stop("Meta-analysis input is missing required columns: ",
         paste(missing, collapse = ", "))
  }

  # Group once per gene; avoid repeated full-table scans.


  data <- data[is.finite(data$avgLog2FC) &
                 is.finite(data$maxSE) & data$maxSE > 0, , drop = FALSE]
  gene_names <- unique(as.character(data[["Gene Symbol"]]))
  by_gene <- split(
    data,
    factor(data[["Gene Symbol"]], levels = gene_names),
    drop = TRUE
  )
  fit_one <- function(tmp_df_genes, gene_name) {
    if (nrow(tmp_df_genes) < 5) {
      return(NULL)
    }
    yi <- as.numeric(tmp_df_genes$avgLog2FC)
    vi <- as.numeric(tmp_df_genes$maxSE)^2
    k <- length(yi)
    centered <- yi - mean(yi)
    tau2_0 <- sum(centered^2) / k
    wi_0 <- 1 / (vi + tau2_0)
    rss_0 <- sum(wi_0 * centered^2) -
      sum(wi_0 * centered)^2 / sum(wi_0)
    tau2 <- max(0, tau2_0 * rss_0 / (k - 1))
    wi <- 1 / (vi + tau2)
    beta <- sum(wi * yi) / sum(wi)
    meta_se <- sqrt(1 / sum(wi))
    # Q uses fixed-effect weights; pooled beta and SE use SJ random-effects weights.

    wi_fixed <- 1 / vi
    beta_fixed <- sum(wi_fixed * yi) / sum(wi_fixed)
    q <- sum(wi_fixed * (yi - beta_fixed)^2)
    trace_p <- sum(wi_fixed) - sum(wi_fixed^2) / sum(wi_fixed)
    vt <- (k - 1) / trace_p
    i2 <- 100 * tau2 / (vt + tau2)
    h2 <- tau2 / vt + 1
    data.frame(
      Gene = gene_name,
      Meta_LFc = beta,
      Meta_SE = meta_se,
      Meta_Pval = 2 * pnorm(abs(beta / meta_se), lower.tail = FALSE),
      Tau2 = tau2,
      I2 = i2,
      H2 = h2,
      Q = q,
      Q_p = pchisq(q, df = k - 1, lower.tail = FALSE),
      stringsAsFactors = FALSE
    )
  }

  worker_text <- Sys.getenv("META_ANALYSIS_WORKERS", "4")
  workers <- suppressWarnings(as.integer(worker_text))
  if (!is.finite(workers) || workers < 1L) workers <- 1L
  available <- parallel::detectCores(logical = FALSE)
  if (is.na(available) || available < 1L) available <- 1L
  workers <- min(workers, available, length(by_gene))

  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("by_gene", "fit_one"), envir = environment())
    results <- parallel::parLapply(
      cl,
      seq_along(by_gene),
      function(i) fit_one(by_gene[[i]], names(by_gene)[i])
    )
  } else {
    results <- lapply(
      seq_along(by_gene),
      function(i) fit_one(by_gene[[i]], names(by_gene)[i])
    )
  }
  results <- Filter(Negate(is.null), results)
  if (!length(results)) {
    return(data.frame(
      Gene = character(), Meta_LFc = numeric(), Meta_SE = numeric(),
      Meta_Pval = numeric(), Tau2 = numeric(), I2 = numeric(),
      H2 = numeric(), Q = numeric(), Q_p = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  data.table::rbindlist(results)
}


# Label nominal and FDR evidence tiers

annotate_meta_results <- function(meta_df) {
  meta_df <- meta_df %>%
    dplyr::mutate(
      Meta_Pval = as.numeric(Meta_Pval),
      Meta_LFc = as.numeric(Meta_LFc),
      Meta_FDR = p.adjust(Meta_Pval, method = "BH"),
      abs_Meta_LFc = abs(Meta_LFc),
      sig_nominal = Meta_Pval < 0.05,
      sig_nominal_lfc = Meta_Pval < 0.05 & abs_Meta_LFc >= 0.1,
      sig_fdr_05 = Meta_FDR < 0.05 & abs_Meta_LFc >= 0.1,
      sig_fdr_10 = Meta_FDR < 0.10 & abs_Meta_LFc >= 0.1,
      sig_fdr_15 = Meta_FDR < 0.15 & abs_Meta_LFc >= 0.1,
      sig_fdr_20 = Meta_FDR < 0.20 & abs_Meta_LFc >= 0.1,
      sig_tier = dplyr::case_when(
        Meta_FDR < 0.05 & abs_Meta_LFc >= 0.1 ~ "FDR<0.05",
        Meta_FDR < 0.10 & abs_Meta_LFc >= 0.1 ~ "FDR<0.10",
        Meta_FDR < 0.15 & abs_Meta_LFc >= 0.1 ~ "FDR<0.15",
        Meta_FDR < 0.20 & abs_Meta_LFc >= 0.1 ~ "FDR<0.20",
        Meta_Pval < 0.05 & abs_Meta_LFc >= 0.1 ~ "Nominal_only",
        TRUE ~ "Not_significant"
      )
    )
  
  return(meta_df)
}

# Select one probe per cohort and gene

# Prefer the highest average expression; break ties by probe ID.
# Keep each probe's effect and SE paired.
# Downstream code uses the legacy avgLog2FC/maxSE aliases.

select_representative_probe <- function(df) {
  required <- c("Gene Symbol", "ID", "AveExpr", "logFC", "SE", "P.Value", "adj.P.Val")
  missing <- setdiff(required, names(df))
  if (length(missing)) {
    stop("Probe table is missing required columns: ", paste(missing, collapse = ", "))
  }

  gene <- trimws(as.character(df$`Gene Symbol`))
  probe <- as.character(df$ID)
  keep <- !is.na(gene) & nzchar(gene) &
    !is.na(probe) & nzchar(probe) &
    is.finite(df$AveExpr) & is.finite(df$logFC) &
    is.finite(df$SE) & df$SE > 0
  df <- df[keep, , drop = FALSE]
  gene <- gene[keep]
  probe <- probe[keep]
  if (!nrow(df)) {
    stop("Probe table has no finite, usable rows after filtering.")
  }

  ord <- order(gene, -df$AveExpr, probe)
  df <- df[ord, , drop = FALSE]
  gene <- gene[ord]
  probe <- probe[ord]
  keep_first <- !duplicated(gene)
  safe_min <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) min(x) else NA_real_
  }
  min_pval <- tapply(df$P.Value, gene, safe_min)
  min_padj <- tapply(df$adj.P.Val, gene, safe_min)
  selected_genes <- gene[keep_first]

  out <- data.frame(
    `Gene Symbol` = selected_genes,
    avgLog2FC = as.numeric(df$logFC[keep_first]),
    maxSE = as.numeric(df$SE[keep_first]),
    minPval = as.numeric(min_pval[selected_genes]),
    minPadj = as.numeric(min_padj[selected_genes]),
    selected_probe = probe[keep_first],
    AveExpr = as.numeric(df$AveExpr[keep_first]),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if ("platform" %in% names(df)) out$platform <- df$platform[1]
  if ("GEO" %in% names(df)) out$GEO <- df$GEO[1]
  out
}


# Analysis A: primary all-cohort model

# Use adjusted cohort estimates where available.
with_covars_dfs_full_list <- list(GSE81761_covars, 
                                  GSE199841_covars, 
                                  seq_GSE109409_covars, 
                                  seq_no_covars_GSE164877,
                                  no_covars_GSE64814, 
                                  seq_no_covars_GSE64814,
                                  seq_no_covars_GSE97356,  
                                  seq_no_covars_GSE217320, 
                                  GSE67663_covars)


# Keep cohort rows for summary statistics.

metaA_sumstat <- do.call(rbind, with_covars_dfs_full_list)

with_covars_combined_df_averaged <- lapply(with_covars_dfs_full_list, select_representative_probe)
with_covars_combined_df_averaged <- do.call(rbind, with_covars_combined_df_averaged) # into dataframe

metaA <- gene_meta_analysis(with_covars_combined_df_averaged)

# Analysis B: unadjusted all-cohort sensitivity


no_covars_dfs_full_list <- list(no_covars_GSE199841, 
                                no_covars_GSE64814, 
                                no_covars_GSE67663,
                                no_covars_GSE81761, 
                                seq_no_covars_GSE109409, 
                                seq_no_covars_GSE164877,
                                seq_no_covars_GSE217320, 
                                seq_no_covars_GSE64814,
                                seq_no_covars_GSE97356)


# Keep cohort rows for summary statistics.

combined_no_covars_df_unaveraged <- do.call(rbind, no_covars_dfs_full_list)

combined_no_covars_df_averaged <- lapply(no_covars_dfs_full_list, select_representative_probe)
combined_no_covars_df_averaged <- do.call(rbind, combined_no_covars_df_averaged)


metaB <- gene_meta_analysis(combined_no_covars_df_averaged)

# Active F: military/combat-context sensitivity

# Five military/combat cohorts; WTC and civilian sources excluded.

covars_list2 <- list(GSE81761_covars, 
                     seq_GSE109409_covars,
                     seq_no_covars_GSE217320,
                     no_covars_GSE64814, 
                     seq_no_covars_GSE64814) # all variables with 2 in the end are part of sensitivity analysis

analysisF_context_definition <- data.frame(
  analysis_id = "F",
  context_id = "military_combat_context_sensitivity",
  output_current = analysis_f_current_path,
  output_active_copy = "results/metaanalysis/Analysis_F_military_combat_sensitivity.csv",
  output_legacy = analysis_f_legacy_path,
  included_cohorts = "GSE109409;GSE81761;GSE217320;GSE64814_1;GSE64814_2",
  excluded_cohorts = "GSE97356;GSE164877;GSE199841;GSE67663",
  exclusion_reason = paste(
    "Excludes WTC/chronic cohorts and civilian/non-military cohorts;",
    "includes MRS/Breen-overlap cohorts, so this is not Breen-independent validation."
  ),
  min_studies_required = 5,
  model = "metafor::rma.uni method=SJ weighted=TRUE; BH FDR over active F genes",
  stringsAsFactors = FALSE
)


# Keep cohort rows for summary statistics.

covars_unaveraged2 <- do.call(rbind, covars_list2)

covars_averaged2 <- lapply(covars_list2, select_representative_probe)
for_metaF_averaged <- do.call(rbind, covars_averaged2)


metaF <- gene_meta_analysis(for_metaF_averaged)

# Summary statistics

summarize_selected_rows <- function(selected) {
  selected %>%
    dplyr::transmute(
      Gene = `Gene Symbol`,
      p_nom = minPval,
      p_adj = minPadj,
      direction = dplyr::if_else(avgLog2FC > 0, "Up", "Down")
    ) %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      n_Pnom = sum(p_nom <= 0.05, na.rm = TRUE),
      n_Padj = sum(p_adj <= 0.05, na.rm = TRUE),
      n_Upreg = sum(direction == "Up", na.rm = TRUE),
      n_Downreg = sum(direction == "Down", na.rm = TRUE),
      .groups = "drop"
    )
}

metaA_sumstat <- summarize_selected_rows(with_covars_combined_df_averaged)
metaA <- annotate_meta_results(dplyr::inner_join(metaA, metaA_sumstat, by = "Gene"))

metaB_sumstat <- summarize_selected_rows(combined_no_covars_df_averaged)
metaB <- annotate_meta_results(dplyr::inner_join(metaB, metaB_sumstat, by = "Gene"))

metaF_sumstat <- summarize_selected_rows(for_metaF_averaged)
metaF <- annotate_meta_results(dplyr::inner_join(metaF, metaF_sumstat, by = "Gene"))

# Save model objects and tables

save(metaA, metaB, metaF,
     metaA_sumstat, metaB_sumstat, metaF_sumstat,
     analysisF_context_definition,
     combined_no_covars_df_averaged, with_covars_combined_df_averaged, 
     for_metaF_averaged, file = 'meta_analysis/meta_results.RData')

write.csv(metaA, 'results/metaanalysis/Analysis_A_all9_adjusted.csv', row.names = FALSE)
write.csv(metaB, 'results/metaanalysis/Analysis_B_all9_unadjusted.csv', row.names = FALSE)
write.csv(metaF, analysis_f_current_path, row.names = FALSE)
write.csv(metaF, 'results/metaanalysis/Analysis_F_military_combat_sensitivity.csv', row.names = FALSE)
write.csv(analysisF_context_definition,
          'results/metaanalysis/Analysis_F_context_definition.csv',
          row.names = FALSE)
