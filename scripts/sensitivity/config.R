fdr_config <- local({
  repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  expected <- file.path(repo_root, "meta_analysis", "meta_results.RData")
  if (!file.exists(expected)) {
    stop("Run the workflow from the repository root.")
  }

  exp_root <- file.path(repo_root, "work", "sensitivity")
  result_root <- file.path(repo_root, "results", "experimental_fdr")
  figure_root <- file.path(repo_root, "figures", "experimental_fdr")

  list(
    repo_root = repo_root,
    exp_root = exp_root,
    result_root = result_root,
    figure_root = figure_root,
    cache_root = file.path(exp_root, "cache"),
    gene_set_root = file.path(exp_root, "gene_sets"),
    cohort_root = file.path(exp_root, "cohorts"),
    log_root = file.path(result_root, "logs"),
    manifest_root = file.path(result_root, "manifests"),
    seed = 20260613L,
    null_iterations = 5000L,
    transcriptome_null_iterations = 0L,
    parallel_workers = as.integer(Sys.getenv("FDR_PARALLEL_WORKERS", "4")),
    min_studies = 5L,
    complete_case = c(A = 9L, F = 5L),
    inflation_type1_limit = 0.06,
    inflation_lambda_limit = 1.10,
    msigdb_version = "2026.1.Hs",
    hallmark_url = paste0(
      "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/",
      "h.all.v2026.1.Hs.symbols.gmt"
    ),
    reactome_url = paste0(
      "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/",
      "c2.cp.reactome.v2026.1.Hs.symbols.gmt"
    ),
    hallmark_fdr_significant = 0.05,
    hallmark_fdr_suggestive = 0.10,
    min_gene_set_size = 15L,
    max_gene_set_size = 500L
  )
})

if (requireNamespace("renv", quietly = TRUE)) {
  renv_library_path <- get("library", renv::paths)(
    project = fdr_config$exp_root
  )
  if (dir.exists(renv_library_path)) {
    .libPaths(unique(c(renv_library_path, .libPaths())))
  }
}

fdr_cohort_specs <- data.frame(
  cohort = c(
    "GSE81761", "GSE199841", "GSE109409", "GSE164877", "GSE64814_2",
    "GSE64814_1", "GSE97356", "GSE217320", "GSE67663"
  ),
  platform = c(
    "array", "array", "RNAseq", "RNAseq", "array",
    "RNAseq", "RNAseq", "RNAseq", "array"
  ),
  model_file = c(
    "models/GSE81761_array_models.RData",
    "models/GSE199841_array_models.RData",
    "models/rnaseq_GSE109409_models.RData",
    "models/rnaseq_GSE164877_models.RData",
    "models/GSE64814_array_models.RData",
    "models/rnaseq_GSE64814_models.RData",
    "models/rnaseq_GSE97356_models.RData",
    "models/rnaseq_GSE217320_models.RData",
    "models/GSE67663_array_models.RData"
  ),
  adjusted_object = c(
    "GSE81761_Top_table_covars",
    "GSE199841_Top_table_covars",
    "GSE109409_Top_table_covars",
    "GSE164877_Top_table_no_covars",
    "GSE64814_Top_table_no_covars",
    "GSE64814_RNAseq_Top_table_no_covars",
    "GSE97356_Top_table_no_covars",
    "GSE217320_Top_table_no_covars",
    "GSE67663_Top_table_covars"
  ),
  unadjusted_object = c(
    "GSE81761_Top_table_no_covars",
    "GSE199841_Top_table_no_covars",
    "GSE109409_Top_table_no_covars",
    "GSE164877_Top_table_no_covars",
    "GSE64814_Top_table_no_covars",
    "GSE64814_RNAseq_Top_table_no_covars",
    "GSE97356_Top_table_no_covars",
    "GSE217320_Top_table_no_covars",
    "GSE67663_Top_table_no_covars"
  ),
  in_F = c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)
