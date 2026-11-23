# Check analysis inputs and file interfaces without running models.

if (!file.exists("scripts/meta_analysis.R")) {
  stop("Run this script from the repository root.")
}

failures <- character()
report <- function(name, result, detail = "") {
  cat(sprintf("%-28s %-15s %s\n", name, result, detail))
  if (identical(result, "FAIL")) {
    failures <<- c(failures, name)
  }
}

nonempty <- function(path) {
  file.exists(path) && !dir.exists(path) &&
    is.finite(file.info(path)$size) && file.info(path)$size > 0
}

read_header <- function(path, separator = "\t") {
  line <- readLines(path, n = 1L, warn = FALSE)
  if (!length(line)) stop("Empty header")
  strsplit(line, separator, fixed = TRUE)[[1L]]
}

scripts <- c(
  "scripts/preprocessing/GSE109409.R",
  "scripts/preprocessing/GSE164877.R",
  "scripts/preprocessing/GSE199841.R",
  "scripts/preprocessing/GSE217320.R",
  "scripts/preprocessing/GSE64814_RNAseq.R",
  "scripts/preprocessing/GSE64814_microarray.R",
  "scripts/preprocessing/GSE67663.R",
  "scripts/preprocessing/GSE81761.R",
  "scripts/preprocessing/GSE97356.R",
  "scripts/meta_analysis.R",
  "scripts/sensitivity/config.R",
  "scripts/sensitivity/utils_io.R",
  "scripts/sensitivity/utils_meta.R",
  "scripts/sensitivity/utils_pathways.R",
  "scripts/sensitivity/stage1_statistical_audit.R",
  "scripts/sensitivity/stage2_ranked_pathways.R"
)

syntax_errors <- vapply(scripts, function(path) {
  if (!nonempty(path)) return("missing script")
  tryCatch({
    parse(file = path)
    ""
  }, error = function(e) conditionMessage(e))
}, character(1))
if (all(!nzchar(syntax_errors))) {
  report("Analysis scripts", "PASS", "16 files parse successfully")
} else {
  for (path in names(syntax_errors)[nzchar(syntax_errors)]) {
    report(path, "FAIL", syntax_errors[[path]])
  }
}

count_files <- c(
  GSE109409_raw_counts_GRCh38.p13_NCBI.tsv = 85L,
  GSE164877_raw_counts_GRCh38.p13_NCBI.tsv = 226L,
  GSE217320_raw_counts_GRCh38.p13_NCBI.tsv = 207L,
  GSE64813_raw_counts_GRCh38.p13_NCBI.tsv = 188L,
  GSE97356_raw_counts_GRCh38.p13_NCBI.tsv = 324L
)

for (filename in names(count_files)) {
  path <- file.path("data", "counts", filename)
  if (!nonempty(path)) {
    report(filename, "FAIL", "count file missing or empty")
    next
  }
  error <- tryCatch({
    lines <- readLines(path, n = 2L, warn = FALSE)
    if (length(lines) < 2L) stop("Missing first data row")
    fields <- strsplit(lines[[1L]], "\t", fixed = TRUE)[[1L]]
    values <- strsplit(lines[[2L]], "\t", fixed = TRUE)[[1L]]
    if (fields[[1L]] != "GeneID") stop("First column is not GeneID")
    if (length(fields) - 1L != count_files[[filename]]) {
      stop("Unexpected number of sample columns")
    }
    if (anyDuplicated(fields) || !all(grepl("^GSM[0-9]+$", fields[-1L]))) {
      stop("Invalid or repeated GSM sample identifiers")
    }
    if (length(values) != length(fields) ||
        !all(grepl("^[0-9]+$", values))) {
      stop("First data row is not an integer-count row")
    }
    ""
  }, error = function(e) conditionMessage(e))
  report(filename, if (nzchar(error)) "FAIL" else "PASS",
         if (nzchar(error)) error else "header and one count row checked")
}

annotation <- "data/reference/Human.GRCh38.p13.annot.tsv"
if (!nonempty(annotation)) {
  report("NCBI count annotation", "FAIL", "file missing or empty")
} else {
  error <- tryCatch({
    fields <- read_header(annotation)
    if (!all(c("GeneID", "Symbol", "GeneType") %in% fields)) {
      stop("Required annotation fields are missing")
    }
    ""
  }, error = function(e) conditionMessage(e))
  report("NCBI count annotation", if (nzchar(error)) "FAIL" else "PASS",
         if (nzchar(error)) error else "required header fields present")
}

gene_info <- "data/reference/Homo_sapiens.gene_info"
if (!nonempty(gene_info)) {
  report("NCBI gene information", "NOT PRESENT",
         "required for meta-analysis; no download attempted")
} else {
  error <- tryCatch({
    if (!all(c("GeneID", "Symbol", "Synonyms") %in% read_header(gene_info))) {
      stop("Required gene-information fields are missing")
    }
    ""
  }, error = function(e) conditionMessage(e))
  report("NCBI gene information", if (nzchar(error)) "FAIL" else "PASS",
         if (nzchar(error)) error else "required header fields present")
}

packages <- c(
  "GEOquery", "limma", "edgeR", "oligo", "affy", "R.utils",
  "dplyr", "stringi", "stringr", "data.table", "metafor",
  "fgsea", "BiocParallel", "digest"
)
missing_packages <- packages[
  !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
]
report("R dependencies",
       if (length(missing_packages)) "NOT INSTALLED" else "PASS",
       if (length(missing_packages)) paste(missing_packages, collapse = ", ")
       else "required packages are available")

model_files <- c(
  "models/GSE81761_array_models.RData",
  "models/GSE199841_array_models.RData",
  "models/rnaseq_GSE109409_models.RData",
  "models/rnaseq_GSE164877_models.RData",
  "models/GSE64814_array_models.RData",
  "models/rnaseq_GSE64814_models.RData",
  "models/rnaseq_GSE97356_models.RData",
  "models/rnaseq_GSE217320_models.RData",
  "models/GSE67663_array_models.RData"
)
found_models <- vapply(model_files, nonempty, logical(1))
report("Nine cohort model files",
       if (all(found_models)) "PASS" else "NOT GENERATED",
       sprintf("%d of %d nonempty; none loaded", sum(found_models),
               length(model_files)))

check_output <- function(label, path, required = NULL) {
  if (!file.exists(path)) {
    report(label, "NOT GENERATED", "output absent; no computation attempted")
    return(invisible(NULL))
  }
  if (!nonempty(path)) {
    report(label, "FAIL", "existing output is empty")
    return(invisible(NULL))
  }
  if (is.null(required)) {
    report(label, "PASS", "file exists; content not loaded")
    return(invisible(NULL))
  }
  error <- tryCatch({
    columns <- names(utils::read.csv(path, nrows = 0L,
                                     check.names = FALSE))
    missing <- setdiff(required, columns)
    if (length(missing)) stop(paste("Missing columns:", paste(missing, collapse = ", ")))
    ""
  }, error = function(e) conditionMessage(e))
  report(label, if (nzchar(error)) "FAIL" else "PASS",
         if (nzchar(error)) error else "header only; no analysis run")
}

check_output("Meta-analysis RData", "meta_analysis/meta_results.RData")
meta_columns <- c("Gene", "Meta_LFc", "Meta_SE", "Meta_Pval", "Meta_FDR")
check_output("Analysis A table", "results/metaanalysis/Analysis_A_all9_adjusted.csv",
             meta_columns)
check_output("Analysis B table", "results/metaanalysis/Analysis_B_all9_unadjusted.csv",
             meta_columns)
check_output("Analysis F table", "results/metaanalysis/Analysis_F_sensitivity.csv",
             meta_columns)
check_output("Stage 1 calibration",
             "results/experimental_fdr/stage1_null_calibration.csv",
             c("analysis", "model_id", "inferentially_eligible"))
check_output("Stage 2 pathways",
             "results/experimental_fdr/stage2_ranked_pathway_results.csv",
             c("analysis", "collection", "method", "pathway", "effect",
               "p_value", "fdr"))

# Exercise two pathway helper functions on four synthetic results.
smoke_error <- tryCatch({
  statements <- as.list(parse(
    file = "scripts/sensitivity/utils_pathways.R"
  ))
  selected <- Filter(function(x) {
    is.call(x) && identical(x[[1L]], as.name("<-")) &&
      is.symbol(x[[2L]]) &&
      as.character(x[[2L]]) %in% c("meta_rank_statistic", "apply_pathway_bh")
  }, statements)
  if (length(selected) != 2L) stop("Pathway helper definitions not found")
  isolated <- new.env(parent = globalenv())
  isolated$fdr_config <- list(
    hallmark_fdr_significant = 0.05,
    hallmark_fdr_suggestive = 0.10
  )
  for (statement in selected) eval(statement, envir = isolated)
  ranked <- isolated$meta_rank_statistic(data.frame(
    Gene = c("UP", "DOWN"), Meta_LFc = c(2, -2), Meta_SE = c(1, 1)
  ))
  if (!(ranked[["UP"]] > 0 && ranked[["DOWN"]] < 0)) {
    stop("Ranked effects have incorrect directions")
  }
  tiny <- data.frame(
    analysis = c("A", "A", "B", "B"),
    collection = "Hallmark",
    method = "fgseaMultilevel",
    p_value = c(0.01, 0.04, 0.01, 0.50)
  )
  adjusted <- isolated$apply_pathway_bh(tiny)
  if (!isTRUE(all.equal(adjusted$fdr, c(0.02, 0.04, 0.02, 0.50)))) {
    stop("BH adjustment did not respect analysis families")
  }
  ""
}, error = function(e) conditionMessage(e))
report("Tiny pathway functions", if (nzchar(smoke_error)) "FAIL" else "PASS",
       if (nzchar(smoke_error)) smoke_error else "2 genes and 4 p-values")

cat("\nNo models, simulations, meta-analyses, pathways or downloads were run.\n")
if (length(failures)) {
  stop("Checks failed: ", paste(unique(failures), collapse = "; "),
       call. = FALSE)
}
cat("Checks complete. Missing generated outputs have not been computed.\n")
