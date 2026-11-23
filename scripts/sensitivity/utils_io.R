source("scripts/sensitivity/config.R")

ensure_experiment_dirs <- function() {
  dirs <- c(
    fdr_config$exp_root,
    file.path(fdr_config$exp_root, "R"),
    file.path(fdr_config$exp_root, "tests"),
    file.path(fdr_config$exp_root, "tests", "testthat"),
    file.path(fdr_config$exp_root, "renv"),
    fdr_config$result_root,
    fdr_config$figure_root,
    fdr_config$cache_root,
    fdr_config$gene_set_root,
    fdr_config$cohort_root,
    fdr_config$log_root,
    fdr_config$manifest_root
  )
  invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

relative_path <- function(path) {
  root <- paste0(normalizePath(fdr_config$repo_root, winslash = "/"), "/")
  sub(paste0("^", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", root)), "",
      normalizePath(path, winslash = "/", mustWork = FALSE))
}

protected_files <- function() {
  root <- fdr_config$repo_root
  fixed <- c(
    file.path(root, "meta_analysis", "meta_results.RData"),
    file.path(root, "results", "ptsd_manuscript_BBI_revision1.md"),
    file.path(root, "REVIEWER_RESPONSE.md"),
    list.files(file.path(root, "models"), recursive = TRUE, full.names = TRUE),
    list.files(file.path(root, "R"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE),
    list.files(file.path(root, "results", "metaanalysis"), recursive = TRUE, full.names = TRUE),
    list.files(file.path(root, "results", "supplementary"), recursive = TRUE, full.names = TRUE)
  )
  submission <- list.files(
    file.path(root, "results"),
    pattern = "\\.(docx|xlsx|pdf)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  files <- unique(c(fixed, submission))
  files[file.exists(files) & !dir.exists(files)]
}

sha256_file <- function(path) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Package 'digest' is required for SHA-256 manifests.")
  }
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

write_hash_manifest <- function(stage, position) {
  ensure_experiment_dirs()
  files <- sort(protected_files())
  info <- file.info(files)
  manifest <- data.frame(
    path = vapply(files, relative_path, character(1)),
    bytes = unname(info$size),
    modified_utc = format(info$mtime, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    sha256 = vapply(files, sha256_file, character(1)),
    stringsAsFactors = FALSE
  )
  out <- file.path(
    fdr_config$manifest_root,
    paste0(stage, "_", position, "_protected_sha256.csv")
  )
  utils::write.csv(manifest, out, row.names = FALSE, na = "")
  manifest
}

compare_hash_manifests <- function(before, after, stage) {
  merged <- merge(before, after, by = "path", all = TRUE, suffixes = c("_before", "_after"))
  changed <- merged[
    is.na(merged$sha256_before) |
      is.na(merged$sha256_after) |
      merged$sha256_before != merged$sha256_after,
    ,
    drop = FALSE
  ]
  out <- file.path(fdr_config$manifest_root, paste0(stage, "_protected_changes.csv"))
  utils::write.csv(changed, out, row.names = FALSE, na = "")
  if (nrow(changed) > 0L) {
    stop(
      "Protected files changed during ", stage, ": ",
      paste(changed$path, collapse = ", ")
    )
  }
  invisible(changed)
}

run_guarded_stage <- function(stage, code) {
  ensure_experiment_dirs()
  before <- write_hash_manifest(stage, "before")
  warnings <- character()
  error <- NULL
  started <- Sys.time()

  value <- tryCatch(
    withCallingHandlers(
      force(code),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      error <<- conditionMessage(e)
      NULL
    }
  )

  after <- write_hash_manifest(stage, "after")
  compare_hash_manifests(before, after, stage)

  log_lines <- c(
    paste("stage:", stage),
    paste("started_utc:", format(started, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
    paste("finished_utc:", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
    paste("seed:", fdr_config$seed),
    paste("status:", if (is.null(error)) "success" else "failed"),
    if (length(warnings)) c("warnings:", paste0("- ", unique(warnings))) else "warnings: none",
    if (!is.null(error)) c("error:", error) else "error: none"
  )
  writeLines(log_lines, file.path(fdr_config$log_root, paste0(stage, ".log")))

  if (!is.null(error)) {
    stop(error, call. = FALSE)
  }
  invisible(value)
}

write_package_manifest <- function() {
  packages <- c(
    "Biobase", "digest", "edgeR", "fgsea", "GEOquery", "GSVA", "limma",
    "metafor", "MCPcounter", "renv", "sva"
  )
  versions <- vapply(
    packages,
    function(pkg) {
      if (requireNamespace(pkg, quietly = TRUE)) {
        as.character(utils::packageVersion(pkg))
      } else {
        NA_character_
      }
    },
    character(1)
  )
  manifest <- data.frame(
    package = packages,
    installed = !is.na(versions),
    version = versions,
    stringsAsFactors = FALSE
  )
  utils::write.csv(
    manifest,
    file.path(fdr_config$result_root, "package_versions.csv"),
    row.names = FALSE,
    na = ""
  )
  writeLines(
    capture.output(sessionInfo()),
    file.path(fdr_config$result_root, "sessionInfo.txt")
  )
  manifest
}
