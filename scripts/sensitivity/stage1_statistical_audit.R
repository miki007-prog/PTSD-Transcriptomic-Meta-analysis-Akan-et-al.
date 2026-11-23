source("scripts/sensitivity/utils_meta.R")

run_guarded_stage("stage1_statistical_audit", {
  if (!requireNamespace("metafor", quietly = TRUE)) {
    stop("Package 'metafor' is required.")
  }
  set.seed(fdr_config$seed)
  env <- load_meta_objects()
  lookup <- read_gene_symbol_lookup()

  current <- list(
    A = get("with_covars_combined_df_averaged", envir = env),
    B = get("combined_no_covars_df_averaged", envir = env),
    F = get("for_metaF_averaged", envir = env)
  )
  saved <- list(
    A = get("metaA", envir = env),
    B = get("metaB", envir = env),
    F = get("metaF", envir = env)
  )

  input_diagnostics <- do.call(rbind, lapply(names(current), function(analysis) {
    diagnose_input_dataset(current[[analysis]], analysis, "canonical_min5")
  }))

  model_grid <- do.call(rbind, lapply(names(current), function(analysis) {
    run_meta_grid(current[[analysis]], analysis, "canonical_min5")
  }))

  reproduction <- do.call(rbind, lapply(names(saved), function(analysis) {
    observed <- model_grid[
      model_grid$analysis == analysis &
        model_grid$variant == "canonical_min5" &
        model_grid$model_id == "SJ_z",
      c("Gene", "estimate", "se", "p_value")
    ]
    reference <- saved[[analysis]][, c("Gene", "Meta_LFc", "Meta_SE", "Meta_Pval")]
    comparison <- merge(reference, observed, by = "Gene", all = TRUE)
    data.frame(
      analysis = analysis,
      reference_genes = nrow(reference),
      reproduced_genes = nrow(observed),
      missing_or_extra_genes = sum(!stats::complete.cases(comparison)),
      maximum_abs_effect_difference = max(
        abs(comparison$Meta_LFc - comparison$estimate), na.rm = TRUE
      ),
      maximum_abs_se_difference = max(
        abs(comparison$Meta_SE - comparison$se), na.rm = TRUE
      ),
      maximum_abs_p_difference = max(
        abs(comparison$Meta_Pval - comparison$p_value), na.rm = TRUE
      ),
      exact_within_1e_10 = all(
        abs(comparison$Meta_LFc - comparison$estimate) < 1e-10 &
          abs(comparison$Meta_SE - comparison$se) < 1e-10 &
          abs(comparison$Meta_Pval - comparison$p_value) < 1e-10,
        na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  }))

  high_probe <- lapply(c("A", "B", "F"), function(analysis) {
    out <- build_highest_expression_dataset(analysis, lookup)
    utils::write.csv(
      out,
      file.path(fdr_config$result_root, paste0("highest_expression_input_", analysis, ".csv")),
      row.names = FALSE
    )
    input_diagnostics <<- rbind(
      input_diagnostics,
      diagnose_input_dataset(out, analysis, "highest_expression_min5")
    )
    out
  })
  names(high_probe) <- c("A", "B", "F")

  high_probe_results <- do.call(rbind, lapply(names(high_probe), function(analysis) {
    run_meta_grid(
      high_probe[[analysis]],
      analysis,
      "highest_expression_min5",
      specs = meta_model_specs[meta_model_specs$model_id == "SJ_z", ]
    )
  }))

  complete_results <- do.call(rbind, lapply(c("A", "F"), function(analysis) {
    run_meta_grid(
      current[[analysis]],
      analysis,
      paste0("canonical_complete_k", fdr_config$complete_case[[analysis]]),
      exact_k = fdr_config$complete_case[[analysis]]
    )
  }))

  all_results <- rbind(model_grid, high_probe_results, complete_results)
  all_results <- all_results[order(
    all_results$analysis, all_results$variant,
    all_results$model_id, all_results$p_value
  ), ]

  probe_diagnostics <- do.call(
    rbind,
    lapply(c("A", "B", "F"), probe_duplication_diagnostics, lookup = lookup)
  )

  simulations <- do.call(rbind, lapply(names(current), function(analysis) {
    canonical_sj <- model_grid[
      model_grid$analysis == analysis &
        model_grid$variant == "canonical_min5" &
        model_grid$model_id == "SJ_z",
    ]
    simulate_null_calibration(current[[analysis]], analysis, canonical_sj)
  }))
  calibration <- summarize_null_calibration(simulations)
  # Transcriptome-wide null FDR simulation (expensive supplement; skip if iterations = 0)
  if (fdr_config$transcriptome_null_iterations > 0L) {
    message("Running transcriptome-level null FDR simulation (",
            fdr_config$transcriptome_null_iterations, " iterations)")
    transcriptome_sim <- do.call(rbind, lapply(c("A", "B", "F"), function(analysis) {
      canonical_sj <- model_grid[
        model_grid$analysis == analysis &
          model_grid$variant == "canonical_min5" &
          model_grid$model_id == "SJ_z",
      ]
      simulate_transcriptome_fdr(current[[analysis]], analysis, canonical_sj)
    }))
    transcriptome_fdr <- summarize_transcriptome_fdr(transcriptome_sim)
  } else {
    transcriptome_fdr <- data.frame(
      note = "Transcriptome-level simulation skipped (transcriptome_null_iterations = 0)",
      stringsAsFactors = FALSE
    )
    transcriptome_sim <- NULL
  }
  model_summary <- summarize_meta_grid(all_results)
  model_summary <- merge(
    model_summary,
    calibration[, c("analysis", "model_id", "inferentially_eligible")],
    by = c("analysis", "model_id"),
    all.x = TRUE
  )
  model_summary$inferentially_eligible[
    model_summary$variant != "canonical_min5"
  ] <- NA

  utils::write.csv(
    all_results,
    file.path(fdr_config$result_root, "stage1_gene_model_results.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    model_summary,
    file.path(fdr_config$result_root, "stage1_model_summary.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    reproduction,
    file.path(fdr_config$result_root, "stage1_reproduction_check.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    input_diagnostics,
    file.path(fdr_config$result_root, "stage1_input_diagnostics.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    probe_diagnostics,
    file.path(fdr_config$result_root, "stage1_probe_duplication.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    calibration,
    file.path(fdr_config$result_root, "stage1_null_calibration.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    transcriptome_fdr,
    file.path(fdr_config$result_root, "stage1_transcriptome_fdr.csv"),
    row.names = FALSE
  )
  saveRDS(
    simulations,
    file.path(fdr_config$result_root, "stage1_null_simulations.rds"),
    compress = "xz"
  )
  if (!is.null(transcriptome_sim)) {
    saveRDS(
      transcriptome_sim,
      file.path(fdr_config$result_root, "stage1_transcriptome_null_simulations.rds"),
      compress = "xz"
    )
  }
})
