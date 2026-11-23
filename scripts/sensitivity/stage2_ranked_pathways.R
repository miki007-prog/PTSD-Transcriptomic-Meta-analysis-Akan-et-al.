source("scripts/sensitivity/utils_pathways.R")

run_guarded_stage("stage2_ranked_pathways", {
  required <- c("fgsea", "limma")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing required packages: ", paste(missing, collapse = ", "))
  }
  calibration_path <- file.path(
    fdr_config$result_root,
    "stage1_null_calibration.csv"
  )
  if (!file.exists(calibration_path)) {
    stop("Run Stage 1 before Stage 2.")
  }
  calibration <- utils::read.csv(calibration_path, stringsAsFactors = FALSE)
  sj_ok <- calibration$model_id == "SJ_z" & calibration$inferentially_eligible
  if (!all(c("A", "B", "F") %in% calibration$analysis[sj_ok])) {
    stop("Canonical SJ model did not pass the predefined calibration gate.")
  }

  gene_sets <- prepare_gene_sets()
  env <- load_meta_objects()
  analyses <- list(
    A = get("metaA", envir = env),
    B = get("metaB", envir = env),
    F = get("metaF", envir = env)
  )

  result_list <- list()
  counter <- 1L
  for (analysis in names(analyses)) {
    statistic <- meta_rank_statistic(analyses[[analysis]])
    for (collection in c("Hallmark", "Reactome")) {
      pathways <- gene_sets[[collection]]
      result_list[[counter]] <- run_fgsea_collection(
        statistic, pathways, analysis, collection
      )
      counter <- counter + 1L
      for (rho in c(0, 0.01, 0.05)) {
        result_list[[counter]] <- run_camera_pr_collection(
          statistic, pathways, analysis, collection, rho
        )
        counter <- counter + 1L
      }
    }
  }

  results <- do.call(rbind, result_list)
  results <- apply_pathway_bh(results)
  results <- results[order(
    results$collection, results$analysis, results$method,
    results$fdr, results$p_value
  ), ]

  hallmark <- results[results$collection == "Hallmark", ]
  # Collect FDR-supported method results for Analysis A.
  hallmark_method_level <- hallmark[
    hallmark$analysis == "A" &
      hallmark$fdr < fdr_config$hallmark_fdr_significant,
  ]
  # Require same-direction fgsea and CAMERA rho=0.05 FDR support.
  hallmark_fgsea <- hallmark[
    hallmark$method == "fgseaMultilevel" &
      hallmark$fdr < fdr_config$hallmark_fdr_significant,
    c("analysis", "pathway", "direction", "fdr")
  ]
  hallmark_camera_robust <- hallmark[
    hallmark$method == "cameraPR_rho_0.05" &
      hallmark$fdr < fdr_config$hallmark_fdr_significant,
    c("analysis", "pathway", "direction", "fdr")
  ]
  names(hallmark_fgsea)[3:4] <- c("fgsea_direction", "fgsea_fdr")
  names(hallmark_camera_robust)[3:4] <- c("cameraPR_direction", "cameraPR_fdr")
  hallmark_robust <- merge(hallmark_fgsea, hallmark_camera_robust,
                           by = c("analysis", "pathway"))
  hallmark_robust <- hallmark_robust[
    hallmark_robust$fgsea_direction == hallmark_robust$cameraPR_direction,
  ]
  # List the FDR-supported methods for each pathway.
  hallmark_methods <- aggregate(
    method ~ analysis + pathway + direction,
    data = hallmark[hallmark$fdr < fdr_config$hallmark_fdr_significant, ],
    FUN = function(x) paste(sort(unique(x)), collapse = ";")
  )
  hallmark_methods$method_count <- lengths(strsplit(hallmark_methods$method, ";"))
  hallmark_methods <- hallmark_methods[order(
    hallmark_methods$analysis, -hallmark_methods$method_count,
    hallmark_methods$pathway
  ), ]
  pathway_support <- aggregate(
    cbind(
      significant = hallmark$fdr < fdr_config$hallmark_fdr_significant,
      suggestive = hallmark$fdr < fdr_config$hallmark_fdr_suggestive
    ),
    by = list(
      analysis = hallmark$analysis,
      pathway = hallmark$pathway,
      direction = hallmark$direction
    ),
    FUN = sum
  )
  pathway_support <- pathway_support[order(
    pathway_support$analysis, -pathway_support$significant,
    -pathway_support$suggestive, pathway_support$pathway
  ), ]

  utils::write.csv(
    results,
    file.path(fdr_config$result_root, "stage2_ranked_pathway_results.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    pathway_support,
    file.path(fdr_config$result_root, "stage2_hallmark_support_summary.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    hallmark_method_level,
    file.path(fdr_config$result_root, "stage2_method_level_hallmark_hits.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    hallmark_robust,
    file.path(fdr_config$result_root, "stage2_ranked_robust_hallmark_hits.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    hallmark_methods,
    file.path(fdr_config$result_root, "stage2_hallmark_method_concordance.csv"),
    row.names = FALSE
  )
  writeLines(
    c(
      "cameraPR is a competitive ranked-list test.",
      "With a summary statistic vector, cameraPR cannot estimate inter-gene correlation.",
      "Results therefore report fixed sensitivity assumptions of 0, 0.01, and 0.05.",
      "BH correction is applied separately within analysis, collection, and method.",
      "Analysis A is primary; F is a trauma-composition sensitivity; B is an adjustment check.",
      "Reactome results are exploratory regardless of nominal or adjusted p-value."
    ),
    file.path(fdr_config$result_root, "stage2_method_notes.txt")
  )
})
