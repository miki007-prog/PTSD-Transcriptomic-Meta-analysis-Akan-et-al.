source("scripts/sensitivity/utils_io.R")

meta_model_specs <- data.frame(
  model_id = c("SJ_z", "REML_z", "REML_adhoc", "EE_z"),
  method = c("SJ", "REML", "REML", "EE"),
  test = c("z", "z", "adhoc", "z"),
  estimand = c(
    "random-effects mean",
    "random-effects mean",
    "random-effects mean with safeguarded Hartung-Knapp",
    "equal-effects mean"
  ),
  stringsAsFactors = FALSE
)

load_meta_objects <- function() {
  env <- new.env(parent = emptyenv())
  load(file.path(fdr_config$repo_root, "meta_analysis", "meta_results.RData"), envir = env)
  env
}

read_gene_symbol_lookup <- function() {
  path <- file.path(fdr_config$repo_root, "metadata", "Homo_sapiens.gene_info")
  genes <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  genes <- genes[!is.na(genes$Symbol) & nzchar(genes$Symbol), c("Symbol", "Synonyms")]

  direct <- data.frame(
    alias = genes$Symbol,
    standard = genes$Symbol,
    priority = 1L,
    stringsAsFactors = FALSE
  )
  synonym_rows <- lapply(seq_len(nrow(genes)), function(i) {
    synonyms <- strsplit(genes$Synonyms[i], "|", fixed = TRUE)[[1]]
    synonyms <- synonyms[!is.na(synonyms) & nzchar(synonyms) & synonyms != "-"]
    if (!length(synonyms)) {
      return(NULL)
    }
    data.frame(
      alias = synonyms,
      standard = genes$Symbol[i],
      priority = 2L,
      stringsAsFactors = FALSE
    )
  })
  synonyms <- do.call(rbind, synonym_rows)
  lookup <- rbind(direct, synonyms)
  lookup <- lookup[order(lookup$alias, lookup$priority, lookup$standard), ]

  alias_counts <- table(lookup$alias)
  ambiguous_synonyms <- names(alias_counts[alias_counts > 1L])
  keep <- lookup$priority == 1L | !lookup$alias %in% ambiguous_synonyms
  lookup <- lookup[keep & !duplicated(lookup$alias), c("alias", "standard")]
  stats::setNames(lookup$standard, lookup$alias)
}

harmonize_top_table <- function(tab, lookup) {
  required <- c("ID", "Gene Symbol", "AveExpr", "logFC", "SE", "P.Value", "adj.P.Val")
  missing <- setdiff(required, names(tab))
  if (length(missing)) {
    stop("Top table is missing columns: ", paste(missing, collapse = ", "))
  }

  symbol <- trimws(as.character(tab[["Gene Symbol"]]))
  mapped <- unname(lookup[symbol])
  out <- tab[!is.na(mapped) & nzchar(mapped), required, drop = FALSE]
  out[["Gene Symbol"]] <- mapped[!is.na(mapped) & nzchar(mapped)]
  out$ID <- as.character(out$ID)
  out
}

load_cohort_top_table <- function(spec, analysis, lookup) {
  env <- new.env(parent = emptyenv())
  load(file.path(fdr_config$repo_root, spec$model_file), envir = env)
  object_name <- if (analysis == "B") spec$unadjusted_object else spec$adjusted_object
  if (!exists(object_name, envir = env, inherits = FALSE)) {
    stop("Object ", object_name, " is absent from ", spec$model_file)
  }
  tab <- get(object_name, envir = env, inherits = FALSE)
  tab <- harmonize_top_table(tab, lookup)
  tab$GEO <- spec$cohort
  tab$platform <- spec$platform
  tab
}

highest_expression_probe <- function(tab) {
  tab <- tab[is.finite(tab$AveExpr) & is.finite(tab$logFC) & is.finite(tab$SE) & tab$SE > 0, ]
  tab <- tab[order(tab[["Gene Symbol"]], -tab$AveExpr, tab$ID), ]
  selected <- tab[!duplicated(tab[["Gene Symbol"]]), ]
  data.frame(
    `Gene Symbol` = selected[["Gene Symbol"]],
    avgLog2FC = selected$logFC,
    maxSE = selected$SE,
    minPval = selected$P.Value,
    minPadj = selected$adj.P.Val,
    platform = selected$platform,
    GEO = selected$GEO,
    selected_probe = selected$ID,
    AveExpr = selected$AveExpr,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

build_highest_expression_dataset <- function(analysis, lookup) {
  specs <- fdr_cohort_specs
  if (analysis == "F") {
    specs <- specs[specs$in_F, ]
  }
  pieces <- lapply(seq_len(nrow(specs)), function(i) {
    tab <- load_cohort_top_table(specs[i, ], analysis, lookup)
    highest_expression_probe(tab)
  })
  do.call(rbind, pieces)
}

fit_meta_model <- function(yi, sei, spec) {
  fit <- tryCatch(
    suppressWarnings(
      metafor::rma.uni(
        yi = yi,
        vi = sei^2,
        method = spec$method,
        test = spec$test,
        weighted = TRUE
      )
    ),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(data.frame(
      estimate = NA_real_, se = NA_real_, p_value = NA_real_,
      tau2 = NA_real_, I2 = NA_real_, Q = NA_real_, Q_p = NA_real_,
      fit_status = conditionMessage(fit),
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    estimate = as.numeric(fit$b),
    se = as.numeric(fit$se),
    p_value = as.numeric(fit$pval),
    tau2 = as.numeric(fit$tau2),
    I2 = as.numeric(fit$I2),
    Q = as.numeric(fit$QE),
    Q_p = as.numeric(fit$QEp),
    fit_status = "ok",
    stringsAsFactors = FALSE
  )
}

run_meta_grid <- function(data, analysis, variant, specs = meta_model_specs,
                          exact_k = NULL, min_k = fdr_config$min_studies) {
  data <- data[
    !is.na(data[["Gene Symbol"]]) &
      nzchar(data[["Gene Symbol"]]) &
      is.finite(data$avgLog2FC) &
      is.finite(data$maxSE) &
      data$maxSE > 0,
    ,
    drop = FALSE
  ]
  groups <- split(data, data[["Gene Symbol"]])
  k <- vapply(groups, nrow, integer(1))
  if (is.null(exact_k)) {
    groups <- groups[k >= min_k]
  } else {
    groups <- groups[k == exact_k]
  }
  genes <- names(groups)

  worker <- function(i) {
    group <- groups[[i]]
    fitted <- lapply(seq_len(nrow(specs)), function(j) {
      result <- fit_meta_model(group$avgLog2FC, group$maxSE, specs[j, ])
      cbind(
        data.frame(
          analysis = analysis,
          variant = variant,
          Gene = genes[i],
          k = nrow(group),
          model_id = specs$model_id[j],
          method = specs$method[j],
          test = specs$test[j],
          estimand = specs$estimand[j],
          stringsAsFactors = FALSE
        ),
        result
      )
    })
    do.call(rbind, fitted)
  }

  workers <- min(fdr_config$parallel_workers, length(groups))
  if (workers > 1L) {
    cluster <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterExport(
      cluster,
      c("groups", "genes", "specs", "analysis", "variant", "fit_meta_model"),
      envir = environment()
    )
    results <- parallel::parLapply(cluster, seq_along(groups), worker)
  } else {
    results <- lapply(seq_along(groups), worker)
  }
  out <- do.call(rbind, results)
  if (is.null(out)) {
    return(data.frame())
  }
  out$Meta_FDR <- ave(
    out$p_value,
    interaction(out$analysis, out$variant, out$model_id, drop = TRUE),
    FUN = function(p) stats::p.adjust(p, method = "BH")
  )
  rownames(out) <- NULL
  out
}

genomic_inflation <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  if (!length(p)) {
    return(NA_real_)
  }
  stats::median(stats::qchisq(1 - p, df = 1)) / stats::qchisq(0.5, df = 1)
}

summarize_meta_grid <- function(results) {
  keys <- interaction(
    results$analysis, results$variant, results$model_id,
    drop = TRUE, lex.order = TRUE
  )
  pieces <- lapply(split(results, keys), function(x) {
    valid <- x$fit_status == "ok" & is.finite(x$p_value)
    p <- x$p_value[valid]
    data.frame(
      analysis = x$analysis[1],
      variant = x$variant[1],
      model_id = x$model_id[1],
      estimand = x$estimand[1],
      genes_tested = sum(valid),
      failed_fits = sum(!valid),
      minimum_p = if (length(p)) min(p) else NA_real_,
      minimum_fdr = if (length(p)) min(x$Meta_FDR[valid]) else NA_real_,
      fdr_05 = sum(x$Meta_FDR[valid] < 0.05, na.rm = TRUE),
      fdr_10 = sum(x$Meta_FDR[valid] < 0.10, na.rm = TRUE),
      fdr_20 = sum(x$Meta_FDR[valid] < 0.20, na.rm = TRUE),
      lambda = genomic_inflation(p),
      median_effect = stats::median(x$estimate[valid], na.rm = TRUE),
      median_se = stats::median(x$se[valid], na.rm = TRUE),
      median_I2 = stats::median(x$I2[valid], na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces)
}

diagnose_input_dataset <- function(data, analysis, variant) {
  coverage <- table(data[["Gene Symbol"]])
  data.frame(
    analysis = analysis,
    variant = variant,
    rows = nrow(data),
    studies = length(unique(data$GEO)),
    genes = length(coverage),
    genes_k_ge_5 = sum(coverage >= 5L),
    genes_complete = sum(coverage == length(unique(data$GEO))),
    median_k = stats::median(as.numeric(coverage)),
    median_abs_effect = stats::median(abs(data$avgLog2FC), na.rm = TRUE),
    median_se = stats::median(data$maxSE, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

probe_duplication_diagnostics <- function(analysis, lookup) {
  specs <- fdr_cohort_specs
  if (analysis == "F") {
    specs <- specs[specs$in_F, ]
  }
  pieces <- lapply(seq_len(nrow(specs)), function(i) {
    tab <- load_cohort_top_table(specs[i, ], analysis, lookup)
    counts <- table(tab[["Gene Symbol"]])
    data.frame(
      analysis = analysis,
      cohort = specs$cohort[i],
      platform = specs$platform[i],
      mapped_probes = nrow(tab),
      mapped_genes = length(counts),
      genes_with_multiple_probes = sum(counts > 1L),
      maximum_probes_per_gene = max(counts),
      proportion_multimapped_genes = mean(counts > 1L),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces)
}

simulate_null_calibration <- function(data, analysis, canonical_sj,
                                      iterations = fdr_config$null_iterations) {
  groups <- split(data, data[["Gene Symbol"]])
  group_sizes <- vapply(groups, nrow, integer(1))
  groups <- groups[group_sizes >= fdr_config$min_studies]
  tau_lookup <- stats::setNames(canonical_sj$tau2, canonical_sj$Gene)
  eligible <- intersect(names(groups), names(tau_lookup)[is.finite(tau_lookup)])
  if (!length(eligible)) {
    stop("No eligible genes for null simulation in analysis ", analysis)
  }

  sampled <- sample(eligible, iterations, replace = TRUE)
  simulation_seeds <- sample.int(.Machine$integer.max, iterations)
  worker <- function(i) {
    set.seed(simulation_seeds[i])
    group <- groups[[sampled[i]]]
    tau2 <- max(0, tau_lookup[[sampled[i]]])
    theta <- stats::rnorm(nrow(group), mean = 0, sd = sqrt(tau2))
    yi <- stats::rnorm(nrow(group), mean = theta, sd = group$maxSE)
    fitted <- lapply(seq_len(nrow(meta_model_specs)), function(j) {
      result <- fit_meta_model(yi, group$maxSE, meta_model_specs[j, ])
      data.frame(
        analysis = analysis,
        iteration = i,
        source_gene = sampled[i],
        k = nrow(group),
        tau2_source = tau2,
        model_id = meta_model_specs$model_id[j],
        p_value = result$p_value,
        fit_status = result$fit_status,
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, fitted)
  }
  workers <- min(fdr_config$parallel_workers, length(sampled))
  if (workers > 1L) {
    cluster <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterExport(
      cluster,
      c(
        "groups", "sampled", "tau_lookup", "analysis",
        "meta_model_specs", "fit_meta_model", "simulation_seeds"
      ),
      envir = environment()
    )
    simulation <- parallel::parLapply(cluster, seq_along(sampled), worker)
  } else {
    simulation <- lapply(seq_along(sampled), worker)
  }
  do.call(rbind, simulation)
}

summarize_null_calibration <- function(simulation) {
  pieces <- lapply(split(simulation, interaction(simulation$analysis, simulation$model_id)),
                   function(x) {
    p <- x$p_value[x$fit_status == "ok" & is.finite(x$p_value)]
    n <- length(p)
    type1 <- mean(p < 0.05)
    mcse <- sqrt(type1 * (1 - type1) / n)
    lambda <- genomic_inflation(p)
    inflated <- type1 > fdr_config$inflation_type1_limit ||
      lambda > fdr_config$inflation_lambda_limit
    data.frame(
      analysis = x$analysis[1],
      model_id = x$model_id[1],
      simulations = n,
      failed_fits = nrow(x) - n,
      type1_at_0_05 = type1,
      type1_mcse = mcse,
      lambda = lambda,
      ks_p_uniform = if (n > 0L) stats::ks.test(p, "punif")$p.value else NA_real_,
      inflation_rule = paste0(
        "type1<=", fdr_config$inflation_type1_limit,
        " and lambda<=", fdr_config$inflation_lambda_limit
      ),
      inferentially_eligible = !inflated,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces)
}

simulate_transcriptome_fdr <- function(data, analysis, canonical_sj,
                                       iterations = fdr_config$transcriptome_null_iterations) {
  # Transcriptome-wide null simulation: simulate all genes under the null,
  # run meta-analysis on the simulated transcriptome, apply BH, and count
  # false discoveries per model. Complements the marginal calibration;
  # directly answers whether BH discoveries are controlled given the
  # observed study-count, SE, and tau^2 structure.
  groups <- split(data, data[["Gene Symbol"]])
  group_sizes <- vapply(groups, nrow, integer(1))
  groups <- groups[group_sizes >= fdr_config$min_studies]
  tau_lookup <- stats::setNames(canonical_sj$tau2, canonical_sj$Gene)
  eligible <- intersect(names(groups), names(tau_lookup)[is.finite(tau_lookup)])
  if (!length(eligible)) {
    stop("No eligible genes for transcriptome simulation in analysis ", analysis)
  }
  groups <- groups[eligible]
  gene_list <- names(groups)

  worker <- function(iter) {
    set.seed(fdr_config$seed + iter)
    sim_data <- do.call(rbind, lapply(gene_list, function(gene) {
      group <- groups[[gene]]
      tau2 <- max(0, tau_lookup[[gene]])
      theta <- stats::rnorm(nrow(group), mean = 0, sd = sqrt(tau2))
      yi <- stats::rnorm(nrow(group), mean = theta, sd = group$maxSE)
      data.frame(
        `Gene Symbol` = gene,
        avgLog2FC = yi,
        maxSE = group$maxSE,
        platform = group$platform,
        GEO = group$GEO,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    }))
    results <- run_meta_grid(sim_data, analysis, "transcriptome_null",
                             specs = meta_model_specs, min_k = fdr_config$min_studies)
    pieces <- lapply(split(results, interaction(results$model_id, drop = TRUE)),
                     function(x) {
      data.frame(
        analysis = analysis,
        iteration = iter,
        model_id = x$model_id[1],
        genes_tested = sum(x$fit_status == "ok", na.rm = TRUE),
        fdr_05 = sum(x$Meta_FDR < 0.05 & x$fit_status == "ok", na.rm = TRUE),
        fdr_10 = sum(x$Meta_FDR < 0.10 & x$fit_status == "ok", na.rm = TRUE),
        fdr_20 = sum(x$Meta_FDR < 0.20 & x$fit_status == "ok", na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, pieces)
  }

  # Sequential with progress reporting to avoid Windows PSOCK stalls
  message("Transcriptome FDR simulation: ", iterations, " iterations, ",
          length(gene_list), " genes, analysis ", analysis)
  results <- lapply(seq_len(iterations), function(i) {
    if (i %% max(1L, floor(iterations / 10L)) == 0L) {
      message("  transcriptome null iteration ", i, " / ", iterations)
    }
    worker(i)
  })
  do.call(rbind, results)
}

summarize_transcriptome_fdr <- function(simulation) {
  pieces <- lapply(split(simulation, interaction(simulation$analysis, simulation$model_id)),
                   function(x) {
    genes_per <- stats::median(x$genes_tested, na.rm = TRUE)
    data.frame(
      analysis = x$analysis[1],
      model_id = x$model_id[1],
      iterations = nrow(x),
      median_genes_tested = genes_per,
      mean_fdp_05 = mean(x$fdr_05 / pmax(1, x$genes_tested), na.rm = TRUE),
      mean_fdp_10 = mean(x$fdr_10 / pmax(1, x$genes_tested), na.rm = TRUE),
      mean_fdp_20 = mean(x$fdr_20 / pmax(1, x$genes_tested), na.rm = TRUE),
      median_fd_05 = stats::median(x$fdr_05, na.rm = TRUE),
      median_fd_10 = stats::median(x$fdr_10, na.rm = TRUE),
      median_fd_20 = stats::median(x$fdr_20, na.rm = TRUE),
      max_fd_05 = max(x$fdr_05, na.rm = TRUE),
      max_fd_10 = max(x$fdr_10, na.rm = TRUE),
      max_fd_20 = max(x$fdr_20, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces)
}
