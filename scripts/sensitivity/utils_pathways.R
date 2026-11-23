source("scripts/sensitivity/utils_meta.R")

download_gene_set_file <- function(url, destination) {
  if (file.exists(destination) && file.info(destination)$size == 0) {
    unlink(destination)
  }
  if (!file.exists(destination)) {
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    utils::download.file(url, destination, mode = "wb", quiet = FALSE)
  }
  if (!file.exists(destination) || file.info(destination)$size == 0) {
    stop("Gene-set download failed: ", url)
  }
  destination
}

parse_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  fields <- strsplit(lines, "\t", fixed = TRUE)
  pathways <- lapply(fields, function(x) unique(x[-c(1, 2)]))
  names(pathways) <- vapply(fields, `[`, character(1), 1L)
  pathways <- pathways[vapply(pathways, length, integer(1)) > 0L]
  pathways
}

prepare_gene_sets <- function() {
  hallmark_path <- file.path(
    fdr_config$gene_set_root,
    paste0("h.all.v", fdr_config$msigdb_version, ".symbols.gmt")
  )
  reactome_path <- file.path(
    fdr_config$gene_set_root,
    paste0("c2.cp.reactome.v", fdr_config$msigdb_version, ".symbols.gmt")
  )
  download_gene_set_file(fdr_config$hallmark_url, hallmark_path)
  download_gene_set_file(fdr_config$reactome_url, reactome_path)

  expected_sha256 <- c(
    "76547221245ab6a88533c2d523a2d3faefbdd8fa611049b75fff89ade0957276",
    "373763dce87b698513cf5a090e84236a3b0603669e56a7b43cd80eb1efaa80e1"
  )
  gene_set_sha256 <- vapply(
    c(hallmark_path, reactome_path), sha256_file, character(1)
  )
  if (!identical(unname(gene_set_sha256), expected_sha256)) {
    stop("MSigDB files differ from the gene sets used in this study.")
  }

  metadata <- data.frame(
    collection = c("Hallmark", "Reactome"),
    msigdb_release = fdr_config$msigdb_version,
    url = c(fdr_config$hallmark_url, fdr_config$reactome_url),
    local_path = c(relative_path(hallmark_path), relative_path(reactome_path)),
    bytes = file.info(c(hallmark_path, reactome_path))$size,
    sha256 = gene_set_sha256,
    checked_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    stringsAsFactors = FALSE
  )
  utils::write.csv(
    metadata,
    file.path(fdr_config$result_root, "stage2_gene_set_manifest.csv"),
    row.names = FALSE
  )
  list(
    Hallmark = parse_gmt(hallmark_path),
    Reactome = parse_gmt(reactome_path),
    metadata = metadata
  )
}

meta_rank_statistic <- function(meta) {
  statistic <- meta$Meta_LFc / meta$Meta_SE
  names(statistic) <- meta$Gene
  statistic <- statistic[is.finite(statistic) & !duplicated(names(statistic))]
  sort(statistic, decreasing = TRUE)
}

run_fgsea_collection <- function(statistic, pathways, analysis, collection) {
  set.seed(fdr_config$seed)
  result <- fgsea::fgseaMultilevel(
    pathways = pathways,
    stats = statistic,
    minSize = fdr_config$min_gene_set_size,
    maxSize = fdr_config$max_gene_set_size,
    eps = 0,
    BPPARAM = BiocParallel::SerialParam()
  )
  result <- as.data.frame(result)
  if (!nrow(result)) {
    return(data.frame())
  }
  data.frame(
    analysis = analysis,
    collection = collection,
    method = "fgseaMultilevel",
    correlation_assumption = NA_real_,
    pathway = result$pathway,
    size = result$size,
    effect = result$NES,
    direction = ifelse(result$NES >= 0, "Up", "Down"),
    p_value = result$pval,
    leading_edge = vapply(result$leadingEdge, paste, collapse = ";", character(1)),
    stringsAsFactors = FALSE
  )
}

run_camera_pr_collection <- function(statistic, pathways, analysis, collection, rho) {
  index <- limma::ids2indices(pathways, identifiers = names(statistic), remove.empty = TRUE)
  result <- limma::cameraPR(
    statistic = statistic,
    index = index,
    use.ranks = TRUE,
    inter.gene.cor = rho,
    sort = FALSE
  )
  result <- as.data.frame(result)
  data.frame(
    analysis = analysis,
    collection = collection,
    method = paste0("cameraPR_rho_", format(rho, trim = TRUE, scientific = FALSE)),
    correlation_assumption = rho,
    pathway = rownames(result),
    size = result$NGenes,
    effect = NA_real_,
    direction = as.character(result$Direction),
    p_value = result$PValue,
    leading_edge = NA_character_,
    stringsAsFactors = FALSE
  )
}

apply_pathway_bh <- function(results) {
  family <- interaction(
    results$analysis, results$collection, results$method,
    drop = TRUE, lex.order = TRUE
  )
  results$fdr <- ave(
    results$p_value,
    family,
    FUN = function(p) stats::p.adjust(p, method = "BH")
  )
  results$evidence_tier <- ifelse(
    results$collection == "Hallmark" &
      results$fdr < fdr_config$hallmark_fdr_significant,
    "Hallmark significant",
    ifelse(
      results$collection == "Hallmark" &
        results$fdr < fdr_config$hallmark_fdr_suggestive,
      "Hallmark suggestive",
      ifelse(results$collection == "Reactome", "Reactome exploratory", "Not supported")
    )
  )
  results
}
