suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(scTenifoldNet)
  library(scTenifoldKnk)
  library(fgsea)
})

source("config/paths.R")

build_donor_balanced_grn <- function(counts, donor_ids, common_genes,
                                     cells_per_donor = 300L, seed = 1L, n_cores = 4L) {
  set.seed(seed)
  keep_cells <- unlist(lapply(unique(donor_ids), function(d) {
    idx <- which(donor_ids == d)
    sample(idx, min(length(idx), cells_per_donor), replace = FALSE)
  }))
  sub_mat <- counts[common_genes, keep_cells, drop = FALSE]
  net <- makeNetworks(sub_mat, q = 0.95, nNet = 10L, nCells = min(500L, ncol(sub_mat)),
                      nComp = 3L, scaleScores = TRUE, symmetric = FALSE, nCores = n_cores)
  tensorDecomposition(net, K = 3L, maxError = 1e-5, maxIter = 1000L)$X
}

run_single_knockout <- function(WT, target_gene, dims = 2L, seed = 1L, n_cores = 4L) {
  genes <- rownames(WT)
  n <- length(genes)
  if (!(target_gene %in% genes) || !any(WT[target_gene, ] != 0)) {
    return(NULL)
  }
  KO <- WT
  KO[target_gene, ] <- 0
  set.seed(seed)
  ma <- manifoldAlignment(WT, KO, d = dims, nCores = n_cores)
  dist_vec <- sqrt(rowSums((ma[seq_len(n), seq_len(dims), drop = FALSE] -
                              ma[n + seq_len(n), seq_len(dims), drop = FALSE])^2))
  data.table(gene = genes, distance = dist_vec)
}

run_cohort_knockouts <- function(counts, donor_ids, common_genes, targets,
                                 n_seeds = 10L, n_cores = 4L) {
  seed_tables <- lapply(seq_len(n_seeds), function(s) {
    WT <- build_donor_balanced_grn(counts, donor_ids, common_genes, seed = 1000L + s, n_cores = n_cores)
    rbindlist(lapply(targets, function(tg) {
      res <- run_single_knockout(WT, tg, dims = 2L, seed = 2000L + s, n_cores = n_cores)
      if (is.null(res)) return(NULL)
      res[, `:=`(target = tg, seed = s)]
      res
    }))
  })
  all_res <- rbindlist(seed_tables)
  agg <- all_res[, .(median_dist = median(distance)), by = .(target, gene)]
  agg[, rank_pct := frank(median_dist, ties.method = "average") / .N, by = target]
  agg
}

aggregate_donor_groups <- function(cohort_results_dt, cohort_to_group) {
  dt <- merge(cohort_results_dt, cohort_to_group, by = "cohort")
  # Average the three Toronto cohorts into a single donor group before cross-group averaging
  grp <- dt[, .(group_rank = mean(rank_pct)), by = .(donor_group, target, gene)]
  n_expected <- uniqueN(cohort_to_group$donor_group)
  grp[, .(mean_rank = mean(group_rank), n_groups = .N), by = .(target, gene)][n_groups == n_expected]
}

run_hallmark_fgsea <- function(ranked_dt, gmt_path) {
  pathways <- gmtPathways(gmt_path)
  targets <- unique(ranked_dt$target)
  res <- lapply(targets, function(tg) {
    sub <- ranked_dt[target == tg & gene != tg]
    stats_vec <- setNames(sub$mean_rank, sub$gene)
    set.seed(20261027L)
    fg <- fgsea(
      pathways = pathways,
      stats = stats_vec,
      scoreType = "pos",
      minSize = 10L,
      maxSize = 500L,
      nPermSimple = 10000L
    )
    fg[, `:=`(target = tg, q_value = p.adjust(pval, method = "BH"))]
    fg
  })
  rbindlist(res)
}

compute_residual_specificity <- function(ranked_dt, targets_18, reactome_gmt) {
  sub <- ranked_dt[target %in% targets_18]
  wide <- dcast(sub, gene ~ target, value.var = "mean_rank")
  mat <- as.matrix(wide[, -1])
  rownames(mat) <- wide$gene
  mat <- scale(mat)
  common_profile <- rowMeans(mat, na.rm = TRUE)

  pathways <- gmtPathways(reactome_gmt)
  out <- lapply(colnames(mat), function(tg) {
    y <- mat[, tg]
    ok <- is.finite(y) & is.finite(common_profile)
    resid_rank <- residuals(lm(y[ok] ~ common_profile[ok]))
    names(resid_rank) <- rownames(mat)[ok]
    resid_rank <- resid_rank[names(resid_rank) != tg]
    set.seed(20261027L)
    fg <- fgsea(pathways = pathways, stats = resid_rank, scoreType = "pos",
                minSize = 10L, maxSize = 500L, nPermSimple = 10000L)
    fg[, target := tg]
    fg
  })
  rbindlist(out)
}

main <- function() {
  meta <- fread(file.path(DATA_DIR, "liver_scrna_cohort_manifest.csv"))
  common_genes <- fread(file.path(DATA_DIR, "vko_common_genes_4013.csv"))$gene
  targets <- fread(file.path(DATA_DIR, "mr_supported_targets_20.csv"))$gene

  cohort_res <- rbindlist(lapply(seq_len(nrow(meta)), function(i) {
    obj <- readRDS(file.path(DATA_DIR, "liver_scrna", meta$rds_file[i]))
    # QC: >=500 UMI, >=300 detected genes, >=1,500 hepatocytes from >=3 donors
    keep <- (Matrix::colSums(obj$counts) >= 500) & (Matrix::colSums(obj$counts > 0) >= 300)
    counts <- obj$counts[, keep, drop = FALSE]
    donors <- obj$donor[keep]
    if (ncol(counts) < 1500L || uniqueN(donors) < 3L) return(NULL)

    r <- run_cohort_knockouts(counts, donors, common_genes, targets, n_seeds = 10L)
    r[, cohort := meta$cohort[i]]
    r
  }))

  agg <- aggregate_donor_groups(cohort_res, meta[, .(cohort, donor_group)])
  fwrite(agg, file.path(OUT_DIR, "vko_cross_cohort_ranks.csv"))

  hallmark <- run_hallmark_fgsea(agg, file.path(DATA_DIR, "msigdb_hallmark.gmt"))
  fwrite(hallmark[, .(target, pathway, pval, q_value, ES, NES, size)],
         file.path(OUT_DIR, "vko_hallmark_fgsea.csv"))

  targets_18 <- agg[, uniqueN(gene), by = target][V1 > 0, target]
  reactome_resid <- compute_residual_specificity(
    agg, targets_18, file.path(DATA_DIR, "reactome_pathways.gmt")
  )
  fwrite(reactome_resid[, .(target, pathway, pval, padj, ES, NES, size)],
         file.path(OUT_DIR, "vko_reactome_residual.csv"))
}

if (sys.nframe() == 0L) main()
