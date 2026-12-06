suppressPackageStartupMessages({
  library(data.table)
  library(cluster)
  library(mclust)
})

source("config/paths.R")

fit_pwas <- function(dt, proteins, covariates, score_col = "score_z") {
  rhs <- paste(c(score_col, covariates), collapse = " + ")
  X_full <- model.matrix(as.formula(paste("~", rhs)), data = dt)
  s_idx <- match(score_col, colnames(X_full))
  b_idx <- match("bmi", colnames(X_full))

  res <- lapply(proteins, function(pr) {
    y <- dt[[pr]]
    ok <- is.finite(y)
    n <- sum(ok)
    if (n < 100L) return(NULL)

    X <- X_full[ok, , drop = FALSE]
    y_ok <- y[ok]
    f <- lm.fit(X, y_ok)
    r <- f$rank
    df <- n - r
    if (df <= 0L) return(NULL)

    inv <- chol2inv(qr.R(f$qr)[seq_len(r), seq_len(r), drop = FALSE])
    vc <- inv * sum(f$residuals^2) / df

    pos_s <- match(s_idx, f$qr$pivot[seq_len(r)])
    beta_s <- unname(f$coefficients[s_idx])
    se_s <- sqrt(vc[pos_s, pos_s])
    p_s <- 2 * pt(-abs(beta_s / se_s), df)

    beta_bmi <- se_bmi <- NA_real_
    if (!is.na(b_idx)) {
      pos_b <- match(b_idx, f$qr$pivot[seq_len(r)])
      if (!is.na(pos_b)) {
        beta_bmi <- unname(f$coefficients[b_idx])
        se_bmi <- sqrt(vc[pos_b, pos_b])
      }
    }

    data.table(
      protein = pr, n = n,
      beta_sd = beta_s, se_sd = se_s, p_value = p_s,
      beta_bmi_per_unit = beta_bmi, se_bmi_per_unit = se_bmi
    )
  })

  out <- rbindlist(res)
  out[, q_value := p.adjust(p_value, method = "BH")]
  out
}

cluster_signature_modules <- function(dt, sig_proteins, covariates) {
  M <- as.matrix(dt[, ..sig_proteins])
  R <- cor(M, use = "pairwise.complete.obs")
  D <- as.dist(sqrt((1 - R) / 2))
  hc <- hclust(D, method = "ward.D2")

  sil_df <- rbindlist(lapply(2:8, function(k) {
    cl <- cutree(hc, k = k)
    data.table(k = k, mean_silhouette = mean(silhouette(cl, D)[, "sil_width"]))
  }))
  best_k <- sil_df[which.max(mean_silhouette), k]
  modules <- cutree(hc, k = best_k)

  # Residualized clustering robustness
  X <- model.matrix(as.formula(paste("~", paste(covariates, collapse = " + "))), data = dt)
  M_res <- apply(M, 2L, function(y) {
    ok <- is.finite(y)
    r <- rep(NA_real_, length(y))
    r[ok] <- lm.fit(X[ok, , drop = FALSE], y[ok])$residuals
    r
  })
  R_res <- cor(M_res, use = "pairwise.complete.obs")
  mod_res <- cutree(hclust(as.dist(sqrt((1 - R_res) / 2)), method = "ward.D2"), k = best_k)
  ari_residual <- mclust::adjustedRandIndex(modules, mod_res)

  # 20 random split-half partitions
  set.seed(20261013L)
  ari_splits <- replicate(20L, {
    idx <- sample.int(nrow(M), floor(nrow(M) / 2))
    r1 <- cor(M[idx, , drop = FALSE], use = "pairwise.complete.obs")
    r2 <- cor(M[-idx, , drop = FALSE], use = "pairwise.complete.obs")
    c1 <- cutree(hclust(as.dist(sqrt((1 - r1) / 2)), method = "ward.D2"), k = best_k)
    c2 <- cutree(hclust(as.dist(sqrt((1 - r2) / 2)), method = "ward.D2"), k = best_k)
    mclust::adjustedRandIndex(c1, c2)
  })

  list(
    membership = data.table(protein = names(modules), module = as.integer(modules)),
    silhouette = sil_df,
    stability = data.table(best_k = best_k, ari_residual = ari_residual,
                           ari_split_median = median(ari_splits),
                           ari_split_min = min(ari_splits))
  )
}

test_recall_interval_interaction <- function(dt, proteins, covariates) {
  rhs <- paste(c("score_z * recall_interval_yr", covariates), collapse = " + ")
  X_full <- model.matrix(as.formula(paste("~", rhs)), data = dt)
  int_idx <- grep("^score_z:recall_interval_yr$", colnames(X_full))

  res <- lapply(proteins, function(pr) {
    y <- dt[[pr]]
    ok <- is.finite(y)
    X <- X_full[ok, , drop = FALSE]
    f <- lm.fit(X, y[ok])
    r <- f$rank; df <- sum(ok) - r
    inv <- chol2inv(qr.R(f$qr)[seq_len(r), seq_len(r), drop = FALSE])
    vc <- inv * sum(f$residuals^2) / df
    pos <- match(int_idx, f$qr$pivot[seq_len(r)])
    b <- unname(f$coefficients[int_idx]); se <- sqrt(vc[pos, pos])
    data.table(protein = pr, beta_int = b, se_int = se,
               p_int = 2 * pt(-abs(b / se), df))
  })
  out <- rbindlist(res)
  out[, q_int := p.adjust(p_int, method = "BH")]
  out
}

main <- function() {
  cohort <- recode_ukb_covariates(fread(file.path(OUT_DIR, "dietary_cohort.csv")))
  cohort[, eid := as.character(eid)]
  olink <- fread(file.path(DATA_DIR, "ukb_olink_baseline_2920.csv"))
  olink[, eid := as.character(eid)]

  proteins <- setdiff(names(olink), "eid")
  dt <- merge(cohort, olink, by = "eid", sort = FALSE)
  req <- c("commercial_meal_score", COVARIATES_11)
  dt <- dt[complete.cases(dt[, ..req])]

  score_sd <- sd(dt$commercial_meal_score)
  dt[, score_z := (commercial_meal_score - mean(commercial_meal_score)) / score_sd]

  # Standardize each protein in the proteomic cohort before protein-wise missing exclusion
  for (pr in proteins) {
    v <- dt[[pr]]
    dt[, (pr) := (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)]
  }

  pwas_main <- fit_pwas(dt, proteins, COVARIATES_11)
  pwas_main[, `:=`(beta_half = beta_sd * (0.5 / score_sd),
                   se_half   = se_sd   * (0.5 / score_sd))]

  pwas_nobmi <- fit_pwas(dt, proteins, setdiff(COVARIATES_11, "bmi"))
  pwas_main <- merge(
    pwas_main,
    pwas_nobmi[, .(protein, beta_sd_nobmi = beta_sd, p_nobmi = p_value)],
    by = "protein", sort = FALSE
  )
  pwas_main[, pct_retained_after_bmi := 100 * beta_sd / beta_sd_nobmi]
  fwrite(pwas_main, file.path(OUT_DIR, "pwas_2920_results.csv"))

  sig_proteins <- pwas_main[q_value < 0.05, protein]
  cl <- cluster_signature_modules(dt, sig_proteins, COVARIATES_11)
  fwrite(cl$membership, file.path(OUT_DIR, "protein_modules.csv"))
  fwrite(cl$silhouette, file.path(OUT_DIR, "module_silhouette.csv"))
  fwrite(cl$stability,  file.path(OUT_DIR, "module_stability.csv"))

  if ("recall_interval_yr" %in% names(dt)) {
    int_res <- test_recall_interval_interaction(dt, proteins, COVARIATES_11)
    fwrite(int_res, file.path(OUT_DIR, "pwas_recall_interval_interaction.csv"))
  }
}

if (sys.nframe() == 0L) main()
