suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
})

source("config/paths.R")

PANEL_SIZES <- c(1:40, 50L, 60L, 80L, 100L, 120L, 146L)

make_outer_folds <- function(sex_vec, k = 5L, seed = 20261025L) {
  set.seed(seed)
  fold <- integer(length(sex_vec))
  for (lv in unique(sex_vec)) {
    idx <- sample(which(sex_vec == lv))
    fold[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  fold
}

impute_and_scale <- function(P, train_idx) {
  out <- P
  for (j in seq_len(ncol(out))) {
    tr <- out[train_idx, j]
    med <- median(tr, na.rm = TRUE)
    bad <- !is.finite(out[, j])
    if (any(bad)) out[bad, j] <- med
    mu <- mean(out[train_idx, j])
    sdv <- sd(out[train_idx, j])
    if (!is.finite(sdv) || sdv < 1e-8) sdv <- 1
    out[, j] <- (out[, j] - mu) / sdv
  }
  out
}

fit_ridge_cox <- function(X_ref, P_sub, y_surv, train_idx, seed = 20261025L) {
  X_all <- cbind(X_ref, P_sub)
  pf <- c(rep(0, ncol(X_ref)), rep(1, ncol(P_sub)))
  n_events <- sum(y_surv[train_idx, 2L])
  nfolds <- if (n_events >= 100L) 5L else 3L
  set.seed(seed)
  cv <- cv.glmnet(
    x = X_all[train_idx, , drop = FALSE],
    y = y_surv[train_idx],
    family = "cox",
    alpha = 0,
    penalty.factor = pf,
    nfolds = nfolds,
    standardize = FALSE
  )
  beta <- as.numeric(coef(cv, s = "lambda.min"))
  names(beta) <- colnames(X_all)
  list(beta = beta, lambda = cv$lambda.min)
}

rank_candidates_in_train <- function(risk_sets, X_ref_all, P_scaled, candidate_proteins,
                                     train_mask, strategy = "ridge") {
  scores <- setNames(numeric(length(candidate_proteins)), candidate_proteins)

  for (oc in names(risk_sets)) {
    rs <- risk_sets[[oc]]
    tr <- rs$rows[train_mask[rs$rows]]
    y_tr <- Surv(rs$time[train_mask[rs$rows]], rs$event[train_mask[rs$rows]])
    Xr <- X_ref_all[tr, rs$ref_cols, drop = FALSE]
    Pr <- P_scaled[tr, candidate_proteins, drop = FALSE]

    if (strategy == "ridge") {
      fit <- fit_ridge_cox(Xr, Pr, y_tr, seq_len(length(tr)))
      b <- abs(fit$beta[candidate_proteins])
      if (max(b) > 0) scores <- scores + b / sum(b)
    } else if (strategy == "martingale") {
      ref_fit <- coxph(y_tr ~ Xr, ties = "efron")
      mres <- residuals(ref_fit, type = "martingale")
      b <- abs(as.numeric(cor(Pr, mres, use = "pairwise.complete.obs")))
      b[!is.finite(b)] <- 0
      if (sum(b) > 0) scores <- scores + b / sum(b)
    } else if (grepl("^enet_", strategy)) {
      alpha_val <- as.numeric(sub("^enet_", "", strategy))
      X_all <- cbind(Xr, Pr)
      pf <- c(rep(0, ncol(Xr)), rep(1, ncol(Pr)))
      nfolds <- if (sum(y_tr[, 2L]) >= 100L) 5L else 3L
      set.seed(20261025L)
      cv <- cv.glmnet(X_all, y_tr, family = "cox", alpha = alpha_val,
                      penalty.factor = pf, nfolds = nfolds, standardize = FALSE)
      b <- as.numeric(coef(cv, s = "lambda.1se"))
      names(b) <- colnames(X_all)
      scores <- scores + as.numeric(b[candidate_proteins] != 0)
    }
  }
  names(sort(scores, decreasing = TRUE))
}

# Breslow baseline hazard and IPCW 10-year cumulative/dynamic ROC & Brier score
compute_10yr_metrics <- function(tr_time, tr_event, tr_lp, te_time, te_event, te_lp, horizon = 10) {
  ord <- order(tr_time)
  tt <- tr_time[ord]; ee <- tr_event[ord]; ex <- exp(tr_lp[ord])
  ev_t <- sort(unique(tt[ee == 1L & tt <= horizon]))
  h0 <- sum(vapply(ev_t, function(t0) sum(ee == 1L & tt == t0) / sum(ex[tt >= t0]), numeric(1)))
  risk_10 <- 1 - exp(-h0 * exp(te_lp))

  # Censoring survival function G(t) estimated in training set
  km_c <- survfit(Surv(tr_time, 1L - tr_event) ~ 1)
  get_G <- function(times) {
    s <- summary(km_c, times = pmin(times, max(km_c$time)), extend = TRUE)$surv
    pmax(s, 1e-4)
  }

  cases <- (te_event == 1L) & (te_time <= horizon)
  ctrls <- te_time > horizon
  w <- numeric(length(te_time))
  w[cases] <- 1 / get_G(te_time[cases])
  w[ctrls] <- 1 / get_G(rep(horizon, sum(ctrls)))
  y10 <- as.integer(cases)

  used <- cases | ctrls
  brier <- sum(w[used] * (y10[used] - risk_10[used])^2) / sum(w[used])

  # IPCW AUC over cases and controls at horizon
  if (sum(cases) == 0L || sum(ctrls) == 0L) return(list(auc = NA_real_, brier = brier))
  r_ca <- risk_10[cases]; w_ca <- w[cases]
  r_co <- risk_10[ctrls]; w_co <- w[ctrls]
  num <- sum(outer(r_ca, r_co, ">") * outer(w_ca, w_co, "*")) +
         0.5 * sum(outer(r_ca, r_co, "==") * outer(w_ca, w_co, "*"))
  auc <- num / (sum(w_ca) * sum(w_co))
  list(auc = auc, brier = brier)
}

paired_delta_c <- function(y_surv, lp_ref, lp_aug) {
  cc <- concordance(y_surv ~ lp_ref + lp_aug, reverse = TRUE)
  c_ref <- unname(cc$concordance[1L])
  c_aug <- unname(cc$concordance[2L])
  v <- cc$var
  var_diff <- v[1L, 1L] + v[2L, 2L] - 2 * v[1L, 2L]
  list(c_ref = c_ref, c_aug = c_aug, delta_c = c_aug - c_ref, var_diff = max(var_diff, 0))
}

evaluate_panel_cv <- function(risk_sets, X_ref_all, P_raw, panel_proteins, folds) {
  res_list <- list()
  for (oc in names(risk_sets)) {
    rs <- risk_sets[[oc]]
    fold_stats <- lapply(1:5, function(fk) {
      tr_local <- which(folds[rs$rows] != fk)
      te_local <- which(folds[rs$rows] == fk)
      P_sc <- impute_and_scale(P_raw[rs$rows, panel_proteins, drop = FALSE], tr_local)
      Xr <- X_ref_all[rs$rows, rs$ref_cols, drop = FALSE]
      y_all <- Surv(rs$time, rs$event)

      ref_fit <- coxph(y_all[tr_local] ~ Xr[tr_local, , drop = FALSE], ties = "efron")
      b_ref <- coef(ref_fit); b_ref[is.na(b_ref)] <- 0
      lp_ref_tr <- as.numeric(Xr[tr_local, , drop = FALSE] %*% b_ref)
      lp_ref_te <- as.numeric(Xr[te_local, , drop = FALSE] %*% b_ref)

      aug_fit <- fit_ridge_cox(Xr, P_sc, y_all, tr_local)
      X_full <- cbind(Xr, P_sc)
      lp_aug_tr <- as.numeric(X_full[tr_local, , drop = FALSE] %*% aug_fit$beta)
      lp_aug_te <- as.numeric(X_full[te_local, , drop = FALSE] %*% aug_fit$beta)

      dc <- paired_delta_c(y_all[te_local], lp_ref_te, lp_aug_te)
      m_ref <- compute_10yr_metrics(rs$time[tr_local], rs$event[tr_local], lp_ref_tr,
                                    rs$time[te_local], rs$event[te_local], lp_ref_te)
      m_aug <- compute_10yr_metrics(rs$time[tr_local], rs$event[tr_local], lp_aug_tr,
                                    rs$time[te_local], rs$event[te_local], lp_aug_te)
      data.table(fold = fk, c_ref = dc$c_ref, c_aug = dc$c_aug,
                 delta_c = dc$delta_c, var_diff = dc$var_diff,
                 auc_ref = m_ref$auc, auc_aug = m_aug$auc,
                 brier_ref = m_ref$brier, brier_aug = m_aug$brier)
    })
    fd <- rbindlist(fold_stats)
    mean_dc <- mean(fd$delta_c)
    se_dc <- sqrt(sum(fd$var_diff)) / nrow(fd)
    p_dc <- if (se_dc > 0) 2 * pnorm(-abs(mean_dc / se_dc)) else NA_real_
    res_list[[oc]] <- data.table(
      outcome = oc,
      c_ref = mean(fd$c_ref), c_aug = mean(fd$c_aug),
      delta_c = mean_dc, se_delta_c = se_dc,
      ci_low = mean_dc - qnorm(0.975) * se_dc,
      ci_high = mean_dc + qnorm(0.975) * se_dc,
      p_value = p_dc,
      auc_ref = mean(fd$auc_ref, na.rm = TRUE),
      auc_aug = mean(fd$auc_aug, na.rm = TRUE),
      brier_ref = mean(fd$brier_ref, na.rm = TRUE),
      brier_aug = mean(fd$brier_aug, na.rm = TRUE)
    )
  }
  out <- rbindlist(res_list)
  out[, q_value := p.adjust(p_value, method = "BH")]
  out
}

main <- function() {
  cohort <- recode_ukb_covariates(fread(file.path(OUT_DIR, "dietary_cohort.csv")))
  cohort[, `:=`(eid = as.character(eid), death_date = as.IDate(death_date))]
  cohort <- cohort[is.na(death_date) | death_date > FOLLOWUP_START]

  olink <- fread(file.path(DATA_DIR, "ukb_olink_baseline_2920.csv"))
  olink[, eid := as.character(eid)]
  sig_proteins <- fread(file.path(OUT_DIR, "pwas_2920_results.csv"))[q_value < 0.05, protein]

  dt <- merge(cohort, olink[, c("eid", sig_proteins), with = FALSE], by = "eid", sort = FALSE)
  req <- c("commercial_meal_score", COVARIATES_11)
  dt <- dt[complete.cases(dt[, ..req])]
  folds <- make_outer_folds(dt$sex, k = 5L)

  X_ref <- model.matrix(
    as.formula(paste("~ commercial_meal_score +", paste(COVARIATES_11, collapse = " + "))),
    data = dt
  )
  X_ref <- X_ref[, colnames(X_ref) != "(Intercept)", drop = FALSE]
  P_raw <- as.matrix(dt[, ..sig_proteins])

  first_dx <- fread(file.path(DATA_DIR, "ukb_incident_outcomes_51.csv"))
  first_dx[, `:=`(eid = as.character(eid), first_dx_date = as.IDate(first_dx_date))]

  # Build eligible risk sets (>=50 total events, >=30 per outer train, >=20 per inner train)
  risk_sets <- list()
  for (oc in unique(first_dx$outcome)) {
    keep <- rep(TRUE, nrow(dt))
    if (oc %in% MALE_ONLY_OUTCOMES)   keep <- dt$sex == "Male"
    if (oc %in% FEMALE_ONLY_OUTCOMES) keep <- dt$sex == "Female"
    dx <- first_dx[outcome == oc]
    dx_date <- dx$first_dx_date[match(dt$eid, dx$eid)]
    keep <- keep & (is.na(dx_date) | dx_date > FOLLOWUP_START)

    censor <- pmin(dt$death_date, ADMIN_CENSOR, na.rm = TRUE)
    keep <- keep & (censor > FOLLOWUP_START)
    rows <- which(keep)
    ev <- as.integer(!is.na(dx_date[rows]) & dx_date[rows] <= censor[rows])
    exit <- pmin(dx_date[rows], censor[rows], na.rm = TRUE)
    tt <- as.numeric(as.IDate(exit) - as.IDate(FOLLOWUP_START)) / 365.25
    ok <- tt > 0
    rows <- rows[ok]; ev <- ev[ok]; tt <- tt[ok]

    outer_tr_min <- min(vapply(1:5, function(fk) sum(ev[folds[rows] != fk]), integer(1)))
    inner_tr_min <- min(vapply(1:5, function(fk) {
      f_in <- folds[rows]
      min(vapply(setdiff(1:5, fk), function(fi) sum(ev[f_in != fk & f_in != fi]), integer(1)))
    }, integer(1)))
    if (sum(ev) >= 50L && outer_tr_min >= 30L && inner_tr_min >= 20L) {
      ref_cols <- colnames(X_ref)
      if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) {
        ref_cols <- ref_cols[!grepl("^sex", ref_cols)]
      }
      risk_sets[[oc]] <- list(rows = rows, time = tt, event = ev, ref_cols = ref_cols)
    }
  }

  # Full-cohort ridge ranking and 27-protein CMPP evaluation
  P_full <- impute_and_scale(P_raw, seq_len(nrow(P_raw)))
  ranked_ridge <- rank_candidates_in_train(risk_sets, X_ref, P_full, sig_proteins,
                                           rep(TRUE, nrow(dt)), strategy = "ridge")
  cmpp_27 <- ranked_ridge[seq_len(27L)]
  fwrite(data.table(rank = seq_along(ranked_ridge), protein = ranked_ridge,
                    in_cmpp_27 = seq_along(ranked_ridge) <= 27L),
         file.path(OUT_DIR, "cmpp_protein_ranking.csv"))

  cv_27 <- evaluate_panel_cv(risk_sets, X_ref, P_raw, cmpp_27, folds)
  fwrite(cv_27, file.path(OUT_DIR, "cmpp_27_nested_cv_performance.csv"))
}

if (sys.nframe() == 0L) main()
