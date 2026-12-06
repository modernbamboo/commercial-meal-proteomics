suppressPackageStartupMessages({
  library(data.table)
  library(HDMT)
  library(parallel)
})

source("config/paths.R")

fit_linear_path <- function(X, y, idx) {
  f <- lm.fit(X, y)
  r <- f$rank
  df <- length(y) - r
  pos <- match(idx, f$qr$pivot[seq_len(r)])
  if (is.na(pos) || df <= 0L || !is.finite(f$coefficients[idx])) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, ok = FALSE))
  }
  inv <- chol2inv(qr.R(f$qr)[seq_len(r), seq_len(r), drop = FALSE])
  se <- sqrt((inv[pos, pos]) * sum(f$residuals^2) / df)
  b  <- unname(f$coefficients[idx])
  list(beta = b, se = se, p = 2 * pt(-abs(b / se), df), ok = TRUE)
}

fit_poisson_path <- function(X, y, offset, idx, start_coef = NULL) {
  f <- suppressWarnings(tryCatch(
    glm.fit(X, y, family = poisson(), offset = offset, start = start_coef,
            control = glm.control(maxit = 60L, epsilon = 1e-8)),
    error = function(e) NULL
  ))
  if (is.null(f) || !isTRUE(f$converged) || f$rank < 1L) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, ok = FALSE))
  }
  r <- f$rank
  pos <- match(idx, f$qr$pivot[seq_len(r)])
  if (is.na(pos) || !is.finite(f$coefficients[idx])) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, ok = FALSE))
  }
  inv <- tryCatch(chol2inv(qr.R(f$qr)[seq_len(r), seq_len(r), drop = FALSE]),
                  error = function(e) NULL)
  if (is.null(inv)) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, ok = FALSE))
  }
  se <- sqrt(inv[pos, pos])
  b  <- unname(f$coefficients[idx])
  list(beta = b, se = se, p = 2 * pnorm(-abs(b / se)), ok = TRUE)
}

make_stratified_folds <- function(event, k = 5L, seed = 20261003L) {
  set.seed(seed)
  fold <- integer(length(event))
  for (v in c(0L, 1L)) {
    idx <- sample(which(event == v))
    fold[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  fold
}

screen_outcome <- function(X_base, M, y, offset, proteins, score_idx,
                           min_n = 500L, min_events = 30L) {
  f0 <- suppressWarnings(tryCatch(
    glm.fit(X_base, y, family = poisson(), offset = offset,
            control = glm.control(maxit = 60L, epsilon = 1e-8)),
    error = function(e) NULL
  ))
  init <- if (!is.null(f0) && isTRUE(f0$converged) && all(is.finite(f0$coefficients))) {
    c(f0$coefficients, 0)
  } else {
    NULL
  }

  rows <- lapply(seq_along(proteins), function(j) {
    m <- M[, j]
    ok <- is.finite(m)
    n <- sum(ok)
    ev <- sum(y[ok])
    if (n < min_n || ev < min_events) {
      return(data.table(protein = proteins[j], n = n, events = ev,
                        beta_a = NA_real_, se_a = NA_real_, p_a = 1,
                        beta_b = NA_real_, se_b = NA_real_, p_b = 1,
                        p_joint = 1, estimable = FALSE))
    }

    X_a <- X_base[ok, , drop = FALSE]
    X_b <- cbind(X_a, protein_z = m[ok])
    pa <- fit_linear_path(X_a, m[ok], score_idx)
    pb <- fit_poisson_path(X_b, y[ok], offset[ok], ncol(X_b), init)
    good <- isTRUE(pa$ok) && isTRUE(pb$ok)

    data.table(
      protein = proteins[j], n = n, events = ev,
      beta_a = pa$beta, se_a = pa$se, p_a = if (good) pa$p else 1,
      beta_b = pb$beta, se_b = pb$se, p_b = if (good) pb$p else 1,
      p_joint = if (good) max(pa$p, pb$p) else 1,
      estimable = good
    )
  })

  res <- rbindlist(rows)
  res[, q_joint := p.adjust(p_joint, method = "BH")]
  res[, ab := beta_a * beta_b]
  res[, se_ab := sqrt((beta_b^2) * (se_a^2) + (beta_a^2) * (se_b^2))]
  res[, pct_indirect := 100 * (exp(ab) - 1)]
  res[, pct_low  := 100 * (exp(ab - qnorm(0.975) * se_ab) - 1)]
  res[, pct_high := 100 * (exp(ab + qnorm(0.975) * se_ab) - 1)]

  # HDMT sensitivity
  pmat <- cbind(pmin(pmax(res$p_a, 1e-300), 1), pmin(pmax(res$p_b, 1e-300), 1))
  null_props <- tryCatch(HDMT::null_estimation(pmat), error = function(e) NULL)
  if (!is.null(null_props)) {
    res[, fdr_hdmt := HDMT::fdr_est(
      null_props$alpha00, null_props$alpha01, null_props$alpha10,
      null_props$alpha1, null_props$alpha2, pmat, exact = 0
    )]
  } else {
    res[, fdr_hdmt := NA_real_]
  }
  res
}

run_mediation <- function(dt, first_dx, proteins, outcomes, covariates,
                          n_perm = 50L, n_cores = 4L) {
  all_res <- list()
  perm_counts <- list()

  for (oc in outcomes) {
    sub <- copy(dt)
    if (oc %in% MALE_ONLY_OUTCOMES)   sub <- sub[sex == "Male"]
    if (oc %in% FEMALE_ONLY_OUTCOMES) sub <- sub[sex == "Female"]

    dx <- first_dx[outcome == oc, .(eid, first_dx_date)]
    sub <- merge(sub, dx, by = "eid", all.x = TRUE, sort = FALSE)
    sub <- sub[is.na(first_dx_date) | first_dx_date > FOLLOWUP_START]

    sub[, censor_date := pmin(death_date, ADMIN_CENSOR, na.rm = TRUE)]
    sub <- sub[censor_date > FOLLOWUP_START]
    sub[, event := as.integer(!is.na(first_dx_date) & first_dx_date <= censor_date)]
    sub[, exit_date := pmin(first_dx_date, censor_date, na.rm = TRUE)]
    sub[, followup_yr := as.numeric(as.IDate(exit_date) - as.IDate(FOLLOWUP_START)) / 365.25]
    sub <- sub[followup_yr > 0]

    covs <- if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) setdiff(covariates, "sex") else covariates
    X <- model.matrix(as.formula(paste("~ score_z +", paste(covs, collapse = " + "))), data = sub)
    score_idx <- match("score_z", colnames(X))
    M <- as.matrix(sub[, ..proteins])
    y <- sub$event
    off <- log(sub$followup_yr)

    full <- screen_outcome(X, M, y, off, proteins, score_idx)

    # 5-fold stratified core stability (selected in >=3 of 5 80% subsets)
    folds <- make_stratified_folds(y, k = 5L)
    fold_hits <- matrix(0L, nrow = length(proteins), ncol = 5L)
    for (fk in 1:5) {
      tr <- folds != fk
      rf <- screen_outcome(X[tr, , drop = FALSE], M[tr, , drop = FALSE],
                           y[tr], off[tr], proteins, score_idx)
      fold_hits[, fk] <- as.integer(rf$q_joint <= 0.05)
    }
    full[, fold_support := rowSums(fold_hits)]
    full[, is_core := (q_joint <= 0.05) & (fold_support >= 3L)]
    full[, outcome := oc]
    all_res[[oc]] <- full

    # Null calibration by permuting the commercial meal score
    if (n_perm > 0L) {
      p_hits <- unlist(mclapply(seq_len(n_perm), function(b) {
        set.seed(20261003L + b)
        Xp <- X
        Xp[, score_idx] <- sample(Xp[, score_idx])
        sum(screen_outcome(Xp, M, y, off, proteins, score_idx)$q_joint <= 0.05)
      }, mc.cores = n_cores))
      perm_counts[[oc]] <- data.table(outcome = oc, perm = seq_len(n_perm), n_hits = p_hits)
    }
  }

  out <- rbindlist(all_res)
  out[, q_joint_global := p.adjust(p_joint, method = "BH")]
  list(results = out, permutations = rbindlist(perm_counts))
}

main <- function() {
  cohort <- recode_ukb_covariates(fread(file.path(OUT_DIR, "dietary_cohort.csv")))
  cohort[, `:=`(eid = as.character(eid), death_date = as.IDate(death_date))]
  cohort <- cohort[is.na(death_date) | death_date > FOLLOWUP_START]

  olink <- fread(file.path(DATA_DIR, "ukb_olink_baseline_2920.csv"))
  olink[, eid := as.character(eid)]
  proteins <- setdiff(names(olink), "eid")

  dt <- merge(cohort, olink, by = "eid", sort = FALSE)
  req <- c("commercial_meal_score", COVARIATES_11)
  dt <- dt[complete.cases(dt[, ..req])]
  dt[, score_z := as.numeric(scale(commercial_meal_score))]
  for (pr in proteins) {
    v <- dt[[pr]]
    dt[, (pr) := (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)]
  }

  first_dx <- fread(file.path(DATA_DIR, "ukb_incident_outcomes_51.csv"))
  first_dx[, `:=`(eid = as.character(eid), first_dx_date = as.IDate(first_dx_date))]

  cox_res <- fread(file.path(OUT_DIR, "incident_disease_cox_m0_m3.csv"))
  outcomes_14 <- unique(cox_res[model %in% c("M2", "M3") & q_value < 0.05, outcome])

  res_main <- run_mediation(dt, first_dx, proteins, outcomes_14, COVARIATES_11, n_perm = 50L)
  fwrite(res_main$results, file.path(OUT_DIR, "mediation_14outcomes_main.csv"))
  fwrite(res_main$permutations, file.path(OUT_DIR, "mediation_permutations.csv"))

  res_nobmi <- run_mediation(dt, first_dx, proteins, outcomes_14,
                             setdiff(COVARIATES_11, "bmi"), n_perm = 0L)
  fwrite(res_nobmi$results, file.path(OUT_DIR, "mediation_14outcomes_nobmi.csv"))
}

if (sys.nframe() == 0L) main()
