suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(glmnet)
})

source("config/paths.R")

# Match each incident case to up to 5 controls on sex, fold, age (+/-2 yr),
# BMI (+/-2 kg/m^2), baseline visit date (+/-1 yr), and risk-set eligibility.
match_case_controls <- function(coho) {
  cases <- coho[event == 1L]
  ctrls <- coho[event == 0L]
  strata <- unique(cases[, .(fold, sex)])

  matched <- lapply(seq_len(nrow(strata)), function(s) {
    ca <- cases[fold == strata$fold[s] & sex == strata$sex[s]]
    co <- ctrls[fold == strata$fold[s] & sex == strata$sex[s]]
    if (nrow(ca) == 0L || nrow(co) == 0L) return(NULL)

    cand <- lapply(seq_len(nrow(ca)), function(i) {
      d_age <- co$age - ca$age[i]
      d_bmi <- co$bmi - ca$bmi[i]
      d_vis <- as.numeric(co$visit_date - ca$visit_date[i]) / 365.25
      pseudo <- co$visit_date + (ca$exit_date[i] - ca$visit_date[i])
      j <- which(
        abs(d_age) <= 2 & abs(d_bmi) <= 2 & abs(d_vis) <= 1 &
          co$exit_date >= ca$exit_date[i] &
          pseudo > FOLLOWUP_START & co$exit_date >= pseudo
      )
      dist <- (d_age[j] / 2)^2 + (d_bmi[j] / 2)^2 + d_vis[j]^2
      j[order(dist, co$row_id[j])]
    })

    # Prioritize cases with the fewest eligible controls across up to 5 rounds
    order_ca <- order(lengths(cand), ca$row_id)
    sets <- vector("list", nrow(ca))
    used <- rep(FALSE, nrow(co))
    for (pass in 1:5) {
      for (i in order_ca) {
        ch <- cand[[i]]
        pick <- ch[match(FALSE, used[ch])]
        if (!is.na(pick)) {
          sets[[i]] <- c(sets[[i]], co$row_id[pick])
          used[pick] <- TRUE
        }
      }
    }
    data.table(case_row = rep(ca$row_id, lengths(sets)),
               ctrl_row = unlist(sets, use.names = FALSE))
  })

  mm <- rbindlist(matched)
  if (nrow(mm) == 0L) return(mm)
  ci <- match(mm$case_row, coho$row_id)
  mm[, lead_blood_yr := as.numeric(coho$exit_date[ci] - coho$visit_date[ci]) / 365.25]
  mm
}

compute_heldout_protein_scores <- function(rs_rows, rs_time, rs_event, X_ref, P_raw, folds) {
  out <- vector("list", 5L)
  for (fk in 1:5) {
    tr <- which(folds[rs_rows] != fk)
    te <- which(folds[rs_rows] == fk)

    P_sc <- P_raw[rs_rows, , drop = FALSE]
    for (j in seq_len(ncol(P_sc))) {
      med <- median(P_sc[tr, j], na.rm = TRUE)
      P_sc[!is.finite(P_sc[, j]), j] <- med
      mu <- mean(P_sc[tr, j]); sdv <- sd(P_sc[tr, j])
      if (!is.finite(sdv) || sdv < 1e-8) sdv <- 1
      P_sc[, j] <- (P_sc[, j] - mu) / sdv
    }

    Xr <- X_ref[rs_rows, , drop = FALSE]
    X_all <- cbind(Xr, P_sc)
    pf <- c(rep(0, ncol(Xr)), rep(1, ncol(P_sc)))
    y_tr <- Surv(rs_time[tr], rs_event[tr])
    nfolds <- if (sum(rs_event[tr]) >= 100L) 5L else 3L
    set.seed(20261118L + fk)
    cv <- cv.glmnet(X_all[tr, , drop = FALSE], y_tr, family = "cox", alpha = 0,
                    penalty.factor = pf, nfolds = nfolds, standardize = FALSE)
    b <- as.numeric(coef(cv, s = "lambda.min"))
    b_prot <- b[(ncol(Xr) + 1L):length(b)]

    center_p <- mean(as.numeric(P_sc[tr, , drop = FALSE] %*% b_prot))
    score_te <- as.numeric(P_sc[te, , drop = FALSE] %*% b_prot) - center_p
    out[[fk]] <- data.table(row_id = rs_rows[te], protein_score = score_te)
  }
  rbindlist(out)
}

summarize_window <- function(dt) {
  d <- dt$case_score - dt$ctrl_mean
  n <- length(d)
  if (n < 2L) {
    return(list(n = n, delta = NA_real_, se = NA_real_, p_one = NA_real_))
  }
  tt <- t.test(d, alternative = "greater")
  list(n = n, delta = mean(d), se = sd(d) / sqrt(n), p_one = unname(tt$p.value))
}

evaluate_prediagnostic_windows <- function(mm, scores_dt, min_cases = 25L) {
  mm <- copy(mm)
  mm[, case_score := scores_dt$protein_score[match(case_row, scores_dt$row_id)]]
  mm[, ctrl_score := scores_dt$protein_score[match(ctrl_row, scores_dt$row_id)]]
  sets <- mm[, .(lead_blood_yr = first(lead_blood_yr),
                 case_score = first(case_score),
                 ctrl_mean = mean(ctrl_score)), by = case_row]

  # Four prediagnostic windows: <5, 5 to <8, 8 to <11, >=11 years
  sets[, window := findInterval(lead_blood_yr, c(0, 5, 8, 11, Inf))]
  win_res <- sets[, summarize_window(.SD), by = window]
  win_res <- merge(data.table(window = 1:4), win_res, by = "window", all.x = TRUE)
  win_res[is.na(n), n := 0L]

  evaluable <- all(win_res$n >= min_cases)
  p_iut <- if (evaluable) max(win_res$p_one) else NA_real_

  # Post hoc >=10-year and >=11-year thresholds
  ge10 <- sets[lead_blood_yr >= 10]
  ge11 <- sets[lead_blood_yr >= 11]
  s10 <- if (nrow(ge10) >= min_cases) summarize_window(ge10) else list(n = nrow(ge10), delta = NA_real_, se = NA_real_, p_one = NA_real_)
  s11 <- if (nrow(ge11) >= min_cases) summarize_window(ge11) else list(n = nrow(ge11), delta = NA_real_, se = NA_real_, p_one = NA_real_)

  list(
    windows = win_res,
    summary = data.table(
      evaluable_4win = evaluable,
      all_4win_positive = if (evaluable) all(win_res$delta > 0) else NA,
      p_iut = p_iut,
      n_ge10 = s10$n, delta_ge10 = s10$delta, p_ge10 = s10$p_one,
      n_ge11 = s11$n, delta_ge11 = s11$delta, p_ge11 = s11$p_one
    )
  )
}

main <- function() {
  cohort <- recode_ukb_covariates(fread(file.path(OUT_DIR, "dietary_cohort.csv")))
  cohort[, `:=`(eid = as.character(eid), visit_date = as.IDate(baseline_date),
                death_date = as.IDate(death_date))]
  cohort <- cohort[is.na(death_date) | death_date > FOLLOWUP_START]

  cmpp_27 <- fread(file.path(OUT_DIR, "cmpp_protein_ranking.csv"))[in_cmpp_27 == TRUE, protein]
  olink <- fread(file.path(DATA_DIR, "ukb_olink_baseline_2920.csv"),
                 select = c("eid", cmpp_27))
  olink[, eid := as.character(eid)]

  dt <- merge(cohort, olink, by = "eid", sort = FALSE)
  req <- c("commercial_meal_score", COVARIATES_11)
  dt <- dt[complete.cases(dt[, ..req])]
  dt[, row_id := seq_len(.N)]

  set.seed(20261025L)
  folds <- integer(nrow(dt))
  for (lv in unique(dt$sex)) {
    idx <- sample(which(dt$sex == lv))
    folds[idx] <- rep(1:5, length.out = length(idx))
  }
  dt[, fold := folds]

  X_ref <- model.matrix(
    as.formula(paste("~ commercial_meal_score +", paste(COVARIATES_11, collapse = " + "))),
    data = dt
  )
  X_ref <- X_ref[, colnames(X_ref) != "(Intercept)", drop = FALSE]
  P_raw <- as.matrix(dt[, ..cmpp_27])

  first_dx <- fread(file.path(DATA_DIR, "ukb_incident_outcomes_51.csv"))
  first_dx[, `:=`(eid = as.character(eid), first_dx_date = as.IDate(first_dx_date))]
  eval_outcomes <- fread(file.path(OUT_DIR, "cmpp_27_nested_cv_performance.csv"))$outcome

  win_all <- list()
  sum_all <- list()
  for (oc in eval_outcomes) {
    sub <- copy(dt[, .(row_id, eid, sex, fold, age, bmi, visit_date, death_date)])
    if (oc %in% MALE_ONLY_OUTCOMES)   sub <- sub[sex == "Male"]
    if (oc %in% FEMALE_ONLY_OUTCOMES) sub <- sub[sex == "Female"]
    dx <- first_dx[outcome == oc, .(eid, first_dx_date)]
    sub <- merge(sub, dx, by = "eid", all.x = TRUE, sort = FALSE)
    sub <- sub[is.na(first_dx_date) | first_dx_date > FOLLOWUP_START]
    sub[, censor_date := pmin(death_date, ADMIN_CENSOR, na.rm = TRUE)]
    sub <- sub[censor_date > FOLLOWUP_START]
    sub[, event := as.integer(!is.na(first_dx_date) & first_dx_date <= censor_date)]
    sub[, exit_date := pmin(first_dx_date, censor_date, na.rm = TRUE)]
    sub[, time_yr := as.numeric(exit_date - as.IDate(FOLLOWUP_START)) / 365.25]
    sub <- sub[time_yr > 0]

    ref_cols <- colnames(X_ref)
    if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) {
      ref_cols <- ref_cols[!grepl("^sex", ref_cols)]
    }
    scores <- compute_heldout_protein_scores(
      sub$row_id, sub$time_yr, sub$event,
      X_ref[, ref_cols, drop = FALSE], P_raw, folds
    )
    mm <- match_case_controls(sub)
    ev <- evaluate_prediagnostic_windows(mm, scores, min_cases = 25L)
    win_all[[oc]] <- cbind(data.table(outcome = oc), ev$windows)
    sum_all[[oc]] <- cbind(data.table(outcome = oc), ev$summary)
  }

  S <- rbindlist(sum_all)
  # Holm correction across all 48 outcomes for each threshold
  for (pcol in c("p_iut", "p_ge10", "p_ge11")) {
    qcol <- sub("^p_", "p_holm_", pcol)
    p <- S[[pcol]]
    q <- rep(NA_real_, length(p))
    ok <- is.finite(p)
    q[ok] <- p.adjust(p[ok], method = "holm", n = nrow(S))
    S[, (qcol) := q]
  }
  fwrite(S, file.path(OUT_DIR, "prediagnostic_cmpp_summary.csv"))
  fwrite(rbindlist(win_all), file.path(OUT_DIR, "prediagnostic_cmpp_four_windows.csv"))
}

if (sys.nframe() == 0L) main()
