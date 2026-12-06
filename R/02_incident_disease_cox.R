suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(splines)
})

source("config/paths.R")

MODEL_COVARS <- list(
  M0 = c("sex"),
  M1 = c("sex", "ethnicity", "townsend", "education"),
  M2 = c("sex", "ethnicity", "townsend", "education",
         "smoking", "alcohol", "moderate_activity_days",
         "vigorous_activity_days", "sleep_hours"),
  M3 = c("sex", "ethnicity", "townsend", "education",
         "smoking", "alcohol", "moderate_activity_days",
         "vigorous_activity_days", "sleep_hours", "bmi")
)

build_risk_set <- function(cohort, first_dx_dt, outcome_name) {
  dt <- copy(cohort)
  if (outcome_name %in% MALE_ONLY_OUTCOMES)   dt <- dt[sex == "Male"]
  if (outcome_name %in% FEMALE_ONLY_OUTCOMES) dt <- dt[sex == "Female"]

  dx <- first_dx_dt[outcome == outcome_name, .(eid, first_dx_date)]
  dt <- merge(dt, dx, by = "eid", all.x = TRUE, sort = FALSE)
  dt <- dt[is.na(first_dx_date) | first_dx_date > FOLLOWUP_START]

  dt[, censor_date := pmin(death_date, ADMIN_CENSOR, na.rm = TRUE)]
  dt <- dt[censor_date > FOLLOWUP_START]

  dt[, event := as.integer(!is.na(first_dx_date) & first_dx_date <= censor_date)]
  dt[, exit_date := pmin(first_dx_date, censor_date, na.rm = TRUE)]

  # Approximate date of birth as 1 July of birth year
  dt[, dob := as.IDate(paste0(birth_year, "-07-01"))]
  dt[, age_entry := as.numeric(as.IDate(FOLLOWUP_START) - dob) / 365.25]
  dt[, age_exit  := as.numeric(as.IDate(exit_date) - dob) / 365.25]
  dt[age_exit > age_entry]
}

fit_cox_models <- function(cohort, first_dx, outcomes, score_col = "commercial_meal_score",
                           min_events = 50L) {
  out <- list()
  for (oc in outcomes) {
    rs <- build_risk_set(cohort, first_dx, oc)
    rs[, score_half := get(score_col) / 0.5]

    for (m_name in names(MODEL_COVARS)) {
      covs <- MODEL_COVARS[[m_name]]
      if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) {
        covs <- setdiff(covs, "sex")
      }
      keep_cols <- c("age_entry", "age_exit", "event", "score_half", covs)
      cc <- rs[complete.cases(rs[, ..keep_cols])]
      if (sum(cc$event) < min_events) next

      rhs <- paste(c("score_half", covs), collapse = " + ")
      f <- as.formula(paste("Surv(age_entry, age_exit, event) ~", rhs))
      fit <- coxph(f, data = cc, ties = "efron")
      s <- summary(fit)
      cf <- s$coefficients["score_half", ]
      ci <- s$conf.int["score_half", ]

      zph <- tryCatch(cox.zph(fit, transform = "km")$table, error = function(e) NULL)
      ph_score  <- if (!is.null(zph)) unname(zph["score_half", "p"]) else NA_real_
      ph_global <- if (!is.null(zph)) unname(zph["GLOBAL", "p"]) else NA_real_

      out[[length(out) + 1L]] <- data.table(
        outcome = oc,
        model = m_name,
        n = nrow(cc),
        events = sum(cc$event),
        beta = unname(cf["coef"]),
        se = unname(cf["se(coef)"]),
        hr = unname(ci["exp(coef)"]),
        ci_low = unname(ci["lower .95"]),
        ci_high = unname(ci["upper .95"]),
        p_value = unname(cf["Pr(>|z|)"]),
        ph_p_score = ph_score,
        ph_p_global = ph_global
      )
    }
  }
  res <- rbindlist(out)
  res[, q_value := p.adjust(p_value, method = "BH"), by = model]
  res[, ph_q_score  := p.adjust(ph_p_score,  method = "BH"), by = model]
  res[, ph_q_global := p.adjust(ph_p_global, method = "BH"), by = model]
  res
}

fit_spline_dose_response <- function(cohort, first_dx, outcomes) {
  covs_m2 <- MODEL_COVARS$M2
  out <- list()
  for (oc in outcomes) {
    rs <- build_risk_set(cohort, first_dx, oc)
    covs <- if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) setdiff(covs_m2, "sex") else covs_m2
    cols <- c("age_entry", "age_exit", "event", "commercial_meal_score", covs)
    cc <- rs[complete.cases(rs[, ..cols])]
    if (sum(cc$event) < 50L) next

    f_lin <- coxph(as.formula(paste("Surv(age_entry, age_exit, event) ~ commercial_meal_score +",
                                    paste(covs, collapse = " + "))), data = cc, ties = "efron")
    f_spl <- coxph(as.formula(paste("Surv(age_entry, age_exit, event) ~ ns(commercial_meal_score, knots = c(0.25, 0.50, 0.75)) +",
                                    paste(covs, collapse = " + "))), data = cc, ties = "efron")
    p_nl <- anova(f_lin, f_spl, test = "LRT")$`Pr(>|Chi|)`[2L]
    out[[oc]] <- data.table(outcome = oc, n = nrow(cc), events = sum(cc$event), p_nonlinear = p_nl)
  }
  rbindlist(out)
}

fit_bmi_stratified <- function(cohort, first_dx, outcomes) {
  covs_base <- setdiff(MODEL_COVARS$M2, "bmi")
  out <- list()
  for (oc in outcomes) {
    rs <- build_risk_set(cohort, first_dx, oc)
    rs[, bmi_cat := cut(bmi, breaks = c(-Inf, 25, 30, Inf),
                        labels = c("<25", "25-<30", ">=30"), right = FALSE)]
    rs[, score_half := commercial_meal_score / 0.5]
    covs <- if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) setdiff(covs_base, "sex") else covs_base
    cols <- c("age_entry", "age_exit", "event", "score_half", "bmi_cat", covs)
    cc <- rs[complete.cases(rs[, ..cols])]
    if (sum(cc$event) < 50L) next

    f_main <- coxph(as.formula(paste("Surv(age_entry, age_exit, event) ~ score_half + bmi_cat +",
                                     paste(covs, collapse = " + "))), data = cc, ties = "efron")
    f_int  <- coxph(as.formula(paste("Surv(age_entry, age_exit, event) ~ score_half * bmi_cat +",
                                     paste(covs, collapse = " + "))), data = cc, ties = "efron")
    p_int <- anova(f_main, f_int, test = "LRT")$`Pr(>|Chi|)`[2L]

    for (lv in levels(cc$bmi_cat)) {
      sub <- cc[bmi_cat == lv]
      if (sum(sub$event) < 20L) next
      fit <- coxph(as.formula(paste("Surv(age_entry, age_exit, event) ~ score_half +",
                                    paste(covs, collapse = " + "))), data = sub, ties = "efron")
      ci <- summary(fit)$conf.int["score_half", ]
      pv <- summary(fit)$coefficients["score_half", "Pr(>|z|)"]
      out[[length(out) + 1L]] <- data.table(
        outcome = oc, bmi_stratum = lv, n = nrow(sub), events = sum(sub$event),
        hr = unname(ci["exp(coef)"]), ci_low = unname(ci["lower .95"]),
        ci_high = unname(ci["upper .95"]), p_value = unname(pv), p_interaction = p_int
      )
    }
  }
  rbindlist(out)
}

fit_age65_piecewise <- function(cohort, first_dx, outcomes) {
  covs_m2 <- MODEL_COVARS$M2
  out <- list()
  for (oc in outcomes) {
    rs <- build_risk_set(cohort, first_dx, oc)
    rs[, score_half := commercial_meal_score / 0.5]
    covs <- if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) setdiff(covs_m2, "sex") else covs_m2
    cols <- c("age_entry", "age_exit", "event", "score_half", covs)
    cc <- rs[complete.cases(rs[, ..cols])]
    if (sum(cc$event) < 50L) next

    sp <- survSplit(Surv(age_entry, age_exit, event) ~ ., data = cc,
                    cut = 65, episode = "age_band")
    sp <- as.data.table(sp)
    sp[, over65 := as.integer(age_band == 2L)]

    rhs <- paste(c("score_half", paste0(covs, ":strata(over65)")), collapse = " + ")
    f <- as.formula(paste("Surv(age_entry, age_exit, event) ~", rhs))
    fit <- coxph(f, data = sp, ties = "efron")
    ci <- summary(fit)$conf.int["score_half", ]
    pv <- summary(fit)$coefficients["score_half", "Pr(>|z|)"]
    out[[oc]] <- data.table(
      outcome = oc, hr = unname(ci["exp(coef)"]),
      ci_low = unname(ci["lower .95"]), ci_high = unname(ci["upper .95"]),
      p_value = unname(pv)
    )
  }
  rbindlist(out)
}

main <- function() {
  cohort <- recode_ukb_covariates(fread(file.path(OUT_DIR, "dietary_cohort.csv")))
  cohort[, eid := as.character(eid)]
  cohort[, death_date := as.IDate(death_date)]
  cohort <- cohort[is.na(death_date) | death_date > FOLLOWUP_START]

  first_dx <- fread(file.path(DATA_DIR, "ukb_incident_outcomes_51.csv"))
  first_dx[, `:=`(eid = as.character(eid), first_dx_date = as.IDate(first_dx_date))]
  outcomes <- unique(first_dx$outcome)

  main_cox <- fit_cox_models(cohort, first_dx, outcomes)
  fwrite(main_cox, file.path(OUT_DIR, "incident_disease_cox_m0_m3.csv"))

  # Alternative mixed-day weights (w = 0.25, 0.75, 1.00)
  wt_list <- lapply(c(0.25, 0.75, 1.00), function(w) {
    cohort[, score_w := (w * n_mixed + n_commercial_only) / n_valid_days]
    r <- fit_cox_models(cohort, first_dx, outcomes, score_col = "score_w")
    r[model %in% c("M2", "M3")][, mixed_weight := w]
  })
  fwrite(rbindlist(wt_list), file.path(OUT_DIR, "incident_disease_weight_sensitivity.csv"))

  sig_outcomes <- unique(main_cox[model %in% c("M2", "M3") & q_value < 0.05, outcome])
  fwrite(fit_spline_dose_response(cohort, first_dx, sig_outcomes),
         file.path(OUT_DIR, "incident_disease_splines.csv"))
  fwrite(fit_bmi_stratified(cohort, first_dx, sig_outcomes),
         file.path(OUT_DIR, "incident_disease_bmi_stratified.csv"))
  fwrite(fit_age65_piecewise(cohort, first_dx, outcomes),
         file.path(OUT_DIR, "incident_disease_age65_sensitivity.csv"))
}

if (sys.nframe() == 0L) main()
