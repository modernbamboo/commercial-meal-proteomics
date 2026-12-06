suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
  library(splines)
})

source("config/paths.R")

# Derive commercial meal score from UKB Oxford WebQ field 20089 (instances 0-4)
# Codes: 461-464 = commercial meals; 465 = home-cooked meals
derive_commercial_meal_score <- function(meal_dt, w_mixed = 0.5) {
  meal_cols <- paste0("p20089_i", 0:4)
  home_n <- comm_n <- mix_n <- tot_n <- integer(nrow(meal_dt))

  for (cc in meal_cols) {
    s <- meal_dt[[cc]]
    valid <- !is.na(s) & nzchar(s)
    has_home <- grepl("465", s)
    has_comm <- grepl("46[1-4]", s)

    tot_n  <- tot_n  + as.integer(valid)
    home_n <- home_n + as.integer(valid & has_home & !has_comm)
    comm_n <- comm_n + as.integer(valid & !has_home & has_comm)
    mix_n  <- mix_n  + as.integer(valid & has_home & has_comm)
  }

  out <- data.table(
    eid = as.character(meal_dt$eid),
    n_valid_days = tot_n,
    n_home_only = home_n,
    n_mixed = mix_n,
    n_commercial_only = comm_n
  )
  out <- out[n_valid_days >= 1L]
  out[, commercial_meal_score := (w_mixed * n_mixed + n_commercial_only) / n_valid_days]
  out[, unweighted_commercial_prop := (n_mixed + n_commercial_only) / n_valid_days]
  out[, score_group := factor(
    fcase(
      commercial_meal_score == 0, "Home-only",
      commercial_meal_score <= 0.5, "Low-to-moderate",
      default = "High"
    ),
    levels = c("Home-only", "Low-to-moderate", "High")
  )]
  out
}

extract_hc3 <- function(fit, terms) {
  vc <- sandwich::vcovHC(fit, type = "HC3")
  cf <- coef(fit)[terms]
  se <- sqrt(diag(vc)[terms])
  z  <- cf / se
  data.table(
    term = terms,
    beta = unname(cf),
    se_hc3 = unname(se),
    ci_low = unname(cf - qnorm(0.975) * se),
    ci_high = unname(cf + qnorm(0.975) * se),
    p_value = unname(2 * pnorm(-abs(z)))
  )
}

fit_baseline_bmi <- function(dt) {
  vars <- c("bmi", "score_group", "age", "sex", "ethnicity",
            "townsend", "education", "smoking", "alcohol")
  cc <- dt[complete.cases(dt[, ..vars])]
  fit <- lm(bmi ~ score_group + age + sex + ethnicity +
              townsend + education + smoking + alcohol, data = cc)
  res <- extract_hc3(fit, c("score_groupLow-to-moderate", "score_groupHigh"))
  res[, n := nrow(cc)]
  res
}

fit_imaging_bmi_spline <- function(dt) {
  vars <- c("bmi_imaging", "bmi", "commercial_meal_score", "followup_years",
            "age", "sex", "ethnicity", "townsend", "education", "smoking", "alcohol")
  cc <- dt[complete.cases(dt[, ..vars])]
  cc[, followup_c := followup_years - mean(followup_years)]

  f_lin <- lm(bmi_imaging ~ commercial_meal_score + bmi + age + sex + ethnicity +
                townsend + education + smoking + alcohol + followup_c, data = cc)
  f_spl <- lm(bmi_imaging ~ ns(commercial_meal_score, knots = c(0.25, 0.50)) +
                bmi + age + sex + ethnicity + townsend + education +
                smoking + alcohol + followup_c, data = cc)

  nonlin_p <- anova(f_lin, f_spl)$`Pr(>F)`[2L]
  grid <- data.table(commercial_meal_score = seq(0, 1, by = 0.05))
  for (v in c("bmi", "age", "townsend", "followup_c")) grid[, (v) := mean(cc[[v]])]
  for (v in c("sex", "ethnicity", "education", "smoking", "alcohol")) {
    grid[, (v) := factor(levels(cc[[v]])[1L], levels = levels(cc[[v]]))]
  }

  X <- model.matrix(delete.response(terms(f_spl)), grid)
  X_diff <- sweep(X, 2L, X[1L, ], "-")
  vc <- sandwich::vcovHC(f_spl, type = "HC3")
  est <- as.numeric(X_diff %*% coef(f_spl))
  se  <- sqrt(pmax(0, rowSums((X_diff %*% vc) * X_diff)))

  list(
    curve = data.table(
      score = grid$commercial_meal_score,
      diff_vs_zero = est,
      ci_low = est - qnorm(0.975) * se,
      ci_high = est + qnorm(0.975) * se,
      n = nrow(cc),
      p_nonlinear = nonlin_p
    ),
    linear = extract_hc3(f_lin, "commercial_meal_score")
  )
}

main <- function() {
  meal_raw <- fread(file.path(DATA_DIR, "ukb_webq_mealtype.csv"), colClasses = "character")
  covs <- recode_ukb_covariates(fread(file.path(DATA_DIR, "ukb_baseline_covariates.csv")))
  covs[, eid := as.character(eid)]

  scores <- derive_commercial_meal_score(meal_raw)
  cohort <- merge(scores, covs, by = "eid", all.x = TRUE, sort = FALSE)
  fwrite(cohort, file.path(OUT_DIR, "dietary_cohort.csv"))

  bmi_ge3 <- fit_baseline_bmi(cohort[n_valid_days >= 3L])
  bmi_ge1 <- fit_baseline_bmi(cohort)
  fwrite(rbind(bmi_ge3[, subset := "ge3_recalls"], bmi_ge1[, subset := "ge1_recall"]),
         file.path(OUT_DIR, "baseline_bmi_associations.csv"))

  if (all(c("bmi_imaging", "followup_years") %in% names(cohort))) {
    long_ge3 <- fit_imaging_bmi_spline(cohort[n_valid_days >= 3L])
    long_ge1 <- fit_imaging_bmi_spline(cohort)
    fwrite(rbind(long_ge3$curve[, subset := "ge3_recalls"],
                 long_ge1$curve[, subset := "ge1_recall"]),
           file.path(OUT_DIR, "imaging_bmi_spline.csv"))
  }
}

if (sys.nframe() == 0L) main()
