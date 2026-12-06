suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ReactomePA)
  library(parallel)
})

source("config/paths.R")

find_two_peaks <- function(counts_dt, min_sep = 5L) {
  setorder(counts_dt, center_age)
  y <- counts_dt$n_sig
  a <- counts_dt$center_age
  is_max <- vapply(seq_along(y), function(i) {
    left_ok  <- (i == 1L) || (y[i] >= y[i - 1L])
    right_ok <- (i == length(y)) || (y[i] >= y[i + 1L])
    left_ok && right_ok
  }, logical(1))
  cand <- counts_dt[is_max][order(-n_sig, center_age)]
  p1 <- cand$center_age[1L]
  p2 <- cand[abs(center_age - p1) >= min_sep, center_age][1L]
  sort(c(p1, p2))
}

run_peak_enrichment <- function(genes, universe_entrez) {
  eg <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID
  if (length(eg) < 3L) return(data.table())

  res <- list()
  for (bg_name in c("database", "proteome")) {
    univ <- if (bg_name == "proteome") universe_entrez else NULL
    go_bp <- tryCatch(enrichGO(eg, OrgDb = org.Hs.eg.db, ont = "BP", universe = univ,
                               minGSSize = 10L, maxGSSize = 500L, pvalueCutoff = 1, qvalueCutoff = 1),
                      error = function(e) NULL)
    kegg  <- tryCatch(enrichKEGG(eg, organism = "hsa", universe = univ,
                                 minGSSize = 10L, maxGSSize = 500L, pvalueCutoff = 1, qvalueCutoff = 1),
                      error = function(e) NULL)
    react <- tryCatch(enrichPathway(eg, organism = "human", universe = univ,
                                    minGSSize = 10L, maxGSSize = 500L, pvalueCutoff = 1, qvalueCutoff = 1),
                      error = function(e) NULL)

    for (nm in c("GO_BP", "KEGG", "Reactome")) {
      obj <- switch(nm, GO_BP = go_bp, KEGG = kegg, Reactome = react)
      if (!is.null(obj) && nrow(as.data.frame(obj)) > 0L) {
        dt <- as.data.table(as.data.frame(obj))
        dt[, `:=`(source = nm, background = bg_name)]
        res[[length(res) + 1L]] <- dt
      }
    }
  }
  rbindlist(res, fill = TRUE)
}

run_peak_protein_cox <- function(dt, first_dx, peak_proteins, outcomes, n_cores = 2L) {
  n_family <- length(peak_proteins)
  jobs <- mclapply(outcomes, function(oc) {
    sub <- copy(dt)
    if (oc %in% MALE_ONLY_OUTCOMES)   sub <- sub[sex == "Male"]
    if (oc %in% FEMALE_ONLY_OUTCOMES) sub <- sub[sex == "Female"]

    dx <- first_dx[outcome == oc, .(eid, first_dx_date)]
    sub <- merge(sub, dx, by = "eid", all.x = TRUE, sort = FALSE)
    sub <- sub[is.na(first_dx_date) | first_dx_date > baseline_date]
    sub[, censor_date := pmin(death_date, ADMIN_CENSOR, na.rm = TRUE)]
    sub <- sub[censor_date > baseline_date]
    sub[, event := as.integer(!is.na(first_dx_date) & first_dx_date <= censor_date)]
    sub[, exit_date := pmin(first_dx_date, censor_date, na.rm = TRUE)]
    sub[, followup_yr := as.numeric(as.IDate(exit_date) - as.IDate(baseline_date)) / 365.25]
    sub <- sub[followup_yr > 0]

    covs <- if (oc %in% c(MALE_ONLY_OUTCOMES, FEMALE_ONLY_OUTCOMES)) setdiff(COVARIATES_11, "sex") else COVARIATES_11
    rows <- lapply(peak_proteins, function(pr) {
      d <- sub[is.finite(get(pr))]
      if (sum(d$event) < 5L) return(NULL)
      d[, protein_z := as.numeric(scale(get(pr)))]
      f <- as.formula(paste("Surv(followup_yr, event) ~ protein_z +", paste(covs, collapse = " + ")))
      fit <- tryCatch(coxph(f, data = d, ties = "efron"), error = function(e) NULL)
      if (is.null(fit)) return(NULL)
      s <- summary(fit)
      b <- s$coefficients["protein_z", ]
      ci <- s$conf.int["protein_z", ]
      ph_p <- tryCatch(cox.zph(fit, terms = TRUE, global = FALSE)$table["protein_z", "p"],
                       error = function(e) NA_real_)
      data.table(
        outcome = oc, protein = pr, n = nrow(d), events = sum(d$event),
        hr = unname(ci["exp(coef)"]), ci_low = unname(ci["lower .95"]),
        ci_high = unname(ci["upper .95"]), p_value = unname(b["Pr(>|z|)"]),
        ph_p = unname(ph_p)
      )
    })
    res <- rbindlist(rows)
    res[, bonferroni_sig := p_value < (0.05 / n_family)]
    res
  }, mc.cores = n_cores)

  rbindlist(jobs)
}

main <- function() {
  deswan <- fread(file.path(OUT_DIR, "deswan_all_widths_strata.csv"))
  pooled <- deswan[width == 3L & stratum == "Overall"]
  counts <- pooled[, .(n_sig = sum(q_value < 0.05)), by = center_age]
  peaks <- find_two_peaks(counts, min_sep = 5L)

  early_set <- pooled[center_age == peaks[1L] & q_value < 0.05, protein]
  late_set  <- pooled[center_age == peaks[2L] & q_value < 0.05, protein]
  early_only <- setdiff(early_set, late_set)
  late_only  <- setdiff(late_set, early_set)

  mods <- fread(file.path(OUT_DIR, "protein_modules.csv"))
  mods[, crest := fcase(
    protein %in% early_only, "Early_only",
    protein %in% late_only,  "Late_only",
    protein %in% intersect(early_set, late_set), "Shared",
    default = "Neither"
  )]
  tab <- table(mods[crest %in% c("Early_only", "Late_only"), .(crest, module)])
  fisher_p <- fisher.test(tab)$p.value
  fwrite(mods, file.path(OUT_DIR, "deswan_peak_membership.csv"))
  fwrite(data.table(early_peak = peaks[1L], late_peak = peaks[2L],
                    n_early_only = length(early_only), n_late_only = length(late_only),
                    n_shared = length(intersect(early_set, late_set)),
                    module_fisher_p = fisher_p),
         file.path(OUT_DIR, "deswan_peak_summary.csv"))

  all_proteins <- fread(file.path(OUT_DIR, "pwas_2920_results.csv"))$protein
  univ_entrez <- unique(bitr(all_proteins, fromType = "SYMBOL", toType = "ENTREZID",
                             OrgDb = org.Hs.eg.db)$ENTREZID)
  enrich_res <- rbind(
    run_peak_enrichment(early_only, univ_entrez)[, crest := "Early_only"],
    run_peak_enrichment(late_only,  univ_entrez)[, crest := "Late_only"],
    fill = TRUE
  )
  fwrite(enrich_res, file.path(OUT_DIR, "deswan_peak_enrichment.csv"))

  cohort <- recode_ukb_covariates(fread(file.path(OUT_DIR, "dietary_cohort.csv")))
  cohort[, `:=`(eid = as.character(eid), baseline_date = as.IDate(baseline_date),
                death_date = as.IDate(death_date))]
  olink <- fread(file.path(DATA_DIR, "ukb_olink_baseline_2920.csv"))
  olink[, eid := as.character(eid)]
  dt <- merge(cohort, olink, by = "eid", sort = FALSE)
  req <- c("commercial_meal_score", COVARIATES_11)
  dt <- dt[complete.cases(dt[, ..req])]

  first_dx <- fread(file.path(DATA_DIR, "ukb_incident_outcomes_51.csv"))
  first_dx[, `:=`(eid = as.character(eid), first_dx_date = as.IDate(first_dx_date))]

  cox_res <- run_peak_protein_cox(dt, first_dx, c(early_only, late_only), unique(first_dx$outcome))
  fwrite(cox_res, file.path(OUT_DIR, "deswan_peak_protein_disease_cox.csv"))
}

if (sys.nframe() == 0L) main()
