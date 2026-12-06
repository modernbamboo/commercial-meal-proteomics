DATA_DIR <- Sys.getenv("CMPP_DATA_DIR", unset = "data")
OUT_DIR  <- Sys.getenv("CMPP_OUT_DIR", unset = "results")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FOLLOWUP_START <- as.Date("2012-07-01")
ADMIN_CENSOR   <- as.Date("2023-03-31")

COVARIATES_11 <- c(
  "age", "sex", "ethnicity", "townsend", "education",
  "smoking", "alcohol", "moderate_activity_days",
  "vigorous_activity_days", "sleep_hours", "bmi"
)

MALE_ONLY_OUTCOMES   <- c("Benign prostatic hyperplasia", "Prostate cancer")
FEMALE_ONLY_OUTCOMES <- c("Breast cancer", "Endometrial/uterine cancer")

recode_ukb_covariates <- function(dt) {
  for (nm in c("moderate_activity_days", "vigorous_activity_days", "sleep_hours")) {
    if (nm %in% names(dt)) {
      dt[, (nm) := suppressWarnings(as.numeric(get(nm)))]
      dt[get(nm) < 0, (nm) := NA_real_]
    }
  }
  if ("sex" %in% names(dt)) {
    dt[, sex := factor(sex, levels = c("Female", "Male"))]
  }
  if ("ethnicity" %in% names(dt)) {
    dt[, ethnicity := factor(ethnicity, levels = c("White", "Other"))]
  }
  if ("education" %in% names(dt)) {
    dt[, education := factor(education, levels = c("No_degree", "Degree"))]
  }
  if ("smoking" %in% names(dt)) {
    dt[, smoking := factor(smoking, levels = c("Never", "Former", "Current"))]
  }
  if ("alcohol" %in% names(dt)) {
    dt[, alcohol := factor(alcohol)]
  }
  dt
}
