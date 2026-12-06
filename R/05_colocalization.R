suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

source("config/paths.R")

run_pair_coloc <- function(region_dt, n_cases, n_controls) {
  z <- region_dt[info_pqtl >= 0.8 & maf_pqtl >= 0.01 & maf_gwas >= 0.01]
  z <- z[!duplicated(snp)]
  if (nrow(z) < 100L) {
    return(list(status = "insufficient_variants", n_snps = nrow(z)))
  }

  d1 <- list(
    beta = z$beta_pqtl,
    varbeta = z$se_pqtl^2,
    snp = z$snp,
    position = z$pos_hg38,
    MAF = z$maf_pqtl,
    N = round(median(z$n_pqtl, na.rm = TRUE)),
    type = "quant",
    sdY = 1
  )
  n_total <- n_cases + n_controls
  d2 <- list(
    beta = z$beta_gwas,
    varbeta = z$se_gwas^2,
    snp = z$snp,
    position = z$pos_hg38,
    MAF = z$maf_gwas,
    N = n_total,
    type = "cc",
    s = n_cases / n_total
  )

  res_primary <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  res_strict  <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-6)

  list(
    status = "ok",
    n_snps = nrow(z),
    pp_h0 = unname(res_primary$summary["PP.H0.abf"]),
    pp_h1 = unname(res_primary$summary["PP.H1.abf"]),
    pp_h2 = unname(res_primary$summary["PP.H2.abf"]),
    pp_h3 = unname(res_primary$summary["PP.H3.abf"]),
    pp_h4 = unname(res_primary$summary["PP.H4.abf"]),
    pp_h4_strict = unname(res_strict$summary["PP.H4.abf"]),
    colocalized_primary = unname(res_primary$summary["PP.H4.abf"]) >= 0.8,
    colocalized_strict  = unname(res_strict$summary["PP.H4.abf"]) >= 0.8
  )
}

main <- function() {
  manifest <- fread(file.path(DATA_DIR, "coloc_manifest_mr_sig_pairs.csv"))
  out <- lapply(seq_len(nrow(manifest)), function(i) {
    row <- manifest[i]
    reg_file <- file.path(DATA_DIR, "coloc_regions", row$region_file)
    reg <- fread(reg_file)
    ans <- run_pair_coloc(reg, row$n_cases, row$n_controls)
    cbind(row[, .(pair_id, protein, endpoint)], as.data.table(ans))
  })
  fwrite(rbindlist(out, fill = TRUE), file.path(OUT_DIR, "coloc_abf_summary.csv"))
}

if (sys.nframe() == 0L) main()
