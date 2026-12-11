# =============================================================================
#  ia_B_gp_extension.R -- DERIVED PANEL: the inertia-free (Garleanu-Pedersen)
#  belief extended to the eligible zero positions of the baseline universe A.
#
#  gamma = 1, lambda = 0.1839) is kept for positive positions; its aim portfolio
#  is long-only clipped and normalized, so a current zero has aim zero at every
#  speed in (0, 1] and does not change the fund's aim portfolio. A zero position
#  receives the portfolio-implied index from the aim portfolio's factor exposure
#  and the market-weight adjustment: alpha = b' Sf (b_aim - b_bench) - ivar*mktwt.
#  The held reconstruction is verified against the stored GP alpha to 1e-10.
#  Only fund-quarters with a genuine prior fund report are kept (a first report
#  reveals no trade), including positions whose prior weight is zero.
#
#  Used by v5_iab_overreaction.R and v5_iab_confirmatory.R (tab:overreact,
#  tab:confirmatory).
#
#  Output: derived/gp_alpha_ext_A/gp_<yq>.parquet (16-quarter blocks)
# =============================================================================
Sys.setenv(MF_UNIVERSE = "A")
if (!exists("BUILD_DIR")) source("00_setup.R")
stopifnot(UNIVERSE == "A")
setDTthreads(2); arrow::set_cpu_count(2)
suppressPackageStartupMessages(library(dplyr))
OUT <- file.path(DERIV_DIR, "gp_alpha_ext_A"); dir.create(OUT, showWarnings = FALSE)

gp <- arrow::open_dataset(file.path(BUILD_DIR, "gp_alpha_panel.parquet"))
ap <- arrow::open_dataset(file.path(BUILD_DIR, "alpha_panel_A.parquet"))
b  <- read_panel("factor_betas"); bc <- paste0("b_", c("mktrf","smb","hml","umd"))
for (v in bc) set(b, j = v, value = pmin(4, pmax(-4, b[[v]])))
b[, ivar := pmin(.25, pmax(1e-4, ivar))]
covs <- read_panel("factor_cov")
b <- merge(b, read_panel("stock_qret", c("permno","yq","mktwt")), by = c("permno","yq"), all.x = TRUE)
bench <- b[is.finite(mktwt), lapply(.SD, function(x) sum(x * mktwt) / sum(mktwt)), by = yq, .SDcols = bc]
b[!is.finite(mktwt), mktwt := 0]

# fund-quarters preceded by a fund report (holdings calendar through 2024Q4)
cal <- unique(read_panel("holdings_panel", c("fundno","yq"))[yq <= 2024L * 4L + 3L])
cal[, fundno := as.integer(fundno)]; setorder(cal, fundno, yq)
cal[, next_q := shift(yq, type = "lead"), by = fundno]
prior <- cal[!is.na(next_q), .(fundno, yq = next_q)]; rm(cal)

aud <- list()
for (lo in seq(1980L * 4L, 2024L * 4L, by = 16L)) {
  hi <- min(lo + 16L, 2025L * 4L)
  h <- as.data.table(gp %>% filter(yq >= lo, yq < hi, n_holdings >= MIN_HOLD, n_holdings <= MAX_HOLD) %>%
        select(fundno, permno, yq, w, aim, alpha, ivar, n_holdings, spell_id, holding_age) %>% collect())
  h[, fundno := as.integer(fundno)]; h[, held := TRUE]
  hb <- merge(h[, .(fundno, permno, yq, aim, alpha)], b[yq >= lo & yq < hi], by = c("permno","yq"))
  fb <- hb[, lapply(.SD, function(x) sum(x * aim)), by = .(fundno, yq), .SDcols = bc]
  fb <- merge(fb, bench[yq >= lo & yq < hi], by = "yq", suffixes = c("", "_bench"))
  fb <- merge(fb, covs[yq >= lo & yq < hi], by = "yq")
  for (i in 0:3) fb[, (paste0("sfa_", i)) := Reduce(`+`, lapply(0:3, function(j)
    get(paste0("sf_", i, j)) * (get(bc[j + 1]) - get(paste0(bc[j + 1], "_bench")))))]
  sf <- fb[, c("fundno","yq", paste0("sfa_", 0:3)), with = FALSE]
  hb <- merge(hb, sf, by = c("fundno","yq"))
  hb[, rec := b_mktrf * sfa_0 + b_smb * sfa_1 + b_hml * sfa_2 + b_umd * sfa_3 + ivar * (aim - mktwt)]
  err <- max(abs(hb$alpha - hb$rec), na.rm = TRUE); stopifnot(err < 1e-10)
  z <- as.data.table(ap %>% filter(yq >= lo, yq < hi, n_holdings >= MIN_HOLD, n_holdings <= MAX_HOLD, !held) %>%
        select(fundno, permno, yq, n_holdings, spell_id, holding_age) %>% collect())
  z[, fundno := as.integer(fundno)]
  z <- merge(z, b[yq >= lo & yq < hi], by = c("permno","yq"))
  z <- merge(z, sf, by = c("fundno","yq"))
  z[, `:=`(w = 0, aim = 0, held = FALSE,
           alpha = b_mktrf * sfa_0 + b_smb * sfa_1 + b_hml * sfa_2 + b_umd * sfa_3 - ivar * mktwt)]
  z <- z[, names(h), with = FALSE]
  all <- merge(rbindlist(list(h, z), use.names = TRUE), prior, by = c("fundno","yq"))
  stopifnot(!anyDuplicated(all, by = c("fundno","permno","yq")), all(all$aim >= 0), all(all[held == FALSE, aim] == 0))
  arrow::write_parquet(arrow::Table$create(all), file.path(OUT, sprintf("gp_%d.parquet", lo)))
  aud[[length(aud) + 1L]] <- data.table(block = lo, N = nrow(all), held = sum(all$held), zeros = sum(!all$held),
                                        max_held_reconstruction_error = err)
  cat(sprintf("block %d: %s rows (%s zeros), held reconstruction error %.1e\n", lo, big(nrow(all)), big(sum(!all$held)), err))
  rm(h, hb, fb, sf, z, all); gc(verbose = FALSE)
}
print(rbindlist(aud))
