# =============================================================================
#  06_build_gp_zeros.R -- DERIVED PANELS: the inertia-free (Garleanu-Pedersen)
#  belief extended to eligible zero positions (Option A universe).
#
#  The GP belief inverts the fund's clipped, normalized aim portfolio
#  aim = max(0, w_bh + a / lambda) / sum(.) instead of its reported weights. A
#  current zero has aim zero at every speed in (0, 1]; it still receives an
#  alpha through the aim portfolio's factor exposures and the market-weight
#  adjustment: alpha = sum_k beta_k s_k + ivar (aim - mktwt), where
#  s = Sigma_f (beta_aim - beta_mkt). A prior fund report is required (a first
#  report does not reveal a trade). Two outputs:
#
#   (1) derived/gp_alpha_A/gp_<block>.parquet -- the stored-speed GP panel
#       (lambda = 0.1839, gp_alpha_panel) with eligible zeros added: positive
#       rows copied from gp_alpha_panel (their alpha is reconstructed to 1e-10 as
#       a check), zero rows inverted from the fund's stored aim. Used by Table
#
#   (2) derived/gp_lambda_A/v_<block>.parquet -- every Option A row re-inverted
#       with the aim at lambda = 0.18 (a_gp018), plus gp_ok = the aim portfolio is
#       non-empty at every speed of IA Table rb_belief Panel B (0.10, 0.15, 0.18,
#       0.25, 0.50, 1.00), and prior_ok. Used by Table tab:primacy column 3
#       (main_03_primacy.R).
#       the FF4 betas and factor covariances are the build inputs
#       (factor_betas, factor_cov), which that script reproduces to 1e-10.
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
suppressPackageStartupMessages(library(dplyr))
setDTthreads(2); arrow::set_cpu_count(2)
say <- function(...) { cat(format(Sys.time()), paste0(..., collapse = ""), "\n"); flush.console() }
rd <- function(f, cols = NULL) as.data.table(if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = dplyr::all_of(cols)))
OUT1 <- file.path(DERIV_DIR, "gp_alpha_A"); OUT2 <- file.path(DERIV_DIR, "gp_lambda_A")
for (p in c(OUT1, OUT2)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

gp  <- arrow::open_dataset(file.path(BUILD_DIR, "gp_alpha_panel.parquet"))
apA <- arrow::open_dataset(file.path(BUILD_DIR, "alpha_panel_A.parquet"))
act <- arrow::open_dataset(file.path(BUILD_DIR, "active_panel.parquet"))
b <- rd(file.path(BUILD_DIR, "factor_betas.parquet")); bc <- paste0("b_", c("mktrf","smb","hml","umd"))
b <- b[, c("permno","yq", bc, "ivar"), with = FALSE]
for (v in bc) set(b, j = v, value = pmin(4, pmax(-4, b[[v]])))
b[, ivar := pmin(.25, pmax(1e-4, ivar))]
covs <- rd(file.path(BUILD_DIR, "factor_cov.parquet"), c("yq", paste0("sf_", rep(0:3, each = 4), rep(0:3, 4))))
mw <- read_panel("stock_qret", c("permno","yq","mktwt"))
b <- merge(b, mw, by = c("permno","yq"), all.x = TRUE)
bench <- b[is.finite(mktwt), lapply(.SD, function(x) sum(x * mktwt) / sum(mktwt)), by = yq, .SDcols = bc]
b[!is.finite(mktwt), mktwt := 0]
# valid prior-report calendar: fund-quarters that follow an earlier re
cal <- unique(read_panel("holdings_panel", c("fundno","yq"))[yq <= 2024L * 4L + 3L])
cal[, fundno := as.integer(fundno)]; setorder(cal, fundno, yq)
cal[, next_q := shift(yq, type = "lead"), by = fundno]
prior <- unique(cal[!is.na(next_q), .(fundno, yq = next_q)]); rm(cal); gc()

# factor exposures of a fund's aim portfolio -> s = Sigma_f (beta_aim - beta_mkt)
fund_s <- function(wt, lo, hi) {
  hb <- merge(wt, b[yq >= lo & yq < hi], by = c("permno","yq"))
  fb <- hb[, lapply(.SD, function(x) sum(x * w)), by = .(fundno, yq), .SDcols = bc]
  fb <- merge(fb, bench[yq >= lo & yq < hi], by = "yq", suffixes = c("", "_bench"))
  fb <- merge(fb, covs[yq >= lo & yq < hi], by = "yq")
  for (i in 0:3) fb[, (paste0("sfa_", i)) := Reduce(`+`, lapply(0:3, function(j)
    get(paste0("sf_", i, j)) * (get(bc[j + 1]) - get(paste0(bc[j + 1], "_bench")))))]
  fb[, c("fundno", "yq", paste0("sfa_", 0:3)), with = FALSE]
}

## ---- (1) stored-speed GP panel with eligible zeros ------------------------------
aud <- list()
for (lo in seq(1980L * 4L, 2024L * 4L, by = 16L)) {
  hi <- min(lo + 16L, 2025L * 4L); target <- file.path(OUT1, sprintf("gp_%d.parquet", lo))
  h <- as.data.table(gp %>% filter(yq >= lo, yq < hi, n_holdings >= 10, n_holdings <= 499) %>%
         select(fundno, permno, yq, w, aim, alpha, ivar, n_holdings, spell_id, holding_age) %>% collect())
  h[, fundno := as.integer(fundno)]; h[, held := TRUE]
  sf <- fund_s(h[, .(fundno, permno, yq, w = aim)], lo, hi)
  hb <- merge(merge(h[, .(fundno, permno, yq, aim, alpha)], b[yq >= lo & yq < hi], by = c("permno","yq")), sf, by = c("fundno","yq"))
  hb[, rec := b_mktrf * sfa_0 + b_smb * sfa_1 + b_hml * sfa_2 + b_umd * sfa_3 + ivar * (aim - mktwt)]
  err <- max(abs(hb$alpha - hb$rec), na.rm = TRUE); stopifnot(err < 1e-10)
  z <- as.data.table(apA %>% filter(yq >= lo, yq < hi, n_holdings >= 10, n_holdings <= 499, !held) %>%
         select(fundno, permno, yq, n_holdings, spell_id, holding_age) %>% collect())
  z[, fundno := as.integer(fundno)]
  z <- merge(z, b[yq >= lo & yq < hi], by = c("permno","yq"))
  z <- merge(z, sf, by = c("fundno","yq"))
  z[, `:=`(w = 0, aim = 0, held = FALSE, alpha = b_mktrf * sfa_0 + b_smb * sfa_1 + b_hml * sfa_2 + b_umd * sfa_3 - ivar * mktwt)]
  all <- rbindlist(list(h, z[, names(h), with = FALSE]), use.names = TRUE)
  all <- merge(all, prior, by = c("fundno","yq"))
  stopifnot(!anyDuplicated(all, by = c("fundno","permno","yq")), all(all$aim >= 0), all(all[held == FALSE, aim] == 0))
  arrow::write_parquet(arrow::Table$create(all), target)
  aud[[length(aud) + 1L]] <- data.table(block = lo, N = nrow(all), held = sum(all$held), zeros = sum(!all$held), max_err = err)
  say("gp_alpha_A block ", lo, ": ", big(nrow(all)), " rows, reconstruction error ", signif(err, 3))
  rm(h, hb, sf, z, all); gc()
}
print(rbindlist(aud)[, .(N = sum(N), held = sum(held), zeros = sum(zeros), max_err = max(max_err))])

## ---- (2) every Option A row re-inverted at lambda = 0.18 -------------------------
LAMS <- c(.10, .15, .18, .25, .50, 1.00)
for (lo in seq(1980L * 4L, 2024L * 4L, by = 8L)) {
  hi <- min(lo + 8L, 2025L * 4L); target <- file.path(OUT2, sprintf("v_%d.parquet", lo))
  h <- as.data.table(apA %>% filter(yq >= lo, yq < hi, n_holdings >= 10, n_holdings <= 499) %>%
         select(fundno, permno, yq, held) %>% collect())
  h[, `:=`(fundno = as.integer(fundno), permno = as.integer(permno), yq = as.integer(yq))]
  a <- as.data.table(act %>% filter(yq >= lo, yq < hi, n_holdings >= 10, n_holdings <= 499, shrcd == 10 | shrcd == 11) %>%
         select(fundno, permno, yq, w_passive, active_w) %>% collect())
  a[, `:=`(fundno = as.integer(fundno), permno = as.integer(permno), yq = as.integer(yq))]
  ok <- a[, .(gp_ok = all(vapply(LAMS, function(l) { s <- sum(pmax(0, w_passive + active_w / l)); is.finite(s) && s > 0 }, TRUE))),
          by = .(fundno, yq)]
  a[, aim := pmax(0, w_passive + active_w / .18)]; a[, aim := aim / sum(aim), by = .(fundno, yq)]
  sf <- fund_s(a[, .(fundno, permno, yq, w = aim)], lo, hi)
  x <- merge(h, b[yq >= lo & yq < hi, c("permno","yq", bc, "ivar", "mktwt"), with = FALSE], by = c("permno","yq"))
  stopifnot(nrow(x) == nrow(h))
  x <- merge(x, sf, by = c("fundno","yq"), all.x = TRUE)
  x <- merge(x, a[, .(fundno, permno, yq, aim)], by = c("fundno","permno","yq"), all.x = TRUE)
  x[is.na(aim), aim := 0]
  x[, a_gp018 := b_mktrf * sfa_0 + b_smb * sfa_1 + b_hml * sfa_2 + b_umd * sfa_3 + ivar * (aim - mktwt)]
  x <- merge(x, ok, by = c("fundno","yq"), all.x = TRUE); x[is.na(gp_ok), gp_ok := FALSE]
  x[, prior_ok := FALSE]; x[prior, on = .(fundno, yq), prior_ok := TRUE]
  arrow::write_parquet(x[, .(fundno, permno, yq, held, a_gp018, gp_ok, prior_ok)], target)
  say("gp_lambda_A block ", lo, ": ", big(nrow(x)), " rows; non-finite a_gp018 ", sum(!is.finite(x$a_gp018)),
      "; fund-quarters failing some speed ", ok[gp_ok == FALSE, .N])
  rm(h, a, ok, sf, x); gc()
}
say("GP PANELS COMPLETE")
