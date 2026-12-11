# =============================================================================
#  07_build_gp_speed_panels.R -- DERIVED PANELS: the inertia-free (Garleanu-Pedersen)
#  belief on the baseline universe (held positions plus eligible zeros).
#
#  Two panels, both built from the stored FF4 inversion inputs (build/f01) and the
#  stored GP aim portfolios (build/g02), and both requiring a genuine prior fund
#  report (a first report reveals no trade):
#
#   (1) derived/gp_alpha_A_999/gp_<block>.parquet -- the stored-speed GP panel
#       (lambda = 0.18390135659145843, build/g02) extended to the eligible zero
#       positions of alpha_panel_A, screened to 10--999 holdings. Positive alphas
#       equal build/gp_alpha_panel exactly (checked to 1e-10); a current zero has
#       clipped aim weight zero, so its alpha is beta' Sigma_F (beta_f - beta_mkt)
#       - sigma^2 w_mkt with the fund's own aim-portfolio factor exposure.
#       and ia_B_speccurve.R (fig:speccurve).
#
#   (2) derived/gp_speed_primacy_A.parquet -- the re-inversion of every
#       alpha_panel_A position (10--499 holdings) on the clipped, normalized aim
#       portfolio at the six speeds of the belief appendix (0.10, 0.15, 0.18,
#       0.25, 0.50, 1), restricted to the predetermined primacy rows (first-ever
#       purchase dated on the screened held history with a CRSP size record; the
#       reproduced and checked against the stored alpha to 1e-10). Used by
#       ia_B_robustness.R (tab:a2_robustness, column 3: speed 0.18; one fund-quarter
#       whose clipped aim is empty at speed 0.10 is excluded from every speed).
#
#  Stored alphas are monthly gamma = 1 indices; standardized loadings are
#  invariant to the common calibration scale.
#  Set FORCE_BUILD=1 to rebuild existing outputs.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); arrow::set_cpu_count(2)
stopifnot(UNIVERSE == "A")
FORCE <- nzchar(Sys.getenv("FORCE_BUILD"))
t0 <- Sys.time()
say <- function(...) { cat(sprintf("[%5.1f min] ", as.numeric(Sys.time() - t0, units = "mins")), sprintf(...), "\n", sep = ""); flush.console() }
EXT_DIR <- file.path(DERIV_DIR, "gp_alpha_A_999")
SPD_FILE <- file.path(DERIV_DIR, "gp_speed_primacy_A.parquet")
ds_collect <- function(ds, lo, hi, cols, lo_h, hi_h, extra = NULL) {
  q <- dplyr::filter(ds, yq >= lo, yq < hi, n_holdings >= lo_h, n_holdings <= hi_h)
  if (!is.null(extra)) q <- extra(q)
  as.data.table(dplyr::collect(dplyr::select(q, dplyr::all_of(cols))))
}

# ---- shared inversion inputs (FF4 betas and covariance, market weights) -------
bc <- paste0("b_", c("mktrf","smb","hml","umd"))
b <- read_panel("factor_betas")
for (v in bc) set(b, j = v, value = pmin(4, pmax(-4, b[[v]])))
b[, ivar := pmin(.25, pmax(1e-4, ivar))]
covs <- read_panel("factor_cov")
b <- merge(b, read_panel("stock_qret", c("permno","yq","mktwt")), by = c("permno","yq"), all.x = TRUE)
bench <- b[is.finite(mktwt), lapply(.SD, function(x) sum(x * mktwt) / sum(mktwt)), by = yq, .SDcols = bc]
b[!is.finite(mktwt), mktwt := 0]
# the fund's factor tilt relative to the market, times Sigma_F: sfa_i = sum_j sf_ij (beta_f,j - beta_mkt,j)
tilt <- function(fb) {
  fb <- merge(fb, bench, by = "yq", suffixes = c("", "_bench"))
  fb <- merge(fb, covs, by = "yq")
  for (i in 0:3) fb[, (paste0("sfa_", i)) := Reduce(`+`, lapply(0:3, function(j)
    get(paste0("sf_", i, j)) * (get(bc[j + 1]) - get(paste0(bc[j + 1], "_bench")))))]
  fb[, c("fundno", "yq", paste0("sfa_", 0:3)), with = FALSE]
}
fac_part <- quote(b_mktrf * sfa_0 + b_smb * sfa_1 + b_hml * sfa_2 + b_umd * sfa_3)

# ---- the prior-report calendar: quarters in which the fund filed a previous report
cal <- unique(read_panel("holdings_panel", c("fundno","yq"))[yq <= 2024L * 4L + 3L])
cal[, fundno := as.integer(fundno)]; setorder(cal, fundno, yq)
cal[, next_q := shift(yq, type = "lead"), by = fundno]
prior <- unique(cal[!is.na(next_q), .(fundno, yq = next_q)]); rm(cal); gc()
say("prior-report fund-quarters: %s", big(nrow(prior)))

# =============================================================================
#  (1) stored-speed GP panel extended to eligible zeros, 10--999 holdings
# =============================================================================
if (FORCE || !dir.exists(EXT_DIR) || length(list.files(EXT_DIR, "\\.parquet$")) < 12L) {
  dir.create(EXT_DIR, showWarnings = FALSE, recursive = TRUE)
  gp <- arrow::open_dataset(file.path(BUILD_DIR, "gp_alpha_panel.parquet"))
  apA <- arrow::open_dataset(file.path(BUILD_DIR, "alpha_panel_A.parquet"))
  aud <- list()
  for (lo in seq(1980L * 4L, 2024L * 4L, by = 16L)) {
    hi <- min(lo + 16L, 2025L * 4L)
    h <- ds_collect(gp, lo, hi, c("fundno","permno","yq","aim","alpha","n_holdings"), 10, 999)
    if (!nrow(h)) next
    h[, `:=`(fundno = as.integer(fundno), held = TRUE)]
    hb <- merge(h[, .(fundno, permno, yq, aim, alpha)], b[yq >= lo & yq < hi], by = c("permno","yq"))
    sf <- tilt(hb[, lapply(.SD, function(x) sum(x * aim)), by = .(fundno, yq), .SDcols = bc])
    hb <- merge(hb, sf, by = c("fundno","yq"))
    hb[, rec := eval(fac_part) + ivar * (aim - mktwt)]
    err <- max(abs(hb$alpha - hb$rec), na.rm = TRUE); stopifnot(err < 1e-10)
    z <- ds_collect(apA, lo, hi, c("fundno","permno","yq","n_holdings","held"), 10, 999,
                    function(q) dplyr::filter(q, !held))
    z[, fundno := as.integer(fundno)]
    z <- merge(z, b[yq >= lo & yq < hi], by = c("permno","yq"))
    z <- merge(z, sf, by = c("fundno","yq"))
    z[, `:=`(held = FALSE, alpha = eval(fac_part) - ivar * mktwt)]
    all <- rbindlist(list(h[, .(fundno, permno, yq, held, alpha, n_holdings)],
                          z[, .(fundno, permno, yq, held, alpha, n_holdings)]), use.names = TRUE)
    all <- merge(all, prior, by = c("fundno","yq"))            # keep genuine prior-report fund-quarters
    stopifnot(!anyDuplicated(all, by = c("fundno","permno","yq")))
    arrow::write_parquet(all, file.path(EXT_DIR, sprintf("gp_%d.parquet", lo)))
    aud[[length(aud) + 1L]] <- data.table(block = lo, N = nrow(all), held = sum(all$held), zeros = sum(!all$held), max_held_error = err)
    say("GP extension block %d: %s rows (%s held, %s zeros), reconstruction error %.1e", lo, big(nrow(all)), big(sum(all$held)), big(sum(!all$held)), err)
    rm(h, hb, sf, z, all); gc()
  }
  fwrite(rbindlist(aud), file.path(EXT_DIR, "extension_audit.csv"))
} else say("gp_alpha_A_999 present (FORCE_BUILD=1 rebuilds)")

# =============================================================================
#  (2) GP re-inversion at six speeds on the predetermined primacy rows, 10--499
# =============================================================================
if (FORCE || !file.exists(SPD_FILE)) {
  r4 <- build_r4f()
  sq <- read_panel("stock_qret", c("permno","yq","logme"))
  sq <- merge(sq, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
  apA <- arrow::open_dataset(file.path(BUILD_DIR, "alpha_panel_A.parquet"))
  act <- arrow::open_dataset(file.path(BUILD_DIR, "active_panel.parquet"))
  # fund-first anchors on the screened held history with a CRSP size record
  hh <- as.data.table(dplyr::collect(dplyr::select(dplyr::filter(apA, n_holdings >= 10, n_holdings <= 499, held), fundno, permno, yq)))
  hh <- merge(hh, sq[is.finite(logme), .(permno, yq)], by = c("permno","yq"))
  anchors <- hh[, .(first_ever = min(yq)), by = .(fundno = as.integer(fundno), permno)]; rm(hh); gc()
  anchors <- merge(anchors, r4[, .(permno, first_ever = yq, first4 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
  LAMS <- c(.1, .15, .18, .25, .5, 1); LN <- sprintf("a_gp%03d", round(100 * LAMS))
  inv <- function(x, wts) {                                  # alpha of every row of x on the portfolio wts
    wx <- merge(wts, b[yq >= min(x$yq) & yq <= max(x$yq), c("permno","yq",bc), with = FALSE], by = c("permno","yq"))
    sf <- tilt(wx[, lapply(.SD, function(z) sum(z * w)), by = .(fundno, yq), .SDcols = bc])
    y <- merge(x[, c("id","fundno","permno","yq", bc, "ivar", "mktwt"), with = FALSE], sf, by = c("fundno","yq"), all.x = TRUE)
    y <- merge(y, wts[, .(fundno, permno, yq, wa = w)], by = c("fundno","permno","yq"), all.x = TRUE)
    y[is.na(wa), wa := 0]
    y[, a := eval(fac_part) + ivar * (wa - mktwt)]
    y[order(id), a]
  }
  parts <- list(); aud <- list()
  for (lo in seq(1980L * 4L, 2024L * 4L, by = 8L)) {
    hi <- min(lo + 8L, 2025L * 4L)
    h <- ds_collect(apA, lo, hi, c("fundno","permno","yq","w","alpha","held","n_holdings"), 10, 499)
    if (!nrow(h)) next
    h[, `:=`(fundno = as.integer(fundno), permno = as.integer(permno), yq = as.integer(yq), n_holdings = NULL)]
    x <- merge(h, b[yq >= lo & yq < hi], by = c("permno","yq")); stopifnot(nrow(x) == nrow(h))
    x[, id := .I]
    # static FF4 comparator on the observed weights (zero rows carry w = 0)
    a_ff4 <- inv(x, x[, .(fundno, permno, yq, w)])
    err <- max(abs(x[order(id), alpha] - a_ff4)); stopifnot(err < 1e-10)
    a <- ds_collect(act, lo, hi, c("fundno","permno","yq","w_passive","active_w","shrcd","n_holdings"), 10, 499,
                    function(q) dplyr::filter(q, shrcd == 10 | shrcd == 11))
    a[, fundno := as.integer(fundno)]
    setorder(x, id)
    out <- x[, .(fundno, permno, yq, held)]
    for (k in seq_along(LAMS)) {
      a[, aim := pmax(0, w_passive + active_w / LAMS[k])]; a[, aim := aim / sum(aim), by = .(fundno, yq)]
      set(out, j = LN[k], value = inv(x, a[, .(fundno, permno, yq, w = aim)]))
    }
    out[, prior_ok := FALSE]; out[prior, prior_ok := TRUE, on = .(fundno, yq)]
    out <- merge(out, anchors, by = c("fundno","permno"), all.x = TRUE)
    out <- merge(out, sq, by = c("permno","yq"), all.x = TRUE)
    out <- out[is.finite(first4) & is.finite(rec4) & is.finite(logme) & yq >= first_ever + 4L]
    out[, gp_ok := prior_ok & Reduce(`&`, lapply(.SD, is.finite)), .SDcols = LN]
    parts[[length(parts) + 1L]] <- out[, .(fundno, permno, yq, held, first_ever, first4, prior_ok, gp_ok, a_gp018)]
    aud[[length(aud) + 1L]] <- data.table(block = lo, N = nrow(h), primacy_N = nrow(out), gp_N = sum(out$gp_ok), max_static_error = err)
    say("GP speed block %d: %s rows, %s primacy rows, %s GP-eligible, static error %.1e", lo, big(nrow(h)), big(nrow(out)), big(sum(out$gp_ok)), err)
    rm(h, x, a, out, a_ff4); gc()
  }
  S <- rbindlist(parts); rm(parts); gc()
  arrow::write_parquet(S, SPD_FILE)
  fwrite(rbindlist(aud), sub("\\.parquet$", "_audit.csv", SPD_FILE))
  say("gp_speed_primacy_A: %s primacy rows, %s GP-eligible (%s held)", big(nrow(S)), big(sum(S$gp_ok)), big(sum(S$gp_ok & S$held)))
} else say("gp_speed_primacy_A present (FORCE_BUILD=1 rebuilds)")
say("done")
