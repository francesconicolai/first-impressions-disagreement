# =============================================================================
#  ia_A_universe_robust.R -- INTERNET APPENDIX tab:rb_universe: fund-specific
#  benchmarks, the lookback window for eligible zeros, and the risk model.
#
#  estimate_risk.R. First-impression loading: Table 3 column 1 (held + zeros,
#  stock x quarter FE, held-scale standardization of load_universe(); the belief
#  is swapped and re-standardized on its own held reference rows). Origin loading:
#  tab:disagorigin column 1 (completed managers, concurrent funds averaged once
#  per manager, keyed to the tab:disagorigin stock-quarters, quarter FE).
#
#  Requires derived/v5_iab_rbu/ from replication/build/v02_benchmark_alpha.py
#  (alpha_bench_A, zero_gap_A, zeros_L20_extra) and v03_risk_variants.py
#  (alpha_window_A, alpha_own_fund_A, alpha_own_mgr_A).
#  Output: output/tables/ta_rb_universe.tex (tab:rb_universe)
# =============================================================================
Sys.setenv(MF_UNIVERSE = "A")
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_b_helpers.R")
setDTthreads(2)
DD <- file.path(DERIV_DIR, "v5_iab_rbu")
rdp <- function(f, cols = NULL) {
  x <- setDT(if (is.null(cols)) arrow::read_parquet(file.path(DD, f)) else arrow::read_parquet(file.path(DD, f), col_select = dplyr::all_of(cols)))
x[, fundno := as.integer(fundno)]; x[] }
RES <- list()
rec <- function(key, m, v = "zf") { RES[[key]] <<- data.table(b = coef(m)[[v]], t = tval(m, v), N = nobs(m))
  cat(sprintf("%-28s %.4f (t %.2f, N %s)\n", key, coef(m)[[v]], tval(m, v), big(nobs(m)))) }
r4 <- build_r4f()

## ---- first-impression loading ---------------------------------------------------
prep <- function(ap) {                        # estimate_tests.R: load_universe() scale
  ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar)]
  ap <- add_first_impression(ap, r4); ap <- ap[is.finite(first_ever)]
  ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq")); ap <- ap[!is.na(logme)]
  ref <- ap[held == TRUE & yq >= first_ever + 4L & is.finite(first4) & is.finite(rec4), alpha]
  qs <- quantile(ref, c(.005, .995), na.rm = TRUE); refw <- pmin(pmax(ref, qs[1]), qs[2]); mu <- mean(refw); s <- sd(refw)
  ap[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]; ap[, z_alpha := (alpha - mu) / s]; ap[] }
prim <- function(ap, key) { P <- primacy_sample(ap)
  rec(key, feols(z_alpha ~ zf | permno^yq, P, cluster = ~ permno + yq)); invisible(NULL) }

raw <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
raw[, fundno := as.integer(fundno)]
prim(prep(copy(raw)), "P market")
# lookback: 4 and 8 quarters (subsets of the eligible zeros), 20 quarters (extra zero rows)
gap <- rdp("zero_gap_A.parquet")
for (L in c(4L, 8L)) {
  keep0 <- gap[gap <= L, .(fundno, yq, permno)]
  ap <- rbind(raw[held == TRUE], raw[held == FALSE][keep0, on = .(fundno, yq, permno), nomatch = 0L])
  prim(prep(ap), sprintf("P lookback %d", L)); rm(ap); gc(verbose = FALSE) }
ext <- rdp("zeros_L20_extra.parquet", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
prim(prep(rbind(raw, ext)), "P lookback 20"); rm(ext); gc(verbose = FALSE)
# fund-specific benchmark
ab <- rdp("alpha_bench_A.parquet", c("fundno","yq","permno","alpha_bench","code"))
bb <- merge(raw, ab, by = c("fundno","yq","permno")); bb[, alpha := alpha_bench]
prim(prep(copy(bb)), "P benchmark")
nonmkt <- unique(ab[, .(fundno, code)])[code != "MKT", fundno]
prim(prep(copy(bb[fundno %in% nonmkt])), "P nonmkt own")
prim(prep(copy(raw[fundno %in% nonmkt])), "P nonmkt market")
rm(bb); gc(verbose = FALSE)
# risk model (estimate_risk.R): the sample is defined on the baseline belief
rw <- raw[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar)]
rw <- add_first_impression(rw, r4); rw <- rw[is.finite(first_ever)]
rw <- merge(rw, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq")); rw <- rw[!is.na(logme)]
stdz <- function(ap, col) { ap <- ap[is.finite(get(col))]
  ref <- ap[held == TRUE & yq >= first_ever + 4L & is.finite(first4) & is.finite(rec4), get(col)]
  qs <- quantile(ref, c(.005, .995)); refw <- pmin(pmax(ref, qs[1]), qs[2]); mu <- mean(refw); s <- sd(refw)
  ap[, z_alpha := (pmin(pmax(get(col), qs[1]), qs[2]) - mu) / s]; ap[] }
w <- rdp("alpha_window_A.parquet")
x <- merge(rw, w, by = c("fundno","yq","permno"), all.x = TRUE); rm(w, rw); gc(verbose = FALSE)
prim(stdz(copy(x), "alpha_w36"), "P window 36")
prim(stdz(copy(x), "alpha_w120"), "P window 120")
o <- rdp("alpha_own_fund_A.parquet", c("fundno","yq","permno","alpha_own"))
x <- merge(x, o, by = c("fundno","yq","permno"), all.x = TRUE); rm(o); gc(verbose = FALSE)
prim(stdz(copy(x[yq >= first_ever + 4L]), "alpha_own"), "P own history")
rm(x, raw); gc(verbose = FALSE)

## ---- origin-of-disagreement loading ------------------------------------------------
keys <- completed_origin()[, .(permno, yq)]
mb <- read_deriv("manager_belief_panel", c("manager","fundno","permno","yq","held","alpha_static","alpha_idio",
                                           "alpha_fac","ret_mgr","ret_mgr1","mgr_first_ever"))
reg <- unique(mb[is.finite(ret_mgr) & is.finite(ret_mgr1) & is.finite(mgr_first_ever),
                 .(manager, permno, anchor = mgr_first_ever, r0 = ret_mgr, r1 = ret_mgr1)])
stopifnot(!anyDuplicated(reg, by = c("manager","permno")))
cm <- mb[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) &
         is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L,
         .(manager, fundno = as.integer(fundno), permno, yq, held, alpha_static, ret_mgr, ret_mgr1, mgr_first_ever)]
rm(mb); gc(verbose = FALSE)
origin <- function(m, acol, key) {
  z <- m[is.finite(get(acol)), .(a = mean(get(acol)), r0 = first(ret_mgr)), by = .(manager, permno, yq)]
  q <- merge(z[, .(bd = sd(a), fd = sd(r0), nm = .N), by = .(permno, yq)][nm >= 3], keys, by = c("permno","yq"))
  q[, `:=`(zb = zscore(bd), zf = zscore(fd)), by = yq]; q <- q[is.finite(zb) & is.finite(zf)]
  rec(key, feols(zb ~ zf | yq, q, cluster = ~ permno + yq)) }
origin(cm, "alpha_static", "O market")
cmb <- merge(cm, ab[, .(fundno, yq, permno, alpha_bench)], by = c("fundno","yq","permno"))
origin(cmb, "alpha_bench", "O benchmark"); rm(cmb, ab); gc(verbose = FALSE)
for (L in c(4L, 8L)) {
  z0 <- merge(cm[held == FALSE], gap, by = c("fundno","yq","permno"))[gap <= L][, gap := NULL]
  origin(rbind(cm[held == TRUE], z0), "alpha_static", sprintf("O lookback %d", L)) }
rm(gap, z0); gc(verbose = FALSE)
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
solo <- mfq[, .(nm = uniqueN(manager), manager = first(manager)), by = .(fundno, yq)][nm == 1L, .(fundno, yq, manager)]
ex <- rdp("zeros_L20_extra.parquet", c("fundno","yq","permno","alpha","alpha_fac","alpha_idio","n_holdings"))
ex <- ex[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(alpha) & is.finite(alpha_fac) & is.finite(alpha_idio)]
ex <- merge(ex, solo, by = c("fundno","yq")); ex <- merge(ex, reg, by = c("manager","permno"))
ex <- ex[is.finite(r0) & is.finite(r1) & yq >= anchor + 5L]
ex <- ex[, .(manager, fundno, permno, yq, held = FALSE, alpha_static = alpha, ret_mgr = r0, ret_mgr1 = r1, mgr_first_ever = anchor)]
origin(rbind(cm, ex), "alpha_static", "O lookback 20"); rm(ex, solo, mfq, reg); gc(verbose = FALSE)
w <- rdp("alpha_window_A.parquet")
cm <- merge(cm, w, by = c("fundno","yq","permno"), all.x = TRUE); rm(w); gc(verbose = FALSE)
origin(cm, "alpha_w36", "O window 36"); origin(cm, "alpha_w120", "O window 120")
om <- rdp("alpha_own_mgr_A.parquet", c("manager","fundno","permno","yq","alpha_own"))
cm <- merge(cm, om, by = c("manager","fundno","permno","yq"), all.x = TRUE)
origin(cm, "alpha_own", "O own history")

## ---- table -------------------------------------------------------------------------
cells <- function(key) { r <- RES[[key]]; if (is.null(r)) c("", "") else c(coef_cell(r$b, r$t, 3), t_cell(r$t, 2)) }
rowk <- function(lab, pk, ok = NULL) { p <- cells(pk); o <- if (is.null(ok)) c("", "") else cells(ok)
  c(sprintf("%s & %s & %s \\\\", lab, p[1], o[1]), sprintf(" & %s & %s \\\\", p[2], o[2])) }
fe <- "Fixed effects & Stock $\\times$ quarter & Quarter \\\\"
lines <- c("\\begin{tabular}{lcc}", "\\toprule",
  " & First-impression loading & Origin-of-disagreement loading \\\\", "\\midrule",
  "\\multicolumn{3}{l}{\\textbf{Panel A: Benchmark of the inversion}}\\\\",
  rowk("\\quad Market (baseline)", "P market", "O market"),
  rowk("\\quad Fund's prospectus or category benchmark", "P benchmark", "O benchmark"),
  rowk("\\quad Funds with a non-market benchmark, market", "P nonmkt market"),
  rowk("\\quad Funds with a non-market benchmark, own benchmark", "P nonmkt own"),
  "\\midrule", fe,
  sprintf("Observations & %s & %s \\\\", big(RES[["P market"]]$N), big(RES[["O market"]]$N)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel B: Lookback window for eligible zero positions}}\\\\",
  rowk("\\quad Four quarters", "P lookback 4", "O lookback 4"),
  rowk("\\quad Eight quarters", "P lookback 8", "O lookback 8"),
  rowk("\\quad Eleven quarters (baseline)", "P market", "O market"),
  rowk("\\quad Twenty quarters", "P lookback 20", "O lookback 20"),
  "\\midrule", fe, "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel C: Risk model}}\\\\",
  rowk("\\quad 36-month rolling window", "P window 36", "O window 36"),
  rowk("\\quad 60-month rolling window (baseline)", "P market", "O market"),
  rowk("\\quad 120-month rolling window", "P window 120", "O window 120"),
  rowk("\\quad Stock risk over the own holding history", "P own history", "O own history"),
  "\\midrule", fe, "\\bottomrule", "\\end{tabular}")
write_fragment("tab:rb_universe", lines, "ta_rb_universe.tex")
