# =============================================================================
#  main_06_twobook.R -- Table tab:twobook: two books run by the same manager
#  (Option A universe: positive and eligible zero positions).
#
#  A cell is a solo manager x stock x quarter with at least two of the manager's
#  books whose investment universe contains the stock. Perceived alpha is
#  winsorized at the 0.5 and 99.5 percentiles of positive positions before
#  averaging. The manager's common component (cell mean, standardized within
#  quarter) is regressed on the stock's four-quarter return blocks at offsets
#  -4, 0, +4 from the manager's first purchase (standardized within quarter):
#  (1) the first-impression block alone, belief dates >= first + 4;
#  (2) the three blocks jointly, belief dates >= first + 8.
#  Stock x quarter FE; stock and quarter clustering; stars at the normal
#  10/5/1 percent cutoffs of the t-statistic (the source's convention).
#  The variance shares quoted in the table note (manager cells and same-family
#  cells, one book per manager, within stock x quarter) are recomputed and
#  printed.
#
#  Output: output/tables/t_twobook.tex, output/v5_main/twobook_{coefficients,varshares}.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
set.seed(1); r4 <- build_r4f()[, .(permno, yq, r4f)]

mb <- read_deriv("manager_belief_panel", c("manager","fundno","yq","permno","alpha_static","ret_mgr","mgr_first_ever","held"))
qh <- quantile(mb[held == TRUE, alpha_static], c(.005, .995), na.rm = TRUE)
mb[, a := pmin(pmax(alpha_static, qh[1]), qh[2])]
cell <- mb[, .N, by = .(manager, permno, yq)][N >= 2]
two <- mb[cell[, .(manager, permno, yq)], on = .(manager, permno, yq)]; rm(mb); gc()
cm <- two[, .(a_mean = mean(a), nb = .N, nheld = sum(held)), by = .(manager, permno, yq, mgr_first_ever)]
for (p in c(-4L, 0L, 4L)) { cm[, anchor := mgr_first_ever + p]
  cm <- merge(cm, r4[, .(permno, anchor = yq, val = r4f)], by = c("permno","anchor"), all.x = TRUE)
  setnames(cm, "val", sprintf("b%d", p + 4L)); cm[, anchor := NULL] }
x1 <- cm[yq >= mgr_first_ever + 4 & is.finite(b4)]; x1[, `:=`(zam = zscore(a_mean), z0 = zscore(b4)), by = yq]
m1 <- feols(zam ~ z0 | permno^yq, x1, cluster = ~ permno + yq)
xj <- cm[yq >= mgr_first_ever + 8 & is.finite(b0) & is.finite(b4) & is.finite(b8)]
xj[, `:=`(zam = zscore(a_mean), zm4 = zscore(b0), z0 = zscore(b4), zp4 = zscore(b8)), by = yq]
mj <- feols(zam ~ zm4 + z0 + zp4 | permno^yq, xj, cluster = ~ permno + yq)
ms <- list(m1, mj)
fwrite(rbindlist(lapply(1:2, function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], N = nobs(ms[[k]])) })),
  file.path(OUTD, "twobook_coefficients.csv"))
cat(sprintf("cells with a zero book: %.1f%%\n", 100 * x1[, mean(nheld < nb)]))

lines <- c("\\begin{tabular}{lcc}", "\\toprule", num_head(2),
  trow("Dependent variable", "\\multicolumn{2}{c}{Manager's common component of perceived alpha}"),
  "\\midrule",
  coef_rows("Year before the first purchase", ms, "zm4", stars = "t"),
  coef_rows("First year from the first purchase", ms, "z0", stars = "t"),
  coef_rows("Second year from the first purchase", ms, "zp4", stars = "t"),
  "\\midrule", trow("Fixed effects", rep("Stock $\\times$ quarter", 2)), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:twobook", lines, "t_twobook.tex")
rm(two, cm, x1, xj, ms, m1, mj); gc()

## ---- variance shares quoted in the note -----------------------------------------
ap <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","n_holdings","held"))[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha)]
ap[, fundno := as.integer(fundno)]
qa <- quantile(ap[held == TRUE, alpha], c(.005, .995), na.rm = TRUE); ap[, a := pmin(pmax(alpha, qa[1]), qa[2])]; ap[, alpha := NULL]
ap[, a_dm := a - mean(a), by = .(permno, yq)]
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
solo <- mfq[, .(nm = uniqueN(manager)), by = .(fundno, yq)][mfq, on = .(fundno, yq)][nm == 1L, .(fundno, yq, manager)]
l2 <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "mflinks/mflink2.parquet"), col_select = c("fundno","mgrcoab")))
fam <- l2[!is.na(mgrcoab) & mgrcoab != "", .N, by = .(fundno = as.integer(fundno), mgrcoab)][order(-N)][, .SD[1], by = fundno][, .(fundno, family = mgrcoab)]
S <- merge(ap[, .(fundno, yq, permno, a, a_dm, held)], solo, by = c("fundno","yq")); S <- merge(S, fam, by = "fundno", all.x = TRUE); rm(ap); gc()
vs <- function(d, keys) { d <- d[, if (.N >= 2) .SD, by = keys]; d[, `:=`(m_dm = mean(a_dm), n = .N), by = keys]
  c(cells = uniqueN(d[, ..keys]), within = 100 * var(d$m_dm) / var(d$a_dm), bench = 100 * mean(1 / d$n)) }
vA <- vs(S, c("manager","permno","yq"))
fx <- S[!is.na(family)]; fx[, r := runif(.N)]; setorder(fx, family, permno, yq, r); fx <- fx[, .SD[1], by = .(family, permno, yq, manager)]
vB <- vs(fx, c("family","permno","yq"))
V <- data.table(cells = c("manager", "family"), n_cells = c(vA["cells"], vB["cells"]), share = c(vA["within"], vB["within"]), independence = c(vA["bench"], vB["bench"]))
fwrite(V, file.path(OUTD, "twobook_varshares.csv")); print(V)
