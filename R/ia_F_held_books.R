# =============================================================================
#  ia_F_held_books.R -- INTERNET APPENDIX, positive positions (HELD):
#  tab:twobook_held and tab:carried_held.
#
#  tab:twobook_held (
#  "held, a32 (no winsorization)"): a cell is a solo manager x stock x quarter
#  with at least two of the manager's books holding the stock (positive
#  positions). The manager's common component (cell mean of perceived alpha,
#  standardized within quarter) on the stock's four-quarter return blocks at
#  offsets -4, 0, +4 from the manager's first purchase (standardized within
#  quarter): (1) first-impression block alone, belief dates >= first + 4;
#  (2) the three blocks jointly, belief dates >= first + 8. Stock x quarter FE,
#  stock and quarter clustering, stars at the normal cutoffs of |t|. The variance
#  shares quoted in the table note (manager cells, and same-family cells with one
#  book per manager, within stock x quarter) are recomputed and printed.
#
#  tab:carried_held (
#  solo-managed positions whose manager first bought the stock in an earlier fund
#  (diff_fund), n_career_funds >= 2, manager holds the stock in exactly one fund
#  now; static and inertia-free (GP) beliefs winsorized at 0.5/99.5 percent and
#  standardized over the sample; three first-impression returns standardized
#  within quarter; stock x quarter FE; clustering by stock and manager.
#
#  Run under MF_UNIVERSE=HELD (manager_belief_panel of positive positions).
#  Output: output/tables/ta_twobook_held.tex, ta_carried_held.tex
# =============================================================================
if (!exists("BUILD_DIR")) { Sys.setenv(MF_UNIVERSE = "HELD"); source("00_setup.R") }
if (UNIVERSE != "HELD") stop("ia_F_held_books.R runs under MF_UNIVERSE=HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
set.seed(1); r4 <- build_r4f()[, .(permno, yq, r4f)]

## ---- tab:twobook_held --------------------------------------------------------------
mb <- read_deriv("manager_belief_panel", c("manager","fundno","yq","permno","alpha_static","mgr_first_ever","held"))
mb <- mb[held == TRUE]
cell <- mb[, .N, by = .(manager, permno, yq)][N >= 2]
two  <- mb[cell[, .(manager, permno, yq)], on = .(manager, permno, yq)]; rm(mb, cell); gc()
cm <- two[, .(a_mean = mean(alpha_static)), by = .(manager, permno, yq, mgr_first_ever)]; rm(two)
for (p in c(-4L, 0L, 4L)) { cm[, anchor := mgr_first_ever + p]
  cm <- merge(cm, r4[, .(permno, anchor = yq, val = r4f)], by = c("permno","anchor"), all.x = TRUE)
  setnames(cm, "val", sprintf("b%d", p + 4L)); cm[, anchor := NULL] }
x1 <- cm[yq >= mgr_first_ever + 4 & is.finite(b4)]; x1[, `:=`(zam = zscore(a_mean), z0 = zscore(b4)), by = yq]
m1 <- feols(zam ~ z0 | permno^yq, x1, cluster = ~ permno + yq)
xj <- cm[yq >= mgr_first_ever + 8 & is.finite(b0) & is.finite(b4) & is.finite(b8)]
xj[, `:=`(zam = zscore(a_mean), zm4 = zscore(b0), z0 = zscore(b4), zp4 = zscore(b8)), by = yq]
mj <- feols(zam ~ zm4 + z0 + zp4 | permno^yq, xj, cluster = ~ permno + yq)
ms <- list(m1, mj); rm(cm, x1, xj); gc()
fwrite(rbindlist(lapply(1:2, function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], N = nobs(ms[[k]])) })),
  file.path(IAE_OUT, "twobook_held_coefficients.csv"))
lines <- c("\\begin{tabular}{lcc}", "\\toprule", num_head(2),
  trow("Dependent variable", "\\multicolumn{2}{c}{Manager's common component of perceived alpha}"), "\\midrule",
  coef_rows("Year before the first purchase", ms, "zm4", stars = "t"),
  coef_rows("First year from the first purchase", ms, "z0", stars = "t"),
  coef_rows("Second year from the first purchase", ms, "zp4", stars = "t"),
  "\\midrule", trow("Fixed effects", rep("Stock $\\times$ quarter", 2)), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:twobook_held", lines, "ta_twobook_held.tex")

# variance shares quoted in the note (positive positions; held-scale winsorization)
ap <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","n_holdings"))[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha)]
ap[, fundno := as.integer(fundno)]
qa <- quantile(ap$alpha, c(.005, .995)); ap[, a := pmin(pmax(alpha, qa[1]), qa[2])]; ap[, alpha := NULL]
ap[, a_dm := a - mean(a), by = .(permno, yq)]
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
solo <- mfq[, .(nm = uniqueN(manager)), by = .(fundno, yq)][mfq, on = .(fundno, yq)][nm == 1L, .(fundno, yq, manager)]
l2 <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "mflinks/mflink2.parquet"), col_select = c("fundno","mgrcoab")))
fam <- l2[!is.na(mgrcoab) & mgrcoab != "", .N, by = .(fundno = as.integer(fundno), mgrcoab)][order(-N)][, .SD[1], by = fundno][, .(fundno, family = mgrcoab)]
S <- merge(ap[, .(fundno, yq, permno, a, a_dm)], solo, by = c("fundno","yq")); S <- merge(S, fam, by = "fundno", all.x = TRUE)
rm(ap, mfq, solo, l2, fam); gc()
vs <- function(d, keys) { d <- d[, if (.N >= 2) .SD, by = keys]; d[, `:=`(m_dm = mean(a_dm), n = .N), by = keys]
  c(cells = uniqueN(d[, ..keys]), within = 100 * var(d$m_dm) / var(d$a_dm), bench = 100 * mean(1 / d$n)) }
vA <- vs(S, c("manager","permno","yq"))
fx <- S[!is.na(family)]; fx[, r := runif(.N)]; setorder(fx, family, permno, yq, r); fx <- fx[, .SD[1], by = .(family, permno, yq, manager)]
vB <- vs(fx, c("family","permno","yq")); rm(S, fx); gc()
V <- data.table(cells = c("manager","family"), n_cells = c(vA["cells"], vB["cells"]), share = c(vA["within"], vB["within"]),
                independence = c(vA["bench"], vB["bench"]))
fwrite(V, file.path(IAE_OUT, "twobook_held_varshares.csv")); print(V)

## ---- tab:carried_held ---------------------------------------------------------------
mb <- read_deriv("manager_belief_panel", c("manager","fundno","yq","permno","alpha_static","alpha_gp","diff_fund","n_fund_now",
                                           "n_career_funds","ret_mgr","ret_fund","ret_spell","ret_rec"))
mb <- mb[!is.na(alpha_static) & !is.na(alpha_gp) & !is.na(ret_mgr) & !is.na(ret_fund) & !is.na(ret_spell) & !is.na(ret_rec)]
d <- mb[diff_fund == TRUE & n_fund_now == 1L & n_career_funds >= 2L]; rm(mb); gc()
for (c in c("alpha_static","alpha_gp")) { qs <- quantile(d[[c]], c(.005, .995), na.rm = TRUE); d[[c]] <- pmin(pmax(d[[c]], qs[1]), qs[2]) }
d[, z_mgr := zscore(ret_mgr), by = yq]; d[, z_fund := zscore(ret_fund), by = yq]; d[, z_spell := zscore(ret_spell), by = yq]
race <- function(belief) { d[, z_a := zscore(get(belief))]
  feols(z_a ~ z_mgr + z_fund + z_spell | permno^yq, d, cluster = ~ permno + manager) }
ms <- list(race("alpha_static"), race("alpha_gp"))
fwrite(rbindlist(lapply(1:2, function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(ms[[k]])) })),
  file.path(IAE_OUT, "carried_held_coefficients.csv"))
lines <- c("\\begin{tabular}{lcc}", "\\toprule", num_head(2), trow("Belief", c("Static", "Inertia-free (GP)")), "\\midrule",
  coef_rows("Manager first impression", ms, "z_mgr"),
  coef_rows("Fund first impression", ms, "z_fund"),
  coef_rows("Position-entry return", ms, "z_spell"),
  "\\midrule", trow("Fixed effects", rep("Stock $\\times$ quarter", 2)), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:carried_held", lines, "ta_carried_held.tex")
