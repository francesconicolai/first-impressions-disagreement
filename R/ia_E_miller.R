# =============================================================================
#  ia_E_miller.R -- INTERNET APPENDIX tab:miller and tab:miller_reg
#  (MF_UNIVERSE=A), tab:miller_held and tab:miller_reg_held (MF_UNIVERSE=HELD):
#  disagreement, short-sale constraints, and subsequent returns.
#
#  Constrained portfolio sorts and panel regressions:
#   * stock-quarters are those of the completed-history population
#     (04_build_completed_panel.R); the formation-available measures (predetermined
#     first-impression dispersion, current belief dispersion) come from that
#     population, while the contemporaneous timing diagnostics use the universe's
#     full first-impression dispersion (derived disagreement_panel), whose
#     windows can be incomplete;
#   * four-quarter lags are calendar lags of the full disagreement panel;
#   * the panel regressions (tab:miller_reg) use one sample on which both the
#     contemporaneous and the predetermined measure are finite.
#  Ownership breadth: share of screened funds holding the stock; declining
#  breadth = bottom X% of the prior-quarter change within quarter. Portfolios:
#  top-minus-bottom quintile of the measure within the constrained set, returns
#  earned in t+1 on the t+1 Carhart factors, annualized alpha in percentage
#  points, four-lag Newey-West t. Panel regressions: four-quarter forward return
#  (starting t+1) on the standardized measure x declining breadth (bottom 30%),
#  recent and prior-year return, book-to-market (each x declining breadth) and
#  standardized size, quarter fixed effects, two-way (stock, quarter) clustering.
#  Stars from the normal cutoffs on |t|, as in the source.
#
#  Output (A):    output/tables/t11_miller.tex, t11_miller_reg.tex
#         (HELD): output/tables/t11_miller_held.tex, t11_miller_reg_held.tex
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
if (!UNIVERSE %in% c("A", "HELD")) stop("tab:miller is built for A or HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
SFX <- if (UNIVERSE == "HELD") "_held" else ""

ap <- read_panel("alpha_panel", c("fundno","yq","permno","n_holdings","held"))
ap <- ap[held == TRUE & n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
ntot <- ap[, .(ntot = uniqueN(fundno)), by = yq]
brd  <- merge(ap[, .(nhold = uniqueN(fundno)), by = .(permno, yq)], ntot, by = "yq")
brd[, breadth := nhold / ntot]; setorder(brd, permno, yq); brd[, dbreadth := breadth - shift(breadth), by = permno]
rm(ap); gc()

original <- read_deriv("disagreement_panel")
matched  <- read_completed(c("permno","yq","belief_disp","first_ret_disp_ssn"))
d <- original[, .(permno, yq, first_ret_disp, n_mgr_ssn, n_mgr, analyst_disp, logme)]
d <- merge(d, matched, by = c("permno","yq"))
r4 <- build_r4f(); rb <- r4[, .(permno, yq, r4b)]
d  <- merge(d, r4[, .(permno, yq = yq - 1L, fwd = r4f)], by = c("permno","yq"))
d  <- merge(d, rb[, .(permno, yq = yq + 4L, mom4 = r4b)], by = c("permno","yq"), all.x = TRUE)
d  <- merge(d, r4[, .(permno, yq, rec = r4b)], by = c("permno","yq"), all.x = TRUE)
d  <- merge(d, brd[, .(permno, yq, dbreadth)], by = c("permno","yq"))
d  <- merge(d, read_panel("comp_chars", c("permno","yq","be")), by = c("permno","yq"), all.x = TRUE)
sq <- read_panel("stock_qret", c("permno","yq","qret"))
d  <- merge(d, sq[, .(permno, yq = yq - 1L, qn = qret)], by = c("permno","yq"), all.x = TRUE)
d[, me := exp(logme)]; d[, bm := (be * 1e3) / me]; d[be <= 0, bm := NA]
d  <- merge(d, read_panel("short_interest", c("permno","yq","sir")), by = c("permno","yq"), all.x = TRUE)
d[, hi_si := as.integer(sir >= quantile(sir, 2/3, na.rm = TRUE)), by = yq]
setorder(d, permno, yq)
d  <- merge(d, original[, .(permno, yq = yq + 4L, disp_lag4 = first_ret_disp)], by = c("permno","yq"), all.x = TRUE)
d  <- merge(d, original[, .(permno, yq = yq + 4L, adisp_lag4 = analyst_disp)], by = c("permno","yq"), all.x = TRUE)
d[, share_ssn := fifelse(n_mgr > 0, n_mgr_ssn / n_mgr, NA_real_)]
d[, zfr := zscore(first_ret_disp), by = yq]; d[, zsz := zscore(logme), by = yq]
for (v in c("rec","mom4","bm","first_ret_disp_ssn")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
rm(original, matched, sq, brd, r4, rb); gc()
ff <- ff_quarterly()

port <- function(s, vw = FALSE, var = "first_ret_disp") {
  s <- s[is.finite(qn) & is.finite(get(var)) & is.finite(me)]
  s[, q := pmin(pmax(ceiling(frank(get(var), ties.method = "first") / .N * 5), 1L), 5L), by = yq]
  ls <- if (vw) s[q %in% c(1, 5), .(r = weighted.mean(qn[q == 5], me[q == 5]) - weighted.mean(qn[q == 1], me[q == 1])), by = yq]
        else    s[q %in% c(1, 5), .(r = mean(qn[q == 5]) - mean(qn[q == 1])), by = yq]
  ls <- merge(ls, ff[, .(yq = yq - 1L, mktrf, smb, hml, umd)], by = "yq")[is.finite(r)]; setorder(ls, yq)
  fit <- lm(r ~ mktrf + smb + hml + umd, ls)
  c(100 * 4 * coef(fit)[1], nw_t(fit, 4)[1]) }
PORT <- list()
rowA <- function(lab, sub, var = "first_ret_disp") {
  ew <- port(sub, var = var); vw <- port(sub, vw = TRUE, var = var)
  PORT[[length(PORT) + 1L]] <<- data.table(row = lab, var = var, ew = ew[1], ew_t = ew[2], vw = vw[1], vw_t = vw[2])
  c(sprintf("%s & %s%s & %s%s \\\\", lab, sprintf("%+.1f", ew[1]), stars(ew[2]), sprintf("%+.1f", vw[1]), stars(vw[2])),
    sprintf(" & (%+.1f) & (%+.1f) \\\\", ew[2], vw[2])) }

RA <- list()
for (thr in c(.2, .3, .4, .5)) { d[, lowbrd := as.integer(dbreadth < quantile(dbreadth, thr, na.rm = TRUE)), by = yq]
  RA[[as.character(thr)]] <- rowA(sprintf("\\quad Declining breadth, bottom %2.0f\\%%", 100 * thr), d[lowbrd == 1L]) }
d[, lowbrd := as.integer(dbreadth < quantile(dbreadth, .3, na.rm = TRUE)), by = yq]
rRise <- rowA("\\quad Remaining stocks (less constrained)", d[lowbrd == 0L])
rSsn <- rowA("\\quad Predetermined first-impression dispersion", d[lowbrd == 1L], var = "first_ret_disp_ssn")
rLag <- rowA("\\quad First-impression dispersion, lagged four quarters", d[lowbrd == 1L], var = "disp_lag4")
rBel <- rowA("\\quad Current belief dispersion", d[lowbrd == 1L], var = "belief_disp")
d[, hi_ssn := as.integer(share_ssn >= median(share_ssn, na.rm = TRUE)), by = yq]
rEnt <- rowA("\\quad Recent-entrant-heavy stocks", d[lowbrd == 1L & hi_ssn == 0L])
rSea <- rowA("\\quad Mostly-seasoned stocks",      d[lowbrd == 1L & hi_ssn == 1L])
rAc  <- rowA("\\quad At portfolio formation", d[lowbrd == 1L], var = "analyst_disp")
rAl  <- rowA("\\quad Lagged four quarters",   d[lowbrd == 1L], var = "adisp_lag4")
rSIc <- rowA("\\quad Contemporaneous first-impression dispersion", d[hi_si == 1L], var = "first_ret_disp")
rSIs <- rowA("\\quad Predetermined first-impression dispersion",   d[hi_si == 1L], var = "first_ret_disp_ssn")
fwrite(rbindlist(PORT), file.path(IAE_OUT, sprintf("miller_portfolios%s.csv", SFX)))

hd <- "\\multicolumn{3}{l}{\\textbf{%s}}\\\\"
lines <- c("\\begin{tabular}{lcc}", "\\toprule", trow("", c("FF4 $\\alpha$, equal-wtd", "FF4 $\\alpha$, value-wtd")), "\\midrule",
  sprintf(hd, "Panel A: Measures available at portfolio formation, bottom-30\\% breadth change"), rSsn, rLag, rBel,
  "\\midrule[\\heavyrulewidth]", sprintf(hd, "Panel B: Alternative constraint proxy: high short interest"), rSIs, rSIc,
  "\\midrule[\\heavyrulewidth]", sprintf(hd, "Panel C: Timing diagnostic across breadth thresholds"), unlist(RA), rRise,
  "\\midrule[\\heavyrulewidth]", sprintf(hd, "Panel D: Timing diagnostic by recent-entrant share, bottom-30\\% breadth change"), rEnt, rSea,
  "\\midrule[\\heavyrulewidth]", sprintf(hd, "Panel E: Analyst-forecast dispersion, bottom-30\\% breadth change"), rAc, rAl,
  "\\bottomrule", "\\end{tabular}")
write_iae(paste0("tab:miller", SFX), lines, paste0("t11_miller", SFX, ".tex"))

## ---- panel regressions (tab:miller_reg) --------------------------------------------
sub <- d[is.finite(dbreadth) & is.finite(fwd) & is.finite(bm) & is.finite(zfr) & is.finite(z_first_ret_disp_ssn)]
pD <- function(zvar) feols(as.formula(sprintf("fwd ~ %s*lowbrd + z_rec*lowbrd + z_mom4*lowbrd + z_bm*lowbrd + zsz | yq", zvar)),
                           sub, cluster = ~ permno + yq)
mp <- pD("z_first_ret_disp_ssn"); mc <- pD("zfr")
stopifnot(nobs(mp) == nobs(mc))
cc <- function(m, v) { ct <- coeftable(m); c(coef_cell(ct[v, 1], ct[v, 3]), t_cell(ct[v, 3])) }
p1 <- cc(mp, "z_first_ret_disp_ssn"); p2 <- cc(mp, "z_first_ret_disp_ssn:lowbrd")
c1 <- cc(mc, "zfr"); c2 <- cc(mc, "zfr:lowbrd")
fwrite(rbindlist(lapply(list(p = mp, c = mc), function(m) { ct <- coeftable(m)
  data.table(term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(m)) }), idcol = "model"),
  file.path(IAE_OUT, sprintf("miller_reg%s.csv", SFX)))
lines <- c("\\begin{tabular}{lcc}", "\\toprule", num_head(2), "\\midrule",
  paste0("Predetermined first-impression dispersion & ", p1[1], " &", EOL), paste0(" & ", p1[2], " &", EOL),
  paste0("\\quad $\\times$ declining breadth & ", p2[1], " &", EOL), paste0(" & ", p2[2], " &", EOL),
  paste0("Contemporaneous first-impression dispersion & & ", c1[1], EOL), paste0(" & & ", c1[2], EOL),
  paste0("\\quad $\\times$ declining breadth & & ", c2[1], EOL), paste0(" & & ", c2[2], EOL),
  "\\midrule", trow("Fixed effects", c("Quarter", "Quarter")), trow("Observations", c(big(nobs(mp)), big(nobs(mc)))),
  "\\bottomrule", "\\end{tabular}")
write_iae(paste0("tab:miller_reg", SFX), lines, paste0("t11_miller_reg", SFX, ".tex"))
