# =============================================================================
#  ia_B_raw_weights.R -- APPENDIX (tab:raw_weights): experienced returns, portfolio
#  weights, and perceived alpha.
#
#  Raw portfolio weights carry mechanical recency: the trailing return loads on
#  the weight under quarter fixed effects but is common to all holders of a stock
#  and is absorbed by stock x quarter fixed effects. The inverted belief loads on
#  the entry experience under those same effects.
#   Panels A and B (fund-first purchase): the first-impression return is dated at
#     the fund's first observed purchase (on the screened holdings history, before
#     the prior-report requirement), its four-quarter window ends before the
#     belief date, and every row has a valid prior fund report (held rows: the
#     active panel's buy-and-hold weight; zero rows: a prior re
#     Panel A includes eligible zeros (w = 0); Panel B keeps positive positions.
#   Panel C (current holding spell, positive positions): the position-entry return
#     covers the first four quarters of the uninterrupted spell and the trailing
#     return is measured within the spell; at least four holding reports.
#  Return regressors are standardized within quarter, dependent variables over each
#  panel's sample; alpha is not winsorized. Two-way (stock, quarter) clustering.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
stopifnot(UNIVERSE == "A")
CL <- ~ permno + yq
z  <- function(x) (x - mean(x)) / sd(x)

## ---- Panels A-B: fund-first purchase --------------------------------------------
r4 <- build_r4f()
ap <- read_panel("alpha_panel", c("fundno","permno","yq","w","alpha","n_holdings","held"))
ap <- ap[n_holdings >= MIN_HOLD & n_holdings <= MAX_HOLD & is.finite(w) & is.finite(alpha)]
ap[, `:=`(n_holdings = NULL, fundno = as.integer(fundno))]
sq <- read_panel("stock_qret", c("permno","yq","qret","logme"))
ap <- merge(ap, sq[is.finite(qret) & is.finite(logme), .(permno, yq)], by = c("permno","yq"))
anchors <- ap[held == TRUE, .(first_ever = min(yq)), by = .(fundno, permno)]
anchors <- merge(anchors, r4[, .(permno, first_ever = yq, first4 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
ap <- merge(ap, anchors, by = c("fundno","permno"), all.x = TRUE); rm(anchors); gc()
ap <- merge(ap, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
ap <- ap[yq >= first_ever + 4L & is.finite(first4) & is.finite(rec4)]
av <- read_panel("active_panel", c("fundno","permno","yq","has_passive"))[has_passive == TRUE]
av[, `:=`(fundno = as.integer(fundno), has_passive = NULL)]
ap[, valid_prior := FALSE]; ap[av, valid_prior := TRUE, on = .(fundno, permno, yq)]; rm(av); gc()
cal <- unique(read_panel("holdings_panel", c("fundno","yq"))[yq <= 2024L * 4L + 3L])
cal[, fundno := as.integer(fundno)]; setorder(cal, fundno, yq); cal[, next_q := shift(yq, type = "lead"), by = fundno]
prior <- unique(cal[!is.na(next_q), .(fundno, yq = next_q)]); rm(cal); gc()
zk <- merge(ap[held == FALSE, .(fundno, permno, yq)], prior, by = c("fundno","yq"))
ap[zk, valid_prior := TRUE, on = .(fundno, permno, yq)]; rm(zk, prior); gc()
ap <- ap[valid_prior == TRUE]; ap[, c("valid_prior","first_ever","fundno") := NULL]
stopifnot(all(ap[held == FALSE, w] == 0))
fitAB <- function(d) {
  d[, z_first := z(first4), by = yq]; d[, z_recent := z(rec4), by = yq]
  d[, `:=`(z_w = z(w), z_alpha = z(alpha))]
  d <- d[is.finite(z_first) & is.finite(z_recent)]
  ms <- list(feols(z_w ~ z_first + z_recent | yq, d, cluster = CL),
             feols(z_w ~ z_first | permno^yq, d, cluster = CL),
             feols(z_alpha ~ z_first | permno^yq, d, cluster = CL))
  stopifnot(length(unique(sapply(ms, nobs))) == 1L); ms }
mA <- fitAB(copy(ap)); mB <- fitAB(ap[held == TRUE]); rm(ap); gc()

## ---- Panel C: current holding spell, positive positions -----------------------------
ap <- read_panel("alpha_panel",  c("fundno","yq","permno","w","alpha","n_holdings","spell_id","holding_age"))
av <- read_panel("active_panel", c("fundno","yq","permno","w_passive","has_passive"))
d <- merge(ap, av, by = c("fundno","yq","permno")); rm(ap, av); gc()
d <- merge(d, read_panel("stock_qret", c("permno","yq","qret","logme")), by = c("permno","yq"))
d <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & has_passive & !is.na(qret) & !is.na(logme) & !is.na(alpha)]
add_endpoints(d)
d <- d[holding_age >= 4]
d[, z_init4 := zscore(er_init4), by = yq]; d[, z_rec4 := zscore(er_rec4), by = yq]
d[, z_w := zscore(w)]; d[, z_alpha := zscore(alpha)]
mC <- list(feols(z_w ~ z_init4 + z_rec4 | yq, d, cluster = CL),
           feols(z_w ~ z_init4 + z_rec4 | permno^yq, d, cluster = CL),
           feols(z_alpha ~ z_init4 + z_rec4 | permno^yq, d, cluster = CL))
rm(d); gc()

cellb <- function(m, v) coef_cell(coef(m)[[v]], tval(m, v)); cellt <- function(m, v) t_cell(tval(m, v))
panelAB <- function(ms, title) c(
  sprintf("\\multicolumn{4}{l}{\\textbf{%s}}\\\\", title),
  sprintf("Trailing return & %s & --- & --- \\\\", cellb(ms[[1]], "z_recent")),
  sprintf(" & %s & & \\\\", cellt(ms[[1]], "z_recent")),
  sprintf("First-impression return & %s \\\\", paste(sapply(ms, cellb, v = "z_first"), collapse = " & ")),
  sprintf(" & %s \\\\", paste(sapply(ms, cellt, v = "z_first"), collapse = " & ")),
  sprintf("Observations & %s \\\\", paste(sapply(ms, function(m) big(m$nobs)), collapse = " & ")))
write_fragment("tab:raw_weights", c(
  "\\begin{tabular}{lccc}", "\\toprule",
  " & (1) & (2) & (3) \\\\",
  "Dependent variable & Portfolio weight & Portfolio weight & Perceived alpha \\\\",
  "Fixed effects & Quarter & Stock $\\times$ quarter & Stock $\\times$ quarter \\\\",
  "\\midrule",
  panelAB(mA, "Panel A: Fund-first purchase: including eligible zeros"),
  "\\midrule[\\heavyrulewidth]",
  panelAB(mB, "Panel B: Fund-first purchase: positive positions"),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{4}{l}{\\textbf{Panel C: Current holding spell: positive positions}}\\\\",
  sprintf("Trailing return & %s \\\\", paste(sapply(mC, cellb, v = "z_rec4"), collapse = " & ")),
  sprintf("& %s \\\\", paste(sapply(mC, cellt, v = "z_rec4"), collapse = " & ")),
  sprintf("Position-entry return & %s \\\\", paste(sapply(mC, cellb, v = "z_init4"), collapse = " & ")),
  sprintf("& %s \\\\", paste(sapply(mC, cellt, v = "z_init4"), collapse = " & ")),
  sprintf("Observations & %s \\\\", paste(sapply(mC, function(m) big(m$nobs)), collapse = " & ")),
  "\\bottomrule", "\\end{tabular}"), "ta1_raw_weights.tex")
