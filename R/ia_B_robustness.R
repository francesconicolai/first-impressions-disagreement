# =============================================================================
#  ia_B_robustness.R -- Appendix: robustness of the first-impression loading
#  (Internet Appendix tab:a2_robustness and tab:a2c_holdings).
#
#  The baseline is Table 4 (tab:primacy), column 1: perceived alpha on the fund's
#  first-ever-purchase return under stock x quarter fixed effects, on the baseline
#  universe (held positions plus eligible zeros), with the four-quarter window
#  complete before the belief date. tab:a2_robustness varies
#    (2) the window (K = 8),
#    (3) the belief: the Garleanu-Pedersen inertia-free belief at speed 0.18 on
#        held positions and eligible zeros (zero aim weights), on fund-quarters
#        with an observed prior report (derived/gp_speed_primacy_A.parquet from
#        07_build_gp_speed_panels.R; the belief appendix's Panel B estimate),
#    (4) the timing (contemporaneous: incomplete windows admitted),
#    (5) winsorization of perceived alpha (off);
#  tab:a2c_holdings moves each bound of the 10--499 holdings screen, applied
#  before the fund's first purchase is dated.
#  Controls (log size, log idiosyncratic variance, trailing return) are
#  stock-quarter level and absorbed by the fixed effects.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)

# --- shared inputs (read once) ----------------------------------------------
sq <- read_panel("stock_qret", c("permno","yq","logme"))
r4 <- build_r4f()                                  # stock forward/trailing return windows
ap_static <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))

# -----------------------------------------------------------------------------
#  One static estimation = (hold screen) x (window) x (winsor on/off) x timing.
# -----------------------------------------------------------------------------
fit_variant <- function(K = 4L, min_hold = MIN_HOLD, max_hold = MAX_HOLD, winsor_dv = TRUE, seasoned = TRUE) {
  ap <- merge(copy(ap_static), sq, by = c("permno","yq"))
  ap <- ap[n_holdings %between% c(min_hold, max_hold) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
  ap <- add_first_impression(ap, r4)                 # first4, first8 (first-ever), rec4
  ap <- ap[!is.na(first4) & !is.na(rec4)]
  if (seasoned) ap <- ap[yq >= first_ever + K]       # window complete before the belief date
  std_alpha(ap, wins = winsor_dv)                    # held scale; 0.5/99.5 winsorization unless switched off
  ap[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  ap[, z_first4 := zscore(if (K == 8L) first8 else first4), by = yq]
  ap[, z_rec    := zscore(rec4), by = yq]
  m <- feols(z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq, ap, cluster = ~ permno + yq)
  rm(ap); gc(); m
}

# -----------------------------------------------------------------------------
#  The inertia-free column: speed 0.18, held + eligible zeros, prior-report
#  fund-quarters, fund-first anchors; alpha winsorized and standardized on the
#  held rows of the estimation sample.
# -----------------------------------------------------------------------------
fit_gp <- function() {
  f <- file.path(DERIV_DIR, "gp_speed_primacy_A.parquet")
  if (!file.exists(f)) stop("run 07_build_gp_speed_panels.R first (derived/gp_speed_primacy_A.parquet)")
  g <- setDT(arrow::read_parquet(f, col_select = c("permno","yq","held","first4","gp_ok","a_gp018")))[gp_ok == TRUE]
  std_alpha(g, col = "a_gp018")
  g[, z_first4 := zscore(first4), by = yq]
  m <- feols(z_alpha ~ z_first4 | permno^yq, g, cluster = ~ permno + yq)
  rm(g); gc(); m
}

fits <- list(
  base     = fit_variant(),
  k8       = fit_variant(K = 8L),
  gp       = fit_gp(),
  contemp  = fit_variant(seasoned = FALSE),
  nowins   = fit_variant(winsor_dv = FALSE))
screens <- list(c(10L, 499L), c(50L, 499L), c(100L, 499L), c(200L, 499L), c(10L, 599L), c(10L, 699L), c(10L, 999L))
hold_fits <- lapply(screens, function(s) if (all(s == c(10L, 499L))) fits$base else fit_variant(min_hold = s[1], max_hold = s[2]))

row_est <- function(ms) c(
  paste0("First-impression return & ", paste(sapply(ms, function(m) coef_cell(coef(m)["z_first4"], tval(m, "z_first4"))), collapse = " & "), " \\\\"),
  paste0(" & ", paste(sapply(ms, function(m) t_cell(tval(m, "z_first4"))), collapse = " & "), " \\\\"))
nobs_row <- function(ms) paste0("Observations & ", paste(sapply(ms, function(m) big(m$nobs)), collapse = " & "), " \\\\")
for (nm in names(fits)) cat(sprintf("  %-8s %+.4f (t %.2f) N=%s\n", nm, coef(fits[[nm]])["z_first4"], tval(fits[[nm]], "z_first4"), big(fits[[nm]]$nobs)))

write_fragment("tab:a2_robustness", c(
  "\\begin{tabular}{lccccc}", "\\toprule",
  " & (1) & (2) & (3) & (4) & (5) \\\\",
  "Specification & Baseline & \\shortstack{8-quarter\\\\window} & \\shortstack{Inertia-free\\\\belief} & \\shortstack{Contem-\\\\poraneous} & \\shortstack{No\\\\winsorisation} \\\\",
  "\\midrule", row_est(fits), "\\midrule",
  "Fixed effects & \\multicolumn{5}{c}{Stock $\\times$ quarter} \\\\",
  nobs_row(fits), "\\bottomrule", "\\end{tabular}"), "ta2_robustness.tex")

for (i in seq_along(screens)) cat(sprintf("  screen %d-%d %+.4f (t %.2f) N=%s\n", screens[[i]][1], screens[[i]][2],
  coef(hold_fits[[i]])["z_first4"], tval(hold_fits[[i]], "z_first4"), big(hold_fits[[i]]$nobs)))
write_fragment("tab:a2c_holdings", c(
  "\\begin{tabular}{lccccccc}", "\\toprule",
  " & (1) & (2) & (3) & (4) & (5) & (6) & (7) \\\\", "\\midrule",
  row_est(hold_fits), "\\midrule",
  paste0("Holdings screen & ", paste(sapply(screens, function(s) sprintf("%d--%d", s[1], s[2])), collapse = " & "), " \\\\"),
  "Fixed effects & \\multicolumn{7}{c}{Stock $\\times$ quarter} \\\\",
  nobs_row(hold_fits), "\\bottomrule", "\\end{tabular}"), "ta2c_holdings_screen.tex")
