# =============================================================================
#  ia_A_gp_lambda.R -- APPENDIX: estimating the Garleanu-Pedersen trading speed
#  lambda (partial adjustment) and testing the frictionless benchmark lambda = 1.
#
#  Reproduces build/g01_gp_lambda.py inside the package's table pipeline. GP with
#  quadratic costs implies the trade closes a fraction lambda of the gap to the
#  aim: w_t - w^bh_t = -lambda*w^bh_t + gamma'Z + delta_ft + e, with the aim's
#  target determinants Z (experienced first-impression and trailing returns, log
#  size, log idiosyncratic variance) and fund-by-quarter fixed effects. The
#  coefficient on the lagged buy-and-hold weight identifies -lambda, so
#  lambda = 1 (instant adjustment) is the hypothesis that this coefficient is -1.
#
#  Output: output/tables/ta30_gp_lambda.tex  (tab:gp_lambda)
#  $fit$; holding age and half-life count observed reports).
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

a  <- read_panel("active_panel", c("fundno","yq","permno","w","w_passive","active_w",
                                   "has_passive","spell_id","holding_age","n_holdings"))
iv <- read_panel("alpha_panel",  c("fundno","yq","permno","ivar"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
a <- merge(a, iv, by = c("fundno","yq","permno"), all.x = TRUE)
a <- merge(a, sq, by = c("permno","yq"),          all.x = TRUE)
a <- a[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & has_passive &
         is.finite(qret) & is.finite(logme) & is.finite(ivar)]

# experienced-return endpoints within the holding spell (aim determinants),
# constructed exactly as in build/g01_gp_lambda.py
setorder(a, spell_id, yq)
a[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
a[, cumlg := cumsum(lgr), by = spell_id]
a[, er_rec4 := cumlg - shift(cumlg, 4L, fill = 0), by = spell_id]
a[, lgr_init := fifelse(holding_age <= 4L, lgr, 0)]
a[, er_init4 := sum(lgr_init), by = spell_id]
a[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
a <- a[holding_age >= 2L]                       # need a lagged (inherited) report

m <- feols(active_w ~ w_passive + er_init4 + er_rec4 + logme + logivar | fundno^yq,
           a, cluster = ~ permno + yq)
b  <- coef(m)["w_passive"]; s <- se(m)["w_passive"]
lam <- -b; lam_se <- s
t1  <- (b + 1) / s                              # H0: lambda = 1  <=>  beta_wbh = -1
p1  <- 2 * pnorm(-abs(t1))
hl  <- log(0.5) / log(1 - lam)
ci  <- c(lam - 1.96 * lam_se, lam + 1.96 * lam_se)
p_b <- 2 * pnorm(-abs(b / s))
stars <- ifelse(p_b < .01, "$^{***}$", ifelse(p_b < .05, "$^{**}$", ifelse(p_b < .1, "$^{*}$", "")))

cat(sprintf("\nlambda = %.4f (se %.4f) | 95%% CI [%.3f, %.3f] | half-life %.1f q\n",
            lam, lam_se, ci[1], ci[2], hl))
cat(sprintf("beta on w^bh = %.4f (se %.4f) | H0 lambda=1: t = %.1f (p = %.2g) => %s\n",
            b, s, t1, p1, ifelse(p1 < .01, "REJECTED", "not rejected")))

tab <- c(
  "\\begin{table}[!ht]\\centering",
  "\\begin{tabular}{lc}", "\\toprule",
  " & (1) \\\\",
  " & Active weight $w_{fit}-w^{bh}_{fit}$ \\\\", "\\midrule",
  sprintf("Lagged buy-and-hold weight $w^{bh}_{fit}$ & $%.3f^{%s}$ \\\\", b, gsub("^\\$\\^\\{|\\}\\$$", "", stars)),
  sprintf(" & $(%.1f)$ \\\\", b / s),          # clustered t-statistic (paper convention), not the SE
  "\\midrule",
  sprintf("Implied trading speed $\\widehat{\\lambda}=-\\hat{\\beta}_{w^{bh}}$ & $%.3f$ \\\\", lam),
  sprintf("95\\%% confidence interval for $\\lambda$ & $[%.3f,\\ %.3f]$ \\\\", ci[1], ci[2]),
  sprintf("Test of $\\lambda=1$ ($t$-statistic) & $%.1f$ \\\\", abs(t1)),
  sprintf("Implied half-life (reports) & $%.1f$ \\\\", hl),
  "\\midrule",
  "Target determinants & Yes \\\\",
  "Fixed effects & Fund $\\times$ quarter \\\\",
  sprintf("Observations & %s \\\\", format(m$nobs, big.mark = ",")),
  "\\bottomrule", "\\end{tabular}",
  paste0(
    "\\caption{\\label{tab:gp_lambda} {\\color{ChadRed} Estimating the trading speed}\\\\\n\\footnotesize ",
    "Ordinary least squares estimate of the Garleanu-Pedersen partial-adjustment relation, ",
    "equation~(\\ref{eq:gp_app_lambda}). The dependent variable is the active weight, the reported ",
    "weight minus the buy-and-hold weight; the coefficient on the lagged buy-and-hold weight ",
    "$w^{bh}_{ft}$ identifies $-\\lambda$, so the implied trading speed is $\\widehat{\\lambda}=-\\hat{\\beta}$. ",
    "The regression includes the aim's target determinants (the experienced first-impression return over ",
    "the first four quarters of the holding spell, the trailing four-quarter return, log market capitalization, ",
    "and log idiosyncratic variance) and fund-by-quarter fixed effects. The frictionless benchmark ",
    "$\\lambda=1$, instantaneous adjustment, is the hypothesis that the coefficient on $w^{bh}_{ft}$ equals ",
    "$-1$; the $t$-statistic reported in the ``Test of $\\lambda=1$'' row tests it. The sample is diversified funds holding 10 to 499 stocks, ",
    "with positions observed for at least two consecutive reports so that the inherited weight is defined. ",
    "$t$-statistics, clustered two ways by stock and quarter, in parentheses beneath the coefficient. ",
    "$^{*}$, $^{**}$, and $^{***}$ denote significance at the 10\\%, 5\\%, and 1\\% level.}"),
  "\\end{table}")
writeLines(as_fragment(tab, "tab:gp_lambda"), file.path(TAB_DIR, "ta30_gp_lambda.tex"))
cat("-> ta30_gp_lambda.tex\n")
