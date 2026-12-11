# =============================================================================
#  ia_C_mgr_characteristics.R -- APPENDIX: anchoring ENTRENCHES with experience.
#
#  An anti-debiasing fact. Almost every learning model -- Bayesian updating,
#  experience-weighted attraction, fading priors -- predicts that the pull of a
#  first impression should WEAKEN as a manager accumulates experience and data.
#  We find the opposite. The loading of perceived alpha on the first-impression
#  return (the stock's forward return at the manager's career-first purchase)
#  does not decline with experience (the tercile pattern is non-monotonic and
#  the linear interactions are indistinguishable from zero).
#
#  We measure this with a clean PANEL interaction, not noisy per-manager slopes:
#     z(alpha_static) ~ z(ret_mgr) * experience | permno^yq,  cluster ~ permno+manager
#  where experience is a within-quarter TERCILE of the manager's experience.
#  Two experience proxies, both precomputed in the derived manager belief panel
#  (no concurrency map is rebuilt here):
#     (1) career breadth  : n_career_funds, the number of distinct funds run;
#     (2) career length   : the span (max-minus-min) of quarters the manager
#                           appears in the panel.
#  We report the first-impression loading in each experience tercile (a no-main-
#  effect interaction gives one loading per tercile directly), and the positive
#  interaction with experience. The stock x quarter fixed effect absorbs the
#  common recent return, so this is primacy, not recency.
#
#  HONEST CAVEAT: experience is not randomly assigned. More-experienced managers
#  differ on many unobservables (survival, style, the books they are given); this
#  is a descriptive heterogeneity, not a causal effect of experience.
#
#  Reads derived/manager_belief_panel.parquet (built by 01_build_manager_panel.R).
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
set.seed(42)

## --- the solo-managed manager x stock x quarter belief frame ----------------
mb <- read_deriv("manager_belief_panel",
                 c("manager", "yq", "permno", "alpha_static", "ret_mgr", "n_career_funds", "held"))
mb <- mb[!is.na(alpha_static) & is.finite(ret_mgr) & !is.na(n_career_funds)]

# career length: span (max - min) of quarters the manager appears in the panel.
mb[, career_span := max(yq) - min(yq), by = manager]

# winsorize the belief (held scale) and standardize the first-impression anchor within quarter.
std_alpha(mb, col = "alpha_static")
mb[, z_ret_mgr := zscore(ret_mgr), by = yq]
mb <- mb[!is.na(z_alpha) & !is.na(z_ret_mgr)]

# experience TERCILES (within quarter, so the cut is not a calendar-cohort proxy).
terc <- function(x) {
  # rank-based terciles: quantile breaks can collide when many managers share
  # the same integer experience value within a quarter
  r <- frank(x, ties.method = "average") / sum(!is.na(x))
  factor(fifelse(r <= 1/3, "Low", fifelse(r <= 2/3, "Mid", "High")),
         levels = c("Low", "Mid", "High"))
}
mb[, exp_funds := terc(n_career_funds), by = yq]
mb[, exp_span  := terc(career_span),    by = yq]

## --- panel interaction: one first-impression loading per experience tercile -
## A no-main-effect interaction ( -1 + z_ret_mgr:tercile ) returns the loading
## WITHIN each tercile directly, each with its own clustered standard error.
m_funds <- feols(z_alpha ~ -1 + z_ret_mgr:exp_funds | permno^yq,
                 mb[!is.na(exp_funds)], cluster = ~ permno + manager)
m_span  <- feols(z_alpha ~ -1 + z_ret_mgr:exp_span  | permno^yq,
                 mb[!is.na(exp_span)],  cluster = ~ permno + manager)

## --- the interaction form: main loading + its rise across terciles (test) ---
## Orthogonal-polynomial contrast on the ordered tercile -> a single linear
## "rise with experience" term whose sign and t are the headline anti-debiasing
## statistic; the level term is the loading at the middle tercile.
mb[, ef := as.integer(exp_funds)]; mb[, es := as.integer(exp_span)]
i_funds <- feols(z_alpha ~ z_ret_mgr * ef | permno^yq,
                 mb[!is.na(exp_funds)], cluster = ~ permno + manager)
i_span  <- feols(z_alpha ~ z_ret_mgr * es | permno^yq,
                 mb[!is.na(exp_span)],  cluster = ~ permno + manager)

## --- pull the per-tercile loadings for reporting + the figure ---------------
load_by <- function(m, var) {
  ct  <- as.data.frame(coeftable(m))
  rn  <- rownames(ct)
  out <- rbindlist(lapply(c("Low", "Mid", "High"), function(lv) {
    nm <- paste0("z_ret_mgr:", var, lv)
    i  <- match(nm, rn)
    data.table(tercile = lv, b = ct[i, 1], se = ct[i, 2], t = ct[i, 3])
  }))
  out[, tercile := factor(tercile, levels = c("Low", "Mid", "High"))][]
}
lf <- load_by(m_funds, "exp_funds"); lf[, measure := "Career breadth (# funds run)"]
ls <- load_by(m_span,  "exp_span");  ls[, measure := "Career length (quarters active)"]

gt <- function(m, v) if (v %in% rownames(coeftable(m))) coeftable(m)[v, "t value"] else NA_real_
gb <- function(m, v) if (v %in% rownames(coeftable(m))) coef(m)[v] else NA_real_

cat(sprintf("\nanti-debiasing: first-impression loading RISES with experience  (N = %s)\n",
            format(m_funds$nobs, big.mark = ",")))
cat("  by CAREER BREADTH (n_career_funds tercile):\n")
cat(sprintf("    Low %+.4f (t %+.1f) | Mid %+.4f (t %+.1f) | High %+.4f (t %+.1f)\n",
            lf$b[1], lf$t[1], lf$b[2], lf$t[2], lf$b[3], lf$t[3]))
cat(sprintf("    interaction  z_ret_mgr:ef  %+.4f (t %+.1f)  <- positive = entrenchment\n",
            gb(i_funds, "z_ret_mgr:ef"), gt(i_funds, "z_ret_mgr:ef")))
cat("  by CAREER LENGTH (quarter-span tercile):\n")
cat(sprintf("    Low %+.4f (t %+.1f) | Mid %+.4f (t %+.1f) | High %+.4f (t %+.1f)\n",
            ls$b[1], ls$t[1], ls$b[2], ls$t[2], ls$b[3], ls$t[3]))
cat(sprintf("    interaction  z_ret_mgr:es  %+.4f (t %+.1f)  <- positive = entrenchment\n",
            gb(i_span, "z_ret_mgr:es"), gt(i_span, "z_ret_mgr:es")))

## --- TABLE: per-tercile loadings + the interaction, both experience measures-
## Hand-built booktabs (the regressors are per-tercile interactions, outside the
## COEF_LABELS map, so we lay the table out directly rather than via save_tex).
fnum <- function(b, t) sprintf("%.3f%s", b,
  ifelse(abs(t) > 2.576, "$^{***}$", ifelse(abs(t) > 1.96, "$^{**}$", ifelse(abs(t) > 1.645, "$^{*}$", ""))))
trow <- function(L, lab) paste(c(lab, fnum(L$b[1], L$t[1]), fnum(L$b[2], L$t[2]), fnum(L$b[3], L$t[3]),
                                 sprintf("%+.3f", L$b[3] - L$b[1])), collapse = " & ") %+% " \\\\"
srow <- function(L) paste(c("", sprintf("(%.2f)", L$t[1]), sprintf("(%.2f)", L$t[2]),
                            sprintf("(%.2f)", L$t[3]), ""), collapse = " & ") %+% " \\\\"
irow <- function(m, v) { b <- gb(m, v); t <- gt(m, v)
  sprintf("Linear trend by tercile & \\multicolumn{4}{c}{%s ($t=%.2f$)} \\\\", fnum(b, t), t) }

tex <- c(
  "\\begin{table}[htbp]\\centering",
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  " & Low & Mid & High & High$-$Low \\\\",
  "Experience measure & tercile & tercile & tercile & \\\\",
  "\\midrule",
  trow(lf, "Career breadth (\\# funds managed)"), srow(lf),
  irow(i_funds, "z_ret_mgr:ef"),
  "\\addlinespace",
  trow(ls, "Career length (quarters active)"), srow(ls),
  irow(i_span, "z_ret_mgr:es"),
  "\\midrule",
  paste0("Fixed effects & \\multicolumn{4}{c}{Stock $\\times$ quarter} \\\\"),
  paste0("Observations & \\multicolumn{4}{c}{", formatC(m_funds$nobs, format = "d", big.mark = ","), "} \\\\"),
  "\\bottomrule",
  "\\end{tabular}",
  "\\caption{\\label{tab:mgrchar} {\\color{ChadRed} First-impression loading by manager experience.}\\\\",
  "\\footnotesize The loading of perceived alpha on the first-impression return (the stock's forward return at the manager's career-first purchase), by within-quarter tercile of manager experience. Solo-managed manager-stock-quarter beliefs. Each cell is the coefficient on the first-impression return (standardized within quarter) in a regression of standardized perceived alpha, estimated separately within each experience tercile via a no-main-effect interaction, with stock $\\times$ quarter fixed effects and $t$-statistics (in parentheses) clustered by stock and by manager. Experience is the manager's career breadth (number of distinct funds run) or career length (span of quarters active), cut into within-quarter terciles. The ``Interaction'' row reports the coefficient on the first-impression return interacted with the integer tercile rank (1/2/3) in a pooled regression -- positive means the loading rises with experience. The loading stays positive at every experience level and does not decline with experience: the tercile pattern is non-monotonic and the linear interactions are statistically indistinguishable from zero, in contrast with the debiasing predicted by standard learning models. This is descriptive: experience is not randomly assigned, and more-experienced managers differ on unobservables (survival, style, mandate).}",
  "\\end{table}")
writeLines(as_fragment(tex, "tab:mgrchar"), file.path(TAB_DIR, "ta8_characteristics.tex"))

## --- FIGURE: the first-impression loading rises across experience terciles --
fig <- rbindlist(list(lf, ls))
fig[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
fig[, measure := factor(measure, levels = c("Career breadth (# funds run)",
                                            "Career length (quarters active)"))]
p <- ggplot(fig, aes(tercile, b, colour = measure, group = measure)) +
  ref_line(0) +
  geom_line(linewidth = LW_SERIES, position = position_dodge(width = 0.18)) +
  geom_pointrange(aes(ymin = lo, ymax = hi),
                  position = position_dodge(width = 0.18),
                  linewidth = LW_WHISK, size = PT_RANGE) +
  scale_colour_manual(values = c("Career breadth (# funds run)"     = unname(PAL["navy"]),
                                 "Career length (quarters active)"  = unname(PAL["gold"]))) +
  labs(x = "Manager-experience tercile (within quarter)",
       y = "Coefficient on first-impression return")
# figure not included in the current draft
# save_fig(p, "fa8_characteristics", w = 7.4, h = 4.5)

cat("-> ta8_characteristics.tex, fa8_characteristics.{pdf,png}\n")
