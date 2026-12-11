# =============================================================================
#  ia_B_magnitudes.R -- INTERNET APPENDIX tab:magnitudes: economic magnitudes
#  of the main first-impression estimates.
#
#  Each row re-estimates a headline coefficient three ways on one sample:
#  (1) the standardized coefficient; (2) basis points per year of annualized
#  perceived alpha per one within-quarter SD of the regressor; (3) basis points
#  per year per 10 percentage points of the raw annual return. Annualized alpha
#  is the stored monthly gamma = 1 index times ALPHA_ANN = 12 (no calibration
#  multiplier), as in the manuscript.
#
#  Rows (sources ported):
#   * First impression, static / inertia-free belief: Table 3 column 1 and the
#     positive-position GP column (magnitudes.R block A; baseline universe A,
#     predetermined K = 4 sample, stock x quarter FE, stock and quarter clusters).
#   * Carried first impression, static belief: Table 6 column 1 on held + eligible
#     most recent holding spell; belief on the held scale); stock x quarter FE,
#     stock and manager clusters.
#   * Carried first impression, inertia-free belief (positive positions):
#     magnitudes.R block B, GP belief.
#   * Origin of disagreement: tab:disagorigin column 1 (completed-history common
#     sample, quarter FE, stock and quarter clusters); columns 2-3 regress the
#     annualized raw belief SD (bp) on the standardized / raw first-impression
#     build_magnitudes.R).
#
#  Output: output/tables/t_magnitudes.tex (tab:magnitudes)
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_b_helpers.R")
setDTthreads(2)

ann1 <- function(x) ALPHA_ANN * x                  # monthly gamma = 1 index -> annual decimal
ROWS <- list()
keep <- function(label, m_z, v_z, m_pp, v_pp, m_rw, v_rw, per_raw = 0.10, mult = 1e4) {
  stopifnot(length(unique(c(nobs(m_z), nobs(m_pp), nobs(m_rw)))) == 1L)
  g <- function(m, v, j) coeftable(m)[v, j]
  ROWS[[length(ROWS) + 1L]] <<- data.table(label = label,
    b_z = g(m_z, v_z, 1), t_z = g(m_z, v_z, 3),
    b_pp = mult * g(m_pp, v_pp, 1), t_pp = g(m_pp, v_pp, 3),
    b_rw = mult * per_raw * g(m_rw, v_rw, 1), t_rw = g(m_rw, v_rw, 3), n = nobs(m_z))
  print(ROWS[[length(ROWS)]])
}

## ---- (A) first impression, static and inertia-free ---------------------------
r4 <- build_r4f()
for (bel in c("static", "gp")) {
  ap <- read_panel(if (bel == "static") "alpha_panel" else "gp_alpha_panel",
                   c("fundno","yq","permno","alpha","ivar","n_holdings", if (bel == "static") "held"))
  if (!"held" %in% names(ap)) ap[, held := TRUE]
  ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
  ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
  ap <- add_first_impression(ap, r4); ap <- ap[!is.na(first4) & !is.na(rec4)]
  ap <- ap[yq >= first_ever + 4L]
  std_alpha(ap)
  ap[, a_ann := ann1(alpha)]
  ap[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  ap[, z_first4 := zscore(first4), by = yq]; ap[, z_rec := zscore(rec4), by = yq]
  m_z  <- feols(z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq, ap, cluster = ~ permno + yq)
  m_pp <- feols(a_ann   ~ z_first4 + z_rec + logme + logivar | permno^yq, ap, cluster = ~ permno + yq)
  m_rw <- feols(a_ann   ~ first4   + rec4  + logme + logivar | permno^yq, ap, cluster = ~ permno + yq)
  keep(if (bel == "static") "First impression, static belief" else "First impression, inertia-free belief",
       m_z, "z_first4", m_pp, "z_first4", m_rw, "first4")
  rm(ap, m_z, m_pp, m_rw); gc(verbose = FALSE)
}

## ---- (B1) carried first impression, static belief, held + eligible zeros -----
mb <- read_deriv("manager_belief_panel",
  c("manager","fundno","yq","permno","held","alpha_static","alpha_gp","diff_fund","n_fund_now",
    "n_career_funds","ret_mgr","ret_fund","ret_spell","ret_rec"))
mb[, fundno := as.integer(fundno)]
mbS <- mb[!is.na(alpha_static) & !is.na(ret_mgr) & !is.na(ret_fund) & !is.na(ret_rec) &
          (!held | (!is.na(alpha_gp) & !is.na(ret_spell)))]
d <- mbS[diff_fund == TRUE & n_career_funds >= 2L &
         ((held & n_fund_now %in% 1L) | (!held & is.na(n_fund_now)))]
rm(mbS); gc(verbose = FALSE)
# a zero row's position-entry return: the entry of the fund's most recent holding
# spell of the stock, which ended before the belief quarter
hp <- read_panel("holdings_panel", c("fundno","permno","yq","spell_id","spell_start_yq"))
hp[, fundno := as.integer(fundno)]
sp <- hp[, .(s_start = spell_start_yq[1], s_end = max(yq)), by = .(fundno, permno, spell_id)]
rm(hp); gc(verbose = FALSE); setkey(sp, fundno, permno, s_end)
z <- d[held == FALSE]; z[, key_q := yq - 1L]
j <- sp[z[, .(fundno, permno, s_end = key_q)], on = .(fundno, permno, s_end), roll = Inf]
stopifnot(nrow(j) == nrow(z))
z[, spell_first_ever := j$s_start][, ret_spell := NULL]
z <- merge(z, r4[, .(permno, spell_first_ever = yq, ret_spell = r4f)], by = c("permno","spell_first_ever"), all.x = TRUE)
z[, c("key_q", "spell_first_ever") := NULL]
d <- rbind(d[held == TRUE], z, use.names = TRUE)[!is.na(ret_spell)]
rm(z, j, sp); gc(verbose = FALSE)
cat(sprintf("carried sample: %s rows (%s held, %s zero)\n", big(nrow(d)), big(sum(d$held)), big(sum(!d$held))))
dS <- copy(d); std_alpha(dS, col = "alpha_static", out = "z_a")
for (v in c("ret_mgr","ret_fund","ret_spell")) dS[, (paste0("z_", sub("ret_", "", v))) := zscore(get(v)), by = yq]
qs <- quantile(dS$alpha_static[dS$held], c(.005, .995), na.rm = TRUE)
dS[, a_ann := ann1(pmin(pmax(alpha_static, qs[1]), qs[2]))]
m_z  <- feols(z_a   ~ z_mgr + z_fund + z_spell | permno^yq, dS, cluster = ~ permno + manager)
m_pp <- feols(a_ann ~ z_mgr + z_fund + z_spell | permno^yq, dS, cluster = ~ permno + manager)
m_rw <- feols(a_ann ~ ret_mgr + ret_fund + ret_spell | permno^yq, dS, cluster = ~ permno + manager)
keep("Carried first impression, static belief", m_z, "z_mgr", m_pp, "z_mgr", m_rw, "ret_mgr")
rm(d, dS, m_z, m_pp, m_rw); gc(verbose = FALSE)

## ---- (B2) carried first impression, inertia-free belief, positive positions --
mb <- mb[!is.na(alpha_static) & !is.na(alpha_gp) &
         !is.na(ret_mgr) & !is.na(ret_fund) & !is.na(ret_spell) & !is.na(ret_rec)]
d <- mb[diff_fund == TRUE & n_fund_now == 1L & n_career_funds >= 2L]
rm(mb); gc(verbose = FALSE)
qs <- quantile(d$alpha_gp, c(.005, .995), na.rm = TRUE); d[, alpha_gp := pmin(pmax(alpha_gp, qs[1]), qs[2])]
for (v in c("ret_mgr","ret_fund","ret_spell")) d[, (paste0("z_", sub("ret_", "", v))) := zscore(get(v)), by = yq]
d[, z_a := zscore(alpha_gp)]; d[, a_ann := ann1(alpha_gp)]
m_z  <- feols(z_a   ~ z_mgr + z_fund + z_spell | permno^yq, d, cluster = ~ permno + manager)
m_pp <- feols(a_ann ~ z_mgr + z_fund + z_spell | permno^yq, d, cluster = ~ permno + manager)
m_rw <- feols(a_ann ~ ret_mgr + ret_fund + ret_spell | permno^yq, d, cluster = ~ permno + manager)
keep("Carried first impression, inertia-free belief (positive positions)", m_z, "z_mgr", m_pp, "z_mgr", m_rw, "ret_mgr")
rm(d, m_z, m_pp, m_rw, r4); gc(verbose = FALSE)

## ---- (C) origin of disagreement ---------------------------------------------
o <- completed_origin()
fit <- function(y, x) feols(as.formula(paste(y, "~", x, "| yq")), o, cluster = ~ permno + yq, fixef.tol = 1e-10)
keep("Origin of disagreement", fit("z_belief_disp", "z_first_ret_disp"), "z_first_ret_disp",
     fit("raw_sd_annual_bp", "z_first_ret_disp"), "z_first_ret_disp",
     fit("raw_sd_annual_bp", "first_ret_disp"), "first_ret_disp", mult = 1)

## ---- the table ---------------------------------------------------------------
R <- rbindlist(ROWS)
body <- unlist(lapply(seq_len(nrow(R)), function(i) with(R[i], c(
  sprintf("%s & %s & %s & %s & %s \\\\", label, coef_cell(b_z, t_z, 3), coef_cell(b_pp, t_pp, 1),
          coef_cell(b_rw, t_rw, 1), big(n)),
  sprintf(" & %s & %s & %s & \\\\", t_cell(t_z), t_cell(t_pp), t_cell(t_rw))))))
lines <- c("\\begin{tabular}{lcccc}", "\\toprule",
  " & (1) & (2) & (3) & \\\\",
  " & Standardised & \\multicolumn{2}{c}{Annualised perceived alpha} & \\\\",
  "\\cmidrule(lr){3-4}",
  " & coefficient & \\shortstack{bp/yr per\\\\1 SD} & \\shortstack{bp/yr per\\\\10 pp return} & Observations \\\\",
  "\\midrule", body, "\\bottomrule", "\\end{tabular}")
write_fragment("tab:magnitudes", lines, "t_magnitudes.tex")
