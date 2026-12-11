# =============================================================================
#  ia_D_weights.R -- INTERNET APPENDIX tab:weights_vs_beliefs and tab:jiangsun:
#  dispersion in portfolio weights versus recovered beliefs, and the all-fund
#  active-weight dispersion of Jiang and Sun (2014), on the origin sample.
#
#  placebo, section 3, is superseded by tab:placebo_entry and is not run).
#  Weight dispersion: cross-manager SD of the portfolio weight among the managers
#  whose perceived alphas define belief dispersion (concurrent funds averaged).
#  All-fund measure: SD across all diversified funds (10-499 holdings, universe A)
#  of the active weight, stock-quarters with at least five funds. Two-way (stock,
#  quarter) clustering; stars from the normal cutoffs.
#  Outputs: output/tables/ta_weights_vs_beliefs.tex, ta_jiangsun.tex.
#  Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")
CL <- ~ permno + yq

D4 <- iad_read("table_common_sample_A"); setorder(D4, permno, yq); D4[, gid := .I]
m <- read_deriv("manager_belief_panel", c("manager","fundno","permno","yq","held","alpha_static","alpha_idio","alpha_fac","ret_mgr","ret_mgr1","mgr_first_ever"))
m <- m[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) & is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
m[, fundno := as.integer(fundno)]
ap <- read_panel("alpha_panel", c("fundno","yq","permno","w","n_holdings","held")); ap[, fundno := as.integer(fundno)]
mw <- read_panel("stock_qret", c("permno","yq","mktwt","qret","logme")); mw[is.na(mktwt), mktwt := 0]
m <- merge(m, ap[, .(fundno, yq, permno, w)], by = c("fundno","yq","permno"), all.x = TRUE)
m <- merge(m, mw[, .(permno, yq, mktwt)], by = c("permno","yq"), all.x = TRUE); m[is.na(mktwt), mktwt := 0]
say("manager-fund rows %s | rows without a matched weight %s", big(nrow(m)), big(sum(is.na(m$w))))
M <- m[, .(a = mean(alpha_static), w = mean(w), aw = mean(w - mktwt), r0 = first(ret_mgr)), by = .(manager, permno, yq)]; rm(m); gc()
M <- merge(M, D4[, .(permno, yq, gid, n_mgr)], by = c("permno","yq"))
chk <- M[, .(n = .N), by = .(gid, n_mgr)]; stopifnot(all(chk$n == chk$n_mgr), nrow(chk) == nrow(D4))
S <- M[, .(bd = sd(a), wd = sd(w, na.rm = TRUE), awd = sd(aw, na.rm = TRUE), fi = sd(r0)), by = gid]; rm(M)
S <- merge(D4, S, by = "gid")
S[, `:=`(z_wd = zscore(wd), z_awd = zscore(awd)), by = yq]
fb <- read_panel("factor_betas", c("permno","yq","ivar")); S <- merge(S, fb, by = c("permno","yq"), all.x = TRUE)
S[, sf := bd / ivar]; S[, z_sf := zscore(sf), by = yq]
say("corr(belief disp, weight disp) %.3f | corr(weight disp, active-weight disp) %.3f", S[, cor(z_belief_disp, z_wd)], S[, cor(z_wd, z_awd)])
S[, `:=`(z_bd = z_belief_disp, z_fi = z_first_ret_disp, z_an = z_analyst_disp)]
S[, `:=`(y_vol = zscore(rvol_fwd), y_turn = zscore(lturn_next), y_dvol = zscore(ldvol_next),
         lrv = zscore(log(pmin(pmax(rvol_trail, 0.02), 3))), lsz = zscore(logme), livar = zscore(log(ivar))), by = yq]

## ---- tab:weights_vs_beliefs ------------------------------------------------------------------
cc <- function(m, v) coef_cell(coef(m)[[v]], tval(m, v)); tc <- function(m, v) t_cell(tval(m, v), 1)
wrow <- function(lab, ms, vs) c(sprintf("%s & %s & %s \\\\", lab, paste(mapply(cc, ms, vs), collapse = " & "), big(ms[[1]]$nobs)),
                                sprintf(" & %s & \\\\", paste(mapply(tc, ms, vs), collapse = " & ")))
d0 <- S[is.finite(z_wd) & is.finite(z_sf)]
orow <- function(lab, rhs) { ms <- list(); for (fe in c("yq", "permno + yq")) for (v in c("z_wd", "z_bd"))
  ms[[length(ms) + 1]] <- feols(as.formula(sprintf("%s ~ %s | %s", v, rhs, fe)), d0, cluster = CL)
  stopifnot(length(unique(sapply(ms, nobs))) == 1L); wrow(lab, ms, rep("z_fi", 4)) }
crow <- function(lab, y) { d1 <- S[is.finite(get(y)) & is.finite(z_wd) & is.finite(z_sf)]; ms <- list(); vs <- character()
  for (fe in c("yq", "permno + yq")) for (v in c("z_wd", "z_bd")) {
    ms[[length(ms) + 1]] <- feols(as.formula(sprintf("%s ~ %s + lrv + lsz | %s", y, v, fe)), d1, cluster = CL); vs <- c(vs, v) }
  stopifnot(length(unique(sapply(ms, nobs))) == 1L); wrow(lab, ms, vs) }
write_fragment("tab:weights_vs_beliefs", c("\\begin{tabular}{lccccc}", "\\toprule",
  " & (1) & (2) & (3) & (4) & \\\\",
  " & \\multicolumn{2}{c}{Quarter FE} & \\multicolumn{2}{c}{Stock + quarter FE} & \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  " & \\shortstack{Weight\\\\dispersion} & \\shortstack{Belief\\\\dispersion} & \\shortstack{Weight\\\\dispersion} & \\shortstack{Belief\\\\dispersion} & Observations \\\\",
  "\\midrule",
  "\\multicolumn{6}{l}{\\textbf{Panel A: Dispersion measures on first-impression dispersion}} \\\\",
  orow("Univariate", "z_fi"), orow("$+$ Analyst dispersion, volatility, size", "z_fi + z_an + lrv + lsz"),
  orow("$+$ Log idiosyncratic variance", "z_fi + z_an + lrv + lsz + livar"),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{6}{l}{\\textbf{Panel B: Market outcomes on each dispersion measure}} \\\\",
  crow("Forward realised volatility", "y_vol"), crow("Next-quarter turnover", "y_turn"), crow("Next-quarter dollar volume", "y_dvol"),
  "\\bottomrule", "\\end{tabular}"), "ta_weights_vs_beliefs.tex")

## ---- tab:jiangsun: all-fund active-weight dispersion ---------------------------------------------
apj <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD)]; rm(ap); gc()
apj <- merge(apj, mw[, .(permno, yq, mktwt)], by = c("permno","yq"), all.x = TRUE); apj[is.na(mktwt), mktwt := 0]
J <- apj[, .(disp_js = sd(w - mktwt), cons_js = mean(w - mktwt), n_fund = .N, breadth = sum(held)), by = .(permno, yq)][n_fund >= 5]
rm(apj); gc(); say("all-fund stock-quarters (>= 5 diversified funds): %s", big(nrow(J)))
S <- merge(S, J, by = c("permno","yq"), all.x = TRUE)
sqr <- mw[, .(permno, yq, qret)]; sqr[, lq := log1p(pmin(pmax(qret, -0.8), 3))]; setorder(sqr, permno, yq)
sqr[, `:=`(ret_next = shift(lq, 1L, type = "lead"), yq_next = shift(yq, 1L, type = "lead"), ret_now = lq), by = permno]
sqr[is.na(yq_next) | yq_next != yq + 1L, ret_next := NA_real_]
S <- merge(S, sqr[, .(permno, yq, ret_next, ret_now)], by = c("permno","yq"), all.x = TRUE)
S <- merge(S, build_r4f()[, .(permno, yq, r4b)], by = c("permno","yq"), all.x = TRUE)
S[, `:=`(z_js = zscore(disp_js), z_cons = zscore(cons_js), z_br = zscore(log1p(breadth)), z_mom12 = zscore(r4b), z_mom1 = zscore(ret_now), y_ret = zscore(ret_next)), by = yq]
jfit <- function(y, rhs, ctrl, fe = "yq") { d1 <- S[is.finite(get(y)) & is.finite(z_js) & is.finite(z_sf)]
  feols(as.formula(sprintf("%s ~ %s%s | %s", y, rhs, ctrl, fe)), d1, cluster = CL) }
JSC <- " + lsz + z_mom1 + z_mom12 + livar + z_br + z_cons"
PA <- lapply(c("z_js","z_bd","z_fi"), function(x) list(x = x, m = list(jfit("y_ret", x, ""), jfit("y_ret", x, JSC), jfit("y_ret", x, paste0(JSC, " + z_an")))))
mj <- jfit("y_ret", "z_js + z_bd", JSC)
arow <- function(lab, p) c(sprintf("%s & %s \\\\", lab, paste(sapply(p$m, cc, v = p$x), collapse = " & ")),
                           sprintf(" & %s \\\\", paste(sapply(p$m, tc, v = p$x), collapse = " & ")))
jrow <- function(lab, v) c(sprintf("%s &  & %s &  \\\\", lab, cc(mj, v)), sprintf(" &  & %s &  \\\\", tc(mj, v)))
brow <- function(lab, y, fe) { m <- jfit(y, "z_js + z_bd", " + lrv + lsz + livar", fe)
  c(sprintf("%s & %s & %s & %s \\\\", lab, cc(m, "z_js"), cc(m, "z_bd"), big(m$nobs)), sprintf(" & %s & %s & \\\\", tc(m, "z_js"), tc(m, "z_bd"))) }
NB <- c(y_vol = "Future realised volatility", y_turn = "Next-quarter turnover", y_dvol = "Next-quarter dollar volume")
write_fragment("tab:jiangsun", c("\\begin{tabular}{lccc}", "\\toprule",
  "\\multicolumn{4}{l}{\\textbf{Panel A: Next-quarter return}} \\\\",
  " & (1) & (2) & (3) \\\\", " & Alone & With controls & \\shortstack{With controls and\\\\analyst dispersion} \\\\", "\\midrule",
  arow("All-fund active-weight dispersion", PA[[1]]), arow("Belief dispersion", PA[[2]]), arow("First-impression dispersion", PA[[3]]),
  jrow("Jointly: all-fund active-weight dispersion", "z_js"), jrow("Jointly: belief dispersion", "z_bd"),
  sprintf("Stock-quarters & %s \\\\", paste(sapply(PA[[1]]$m, function(m) big(m$nobs)), collapse = " & ")),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{4}{l}{\\textbf{Panel B: Market outcomes on both measures jointly}} \\\\",
  " & \\shortstack{All-fund active-\\\\weight dispersion} & \\shortstack{Belief\\\\dispersion} & Stock-quarters \\\\", "\\midrule",
  "\\multicolumn{4}{l}{\\quad\\textit{Quarter fixed effects}} \\\\",
  unlist(lapply(names(NB), function(y) brow(NB[[y]], y, "yq"))),
  "\\multicolumn{4}{l}{\\quad\\textit{Stock and quarter fixed effects}} \\\\",
  unlist(lapply(names(NB), function(y) brow(NB[[y]], y, "permno + yq"))),
  "\\bottomrule", "\\end{tabular}"), "ta_jiangsun.tex")
