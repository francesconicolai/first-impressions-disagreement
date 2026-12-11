# =============================================================================
#  ia_B_riskperception.R -- Internet Appendix tab:riskperception: signed and
#  absolute experienced returns, and the scale-free belief.
#
#   Panel A: Table 4, column 1 (battery sample of load_universe, stock x quarter
#     fixed effects) with the signed first-impression return and its magnitude
#     (|r|, then r^2) entered jointly; the same signed/|r| pair for the four-
#     quarter blocks beginning four quarters before, at, and four quarters after
#     a33_signed_magnitude.R.
#   Panel B: perceived alpha divided by the stock's idiosyncratic variance,
#     winsorized and standardized on positive positions; baseline universe,
#     positive positions, zero-weight rows.
#   Panel C: the cross-manager dispersion of the scale-free belief (the dispersion
#     of manager beliefs divided by the stock's idiosyncratic variance) on
#     first-impression dispersion, on the locked stock-quarters of Table 7
#     (tab:disagorigin: completed histories, concurrent funds averaged once per
#     manager, at least three managers, every column variable finite), with
#     analyst-forecast dispersion, log trailing volatility, log size and log
#     idiosyncratic variance as controls (the "+ivar" specification of
#     The locked sample is rebuilt here as in
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
source("00_ia_b_primacy_helpers.R")
stopifnot(UNIVERSE == "A")
CL <- ~ permno + yq

## ---- Panel A: signed and absolute --------------------------------------------------
r4 <- build_r4f()[, .(permno, yq, r4f)]
ap <- load_universe(r4 = build_r4f()); P <- primacy_sample(ap)
P[, `:=`(zabs = zscore(abs(first4)), zsq = zscore(first4^2)), by = yq]
m1 <- feols(z_alpha ~ zf + zabs | permno^yq, P, cluster = CL)
m2 <- feols(z_alpha ~ zf + zsq | permno^yq, P, cluster = CL)
P[, c("zabs","zsq") := NULL]
blk <- lapply(c(-4L, 0L, 4L), function(p) {
  d <- merge(ap, r4[, .(permno, first_ever = yq - p, rb = r4f)], by = c("permno","first_ever"))
  d <- d[yq >= first_ever + p + 4L & is.finite(rb)]; d[, `:=`(zs = zscore(rb), za_ = zscore(abs(rb))), by = yq]
  m <- feols(z_alpha ~ zs + za_ | permno^yq, d, cluster = CL); rm(d); gc(); m })
rm(ap); gc()

## ---- Panel B: scale-free belief -----------------------------------------------------
P[, a_sf := alpha / ivar]; std_alpha(P, col = "a_sf", out = "z_sf")
mB <- list(feols(z_sf ~ zf | permno^yq, P, cluster = CL),
           feols(z_sf ~ zf | permno^yq, P[held == TRUE], cluster = CL),
           feols(z_sf ~ zf | permno^yq, P[held == FALSE], cluster = CL))
rm(P); gc()

## ---- Panel C: dispersion of the scale-free belief on the locked origin sample -------
m <- read_deriv("manager_belief_panel", c("manager","permno","yq","held","alpha_static","alpha_idio","alpha_fac",
                                          "ret_mgr","ret_mgr1","fe_mgr","ret_rec","mgr_first_ever"))
m <- m[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) & is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
m <- m[, .(a = mean(alpha_static), i = mean(alpha_idio), f = mean(alpha_fac), r0 = first(ret_mgr), r1 = first(ret_mgr1),
           eps = first(fe_mgr), rec = first(ret_rec)), by = .(manager, permno, yq)]
D <- m[, .(belief_disp = sd(a), disp_idio = sd(i), disp_fac = sd(f), first_ret_disp = sd(r0), first_ret_disp_y1 = sd(r1),
           first_eps_disp = sd(eps, na.rm = TRUE), recent_ret = first(rec), n_mgr = .N), by = .(permno, yq)][n_mgr >= 3L]
rm(m); gc()
D <- merge(D, read_deriv("disagreement_panel", c("permno","yq","analyst_disp","logme","rvol_trail")), by = c("permno","yq"), all.x = TRUE)
needed <- c("belief_disp","disp_idio","disp_fac","first_ret_disp","first_ret_disp_y1","first_eps_disp","analyst_disp","recent_ret")
D <- D[Reduce(`&`, lapply(D[, ..needed], is.finite))]
zv <- setdiff(needed, "recent_ret")
for (v in zv) D[, (paste0("z_", v)) := zscore(get(v)), by = yq]
D[, labs_recent := zscore(abs(recent_ret)), by = yq]
D <- D[Reduce(`&`, lapply(D[, c(paste0("z_", zv), "labs_recent"), with = FALSE], is.finite))]
cat(sprintf("locked origin sample: %s stock-quarters\n", big(nrow(D))))
D <- merge(D, read_panel("factor_betas", c("permno","yq","ivar")), by = c("permno","yq"), all.x = TRUE)
D[, z_sf := zscore(belief_disp / ivar), by = yq]              # ivar is common to the stock-quarter
D[, `:=`(lrv = zscore(log(pmin(pmax(rvol_trail, 0.02), 3))), lsz = zscore(logme), livar = zscore(log(ivar))), by = yq]
D0 <- D[is.finite(z_sf)]
mC <- list(feols(z_sf ~ z_first_ret_disp + z_analyst_disp + lrv + lsz + livar | yq, D0, cluster = CL),
           feols(z_sf ~ z_first_ret_disp + z_analyst_disp + lrv + lsz + livar | permno + yq, D0, cluster = CL))
for (fe in c("yq", "permno + yq")) {                           # diagnostics: univariate and log-ivar-only versions
  u <- feols(as.formula(sprintf("z_sf ~ z_first_ret_disp | %s", fe)), D0, cluster = CL)
  v <- feols(as.formula(sprintf("z_sf ~ z_first_ret_disp + livar | %s", fe)), D0, cluster = CL)
  cat(sprintf("Panel C diagnostics [%s]: univariate %+.4f (t %.2f) N=%s | log ivar only %+.4f (t %.2f) N=%s\n", fe,
      coef(u)[1], tval(u, "z_first_ret_disp"), big(u$nobs), coef(v)[1], tval(v, "z_first_ret_disp"), big(v$nobs)))
}
for (k in 1:2) cat(sprintf("Panel C col %d: %+.4f (t %.2f) N=%s\n", k, coef(mC[[k]])[1], tval(mC[[k]], "z_first_ret_disp"), big(mC[[k]]$nobs)))

## ---- fragment -----------------------------------------------------------------------
ca <- function(m, v) coef_cell(coef(m)[[v]], tval(m, v)); ta <- function(m, v) t_cell(tval(m, v), 1)
pA <- function(lab, m, vs, va) c(sprintf("%s & %s & %s & %s \\\\", lab, ca(m, vs), ca(m, va), big(m$nobs)),
                                 sprintf(" & %s & %s & \\\\", ta(m, vs), ta(m, va)))
write_fragment("tab:riskperception", c(
  "\\begin{tabular}{lccc}", "\\toprule",
  "\\multicolumn{4}{l}{\\textbf{Panel A: Signed and absolute experienced returns, entered jointly}} \\\\",
  " & Signed return & Magnitude & Observations \\\\", "\\midrule",
  pA("First impression, magnitude $|r|$", m1, "zf", "zabs"),
  pA("First impression, magnitude $r^2$", m2, "zf", "zsq"),
  pA("Block $p=-4$ (before the purchase), $|r|$", blk[[1]], "zs", "za_"),
  pA("Block $p=0$ (the first impression), $|r|$", blk[[2]], "zs", "za_"),
  pA("Block $p=+4$ (after the purchase), $|r|$", blk[[3]], "zs", "za_"),
  "\\midrule", "Fixed effects & \\multicolumn{3}{c}{Stock $\\times$ quarter} \\\\",
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{4}{l}{\\textbf{Panel B: Scale-free belief}} \\\\",
  " & (1) & (2) & (3) \\\\", "Sample & Held + zeros & Held & Zeros only \\\\", "\\midrule",
  reg_rows(mB, "zf", "First-impression return", dt = 1), "\\midrule",
  tex_row("Fixed effects", rep("Stock $\\times$ quarter", 3)),
  tex_row("Observations", nobs_cells(mB)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{4}{l}{\\textbf{Panel C: Dispersion of the scale-free belief}} \\\\",
  " & (1) & (2) & \\\\", "\\midrule",
  reg_rows(c(mC, list(NULL)), "z_first_ret_disp", "First-impression dispersion", dt = 1), "\\midrule",
  "Fixed effects & Quarter & Stock, quarter & \\\\",
  tex_row("Observations", c(nobs_cells(mC), "")),
  "\\bottomrule", "\\end{tabular}"), "ta_riskperception.tex")
