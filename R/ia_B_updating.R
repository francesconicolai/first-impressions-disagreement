# =============================================================================
#  ia_B_updating.R -- INTERNET APPENDIX tab:overreact and tab:confirmatory on
#  the baseline universe (held positions plus eligible zeros).
#
#  run_revisions.R (universe A), which runs a12_overreaction.R and
#  a22_confirmatory_updating.R on a manager panel whose static and inertia-free
#  beliefs share identical fund-stock-quarter keys: the solo-manager panel
#  (01_build_manager_panel.R, universe A) joined to the GP extension (ia_B_gp_extension.R), rows
#  with both beliefs finite. Concurrent funds are averaged once per manager.
#   * tab:overreact (a12): standardized forecast error z(r_{t+1..t+4}) - z(alpha)
#     on the quarter-standardized belief revision (reports one or two quarters
#     apart); alpha winsorized at 0.5/99.5; quarter FE; stock and quarter clusters.
#   * tab:confirmatory (a22): consecutive-quarter revisions of the globally
#     standardized belief on news, a contradiction flag (sign of quarter-
#     standardized news opposite to the manager's first-impression return) and
#     their interaction; completed entry-year histories (yq >= mgr_first_ever + 4)
#     and finite static and GP revisions and lags in every column; manager,
#     stock and quarter clusters. (The within-cell permutation of run_revisions.R
#     is reported in the prose only and is not re-run here.)
#
#  Requires: derived/gp_alpha_ext_A/ (ia_B_gp_extension.R).
#  Output: output/tables/ta12_overreaction.tex (tab:overreact),
#          output/tables/ta22_confirmatory.tex (tab:confirmatory)
# =============================================================================
Sys.setenv(MF_UNIVERSE = "A")
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_b_helpers.R")
setDTthreads(2)

## ---- the common static / inertia-free manager panel --------------------------
mb0 <- read_deriv("manager_belief_panel", c("manager","fundno","permno","yq","alpha_static",
                  "held","ret_mgr","mgr_first_ever","eps_rev","logivar"))
mb0[, fundno := as.integer(fundno)]
gdir <- file.path(DERIV_DIR, "gp_alpha_ext_A")
chunks <- list()
for (f in list.files(gdir, pattern = "parquet$", full.names = TRUE)) {
  q0 <- as.integer(sub("gp_([0-9]+).parquet", "\\1", basename(f)))
  s <- mb0[yq >= q0 & yq < q0 + 16L]; if (!nrow(s)) next
  g <- as.data.table(arrow::read_parquet(f, col_select = c("fundno","permno","yq","alpha")))
  setnames(g, "alpha", "alpha_gp")
  chunks[[length(chunks) + 1L]] <- merge(s, g, by = c("fundno","permno","yq"))
  rm(s, g); gc(verbose = FALSE)
}
mb0 <- rbindlist(chunks)[is.finite(alpha_static) & is.finite(alpha_gp)]; rm(chunks); gc(verbose = FALSE)
cat(sprintf("common static/GP manager rows: %s (%s zeros)\n", big(nrow(mb0)), big(sum(!mb0$held))))
r4 <- build_r4f()

## ---- tab:overreact -------------------------------------------------------------
mb <- mb0[, .(alpha_static = mean(alpha_static, na.rm = TRUE), alpha_gp = mean(alpha_gp, na.rm = TRUE)),
          by = .(manager, permno, yq)]
for (c_ in c("alpha_static","alpha_gp")) mb[, (c_) := winsor(get(c_))]
setorder(mb, manager, permno, yq)
mb[, ys := shift(yq), by = .(manager, permno)]
mb[, `:=`(as_lag = shift(alpha_static), ag_lag = shift(alpha_gp)), by = .(manager, permno)]
mb <- mb[!is.na(as_lag) & (yq - ys) >= 1 & (yq - ys) <= 2]
mb <- merge(mb, r4[, .(permno, yq = yq - 1L, fwd = r4f)], by = c("permno","yq"))   # t+1..t+4
mb <- mb[is.finite(fwd)]
mb[, zfwd := zscore(fwd), by = yq]
cg <- function(acol, lcol) {
  x <- copy(mb); x[, za := zscore(get(acol)), by = yq]; x[, zrev := zscore(get(acol) - get(lcol)), by = yq]
  x[, err := zfwd - za]
  feols(err ~ zrev | yq, x, cluster = ~ permno + yq) }
mS <- cg("alpha_static", "as_lag"); mG <- cg("alpha_gp", "ag_lag")
stopifnot(nobs(mS) == nobs(mG))
lines <- c("\\begin{tabular}{lcc}", "\\toprule",
  " & Static belief & Inertia-free belief \\\\", "\\midrule",
  reg_rows(list(mS, mG), c(zrev = "Belief revision"), dt = 1), "\\midrule",
  "Fixed effects & Quarter & Quarter \\\\",
  row_of("Observations", c(big(nobs(mS)), big(nobs(mG)))),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:overreact", lines, "ta12_overreaction.tex")
rm(mb, mS, mG); gc(verbose = FALSE)

## ---- tab:confirmatory --------------------------------------------------------
mb <- mb0[, .(alpha_static = mean(alpha_static, na.rm = TRUE), alpha_gp = mean(alpha_gp, na.rm = TRUE),
              ret_mgr = first(ret_mgr), mgr_first_ever = first(mgr_first_ever), eps_rev = first(eps_rev),
              logivar = mean(logivar, na.rm = TRUE)), by = .(manager, permno, yq)]
rm(mb0); gc(verbose = FALSE)
for (a in c("alpha_static","alpha_gp")) {
  qs <- quantile(mb[[a]], c(.005, .995), na.rm = TRUE)
  mb[, (a) := pmin(pmax(get(a), qs[1]), qs[2])]
  mb[, (paste0("z_", a)) := zscore(get(a))]
}
setorder(mb, manager, permno, yq)
mb[, `:=`(dz_static = z_alpha_static - shift(z_alpha_static), z_lag = shift(z_alpha_static),
          dz_gp = z_alpha_gp - shift(z_alpha_gp), z_lag_gp = shift(z_alpha_gp),
          gap = yq - shift(yq)), by = .(manager, permno)]
mb <- mb[gap == 1L]
mb <- merge(mb, read_panel("stock_qret", c("permno","yq","qret","logme")), by = c("permno","yq"), all.x = TRUE)
mb[, news  := zscore(eps_rev), by = yq]
mb[, rnews := zscore(pmin(pmax(qret, -0.8), 3.0)), by = yq]
mb[, fi_pos := ret_mgr > 0]
mb[, contra  := as.integer((news  < 0 & fi_pos) | (news  > 0 & !fi_pos))]
mb[, contraR := as.integer((rnews < 0 & fi_pos) | (rnews > 0 & !fi_pos))]
base <- quote(yq >= mgr_first_ever + 4L & is.finite(logivar) & is.finite(dz_gp) & is.finite(z_lag_gp) &
              is.finite(dz_static) & !is.na(fi_pos) & is.finite(z_lag) & is.finite(logme))
e  <- mb[eval(base) & is.finite(news)]
eR <- mb[eval(base) & is.finite(rnews)]
CT3 <- ~ manager + permno + yq
M <- list(
  feols(dz_static ~ news * contra + z_lag + logme + logivar | manager + yq, e, cluster = CT3),
  feols(dz_gp ~ news * contra + z_lag_gp + logme + logivar | manager + yq, e, cluster = CT3),
  feols(dz_static ~ news:contra + contra + z_lag | permno^yq + manager, e, cluster = CT3),
  feols(dz_gp ~ news:contra + contra + z_lag_gp | permno^yq + manager, e, cluster = CT3),
  feols(dz_static ~ rnews * contraR + z_lag + logme + logivar | manager + yq, eR, cluster = CT3))
stopifnot(length(unique(sapply(M[1:4], nobs))) == 1L)
rows <- list("News" = c("news", "rnews"),
             "News $\\times$ contradicts" = c("news:contra", "rnews:contraR"),
             "Contradicts the first impression" = c("contra", "contraR"),
             "Lagged belief" = c("z_lag", "z_lag_gp"),
             "Log size" = "logme", "Log idiosyncratic variance" = "logivar")
fe1 <- "\\tcell{Manager,\\\\quarter}"; fe2 <- "\\tcell{Stock $\\times$ quarter,\\\\manager}"
lines <- c("\\begin{tabular}{lccccc}", "\\toprule",
  " & \\multicolumn{4}{c}{EPS-revision news} & \\multicolumn{1}{c}{Return news} \\\\",
  "\\cmidrule(lr){2-5}\\cmidrule(lr){6-6}",
  "Belief: & Static & Inertia-free & Static & Inertia-free & Static \\\\", "\\midrule",
  reg_rows_pooled(M, rows), "\\midrule",
  row_of("Fixed effects", c(fe1, fe1, fe2, fe2, fe1)),
  row_of("Observations", sapply(M, function(m) big(nobs(m)))),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:confirmatory", lines, "ta22_confirmatory.tex")
cat(sprintf("EPS sample %d-%d\n", min(e$yq) %/% 4, max(e$yq) %/% 4))
