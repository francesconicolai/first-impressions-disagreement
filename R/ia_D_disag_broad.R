# =============================================================================
#  ia_D_disag_broad.R -- INTERNET APPENDIX tab:disag_broad and
#  tab:disag_altmeasures: first-impression dispersion among the eligible managers
#  and among all experienced managers, and alternative dispersion statistics.
#
#  script with offsetting churn that counts full sales to zero), universe A.
#  Belief dispersion and the stock-quarters stay fixed across the two columns;
#  only the history population expands (union of the A and HELD experience
#  registries, managers active in the quarter, both windows complete). Each
#  comparison re-standardizes on its own identical sample; quarter FE; stock-and-
#  quarter clustering; stars from the clustered p-value. Panel B: equal-weighted
#  top-minus-bottom dispersion quintiles within the bottom 30% of breadth changes,
#  four-factor alpha in %/yr, Newey-West (4 lags).
#  Outputs: output/tables/ta26_disag_broad.tex, ta27_disag_altmeasures.tex.
#  Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")

b <- iad_read("broad_spreads"); setnames(b, setdiff(names(b), c("permno","yq")), paste0("B_", setdiff(names(b), c("permno","yq"))))
nwse <- function(m, L = 4L) { X <- model.matrix(m); u <- resid(m); n <- nrow(X); S <- X * u; bread <- solve(crossprod(X)); meat <- crossprod(S)
  for (l in 1:L) { G <- crossprod(S[(l + 1):n, , drop = FALSE], S[1:(n - l), , drop = FALSE]); meat <- meat + (1 - l / (L + 1)) * (G + t(G)) }
  sqrt(diag(bread %*% meat %*% bread)) }
ff <- setDT(arrow::read_parquet(FF_FILE)); ff[, dt := as.Date(date)]
ff[, yq := as.integer(format(dt, "%Y")) * 4L + (as.integer(format(dt, "%m")) - 1L) %/% 3L]
ff <- ff[, lapply(.SD, function(x) prod(1 + x) - 1), by = yq, .SDcols = c("mktrf","smb","hml","umd")]; ff[, yq := yq - 1L]
sq <- read_panel("stock_qret", c("permno","yq","qret","logme"))
brd <- iad_read("held_breadth"); off <- iad_read("offsetting_with_controls_exits")

h <- iad_read("eligible_spreads_A"); setnames(h, setdiff(names(h), c("permno","yq")), paste0("H_", setdiff(names(h), c("permno","yq"))))
base <- iad_read("table_common_sample_A")
d <- Reduce(function(x, y) merge(x, y, by = c("permno","yq")), list(base, h, b)); d <- d[B_N >= 3]
stopifnot(all(d$H_N == d$n_mgr), max(abs(d$H_sd - d$first_ret_disp)) < 1e-7, max(abs(d$H_sd1 - d$first_ret_disp_y1)) < 1e-7)
say("stock-quarters with both populations: %s", big(nrow(d)))
cellrows <- function(label, o1, o2, d_t = 1) c(paste0("\\quad ", label, " & ", pcell(o1$b, o1$p), " & ", pcell(o2$b, o2$p), EOL),
                                           paste0(" & ", t_cell(o1$t, d_t), " & ", t_cell(o2$t, d_t), EOL))
regpair <- function(dd, y, hv, bv, controls = "", row = "", ystd = FALSE) {
  vars <- c(y, hv, bv, if (nchar(controls)) strsplit(controls, " + ", fixed = TRUE)[[1]] else character())
  dd <- copy(dd[Reduce(`&`, lapply(dd[, ..vars], is.finite))]); for (v in c(hv, bv, if (ystd) y)) dd[, (paste0("z_", v)) := zs(get(v)), by = yq]
  yn <- if (ystd) paste0("z_", y) else y
  good <- dd[, .(ok = all(is.finite(get(yn)) & is.finite(get(paste0("z_", hv))) & is.finite(get(paste0("z_", bv))))), by = yq][ok == TRUE, yq]; dd <- dd[yq %in% good]
  ctrl <- if (nchar(controls)) paste0(" + ", controls) else ""
  out <- lapply(c(hv, bv), function(v) dext(dfit(yn, paste0("z_", v, ctrl), dd), paste0("z_", v)))
  say("%-48s eligible %.4f (t %.1f) | all experienced %.4f (t %.1f) | N %s", row, out[[1]]$b, out[[1]]$t, out[[2]]$b, out[[2]]$t, big(out[[1]]$N))
  cellrows(row, out[[1]], out[[2]]) }
rows <- c(regpair(d, "belief_disp", "H_sd", "B_sd", row = "Belief dispersion (entry-year histories)", ystd = TRUE),
          regpair(d, "belief_disp", "H_sd1", "B_sd1", row = "Belief dispersion (first-full-year histories)", ystd = TRUE))
# alternative statistics: outcome fixed; log SD on the common positive-SD subset
anames <- c(sd = "Standard deviation", var = "Variance", mad = "Mean absolute deviation", iqr = "Interquartile range",
            gini = "Gini mean difference", entropy = "Differential entropy ($\\log\\hat\\sigma$)")
d[, `:=`(H_entropy = log(H_sd), B_entropy = log(B_sd))]
arows <- unlist(lapply(names(anames), function(v) regpair(d, "belief_disp", paste0("H_", v), paste0("B_", v), row = anames[[v]], ystd = TRUE)))
write_fragment("tab:disag_altmeasures", c("\\begin{tabular}{lcc}", "\\toprule",
  paste0(" & Eligible managers & All experienced managers", EOL), "\\midrule", arows, "\\bottomrule", "\\end{tabular}"), "ta27_disag_altmeasures.tex")
# market outcomes on the broad completed stock-quarter panel
panel <- iad_read("completed_stock_quarters_A"); dc <- merge(panel, b, by = c("permno","yq"))[B_N >= 3]
dc[, `:=`(H_sd = first_ret_disp, H_sd1 = first_ret_disp_y1, lrvol_fwd = log(pmin(pmax(rvol_fwd, .02), 3)), lrvol_trail = log(pmin(pmax(rvol_trail, .02), 3)),
          ltn = log(pmin(pmax(turnover, 1e-4), 200)), ldvol = log1p(qdvol))]
for (y in c("lrvol_fwd","ltn","ldvol")) {
  vars <- c(y, "H_sd", "B_sd", "logme", "n_mgr", "lrvol_trail"); ss <- dc[Reduce(`&`, lapply(dc[, ..vars], is.finite))]; ss[, z_n_mgr := zs(n_mgr), by = yq]
  rows <- c(rows, regpair(ss, y, "H_sd", "B_sd", "logme + z_n_mgr + lrvol_trail", row = c(lrvol_fwd = "Future realised volatility", ltn = "Turnover", ldvol = "Dollar volume")[[y]])) }
g <- merge(off[offset > 0], dc[, .(permno, yq, H_sd, B_sd, logme)], by = c("permno","yq"))
g <- g[is.finite(net) & is.finite(nmgr) & is.finite(logme) & is.finite(H_sd) & is.finite(B_sd)]
g[, `:=`(y_off = zs(log(offset)), z_net_trade = zs(log(pmax(abs(net), 1e-8))), z_n_mgr = zs(nmgr)), by = yq]
rows <- c(rows, regpair(g, "y_off", "H_sd", "B_sd", "z_net_trade + z_n_mgr + logme", row = "Offsetting trade churn"))
# declining-breadth pricing sort: common stocks across the four sorts
sortd <- merge(dc[, .(permno, yq, H_sd, H_sd1, B_sd, B_sd1)], brd[, .(permno, yq, lowbrd)], by = c("permno","yq"))
sortd <- merge(sortd, sq[, .(permno, yq = yq - 1L, qn = qret)], by = c("permno","yq"))
cols <- c("H_sd","H_sd1","B_sd","B_sd1","qn"); sortd <- sortd[lowbrd == TRUE & Reduce(`&`, lapply(sortd[, ..cols], is.finite))]; sortd <- sortd[, if (.N >= 10L) .SD, by = yq]
sr <- list()
for (v in c("H_sd","B_sd","H_sd1","B_sd1")) {
  ss <- copy(sortd); ss[, quint := as.integer(ceiling(frank(get(v), ties.method = "first") / .N * 5)), by = yq]
  ls <- ss[quint %in% c(1L, 5L), .(ret = mean(qn[quint == 5]) - mean(qn[quint == 1])), by = yq]; ls <- merge(ls, ff, by = "yq"); setorder(ls, yq)
  mod <- lm(ret ~ mktrf + smb + hml + umd, ls); se <- nwse(mod)[1]; bb <- coef(mod)[1]; tt <- bb / se; pv <- 2 * pt(-abs(tt), df = nrow(ls) - 5)
  sr[[v]] <- data.table(variable = v, b = as.numeric(bb * 400), t = as.numeric(tt), p = as.numeric(pv), N = nrow(ls)) }
sr <- rbindlist(sr); print(sr)
srow <- function(hv, bv, label) { x <- sr[variable == hv]; y <- sr[variable == bv]
  c(paste0("\\quad ", label, " & ", pcell(x$b, x$p, 1), " & ", pcell(y$b, y$p, 1), EOL), paste0(" & ", t_cell(x$t, 1), " & ", t_cell(y$t, 1), EOL)) }
write_fragment("tab:disag_broad", c("\\begin{tabular}{lcc}", "\\toprule",
  paste0(" & Eligible managers & All experienced managers", EOL), "\\midrule",
  paste0("\\multicolumn{3}{l}{\\textbf{Panel A: Loadings on first-impression dispersion (per SD)}}", EOL), rows,
  "\\midrule[\\heavyrulewidth]",
  paste0("\\multicolumn{3}{l}{\\textbf{Panel B: Declining-breadth pricing sort, four-factor alpha (\\%/yr)}}", EOL),
  srow("H_sd", "B_sd", "Completed entry-year histories"), srow("H_sd1", "B_sd1", "Completed first-full-year histories"),
  "\\bottomrule", "\\end{tabular}"), "ta26_disag_broad.tex")
