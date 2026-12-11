# =============================================================================
#  ia_F_held_origin.R -- INTERNET APPENDIX, positive positions (HELD):
#  tab:disagorigin_held, tab:originvar_held, figure held_f05_disagreement_origin.
#
#  Positive-position twin of tab:disagorigin / tab:originvar. Belief dispersion on
#  first-impression dispersion across stock-quarters with at least three solo
#  managers whose entry-year and first-full-year windows are complete
#  (04_build_completed_panel.R run under MF_UNIVERSE=HELD). One common sample
#  components, entry-year and first-full-year history, first-purchase earnings
#  yield, analyst) and the absolute recent return, each standardized within
#  quarter. Columns: (1) history; (2) + earnings-yield dispersion; (3) + analyst
#  dispersion; (4) + |recent return|; (5) first-full-year history; (6) history
#  with stock and quarter fixed effects on the common sample with finite size,
#  build_held_origin_robust.R). tab:originvar_held: univariate, incremental and
#  Shapley within-quarter R^2 of the three sources on the same sample.
#  Two-way (stock, quarter) clustering; stars from the clustered p-value.
#
#  Run: Rscript -e 'Sys.setenv(MF_UNIVERSE="HELD"); source("00_setup.R"); source("ia_F_held_origin.R")'
#  Needs: 04_build_completed_panel.R under HELD.
#  Output: output/tables/ta_disagorigin_held.tex, ta_originvar_held.tex,
#          output/figures/held_f05_disagreement_origin.{pdf,png}
# =============================================================================
if (!exists("BUILD_DIR")) { Sys.setenv(MF_UNIVERSE = "HELD"); source("00_setup.R") }
if (UNIVERSE != "HELD") stop("ia_F_held_origin.R runs under MF_UNIVERSE=HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
zs <- function(x) (x - mean(x)) / sd(x)

d <- read_csq()
needed <- c("belief_disp","disp_idio","disp_fac","first_ret_disp","first_ret_disp_y1","first_eps_disp","analyst_disp","recent_ret")
d <- d[Reduce(`&`, lapply(d[, ..needed], is.finite))]
zvars <- setdiff(needed, "recent_ret")
for (v in zvars) d[, (paste0("z_", v)) := zs(get(v)), by = yq]
d[, labs_recent := zs(abs(recent_ret)), by = yq]
good <- Reduce(`&`, lapply(d[, c(paste0("z_", zvars), "labs_recent"), with = FALSE], is.finite))
cat(sprintf("HELD common sample: %s stock-quarters (dropped %s in degenerate quarters)\n", big(sum(good)), big(sum(!good))))
d <- d[good]

fit <- function(y, x, fe = "yq", data = d) {
  m <- feols(as.formula(paste(y, "~", x, "|", fe)), data, cluster = ~ permno + yq, fixef.tol = 1e-10)
  stopifnot(nobs(m) == nrow(data)); m }
# common sample restricted to finite size, trailing volatility, market beta and
# idiosyncratic variance (22 stock-quarters lack trailing volatility), dispersions
# re-standardized within quarter on that sample
fb <- read_panel("factor_betas", c("permno","yq","b_mktrf","ivar"))
d6 <- merge(d, fb, by = c("permno","yq"), all.x = TRUE)
d6 <- d6[is.finite(logme) & is.finite(rvol_trail) & is.finite(b_mktrf) & is.finite(ivar)]
for (v in c("belief_disp","first_ret_disp")) d6[, (paste0("z_", v)) := zs(get(v)), by = yq]
cat(sprintf("column 6 sample: %s stock-quarters\n", big(nrow(d6))))
ms <- list(fit("z_belief_disp", "z_first_ret_disp"),
           fit("z_belief_disp", "z_first_ret_disp + z_first_eps_disp"),
           fit("z_belief_disp", "z_first_ret_disp + z_first_eps_disp + z_analyst_disp"),
           fit("z_belief_disp", "z_first_ret_disp + labs_recent"),
           fit("z_belief_disp", "z_first_ret_disp_y1"),
           fit("z_belief_disp", "z_first_ret_disp", fe = "permno + yq", data = d6))
fwrite(rbindlist(lapply(seq_along(ms), function(k) {
  ct <- coeftable(ms[[k]]); data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4],
                                       N = nobs(ms[[k]]), wr2 = fitstat(ms[[k]], "wr2")$wr2) })),
       file.path(IAE_OUT, "disagorigin_held_coefficients.csv"))
lines <- c("\\begin{tabular}{lcccccc}", "\\toprule", num_head(6), "\\midrule",
  coef_rows("First-impression dispersion", ms, "z_first_ret_disp"),
  coef_rows("First-full-year dispersion", ms, "z_first_ret_disp_y1"),
  coef_rows("First-purchase earnings-yield dispersion", ms, "z_first_eps_disp"),
  coef_rows("Analyst-forecast dispersion", ms, "z_analyst_disp"),
  coef_rows("$|$Recent return$|$", ms, "labs_recent"),
  "\\midrule",
  trow("Fixed effects", c(rep("Quarter", 5), "Stock, quarter")),
  wr2_row(ms), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:disagorigin_held", lines, "ta_disagorigin_held.tex")

## ---- tab:originvar_held: univariate / incremental / Shapley within R^2 ----------------
SRC <- c(F = "z_first_ret_disp", E = "z_first_eps_disp", A = "z_analyst_disp")
key <- function(s) if (!length(s)) "0" else paste(sort(s), collapse = "")
combos <- unlist(lapply(0:3, function(k) combn(names(SRC), k, simplify = FALSE)), recursive = FALSE)
R <- setNames(lapply(combos, function(s) if (!length(s)) 0 else fitstat(fit("z_belief_disp", paste(SRC[s], collapse = "+")), "wr2")$wr2),
              vapply(combos, key, ""))
full <- R[["AEF"]]
imp <- rbindlist(lapply(names(SRC), function(i) { others <- setdiff(names(SRC), i); sh <- 0
  for (k in 0:2) for (S in combn(others, k, simplify = FALSE)) sh <- sh + factorial(k) * factorial(2 - k) / 6 * (R[[key(c(S, i))]] - R[[key(S)]])
  data.table(source = i, standalone = R[[i]], incremental = full - R[[key(others)]], shapley = sh, share = sh / full) }))
stopifnot(abs(sum(imp$shapley) - full) < 1e-10)
print(imp)
fwrite(imp, file.path(IAE_OUT, "originvar_held.csv"))
lab <- c(F = "First-impression dispersion", E = "First-purchase earnings-yield dispersion", A = "Analyst-forecast dispersion")
rows <- sapply(seq_len(nrow(imp)), function(j) { r <- imp[j]
  paste0(lab[[r$source]], " & ", paste(fmt_num(c(r$standalone, r$incremental, r$shapley)), collapse = " & "),
         " & ", fmt_num(100 * r$share, 1), "\\%", EOL) })
write_iae("tab:originvar_held", c("\\begin{tabular}{lcccc}", "\\toprule",
  paste0(" & Univariate & Incremental & Shapley & Share of explained", EOL),
  paste0(" & within $R^2$ & within $R^2$ & within $R^2$ & variation", EOL), "\\midrule", rows, "\\midrule",
  paste0("Full model & \\multicolumn{3}{c}{", fmt_num(full), "} & 100.0\\%", EOL),
  paste0("Observations & \\multicolumn{4}{c}{", big(nrow(d)), "}", EOL), "\\bottomrule", "\\end{tabular}"),
  "ta_originvar_held.tex")

## ---- positive-position magnitude quoted in tab:main_universe_comparison ---------------
## annualized raw belief SD (gamma = 1, monthly x 12, bp) on standardized first-impression
## dispersion, quarter FE (the tab:magnitudes "Origin of disagreement" column 2 design)
d[, raw_sd_annual_bp := 1e4 * ALPHA_ANN * raw_sd]
mm <- fit("raw_sd_annual_bp", "z_first_ret_disp")
fwrite(data.table(term = "z_first_ret_disp", b = coef(mm)[["z_first_ret_disp"]], t = tval(mm, "z_first_ret_disp"),
                  p = coeftable(mm)["z_first_ret_disp", 4], N = nobs(mm)), file.path(IAE_OUT, "magnitude_origin_held.csv"))
cat(sprintf("HELD origin magnitude: %.2f bp per SD (t %.2f)\n", coef(mm)[1], tval(mm, "z_first_ret_disp")))

## ---- Figure: 25 equal-count bins of quarter-demeaned dispersions (zero history
## dispersion omitted from the plot only), OLS line through the origin ------------------
bs <- copy(d[first_ret_disp > 0])
bs[, `:=`(x = z_first_ret_disp - mean(z_first_ret_disp), y = z_belief_disp - mean(z_belief_disp)), by = yq]
bs[, bin := cut(x, breaks = unique(quantile(x, seq(0, 1, length.out = 26))), include.lowest = TRUE, labels = FALSE)]
bins <- bs[, .(x = mean(x), y = mean(y), se = sd(y) / sqrt(.N), N = .N), by = bin]
bins[, `:=`(lo = y - 1.96 * se, hi = y + 1.96 * se)]
slope <- sum(bs$x * bs$y) / sum(bs$x^2)
setorder(bins, bin); fwrite(bins, file.path(IAE_OUT, "held_f05_bins.csv"))
cat(sprintf("figure: %s plotted stock-quarters, slope %.6f\n", big(nrow(bs)), slope))
p <- ggplot(bins, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = .3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = .3) +
  geom_abline(intercept = 0, slope = slope, colour = "#A32638", linewidth = .65) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .035, linewidth = .35) + geom_point(size = 1.8) +
  labs(x = "First-impression dispersion (standard deviations)", y = "Belief dispersion (standard deviations)") +
  theme_classic(base_family = "serif", base_size = 12) +
  theme(axis.title = element_text(size = 11), plot.margin = margin(8, 8, 8, 8))
ggsave(file.path(IAE_FIG_DIR, "held_f05_disagreement_origin.pdf"), p, width = 6.6, height = 4.8, device = cairo_pdf)
ggsave(file.path(IAE_FIG_DIR, "held_f05_disagreement_origin.png"), p, width = 6.6, height = 4.8, dpi = 200)
cat("-> held_f05_disagreement_origin.{pdf,png}\n")
