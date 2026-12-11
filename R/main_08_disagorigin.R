# =============================================================================
#  main_08_disagorigin.R -- Table tab:disagorigin and Figure f05_disagreement_origin.
#
#  Belief dispersion on first-impression dispersion across stock-quarters, on the
#  completed-history population (04_build_completed_panel.R): one common sample
#  requiring every dispersion used by the six-column design (belief,
#  idiosyncratic and factor components, entry-year and first-full-year history,
#  first-purchase earnings yield, analyst) and the absolute recent return, each
#  standardized within quarter; quarters whose standardized regressor is
#  degenerate are dropped. Columns: (1) history; (2) + earnings-yield dispersion;
#  (3) + analyst dispersion; (4) + |recent return|; (5) first-full-year history;
#  (6) history with stock and quarter fixed effects on the same observations.
#  Two-way (stock, quarter) clustering.
#
#  Output: output/tables/t05_disagreement_origin.tex, output/figures/f05_disagreement_origin.{pdf,png},
#          output/v5_main/disagorigin_{coefficients,figure_bins}.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
zs <- function(x) (x - mean(x)) / sd(x)

d <- as.data.table(arrow::read_parquet(file.path(DERIV_DIR, paste0("completed_stock_quarters", UNIV_SUFFIX, ".parquet"))))
needed <- c("belief_disp","disp_idio","disp_fac","first_ret_disp","first_ret_disp_y1","first_eps_disp","analyst_disp","recent_ret")
d <- d[Reduce(`&`, lapply(d[, ..needed], is.finite))]
zvars <- setdiff(needed, "recent_ret")
for (v in zvars) d[, (paste0("z_", v)) := zs(get(v)), by = yq]
d[, labs_recent := zs(abs(recent_ret)), by = yq]
good <- Reduce(`&`, lapply(d[, c(paste0("z_", zvars), "labs_recent"), with = FALSE], is.finite))
cat(sprintf("common sample: %s stock-quarters (dropped %s in degenerate quarters)\n", big(sum(good)), big(sum(!good))))
d <- d[good]
arrow::write_parquet(d, file.path(DERIV_DIR, paste0("disagorigin_common_sample", UNIV_SUFFIX, ".parquet")))

fit <- function(y, x, fe = "yq") {
  m <- feols(as.formula(paste(y, "~", x, "|", fe)), d, cluster = ~ permno + yq, fixef.tol = 1e-10)
  stopifnot(nobs(m) == nrow(d)); m }
ms <- list(fit("z_belief_disp", "z_first_ret_disp"),
           fit("z_belief_disp", "z_first_ret_disp + z_first_eps_disp"),
           fit("z_belief_disp", "z_first_ret_disp + z_first_eps_disp + z_analyst_disp"),
           fit("z_belief_disp", "z_first_ret_disp + labs_recent"),
           fit("z_belief_disp", "z_first_ret_disp_y1"),
           fit("z_belief_disp", "z_first_ret_disp", fe = "permno + yq"))
fwrite(rbindlist(lapply(seq_along(ms), function(k) {
  ct <- coeftable(ms[[k]]); data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4],
                                       N = nobs(ms[[k]]), wr2 = fitstat(ms[[k]], "wr2")$wr2) })),
       file.path(OUTD, "disagorigin_coefficients.csv"))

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
write_fragment("tab:disagorigin", lines, "t05_disagreement_origin.tex")

# ---- Figure: 25 equal-count bins of quarter-demeaned dispersions (zero history
# dispersion omitted from the plot only), OLS line through the origin ----------
bs <- copy(d[first_ret_disp > 0])
bs[, `:=`(x = z_first_ret_disp - mean(z_first_ret_disp), y = z_belief_disp - mean(z_belief_disp)), by = yq]
bs[, bin := cut(x, breaks = unique(quantile(x, seq(0, 1, length.out = 26))), include.lowest = TRUE, labels = FALSE)]
bins <- bs[, .(x = mean(x), y = mean(y), se = sd(y) / sqrt(.N), N = .N), by = bin]
bins[, `:=`(lo = y - 1.96 * se, hi = y + 1.96 * se)]
slope <- sum(bs$x * bs$y) / sum(bs$x^2)
setorder(bins, bin); fwrite(bins, file.path(OUTD, "disagorigin_figure_bins.csv"))
cat(sprintf("figure: %s plotted stock-quarters, slope %.6f, omitted zero-dispersion share %.4f\n",
            big(nrow(bs)), slope, 1 - nrow(bs) / nrow(d)))
p <- ggplot(bins, aes(x, y)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = .3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = .3) +
  geom_abline(intercept = 0, slope = slope, colour = "#A32638", linewidth = .65) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .035, linewidth = .35) + geom_point(size = 1.8) +
  labs(x = "First-impression dispersion (standard deviations)", y = "Belief dispersion (standard deviations)") +
  theme_classic(base_family = "serif", base_size = 12) +
  theme(axis.title = element_text(size = 11), plot.margin = margin(8, 8, 8, 8))
ggsave(file.path(FIG_DIR, "f05_disagreement_origin.pdf"), p, width = 6.6, height = 4.8, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "f05_disagreement_origin.png"), p, width = 6.6, height = 4.8, dpi = 200)
cat("-> f05_disagreement_origin.{pdf,png}\n")
