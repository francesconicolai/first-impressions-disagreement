# =============================================================================
#  ia_B_decile_profile.R -- Internet Appendix fig:deciles
#  (figures/fa_decile_profile.pdf): perceived alpha across within-quarter deciles
#  of the first-impression return, relative to the fifth decile.
#
#  The battery sample of load_universe + primacy_sample (Table 4 scale; +1,478
#  rows over Table 4), stock x quarter fixed effects, two-way (stock, quarter)
#  clustering; four profiles: the baseline universe, positive positions, zero-
#  weight rows, and the baseline universe with stock x quarter and fund x quarter
#  fixed effects.
#  scripts/s2_level_v4.R (decile profile), s2b_symmetry_inception_followup.R
#  (held, zeros, two-way) and writes the decile-profile figure.
#  Deciles rank the first-impression return within quarter; funds that share a
#  stock and a first-purchase quarter share the return, and those ties are broken
#  at random (frank(ties.method = "random")). The original runs were unseeded;
#  this script fixes the seed, so its profile reproduces the paper's figure up to
#  that tie-breaking.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
stopifnot(UNIVERSE == "A")
set.seed(20260922)
CL <- ~ permno + yq

ap <- load_universe(r4 = build_r4f()); P <- primacy_sample(ap); rm(ap); gc()
P[, fdec := as.integer(ceiling(10 * frank(first4, ties.method = "random") / .N)), by = yq]
dtab <- function(m, lab) {
  d <- as.data.table(coeftable(m), keep.rownames = "term"); setnames(d, c("term","b","se","t","p"))
  d[, decile := as.integer(sub("fdec::", "", term))]
  d <- rbind(d, data.table(term = "ref", b = 0, se = 0, t = NA_real_, p = NA_real_, decile = 5L))[order(decile)]
  d[, `:=`(sample = lab, N = m$nobs)]; d }
D <- rbindlist(list(
  dtab(feols(z_alpha ~ i(fdec, ref = 5) | permno^yq, P, cluster = CL), "Held + zeros"),
  dtab(feols(z_alpha ~ i(fdec, ref = 5) | permno^yq, P[held == TRUE], cluster = CL), "Held positions"),
  dtab(feols(z_alpha ~ i(fdec, ref = 5) | permno^yq, P[held == FALSE], cluster = CL), "Zero positions"),
  dtab(feols(z_alpha ~ i(fdec, ref = 5) | permno^yq + fundno^yq, P, cluster = CL), "Held + zeros, stock and fund by quarter FE")))
rm(P); gc()
D[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
fwrite(D, file.path(FIG_DIR, "fa_decile_profile.csv"))
for (s in unique(D$sample)) cat(sprintf("%s (N %s): %s\n", s, big(D[sample == s, N[1]]),
  paste(sprintf("D%d %+.4f", D[sample == s, decile], D[sample == s, b]), collapse = " ")))
D[, sample := factor(sample, levels = c("Held + zeros", "Held positions", "Zero positions", "Held + zeros, stock and fund by quarter FE"))]
pg <- ggplot(D, aes(decile, b, colour = sample, fill = sample)) + ref_line() +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = CI_ALPHA, colour = NA) +
  geom_line(linewidth = LW_SERIES) + geom_point(size = PT_SERIES) +
  scale_colour_manual(values = SERIES_COLS[1:4]) + scale_fill_manual(values = SERIES_COLS[1:4]) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Decile of the first-impression return (within quarter)", y = "Perceived alpha relative to decile 5 (SD)") +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))
save_fig(pg, "fa_decile_profile", w = 7, h = 4.6)
cat("-> fa_decile_profile.{pdf,png}\n")
