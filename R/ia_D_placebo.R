# =============================================================================
#  ia_D_placebo.R -- INTERNET APPENDIX tab:placebo: permutation test of the
#  origin-of-disagreement relation on the origin common sample (285,132
#  stock-quarters, universe A).
#
#  NPERM (default 10,000) independent uniform shuffles of the completed
#  entry-year histories within quarter and manager-count strata (bins 3-4, 5-6,
#  7-9, 10-14, 15-24, 25-49, 50+), beliefs and cell membership fixed; MT19937-64
#  with seed 1 (ia_D_disag.cpp); the quarter-FE loading is computed from
#  sufficient statistics and checked against fixest on three draws.
#  Output: output/tables/ta10_placebo.tex. Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R"); iad_cpp()
NPERM <- as.integer(Sys.getenv("NPERM", "10000"))   # one sequential stream: the first 1,000 draws are the earlier 1,000-draw run

d <- iad_read("table_common_sample_A"); setorder(d, permno, yq)
d[, `:=`(cid = .I - 1L, qid = match(yq, sort(unique(yq))) - 1L)]
m <- iad_read("completed_managers_A", c("manager","permno","yq","r0"))
m <- merge(m, d[, .(permno, yq, cid)], by = c("permno","yq")); m[, n := .N, by = cid]
m[, bin := as.integer(cut(n, c(2, 4, 6, 9, 14, 24, 49, Inf), labels = FALSE))]
stopifnot(!anyNA(m$bin)); setorder(m, yq, bin, permno, manager)
sizes <- m[, .N, by = .(yq, bin)]$N; starts <- as.integer(c(0, cumsum(sizes)))
nc <- m[, .(n = .N, true_sd = sd(r0)), by = cid][order(cid)]
stopifnot(max(abs(nc$true_sd - d$first_ret_disp)) < 1e-12)
d[, `:=`(y = zs(belief_disp), x = zs(first_ret_disp)), by = yq]
actual <- dext(dfit("y", "x", d), "x")
ans <- iad_permute_dispersion(m$r0, as.integer(m$cid), starts, as.integer(nc$n), as.integer(d$qid), d$y, NPERM, 1L)
for (k in 1:3) { d[, raw_x := ans$validation_dispersion[, k]]; d[, xperm := zs(raw_x), by = yq]
  stopifnot(abs(coef(dfit("y", "xperm", d))[["xperm"]] - ans$coefficients[k]) < 1e-10) }
pc <- ans$coefficients; exceed <- sum(pc >= actual$b); pval <- (1 + exceed) / (NPERM + 1)
say("actual %.4f (t %.2f, N %s) | placebo mean %.4f, max %.4f, %d draws at or above, p %.4f",
    actual$b, actual$t, big(nrow(d)), mean(pc), max(pc), exceed, pval)
write_fragment("tab:placebo", c(
  "\\begin{tabular}{lc}", "\\toprule",
  paste0("Actual (true stock-manager pairing) & ", pcell(actual$b, actual$p), EOL),
  paste0(" & ", t_cell(actual$t), EOL), "\\addlinespace",
  paste0(sprintf("Placebo loading, mean over %s permutations & ", big(NPERM)), fmt_num(mean(pc)), EOL),
  paste0(sprintf("Placebo loading, maximum over %s permutations & ", big(NPERM)), fmt_num(max(pc)), EOL),
  paste0("Permutations with loading $\\geq$ actual & ", exceed, " / ", big(NPERM), EOL),
  paste0("Permutation $p$-value & ", if (pval < .001) "$<0.001$" else sprintf("%.3f", pval), EOL),
  "\\midrule",
  paste0("Dependent variable & Belief dispersion", EOL), paste0("Fixed effects & Quarter", EOL),
  paste0("Observations & ", big(nrow(d)), EOL), "\\bottomrule", "\\end{tabular}"), "ta10_placebo.tex")
