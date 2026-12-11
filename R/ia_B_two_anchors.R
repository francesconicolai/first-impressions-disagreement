# =============================================================================
#  ia_B_two_anchors.R -- Appendix (tab:two_anchors): two primacy anchors within a
#  fund.
#
#  The design of Table 4 (tab:primacy), column 1: the static belief winsorized and
#  standardized on positive positions (load_universe), the baseline universe with
#  eligible zeros, belief dates at least four quarters after the fund's first-ever
#  purchase, stock x quarter fixed effects, two-way (stock, quarter) clustering.
#  Two anchors enter jointly: the first-impression return (four quarters from the
#  fund's first-ever purchase) and the entry return of the current holding spell
#  (held rows) or of the fund's most recent spell in the stock (zero rows), the
#  four-quarter return from the spell's first quarter, complete before the belief
#  date. Only positions whose spell began after the first-ever purchase are used:
#  (1) all such repurchased positions; (2) spells that began at least four
#  quarters after the first purchase, so the two windows do not overlap.
#  version used the held-only inertia-free panel).
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
source("00_ia_b_primacy_helpers.R")

r4 <- build_r4f()
ap <- load_universe(r4 = r4)
P  <- primacy_sample(ap); rm(ap); gc()
hp <- read_panel("holdings_panel", c("fundno","permno","yq","spell_id","spell_start_yq"))
hp[, fundno := as.integer(fundno)]
sp <- unique(hp[, .(fundno, permno, s_start = spell_start_yq)]); rm(hp); gc()
setkey(sp, fundno, permno, s_start)
P[, fundno := as.integer(fundno)]
# the latest spell start on or before the belief quarter: the current spell of a
# held row, the most recent spell of a zero row
j <- sp[P[, .(fundno, permno, s_start = yq)], on = .(fundno, permno, s_start), roll = Inf, x.s_start]
P[, spell_start := j]; rm(j)
P <- merge(P, r4[, .(permno, spell_start = yq, spell4 = r4f)], by = c("permno","spell_start"), all.x = TRUE)
R <- P[is.finite(spell_start) & spell_start > first_ever & yq >= spell_start + 4L & is.finite(spell4)]
rm(P); gc()
R[, z_sp := zscore(spell4), by = yq]
m <- list(feols(z_alpha ~ zf + z_sp | permno^yq, R, cluster = ~ permno + yq),
          feols(z_alpha ~ zf + z_sp | permno^yq, R[spell_start >= first_ever + 4L], cluster = ~ permno + yq))
for (k in 1:2) cat(sprintf("col %d: first impression %.4f (t %.2f) | spell entry %.4f (t %.2f) | N %s\n", k,
  coef(m[[k]])["zf"], tval(m[[k]], "zf"), coef(m[[k]])["z_sp"], tval(m[[k]], "z_sp"), big(m[[k]]$nobs)))
write_fragment("tab:two_anchors", c(
  "\\begin{tabular}{lcc}", "\\toprule",
  "& (1) & (2) \\\\", "& Repurchased positions & Non-overlapping windows \\\\", "\\midrule",
  reg_rows(m, c("zf","z_sp"), c("First-impression return","Current-spell entry return")),
  "\\midrule",
  tex_row("Fixed effects", rep("Stock $\\times$ quarter", 2)),
  tex_row("Observations", nobs_cells(m)),
  "\\bottomrule", "\\end{tabular}"), "ta7_two_anchors.tex")
