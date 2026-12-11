# =============================================================================
#  ia_B_init_signals.R -- Internet Appendix tab:init_signals: the first-impression
#  loading and analyst signals dated at the fund's first purchase.
#
#  The primacy sample of Table 4 (load_universe + primacy_sample: baseline universe,
#  held scale, belief date at least four quarters after the first purchase),
#  restricted to fund-stock-quarters whose purchase quarter carries all four IBES
#  signals (price-target-implied return, consensus recommendation, forward
#  earnings yield, EPS revision). Signals are standardized within the belief
#  quarter. Columns 1-5: perceived alpha on the Table 4 scale with stock x quarter
#  fixed effects (column 3 adds fund x quarter effects; 4 held, 5 zeros only).
#  Columns 6-7: the design of tab:external / tab:external_init on the same rows
#  (alpha standardized within fund-quarter, trailing return, fund x quarter
#  effects). Two-way (stock, quarter) clustering.
#  s6_referee_closers.R, part A.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
source("00_ia_b_primacy_helpers.R")
CL <- ~ permno + yq

r4 <- build_r4f()
ap <- load_universe(r4 = r4)
P  <- primacy_sample(ap); rm(ap); gc()
ib  <- read_panel("ibes_signals", c("permno","yq","PTIR","REC","FEPS","EPS_REV"))
ib0 <- ib[, .(permno, first_ever = yq, PTIR0 = PTIR, REC0 = REC, FEPS0 = FEPS, EPS_REV0 = EPS_REV)]
P[ib0, on = c("permno","first_ever"), `:=`(PTIR0 = i.PTIR0, REC0 = i.REC0, FEPS0 = i.FEPS0, EPS_REV0 = i.EPS_REV0)]
ok <- P[, is.finite(PTIR0) & is.finite(REC0) & is.finite(FEPS0) & is.finite(EPS_REV0)]
S  <- P[ok, .(fundno, yq, permno, held, alpha, z_alpha, zf, z_rec, first_ever, PTIR0, REC0, FEPS0, EPS_REV0)]
rm(P, ok); gc()
for (v in c("PTIR0","REC0","FEPS0","EPS_REV0")) S[, (paste0("z_", v)) := zscore(get(v)), by = yq]
S[, zfq := zscore(alpha), by = .(fundno, yq)]
cat(sprintf("rows with all four signals at purchase: %s (%s held, %s zeros); entries %d..%d, beliefs %d..%d; corr(zf, z_PTIR0) %.3f\n",
    big(nrow(S)), big(sum(S$held)), big(sum(!S$held)), min(S$first_ever) %/% 4, max(S$first_ever) %/% 4,
    min(S$yq) %/% 4, max(S$yq) %/% 4, S[, cor(zf, z_PTIR0)]))
INI <- "z_PTIR0 + z_REC0 + z_FEPS0 + z_EPS_REV0"
m <- list(
  feols(z_alpha ~ zf | permno^yq, S, cluster = CL),
  feols(as.formula(paste("z_alpha ~ zf +", INI, "| permno^yq")), S, cluster = CL),
  feols(as.formula(paste("z_alpha ~ zf +", INI, "| permno^yq + fundno^yq")), S, cluster = CL),
  feols(as.formula(paste("z_alpha ~ zf +", INI, "| permno^yq")), S[held == TRUE], cluster = CL),
  feols(as.formula(paste("z_alpha ~ zf +", INI, "| permno^yq")), S[held == FALSE], cluster = CL),
  feols(zfq ~ zf + z_rec | fundno^yq, S, cluster = CL),
  feols(as.formula(paste("zfq ~ zf + z_rec +", INI, "| fundno^yq")), S, cluster = CL))
sq_fe <- "\\tcell{Stock $\\times$\\\\quarter}"; fq_fe <- "\\tcell{Fund $\\times$\\\\quarter}"
write_fragment("tab:init_signals", c(
  "\\begin{tabular}{lccccccc}", "\\toprule",
  " & (1) & (2) & (3) & (4) & (5) & (6) & (7) \\\\",
  tex_row("Sample", c(rep("Held + zeros", 3), "Held", "Zeros only", rep("Held + zeros", 2))),
  "\\midrule",
  reg_rows(m, c("zf","z_PTIR0","z_REC0","z_FEPS0","z_EPS_REV0","z_rec"),
           c("First-impression return","Price-target return at purchase","Recommendation at purchase",
             "Forward E/P at purchase","EPS revision at purchase","Trailing return"), dt = 1),
  "\\midrule",
  tex_row("Fixed effects", c(sq_fe, sq_fe, "\\tcell{Stock $\\times$ quarter,\\\\fund $\\times$ quarter}", sq_fe, sq_fe, fq_fe, fq_fe)),
  tex_row("Observations", nobs_cells(m)),
  "\\bottomrule", "\\end{tabular}"), "ta_init_signals.tex")
