# =============================================================================
#  ia_B_external_initiation.R -- Appendix (tab:external_init): the first-impression
#  loading and analyst signals measured contemporaneously and at initiation.
#
#  Companion to ia_B_external.R. The same four IBES signals are also dated at the
#  fund's first quarter holding the stock. Perceived alpha is standardized within
#  fund-quarter; fund x quarter fixed effects; the common sample requires signals
#  at both dates and a belief date at least eight quarters after the first
#  purchase, which is dated before the IBES coverage requirement. Baseline
#  universe (held positions plus eligible zeros).
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
source("00_ia_b_primacy_helpers.R")

ap <- read_panel("alpha_panel",  c("fundno","yq","permno","alpha","n_holdings","held"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
ib <- read_panel("ibes_signals", c("permno","yq","PTIR","REC","FEPS","EPS_REV"))
d <- merge(ap, sq, by = c("permno","yq")); rm(ap); gc()
d <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(qret) & !is.na(logme) & !is.na(alpha)]
r4 <- build_r4f()
d <- add_first_impression(d, r4)
d <- d[yq >= first_ever + 8L & !is.na(first4) & !is.na(rec4)]
d <- merge(d, ib, by = c("permno","yq"))
ib0 <- ib[, .(permno, first_ever = yq, PTIR0 = PTIR, REC0 = REC, FEPS0 = FEPS, EPS_REV0 = EPS_REV)]
d   <- merge(d, ib0, by = c("permno","first_ever"), all.x = TRUE)
qs <- quantile(d$alpha, c(.005, .995), na.rm = TRUE); d[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
d[, z_alpha  := zscore(alpha), by = .(fundno, yq)]
d[, z_first4 := zscore(first4), by = yq]; d[, z_rec := zscore(rec4), by = yq]
for (v in c("PTIR","REC","FEPS","EPS_REV"))     d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
for (v in c("PTIR0","REC0","FEPS0","EPS_REV0")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
CON <- c("z_PTIR","z_REC","z_FEPS","z_EPS_REV"); INI <- c("z_PTIR0","z_REC0","z_FEPS0","z_EPS_REV0")
d <- d[complete.cases(d[, c("z_alpha","z_first4","z_rec", CON, INI), with = FALSE])]
cat(sprintf("common analyst-covered sample: N = %s (%d..%d); corr(first impression, initiation price target) %.3f\n",
            big(nrow(d)), d[, min(yq)] %/% 4, d[, max(yq)] %/% 4, d[, cor(z_first4, z_PTIR0)]))

f <- function(rhs) feols(as.formula(paste("z_alpha ~ z_first4 + z_rec", rhs, "| fundno^yq")), d, cluster = ~ permno + yq)
m <- list(f(""), f(paste("+", paste(CON, collapse = " + "))), f(paste("+", paste(INI, collapse = " + "))),
          f(paste("+", paste(c(CON, INI), collapse = " + "))))
lab <- c("Price-target-implied return", "Recommendation", "Forward E/P", "EPS revision")
write_fragment("tab:external_init", c(
  "\\begin{tabular}{lcccc}", "\\toprule", " & (1) & (2) & (3) & (4) \\\\", "\\midrule",
  reg_rows(m, c("z_first4","z_rec", CON, INI),
           c("First-impression return", "Trailing return", paste(lab, "(current)"), paste(lab, "(initiation)"))),
  "\\midrule",
  tex_row("Fixed effects", rep("Fund $\\times$ quarter", 4)),
  tex_row("Observations", nobs_cells(m)),
  "\\bottomrule", "\\end{tabular}"), "ta4b_external_initiation.tex")
