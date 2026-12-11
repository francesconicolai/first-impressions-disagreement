# =============================================================================
#  ia_B_recency.R -- INTERNET APPENDIX tab:recency: perceived alpha and the
#  recent return, identified once the stock-by-quarter effect is replaced by
#  quarter (or additive stock and quarter) effects and stock-time controls.
#
#  belief on the held scale, all belief dates with a defined first-impression,
#  trailing, prior-year and two-year-prior return; IBES controls in columns 3-4).
#  Renders the manuscript layout ("Stock, quarter" fixed-effect cells).
#  old layout.
#
#  Output: output/tables/t02_recency.tex  (tab:recency)
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_b_helpers.R")
setDTthreads(2)

r4  <- build_r4f()
apr <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
sqr <- read_panel("stock_qret",  c("permno","yq","logme"))
ib  <- read_panel("ibes_signals", c("permno","yq","PTIR","REC","FEPS","EPS_REV"))
apr <- merge(apr, sqr, by = c("permno","yq"))
apr <- apr[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
apr[, first_ever := min_held(yq, held), by = .(fundno, permno)]
apr <- merge(apr, r4[, .(permno, first_ever = yq, first4 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
apr <- merge(apr, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
rb  <- r4[, .(permno, yq, rb = r4b)]
apr <- merge(apr, rb[, .(permno, yq = yq + 4L, mom4 = rb)], by = c("permno","yq"), all.x = TRUE)
apr <- merge(apr, rb[, .(permno, yq = yq + 8L, mom8 = rb)], by = c("permno","yq"), all.x = TRUE)
apr <- merge(apr, ib, by = c("permno","yq"), all.x = TRUE)
apr <- apr[!is.na(first4) & !is.na(rec4) & !is.na(mom4) & !is.na(mom8)]
rm(r4, rb, sqr, ib); gc(verbose = FALSE)

std_alpha(apr)
apr[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
for (v in c("first4","rec4","mom4","mom8","PTIR","REC","FEPS","EPS_REV"))
  apr[, (paste0("z_", v)) := zscore(get(v)), by = yq]

price_ctrl <- "z_mom4 + z_mom8 + logme + logivar"
ibes_ctrl  <- paste(price_ctrl, "+ z_PTIR + z_REC + z_FEPS + z_EPS_REV")
ff <- function(rhs, fe, d) feols(as.formula(sprintf("z_alpha ~ z_first4 + z_rec4 + %s | %s", rhs, fe)),
                                 d, cluster = ~ permno + yq)
ibe <- apr[complete.cases(apr[, .(z_PTIR, z_REC, z_FEPS, z_EPS_REV)])]
M <- list(ff(price_ctrl, "yq", apr), ff(price_ctrl, "permno + yq", apr),
          ff(ibes_ctrl, "yq", ibe),  ff(ibes_ctrl, "permno + yq", ibe))

labs <- c(z_first4 = "First-impression return", z_rec4 = "Trailing return",
          z_mom4 = "Prior-year return", z_mom8 = "Two-year-prior return",
          z_PTIR = "Price-target-implied return", z_REC = "Recommendation",
          z_FEPS = "Forward E/P", z_EPS_REV = "EPS revision",
          logme = "Log size", logivar = "Log idiosyncratic variance")
lines <- c("\\begin{tabular}{lcccc}", "\\toprule",
  " & (1) & (2) & (3) & (4) \\\\", "\\midrule",
  reg_rows(M, labs), "\\midrule",
  "Fixed effects & Quarter & Stock, quarter & Quarter & Stock, quarter \\\\",
  "Analyst controls & No & No & Yes & Yes \\\\",
  row_of("Observations", sapply(M, function(m) big(nobs(m)))),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:recency", lines, "t02_recency.tex")
