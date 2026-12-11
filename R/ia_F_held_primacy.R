# =============================================================================
#  ia_F_held_primacy.R -- INTERNET APPENDIX, positive positions (HELD):
#  tab:primacy_held and tab:recency_held.
#
#  tab:primacy_held: perceived alpha (winsorized at 0.5/99.5 percent and
#  standardized over the sample) on the within-quarter standardized first-
#  impression return, with the recent return, log size and log idiosyncratic
#  variance (absorbed) and stock x quarter FE; belief dates at least K quarters
#  after the fund's first purchase. (1) K = 4; (2) K = 8 (per-year rate);
#  (3) K = 4 on the Garleanu-Pedersen inertia-free belief (gp_alpha_panel).
#  tab:recency_held: quarter FE (or additive stock and quarter FE) with the
#  trailing, prior-year and two-year-prior returns, log size and log
#  idiosyncratic variance, plus the IBES signals in columns 3-4 (IBES sample).
#  Two-way (stock, quarter) clustering; stars from the clustered p-value.
#
#  Output: output/tables/ta_primacy_held.tex, ta_recency_held.tex
# =============================================================================
if (!exists("BUILD_DIR")) { Sys.setenv(MF_UNIVERSE = "HELD"); source("00_setup.R") }
if (UNIVERSE != "HELD") stop("ia_F_held_primacy.R runs under MF_UNIVERSE=HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
CL <- ~ permno + yq
r4 <- build_r4f()
sq <- read_panel("stock_qret", c("permno","yq","logme"))

## ---- tab:primacy_held ---------------------------------------------------------------
ap <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
ap <- merge(ap, sq, by = c("permno","yq"))
ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
ap[, first_ever := min_held(yq, held), by = .(fundno, permno)]
ap <- merge(ap, r4[, .(permno, first_ever = yq, first4 = r4f, first8 = r8f)], by = c("permno","first_ever"), all.x = TRUE)
ap <- merge(ap, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
ap <- ap[!is.na(first4) & !is.na(rec4)]
prep <- function(d) { std_alpha(d); d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  d[, z_first4 := zscore(first4), by = yq]; d[, z_first8 := zscore(first8), by = yq]; d[, z_rec := zscore(rec4), by = yq]; d }
ap4 <- prep(ap[yq >= first_ever + 4L])
ap8 <- prep(ap[!is.na(first8) & yq >= first_ever + 8L]); rm(ap); gc()
m1 <- feols(z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq, ap4, cluster = CL); rm(ap4); gc()
m2 <- feols(z_alpha ~ z_first8 + z_rec + logme + logivar | permno^yq, ap8, cluster = CL); rm(ap8); gc()
g <- read_panel("gp_alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings"))
g <- merge(g, sq, by = c("permno","yq"))
g <- g[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(logme) & !is.na(alpha) & !is.na(ivar)]
g <- add_first_impression(g, r4)
g <- g[!is.na(first4) & !is.na(rec4) & yq >= first_ever + 4L]
std_alpha(g); g[, z_first4 := zscore(first4), by = yq]; g[, z_rec := zscore(rec4), by = yq]
g[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
m3 <- feols(z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq, g, cluster = CL); rm(g); gc()
ms <- list(m1, m2, m3); vars <- c("z_first4", "z_first8", "z_first4")
res <- rbindlist(lapply(1:3, function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, b = ct[vars[k], 1], se = ct[vars[k], 2], t = ct[vars[k], 3], p = ct[vars[k], 4], N = nobs(ms[[k]])) }))
fwrite(res, file.path(IAE_OUT, "primacy_held_coefficients.csv")); print(res)
sxq <- "Stock $\\times$ quarter"
lines <- c("\\begin{tabular}{lccc}", "\\toprule", num_head(3),
  trow("Window", c("4 quarters", "8 quarters", "4 quarters")),
  trow("Sample", c("Held", "Held", "Held")),
  trow("Belief", c("Static", "Static", "Inertia-free (GP)")), "\\midrule",
  trow("First-impression return", paste0(fmt_num(res$b, 3), star_p(res$p))), trow("", t_cell(res$t)),
  "\\midrule", trow("Fixed effects", rep(sxq, 3)), trow("Observations", big(res$N)),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:primacy_held", lines, "ta_primacy_held.tex")
rm(ms, m1, m2, m3); gc()

## ---- tab:recency_held ---------------------------------------------------------------
apr <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
ib  <- read_panel("ibes_signals", c("permno","yq","PTIR","REC","FEPS","EPS_REV"))
apr <- merge(apr, sq, by = c("permno","yq"))
apr <- apr[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
apr[, first_ever := min_held(yq, held), by = .(fundno, permno)]
apr <- merge(apr, r4[, .(permno, first_ever = yq, first4 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
apr <- merge(apr, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
rb  <- r4[, .(permno, yq, rb = r4b)]
apr <- merge(apr, rb[, .(permno, yq = yq + 4L, mom4 = rb)], by = c("permno","yq"), all.x = TRUE)
apr <- merge(apr, rb[, .(permno, yq = yq + 8L, mom8 = rb)], by = c("permno","yq"), all.x = TRUE)
apr <- merge(apr, ib, by = c("permno","yq"), all.x = TRUE)
apr <- apr[!is.na(first4) & !is.na(rec4) & !is.na(mom4) & !is.na(mom8)]
rm(r4, rb, ib, sq); gc()
std_alpha(apr)
apr[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
for (v in c("first4","rec4","mom4","mom8","PTIR","REC","FEPS","EPS_REV")) apr[, (paste0("z_", v)) := zscore(get(v)), by = yq]
price_ctrl <- "z_mom4 + z_mom8 + logme + logivar"
ibes_ctrl  <- paste(price_ctrl, "+ z_PTIR + z_REC + z_FEPS + z_EPS_REV")
ff  <- function(rhs, fe, d) feols(as.formula(sprintf("z_alpha ~ z_first4 + z_rec4 + %s | %s", rhs, fe)), d, cluster = CL)
ibe <- apr[complete.cases(apr[, .(z_PTIR, z_REC, z_FEPS, z_EPS_REV)])]
M <- list(ff(price_ctrl, "yq", apr), ff(price_ctrl, "permno + yq", apr), ff(ibes_ctrl, "yq", ibe), ff(ibes_ctrl, "permno + yq", ibe))
fwrite(rbindlist(lapply(1:4, function(k) { ct <- coeftable(M[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(M[[k]])) })),
  file.path(IAE_OUT, "recency_held_coefficients.csv"))
labs <- c(z_first4 = "First-impression return", z_rec4 = "Trailing return", z_mom4 = "Prior-year return",
          z_mom8 = "Two-year-prior return", z_PTIR = "Price-target-implied return", z_REC = "Recommendation",
          z_FEPS = "Forward E/P", z_EPS_REV = "EPS revision", logme = "Log size", logivar = "Log idiosyncratic variance")
lines <- c("\\begin{tabular}{lcccc}", "\\toprule", num_head(4), "\\midrule",
  unlist(lapply(names(labs), function(v) coef_rows(labs[[v]], M, v))), "\\midrule",
  trow("Fixed effects", c("Quarter", "Stock, quarter", "Quarter", "Stock, quarter")),
  trow("Analyst controls", c("No", "No", "Yes", "Yes")), nobs_row(M),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:recency_held", lines, "ta_recency_held.tex")
