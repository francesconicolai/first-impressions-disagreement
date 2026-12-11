# =============================================================================
#  main_05_carried.R -- Table tab:carried: the manager-carried first impression
#  (Option A universe: positive and eligible zero positions).
#
#  Carried sample (extended to eligible zero rows): solo
#  manager, career-first purchase of the stock made while running an earlier
#  fund (diff_fund), n_career_funds >= 2, and no concurrent holding elsewhere
#  (held rows: the manager holds the stock in exactly one fund; zero rows: in
#  none). Regressors, each the stock's forward four-quarter return standardized
#  within quarter: after the manager's career-first purchase, after the current
#  fund's first-ever holding, and after entry into the current holding spell or,
#  for a zero row, into the fund's most recent spell (zero rows without one are
#  dropped). Belief: (1) static, winsorized and standardized on the held rows of
#  the sample; (2) zero rows only, on the scale of (1) with regressors
#  re-standardized within quarter; (3) the inertia-free GP belief with eligible
#  zeros (06_build_gp_zeros.R, prior fund report required), winsorized and
#  standardized on its held rows. Stock x quarter FE; clustering by stock and
#  manager.
#
#  Output: output/tables/t03_manager_carried.tex, output/v5_main/carried_coefficients.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
if (UNIVERSE != "A") stop("tab:carried is the Option A table; see IA tab:carried_held")

mb <- read_deriv("manager_belief_panel",
  c("manager","fundno","yq","permno","held","alpha_static","alpha_gp","diff_fund","n_fund_now",
    "n_career_funds","ret_mgr","ret_fund","ret_spell","ret_rec","mgr_first_ever","fund_first_ever","spell_first_ever"))
mb[, fundno := as.integer(fundno)]
mb <- mb[!is.na(alpha_static) & !is.na(ret_mgr) & !is.na(ret_fund) & !is.na(ret_rec) &
         (!held | (!is.na(alpha_gp) & !is.na(ret_spell)))]
d <- mb[diff_fund == TRUE & n_career_funds >= 2L][(held & n_fund_now %in% 1L) | (!held & is.na(n_fund_now))]
rm(mb); gc()

## last holding spell of the fund in the stock before a zero row
r4 <- build_r4f()
hp <- read_panel("holdings_panel", c("fundno","permno","yq","spell_id","spell_start_yq"))
hp[, fundno := as.integer(fundno)]
sp <- hp[, .(s_start = spell_start_yq[1], s_end = max(yq)), by = .(fundno, permno, spell_id)]; rm(hp); gc()
setkey(sp, fundno, permno, s_end)
lastspell <- function(z) {
  z <- copy(z); z[, key_q := yq - 1L]
  j <- sp[z[, .(fundno, permno, s_end = key_q)], on = .(fundno, permno, s_end), roll = Inf]
  stopifnot(nrow(j) == nrow(z))
  z[, spell_first_ever := j$s_start]
  z[, ret_spell := NULL]
  z <- merge(z, r4[, .(permno, spell_first_ever = yq, ret_spell = r4f)], by = c("permno","spell_first_ever"), all.x = TRUE)
  z[, key_q := NULL]; z }
n0 <- nrow(d)
d[, rid := .I]; z0 <- lastspell(d[held == FALSE])
d <- rbind(d[held == TRUE], z0, use.names = TRUE, fill = TRUE); d[, rid := NULL]; d <- d[!is.na(ret_spell)]; rm(z0)
cat(sprintf("carried sample: %s rows (%s held, %s zero); %s zero rows dropped without a prior spell return\n",
            big(nrow(d)), big(sum(d$held)), big(sum(!d$held)), big(n0 - nrow(d))))

zret <- function(x) { for (v in c("ret_mgr","ret_fund","ret_spell")) x[, (paste0("z_", sub("ret_", "", v))) := zscore(get(v)), by = yq]; x }
F3 <- z_a ~ z_mgr + z_fund + z_spell | permno^yq
fit <- function(x) feols(F3, x, cluster = ~ permno + manager)
dS <- copy(d); std_alpha(dS, col = "alpha_static", out = "z_a"); dS <- zret(dS)
dZ <- zret(copy(dS[held == FALSE]))
m1 <- fit(dS); m2 <- fit(dZ); rm(dS, dZ); gc()

gpd <- file.path(DERIV_DIR, "gp_alpha_A")
if (!dir.exists(gpd)) stop("run 06_build_gp_zeros.R first")
gp <- as.data.table(arrow::open_dataset(gpd) |> dplyr::select(fundno, permno, yq, alpha, held) |> dplyr::collect())
gp[, fundno := as.integer(fundno)]; setnames(gp, c("alpha","held"), c("alpha_gpA","held_gp"))
x <- merge(d, gp, by = c("fundno","permno","yq")); rm(gp); gc()
stopifnot(all(x$held == x$held_gp))
ref <- x[held == TRUE, alpha_gpA]; qs <- quantile(ref, c(.005, .995)); refw <- pmin(pmax(ref, qs[1]), qs[2])
x[, z_a := (pmin(pmax(alpha_gpA, qs[1]), qs[2]) - mean(refw)) / sd(refw)]
x <- zret(x)
m3 <- fit(x)

ms <- list(m1, m2, m3)
fwrite(rbindlist(lapply(1:3, function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(ms[[k]])) })),
  file.path(OUTD, "carried_coefficients.csv"))
lines <- c("\\begin{tabular}{lccc}", "\\toprule", num_head(3),
  trow("Sample", c("Held + zeros", "Zeros only", "Held + zeros")),
  trow("Belief", c("Static", "Static", "Inertia-free (GP)")),
  "\\midrule",
  coef_rows("Manager first impression", ms, "z_mgr"),
  coef_rows("Fund first impression", ms, "z_fund"),
  coef_rows("Position-entry return", ms, "z_spell"),
  "\\midrule", trow("Fixed effects", rep("Stock $\\times$ quarter", 3)), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:carried", lines, "t03_manager_carried.tex")
