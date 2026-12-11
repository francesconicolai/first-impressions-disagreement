# =============================================================================
#  ia_B_belief_components.R -- Internet Appendix tab:belief_components: the
#  first-impression and manager-carried loadings on the two components of
#  perceived alpha.
#
#  alpha = factor component beta_i' Sigma_F (beta_f - beta_mkt) + idiosyncratic
#  component sigma_i^2 (w_fi - w_mkt_i) (stored as alpha_fac and alpha_idio). Each
#  component is winsorized and standardized on its own positive-position reference
#  rows, as perceived alpha is in Table 4. Within a stock-quarter the idiosyncratic
#  component of an eligible zero is common to all funds, so it is estimated on
#  positive positions only.
#   Panel A: Table 4, column 1 (first-impression return, stock x quarter fixed
#     effects; rows with fund x quarter effects added), baseline universe dated
#     before the size screen as in load_universe (+1,478 rows over Table 4).
#   Panel B: Table 6, column 1 (manager, fund, and position-entry returns; stock x
#     quarter effects; clustered by stock and manager) on the manager-carried
#     sample with zero rows (the carried-sample construction of
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
source("00_ia_b_primacy_helpers.R")
stopifnot(UNIVERSE == "A")

## ---- Panel A: the primacy design on each component -----------------------------
r4 <- build_r4f()
raw <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","alpha_fac","alpha_idio","ivar","n_holdings","held"))
raw[, fundno := as.integer(fundno)]
raw <- raw[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar)]
raw <- add_first_impression(raw, r4); raw <- raw[is.finite(first_ever)]
raw <- merge(raw, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq")); raw <- raw[!is.na(logme)]
stdz <- function(ap, col, out) {
  ref <- ap[held == TRUE & yq >= first_ever + 4L & is.finite(first4) & is.finite(rec4), get(col)]
  qs <- quantile(ref, c(.005, .995)); refw <- pmin(pmax(ref, qs[1]), qs[2]); mu <- mean(refw); s <- sd(refw)
  ap[, (out) := (pmin(pmax(get(col), qs[1]), qs[2]) - mu) / s] }
stdz(raw, "alpha", "z_alpha"); stdz(raw, "alpha_fac", "z_fac"); stdz(raw, "alpha_idio", "z_idio")
P <- primacy_sample(raw); rm(raw); gc()
fitA <- function(dv, d, fe = "permno^yq") feols(as.formula(sprintf("%s ~ zf | %s", dv, fe)), d, cluster = ~ permno + yq)
sub3 <- function(f) list(f(P), f(P[held == TRUE]), f(P[held == FALSE]))
A <- list(
  alpha = sub3(function(d) fitA("z_alpha", d)),
  fac   = sub3(function(d) fitA("z_fac", d)),
  idio  = list(NULL, fitA("z_idio", P[held == TRUE]), NULL),
  facFQ = list(fitA("z_fac", P, "permno^yq + fundno^yq"), NULL, NULL),
  idiFQ = list(NULL, fitA("z_idio", P[held == TRUE], "permno^yq + fundno^yq"), NULL))
rm(P); gc()

## ---- Panel B: the carried design on each component -------------------------------
mb <- read_deriv("manager_belief_panel",
  c("manager","fundno","yq","permno","held","alpha_static","alpha_gp","alpha_fac","alpha_idio","diff_fund","n_fund_now",
    "n_career_funds","ret_mgr","ret_fund","ret_spell","ret_rec","mgr_first_ever","fund_first_ever","spell_first_ever"))
mb[, fundno := as.integer(fundno)]
mb <- mb[!is.na(alpha_static) & !is.na(ret_mgr) & !is.na(ret_fund) & !is.na(ret_rec) &
         (!held | (!is.na(alpha_gp) & !is.na(ret_spell)))]
# solo manager, career-first purchase before the current fund's first holding, two or
# more career funds, no concurrent holding elsewhere (held: exactly one fund; zero: none)
d <- mb[diff_fund == TRUE & n_career_funds >= 2L][(held & n_fund_now %in% 1L) | (!held & is.na(n_fund_now))]
rm(mb); gc()
# zero rows: the entry return of the fund's most recent holding spell, ended before t
hp <- read_panel("holdings_panel", c("fundno","permno","yq","spell_id","spell_start_yq"))
hp[, fundno := as.integer(fundno)]
sp <- hp[, .(s_start = spell_start_yq[1], s_end = max(yq)), by = .(fundno, permno, spell_id)]; rm(hp); gc()
setkey(sp, fundno, permno, s_end)
z0 <- d[held == FALSE]; z0[, key_q := yq - 1L]
j <- sp[z0[, .(fundno, permno, s_end = key_q)], on = .(fundno, permno, s_end), roll = Inf]
stopifnot(nrow(j) == nrow(z0))
z0[, spell_first_ever := j$s_start]; z0[, ret_spell := NULL]; rm(j)
z0 <- merge(z0, r4[, .(permno, spell_first_ever = yq, ret_spell = r4f)], by = c("permno","spell_first_ever"), all.x = TRUE)
z0[, key_q := NULL]
d <- rbind(d[held == TRUE], z0, use.names = TRUE, fill = TRUE)[!is.na(ret_spell)]; rm(z0); gc()
cat(sprintf("carried sample: %s rows (%s held, %s zero)\n", big(nrow(d)), big(sum(d$held)), big(sum(!d$held))))
B <- list()
for (col in c("alpha_static","alpha_fac","alpha_idio")) {
  x <- copy(d); std_alpha(x, col = col, out = "z_a")
  for (v in c("ret_mgr","ret_fund","ret_spell")) x[, (paste0("z_", sub("ret_", "", v))) := zscore(get(v)), by = yq]
  f <- function(xs) feols(z_a ~ z_mgr + z_fund + z_spell | permno^yq, xs, cluster = ~ permno + manager)
  B[[col]] <- list(if (col == "alpha_idio") NULL else f(x), f(x[held == TRUE]), NULL)
  rm(x); gc()
}

rw <- function(ms, v, lab) reg_rows(ms, v, lab)
write_fragment("tab:belief_components", c(
  "\\begin{tabular}{lccc}", "\\toprule",
  " & (1) & (2) & (3) \\\\", " & Held + zeros & Held & Zeros only \\\\", "\\midrule",
  "\\multicolumn{4}{l}{\\textbf{Panel A: First-impression loading (design of Table~\\ref{tab:primacy}, column~1)}} \\\\",
  rw(A$alpha, "zf", "Perceived alpha"), rw(A$fac, "zf", "Factor component"), rw(A$idio, "zf", "Idiosyncratic component"),
  rw(A$facFQ, "zf", "Factor component, fund $\\times$ quarter fixed effects"),
  rw(A$idiFQ, "zf", "Idiosyncratic component, fund $\\times$ quarter fixed effects"),
  tex_row("Observations", nobs_cells(A$alpha)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{4}{l}{\\textbf{Panel B: Manager first impression (design of Table~\\ref{tab:carried}, column~1)}} \\\\",
  rw(B$alpha_static, "z_mgr", "Perceived alpha"), rw(B$alpha_fac, "z_mgr", "Factor component"),
  rw(B$alpha_idio, "z_mgr", "Idiosyncratic component"),
  tex_row("Observations", nobs_cells(B$alpha_static)),
  "\\bottomrule", "\\end{tabular}"), "ta_belief_components.tex")
