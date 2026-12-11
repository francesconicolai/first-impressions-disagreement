# =============================================================================
#  main_03_primacy.R -- Table tab:primacy: perceived alpha and the first-
#  impression return (Option A universe: positive and eligible zero positions).
#
#  Perceived alpha winsorized and standardized on the positive rows of the
#  predetermined sample (the held scale, std_alpha); the first-impression return
#  is the stock's return over the first K quarters from the fund's first-ever
#  purchase, standardized within quarter; recency, log size and log idiosyncratic
#  variance are stock-quarter objects absorbed by the stock x quarter effect.
#  Belief dates are at least K quarters after the first purchase.
#   (1) K = 4;  (2) K = 8 (per-year rate, own held scale);  (3) K = 4 on the
#   inertia-free belief at lambda = 0.18 (06_build_gp_zeros.R), prior fund report
#   required and fund-quarters whose clipped aim is empty at some speed of
#   rb_belief Panel B removed, standardized on its own held rows;  (4) zero rows
#   only, on the held scale of (1);  (5) + fund x quarter effects;  (6) window
#   q0+1..q0+4, belief dates from q0+5 (load_universe scale).
#  Two-way (stock, quarter) clustering.
#
#  Output: output/tables/t02_primacy.tex, output/v5_main/primacy_coefficients.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
if (UNIVERSE != "A") stop("tab:primacy is the Option A table; see IA tab:primacy_held for positive positions")
CL <- ~ permno + yq
r4 <- build_r4f()

## ---- columns 1, 2, 4, 5 (baseline, 8-quarter, zeros, and two-way FE) ------------------------
ap <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
ap[, first_ever := min_held(yq, held), by = .(fundno, permno)]
ap <- merge(ap, r4[, .(permno, first_ever = yq, first4 = r4f, first8 = r8f)], by = c("permno", "first_ever"), all.x = TRUE)
ap <- merge(ap, r4[, .(permno, yq, rec4 = r4b)], by = c("permno", "yq"), all.x = TRUE)
ap <- ap[!is.na(first4) & !is.na(rec4)]
prep_ssn <- function(d) {
  std_alpha(d)
  d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  d[, z_first4 := zscore(first4), by = yq]; d[, z_first8 := zscore(first8), by = yq]
  d[, z_rec := zscore(rec4), by = yq]; d }
ap4 <- prep_ssn(ap[yq >= first_ever + 4L])
ap8 <- prep_ssn(ap[!is.na(first8) & yq >= first_ever + 8L]); rm(ap); gc()
fml <- function(fe) as.formula(sprintf("z_alpha ~ z_first4 + z_rec + logme + logivar | %s", fe))
m1 <- feols(fml("permno^yq"), ap4, cluster = CL)
m2 <- feols(z_alpha ~ z_first8 + z_rec + logme + logivar | permno^yq, ap8, cluster = CL); rm(ap8); gc()
m4 <- feols(fml("permno^yq"), ap4[held == FALSE], cluster = CL)
m5 <- feols(z_alpha ~ z_first4 | permno^yq + fundno^yq, ap4, cluster = CL)
cat(sprintf("K=4: %.4f (t %.2f) N %s | zeros %.4f | 2-way %.4f\n", coef(m1)["z_first4"], tval(m1, "z_first4"), big(nobs(m1)),
            coef(m4)["z_first4"], coef(m5)["z_first4"]))
# Liu-Winegar (2025) scaling check under stock x quarter FE
sd_tot <- sd(ap4$first4); sd_w <- sd(ap4[, first4 - mean(first4), by = .(permno, yq)]$V1)
b_full <- coef(feols(z_alpha ~ I(first4 / sd_tot) | permno^yq, ap4))[[1]]
b_w    <- coef(feols(z_alpha ~ I(first4 / sd_w) | permno^yq, ap4))[[1]]
cat(sprintf("FE scaling check: sd_tot %.4f, sd_within %.4f (%.1f%%) | b_within %.4f, b_q %.4f, b_full %.4f\n",
            sd_tot, sd_w, 100 * sd_w / sd_tot, b_w, coef(m1)["z_first4"], b_full))
cat(sprintf("primacy sample corr(first4, rec4) = %.4f\n", cor(ap4$first4, ap4$rec4)))

## ---- column 3: inertia-free belief at lambda = 0.18, held + zeros ----------------
gpd <- file.path(DERIV_DIR, "gp_lambda_A")
if (!dir.exists(gpd)) stop("run 06_build_gp_zeros.R first")
g <- as.data.table(arrow::open_dataset(gpd) |> dplyr::filter(prior_ok, gp_ok) |>
                     dplyr::select(fundno, permno, yq, held, a_gp018) |> dplyr::collect())
g <- g[is.finite(a_gp018)]
g3 <- merge(ap4[, .(fundno, permno, yq, held, first4)], g[, .(fundno, permno, yq, held_g = held, a_gp018)],
            by = c("fundno","permno","yq")); rm(g); gc()
stopifnot(all(g3$held == g3$held_g))
qs <- g3[held == TRUE, quantile(a_gp018, c(.005, .995))]
g3[, a_w := pmin(qs[2], pmax(qs[1], a_gp018))]
sig <- g3[held == TRUE, sd(a_w)]; mu <- g3[held == TRUE, mean(a_w)]
g3[, z_gp := (a_w - mu) / sig]; g3[, z_first4 := zscore(first4), by = yq]
m3 <- feols(z_gp ~ z_first4 | permno^yq, g3, cluster = CL)
cat(sprintf("GP 0.18 held+zeros: %.4f (t %.2f) N %s (%s zero rows)\n", coef(m3)[1], tval(m3, "z_first4"), big(nobs(m3)), big(sum(!g3$held))))
rm(g3, ap4); gc()

## ---- column 6: first full year after the entry quarter (s5) --------------------
apu <- load_universe(r4 = r4)
apu <- merge(apu, r4[, .(permno, first_ever = yq - 1L, r_first1 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
P5 <- apu[yq >= first_ever + 5L & is.finite(r_first1)]; rm(apu); gc()
P5[, zx := zscore(r_first1), by = yq]
m6 <- feols(z_alpha ~ zx | permno^yq, P5, cluster = CL); rm(P5); gc()

ms <- list(m1, m2, m3, m4, m5, m6)
vars <- c("z_first4", "z_first8", "z_first4", "z_first4", "z_first4", "zx")
res <- rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = vars[k], b = ct[vars[k], 1], se = ct[vars[k], 2], t = ct[vars[k], 3], p = ct[vars[k], 4], N = nobs(ms[[k]])) }))
fwrite(res, file.path(OUTD, "primacy_coefficients.csv")); print(res)
cells <- vapply(seq_along(ms), function(k) paste0(fmt_num(res$b[k], 3), star_p(res$p[k])), "")
tcs   <- vapply(seq_along(ms), function(k) t_cell(res$t[k]), "")
lines <- c("\\begin{tabular}{lcccccc}", "\\toprule", num_head(6),
  trow("Window", c("4 quarters", "8 quarters", "4 quarters", "4 quarters", "4 quarters", "First full year")),
  trow("Sample", c("Held + zeros", "Held + zeros", "Held + zeros", "Zeros only", "Held + zeros", "Held + zeros")),
  trow("Belief", c("Static", "Static", "Inertia-free", "Static", "Static", "Static")),
  "\\midrule",
  trow("First-impression return", cells), trow("", tcs),
  "\\midrule",
  trow("Stock $\\times$ quarter FE", rep("Yes", 6)),
  trow("Fund $\\times$ quarter FE", c("No", "No", "No", "No", "Yes", "No")),
  trow("Observations", big(res$N)),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:primacy", lines, "t02_primacy.tex")
