# =============================================================================
#  ia_B_learning_buckets.R -- the shape of the weighting (serial-position)
#  curve.
#
#  We cut each holding spell [first purchase -> now] into segments and regress
#  the current perceived alpha on the return experienced in each segment, with
#  firm controls and quarter fixed effects. The coefficients trace how the belief
#  weights experience across the life of the holding. Two cuts:
#    (A) three fixed windows: first 4 quarters (start), the middle, last 4 (end);
#    (B) five (and three) equal fractional buckets of the spell.
#  The serial-position prediction is a U: start and end loadings high, middle low.
#
#  Emits: t_learning_buckets.tex, f_learning_buckets.{pdf,png}.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

# --- positions: spell id, holding age, perceived alpha, firm controls --------
av <- read_panel("active_panel", c("fundno","yq","permno","spell_id","holding_age","n_holdings"))
ap <- read_panel("alpha_panel",  c("fundno","yq","permno","alpha","ivar"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
d  <- merge(av, ap, by = c("fundno","yq","permno"))
d  <- merge(d,  sq, by = c("permno","yq"))
d  <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) &
        !is.na(alpha) & !is.na(ivar) & !is.na(logme) & !is.na(qret) &
        !is.na(spell_id) & !is.na(holding_age) & holding_age >= 1]

# cumulative spell log-return by holding age (the experience path of the position)
setorder(d, spell_id, yq)
d[, lgr   := log1p(pmin(pmax(qret, -0.8), 3.0))]
d[, cumlg := cumsum(lgr), by = spell_id]

# alpha: winsorize and globally standardize; firm controls
qs <- quantile(d$alpha, c(.005, .995), na.rm = TRUE); d[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
d[, z_alpha  := zscore(alpha)]
d[, logivar  := log(pmin(pmax(ivar, 1e-4), 0.25))]

# lookup of cumulative return at an arbitrary holding age within a spell
la <- d[, .(spell_id, age = holding_age, cumlg)]; setkey(la, spell_id, age)
cum_at <- function(sid, target_age) {
  q <- data.table(spell_id = sid, age = as.integer(pmax(target_age, 0L)))
  v <- la[q, on = .(spell_id, age), roll = TRUE]$cumlg     # nearest observed age <= target
  v[is.na(v) | target_age <= 0L] <- 0
  v
}

# =============================================================================
#  (A) three fixed windows: first 4q (start), middle, last 4q (end)
# =============================================================================
d[, cum4   := cum_at(spell_id, rep(4L, .N))]
d[, cum_hm4:= cum_at(spell_id, holding_age - 4L)]
d[, seg_start := cum4]                         # return over the first 4 quarters
d[, seg_end   := cumlg - cum_hm4]              # return over the last 4 quarters
d[, seg_mid   := cum_hm4 - cum4]               # everything in between
A <- d[holding_age >= 9]                       # need a distinct middle
for (v in c("seg_start","seg_mid","seg_end")) A[, (paste0("z_",v)) := zscore(get(v)), by = yq]

mA1 <- feols(z_alpha ~ z_seg_start + z_seg_mid + z_seg_end + logme + logivar | yq,
             A, cluster = ~ permno + yq)
mA2 <- feols(z_alpha ~ z_seg_start + z_seg_mid + z_seg_end + logme + logivar | permno^yq,
             A, cluster = ~ permno + yq)
cat("\n(A) start/middle/end, quarter FE + firm controls:\n"); print(coeftable(mA1)[1:3, ])

## console diagnostics quoted in the paper's prose: the average length of the
## middle window, and the per-unit-of-return (unstandardized) start and middle
## loadings behind the "about 70 percent more weight" footnote
cat(sprintf("middle window: mean length %.1f quarters\n", A[, mean(holding_age - 8L)]))
mraw <- feols(z_alpha ~ seg_start + seg_mid + seg_end + logme + logivar | permno^yq,
              A, cluster = ~ permno + yq)
cat(sprintf("per unit of return (stock x qtr FE): start %+.4f | middle %+.4f | ratio %.2f\n",
            coef(mraw)["seg_start"], coef(mraw)["seg_mid"],
            coef(mraw)["seg_start"] / coef(mraw)["seg_mid"]))

save_tex(list("Quarter FE" = mA1, "Stock $\\times$ quarter FE" = mA2),
         file = "t_learning_buckets.tex",
         title = "The shape of the weighting curve. Perceived alpha on the return experienced in the first four quarters of the holding, the middle, and the last four quarters, with firm controls.",
         label = "tab:learncurve",
         show_spec = FALSE,   # omit the Specification header row
         notes = paste("Each column estimates $\\hat\\alpha_{fit} = \\beta_{1} z(r^{\\mathrm{start}}_{fit}) +",
           "\\beta_{2} z(r^{\\mathrm{mid}}_{fit}) + \\beta_{3} z(r^{\\mathrm{end}}_{fit}) + \\gamma' X_{it} + \\delta + \\varepsilon_{fit}$,",
           "where $r^{\\mathrm{start}}$, $r^{\\mathrm{mid}}$ and $r^{\\mathrm{end}}$ are the returns the fund experienced over the first four quarters of the holding spell, the middle, and the last four quarters; $X_{it}$ is log size and log idiosyncratic variance.",
           "Holdings with a spell of at least nine quarters, so the three windows do not overlap. Segment returns standardized within quarter; perceived alpha standardized over the sample.",
           "The middle window is the aggregate of the holding's middle third; Figure~\\ref{fig:learncurve} splits it into three equal sub-buckets, five segments in all, whose center loads $0.001$, indistinguishable from zero.",
           "Column (1) uses quarter fixed effects; column (2) stock-by-quarter fixed effects, which absorb the common recent return and so attenuate the end window.",
           "Two-way (stock and quarter) clustered $t$-statistics."))

# =============================================================================
#  (B) five segments: the first four quarters (primacy) and the last four
#  (recency) are fixed end windows; the middle is split into three equal
#  sub-buckets. Only the middle is refined; the ends are always the same objects.
# =============================================================================
M <- 3L                                                            # three middle buckets -> five segments
d[, cum_hm4_full := cum_at(spell_id, holding_age - 4L)]            # cumlg at age h-4
bd <- d[holding_age >= max(9L, 8L + M)]
bd[, z_seg_first := zscore(cum4), by = yq]                         # first 4 quarters (primacy)
bd[, z_seg_last  := zscore(cumlg - cum_hm4_full), by = yq]         # last 4 quarters (recency)
Bm <- matrix(0, nrow(bd), M + 1); Bm[, 1] <- bd$cum4; Bm[, M + 1] <- bd$cum_hm4_full
for (j in 1:(M - 1))                                               # interior middle boundaries
  Bm[, j + 1] <- cum_at(bd$spell_id, 4L + as.integer(round((bd$holding_age - 8L) * j / M)))
for (j in 1:M) { bd[, .mm := Bm[, j + 1] - Bm[, j]]; bd[, (sprintf("z_mid%d", j)) := zscore(.mm), by = yq] }
terms <- c("z_seg_first", sprintf("z_mid%d", 1:M), "z_seg_last")
mB <- feols(as.formula(sprintf("z_alpha ~ %s + logme + logivar | yq", paste(terms, collapse = " + "))),
            bd, cluster = ~ permno + yq)
cat(sprintf("\n(B) five segments (n=%s):\n", formatC(mB$nobs, format = "d", big.mark = ","))); print(round(coeftable(mB)[terms, 1:3], 4))

ct  <- coeftable(mB)[terms, , drop = FALSE]
pos <- c(0.06, 0.06 + 0.88 * (1:M) / (M + 1), 0.94)                # first at 0.06, last at 0.94
fig <- data.table(pos = pos, b = ct[, "Estimate"], se = ct[, "Std. Error"])
fig[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]

p <- ggplot(fig, aes(pos, b)) +
  ref_line(0) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(breaks = c(0.06, 0.5, 0.94), labels = c("first 4q","middle","last 4q"), limits = c(0, 1)) +
  labs(x = "Position in the holding period", y = "Loading of belief on segment return (per SD)")
save_fig(p, "f_learning_buckets", w = 7.2, h = 4.2)

cat("\n-> t_learning_buckets.tex, f_learning_buckets.{pdf,png}\n")
