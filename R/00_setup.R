# =============================================================================
#  Revealed Expectations, First Impressions, and the Origins of Disagreement
#  in the Mutual-Fund Industry
#
#  Francesco Nicolai & Simona Risteska
#
#  00_setup.R -- packages, configuration, shared data helpers, the publication
#  plotting theme, and the LaTeX table builder. Sourced by every script.
#  Edit ONLY the CONFIG block to point at your data.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(fixest)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
setFixest_notes(FALSE)
# Keep observations that the fixed effects fit perfectly (singleton cells).
# fixest's newer default (fixef.rm = "perfect_fit") silently drops them, which
# leaves every coefficient unchanged but shrinks the printed observation count
# (e.g. Table 3: 399,372 -> 324,614) and perturbs clustered t-statistics at the
# margin. The published tables count the full estimation sample.
setFixest_estimation(fixef.rm = "none")
setDTthreads(0)                                          # use all cores for data.table

# ----------------------------------------------------------------------------
#  CONFIG -- the only paths a replicator must set.
# ----------------------------------------------------------------------------
DATA_ROOT <- Sys.getenv("MF_DATA_ROOT", "")
if (!nzchar(DATA_ROOT)) {
  stop("MF_DATA_ROOT is not set. Set Sys.setenv(MF_DATA_ROOT = '/path/to/MF_Learning') or export MF_DATA_ROOT before running (see replication/README.md).")
}
BUILD_DIR <- file.path(DATA_ROOT, "build")               # base analysis panels (Python build)
MGR_DIR   <- file.path(DATA_ROOT, "manager")             # manager-career panel (Python build)
DERIV_DIR <- file.path(DATA_ROOT, "derived")             # derived R panels (built by 01_build_manager_panel.R, 02_build_disagreement_panel.R)
FF_FILE   <- file.path(DATA_ROOT, "ff", "factors_monthly.parquet")

# Resolve this package from the sourced setup file (or its R working directory).
# MF_PKG_ROOT remains an explicit override for unusual execution environments.
.setup_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
.setup_default <- if (!is.null(.setup_file)) dirname(dirname(normalizePath(.setup_file, winslash = "/"))) else dirname(normalizePath(getwd(), winslash = "/"))
PKG_ROOT <- Sys.getenv("MF_PKG_ROOT", .setup_default)
rm(.setup_file, .setup_default)

# ----------------------------------------------------------------------------
#    A     baseline: held positions plus zero weights for stocks the fund held in
#          the past 11 quarters (Koijen-Yogo universe; build/f03_expand_universe.py)
#    B     robustness: zero weights for stocks held within 11 quarters before or
#          after t (look-ahead universe)
#    HELD  robustness: positive weights only (the held panel, alpha_panel.parquet)
#  Select with the environment variable MF_UNIVERSE (default A). read_panel()
#  redirects "alpha_panel" to the variant and every variant carries a logical
#  `held` column, so a script that needs held positions (spells, weights, trades)
#  filters `held == TRUE` and runs identically under every universe. Derived
#  panels and outputs are suffixed by universe; the baseline (A) writes to the
#  unsuffixed output/tables and output/figures.
# ----------------------------------------------------------------------------
UNIVERSE <- toupper(Sys.getenv("MF_UNIVERSE", "A"))
if (!UNIVERSE %in% c("A", "B", "HELD")) stop("MF_UNIVERSE must be A, B, or HELD")
UNIV_SUFFIX <- if (UNIVERSE == "HELD") "" else paste0("_", UNIVERSE)      # derived-panel suffix
OUT_SUFFIX  <- if (UNIVERSE == "A") "" else paste0("_", tolower(UNIVERSE)) # output-folder suffix
UNIV_LABEL  <- c(A = "Option A universe (held + zero weights, past 11 quarters)",
                 B = "Option B universe (held + zero weights, 11 quarters before and after)",
                 HELD = "held positions only")[[UNIVERSE]]
TAB_DIR   <- file.path(PKG_ROOT, "output", paste0("tables",  OUT_SUFFIX))
FIG_DIR   <- file.path(PKG_ROOT, "output", paste0("figures", OUT_SUFFIX))
for (d in c(DERIV_DIR, TAB_DIR, FIG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Sample screens used throughout (Sammon-Shim cleaned, diversified equity funds).
MIN_HOLD <- 10L
MAX_HOLD <- 499L
POST     <- 2008L * 4L
MIN_MGR  <- 3L                                           # min managers to measure disagreement

# ----------------------------------------------------------------------------
#  Units: ALL return measures are reported at ANNUAL rates.
# ----------------------------------------------------------------------------
#  - Stored perceived alpha from the inversion (f01/f02) remains a MONTHLY
#    portfolio-implied index at gamma=1 (60-month betas, monthly ivar and Sf).
#  - Stored perceived-alpha columns are monthly gamma = 1 inversion indexes.
#    Whenever raw-unit magnitudes are reported, tables annualize them by
#    multiplying by ALPHA_ANN = 12. Standardized calculations are invariant to
#    any common positive risk-aversion scale.
#  - Four-quarter window returns (first4, rec4, r4f, r4b, er_init4, er_rec4)
#    are annual-horizon log returns and need no rescaling.
#  - Multi-year or sub-year windows are expressed as PER-YEAR rates below
#    (r8f and er_init8 divided by 2; er_init2 multiplied by 2).
ALPHA_ANN <- 12

# ----------------------------------------------------------------------------
#  Data access
# ----------------------------------------------------------------------------
.read <- function(dir, name, cols) {
  f <- file.path(dir, paste0(name, ".parquet"))
  dt <- if (is.null(cols)) arrow::read_parquet(f)
        else arrow::read_parquet(f, col_select = dplyr::all_of(cols))
  setDT(dt); dt[]
}
# "alpha_panel" resolves to the selected universe: alpha_panel_A / alpha_panel_B
# (held + zero rows, with a `held` flag written by f03), or the held panel itself
# under HELD, to which the flag is attached here so every variant has it.
read_panel <- function(name, cols = NULL) {
  if (name == "alpha_panel" && UNIVERSE != "HELD") return(.read(BUILD_DIR, paste0("alpha_panel", UNIV_SUFFIX), cols))
  if (name == "alpha_panel") {
    want_flag <- is.null(cols) || "held" %in% cols
    dt <- .read(BUILD_DIR, name, if (is.null(cols)) NULL else setdiff(cols, "held"))
    if (want_flag) dt[, held := TRUE]
    return(dt[])
  }
  .read(BUILD_DIR, name, cols)
}
read_mgr   <- function(name, cols = NULL) .read(MGR_DIR,   name, cols)   # manager panels
# derived R panels are built per universe (01_build_manager_panel.R, 02_build_disagreement_panel.R): manager_belief_panel_A, ...
deriv_name <- function(name) ifelse(name %in% c("manager_belief_panel", "disagreement_panel"), paste0(name, UNIV_SUFFIX), name)
read_deriv <- function(name, cols = NULL) .read(DERIV_DIR, deriv_name(name), cols)

# ----------------------------------------------------------------------------
#  Experienced-return windows
# ----------------------------------------------------------------------------
# Stock forward/trailing log-return windows on a complete permno x quarter grid,
# ALL AT ANNUAL RATES:
#   r4f = forward four-quarter return (the experience just after an entry);
#   r8f = forward eight-quarter return expressed PER YEAR (cumulative / 2);
#   r4b = trailing four quarters (the recent return / recency).
# Standardized coefficients are invariant to the r8f rescaling; only raw-unit
# reporting changes. (Stored parquet frames built before 2026-07-23 carry the
# eight-quarter CUMULATIVE first8; scripts that mix the two raw-unit sources
# must rescale. All package scripts consume these z-scored.)
build_r4f <- function() {
  sq <- read_panel("stock_qret", c("permno", "yq", "qret"))[!is.na(qret)]
  sq[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
  rng  <- sq[, .(lo = min(yq), hi = max(yq)), by = permno]
  grid <- rng[, .(yq = seq(lo, hi)), by = permno]
  grid <- merge(grid, sq[, .(permno, yq, lgr)], by = c("permno", "yq"), all.x = TRUE)
  grid[is.na(lgr), lgr := 0]; setorder(grid, permno, yq)
  grid[, cum := cumsum(lgr), by = permno]
  # cum is the running cumulative log return, so any window return is a difference
  # of two cumulants. IMPORTANT: data.table's shift() defaults to type = "lag", so
  # shift(cum, 1L) is cum[t-1] (the PRIOR cumulant), NOT cum[t+1]. Hence r4f spans
  # the FOUR quarters t..t+3, not two:
  #   r4f[t] = cum[t+3] - cum[t-1] = lgr[t] + lgr[t+1] + lgr[t+2] + lgr[t+3],
  # the return over the four quarters beginning with the entry quarter t. Likewise
  # r8f is the eight-quarter forward return (t..t+7) expressed per year (/2), and
  # r4b the trailing four quarters (t-3..t) = cum[t] - cum[t-4].
  grid[, r4f := shift(cum, 3L, type = "lead") - shift(cum, 1L), by = permno]        # forward 4q: t..t+3
  grid[, r8f := (shift(cum, 7L, type = "lead") - shift(cum, 1L)) / 2, by = permno]  # forward 8q (t..t+7), per year
  grid[, r4b := cum - shift(cum, 4L), by = permno]                                  # trailing 4q: t-3..t
  grid[, .(permno, yq, r4f, r8f, r4b)]
}

# First-impression anchor: the return over the first 4/8 quarters from the fund's
# FIRST-EVER purchase with the stock (min quarter over all of the fund's holdings
# of it, surviving sell-and-rebuy), plus the trailing recency control.
# first held quarter of a group (NA, not Inf, when the group's held rows were screened out)
min_held <- function(yq, held) { v <- yq[held]; if (length(v)) min(v) else NA_integer_ }
add_first_impression <- function(dt, r4) {
  # the first HELD quarter of the pair: under the A/B universes a zero-weight row
  # inherits the date of the position it follows (or, under B, precedes)
  if ("held" %in% names(dt)) dt[, first_ever := min_held(yq, held), by = .(fundno, permno)]
  else dt[, first_ever := min(yq), by = .(fundno, permno)]
  fi <- r4[, .(permno, first_ever = yq, first4 = r4f, first8 = r8f)]
  dt <- merge(dt, fi, by = c("permno", "first_ever"), all.x = TRUE)
  dt <- merge(dt, r4[, .(permno, yq, rec4 = r4b)], by = c("permno", "yq"), all.x = TRUE)
  dt[]
}

# Experienced-return endpoints over each holding SPELL (in fund-report time),
# ALL AT ANNUAL RATES:
#   er_init{K} = return over the first K quarters of the spell, expressed PER
#                YEAR (K=2 multiplied by 2, K=4 unchanged, K=8 divided by 2);
#   er_rec4    = trailing four quarters within the spell (annual horizon).
# Standardized coefficients are invariant to the K=2 and K=8 rescalings.
add_endpoints <- function(dt) {
  setorder(dt, spell_id, yq)
  dt[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
  dt[, cumlg := cumsum(lgr), by = spell_id]
  dt[, er_rec4 := cumlg - shift(cumlg, 4L, fill = 0), by = spell_id]
  for (K in c(2L, 4L, 8L)) {
    dt[, .m := fifelse(holding_age <= K, lgr, 0)]
    dt[, (paste0("er_init", K)) := sum(.m) * (4 / K), by = spell_id]
  }
  dt[, .m := NULL]; invisible(dt[])
}

# The fund-stock-quarter panel of the selected universe with the first impression
# attached: screened (MIN_HOLD..MAX_HOLD), first_ever = the first HELD quarter of
# the pair, first4 / first8 / rec4 from build_r4f(), log size, log idiosyncratic
# variance, and the belief on the held scale (std_alpha). Used by the battery
load_universe <- function(extra = NULL, r4 = build_r4f()) {
  ap <- read_panel("alpha_panel", unique(c("fundno","yq","permno","alpha","ivar","n_holdings","held", extra)))
  ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar)]
  ap <- add_first_impression(ap, r4); ap <- ap[is.finite(first_ever)]
  ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
  ap <- ap[!is.na(logme)]
  # on the held rows of its predetermined K = 4 sample (std_alpha on ap4), so Table 3
  # column 2 is measured on that scale. Every fund-level exhibit built from this
  # panel uses the same bounds, mean, and SD (the held rows of the predetermined
  # sample), applied to every row, so a battery's "none" row reproduces Table 3
  # exactly and every subsample loading is on one scale. Standardizing on the full
  # screened panel instead gives a loading about 15-20 percent smaller (a wider
  # held SD once young positions are included).
  ref <- ap[held == TRUE & yq >= first_ever + 4L & is.finite(first4) & is.finite(rec4), alpha]
  qs  <- quantile(ref, c(.005, .995), na.rm = TRUE); refw <- pmin(pmax(ref, qs[1]), qs[2])
  mu  <- mean(refw); s <- sd(refw)
  ap[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]; ap[, z_alpha := (alpha - mu) / s]
  ap[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  ap[]
}
# the predetermined primacy sample (the K-quarter window realized before the belief date)
primacy_sample <- function(ap, K = 4L) {
  v <- if (K == 8L) "first8" else "first4"
  d <- ap[yq >= first_ever + K & is.finite(get(v)) & is.finite(rec4)]
  d[, zf := zscore(get(v)), by = yq]; d[, z_rec := zscore(rec4), by = yq]; d[]
}
# a table cell "0.019$^{***}$ (7.5)" from a coefficient and its t-statistic
stars <- function(t) ifelse(abs(t) > 2.576, "$^{***}$", ifelse(abs(t) > 1.96, "$^{**}$", ifelse(abs(t) > 1.645, "$^{*}$", "")))
# Manuscript convention: a plain hyphen for negatives, and a
# value that rounds to zero prints without a sign (0.000, (0.0)).
fmt_num <- function(x, d = 3) { s <- sprintf(paste0("%.", d, "f"), x); sub("^-(0\\.0*)$", "\\1", s) }
fmt_cell <- function(b, t, d = 3) sprintf("%s%s (%s)", fmt_num(b, d), stars(t), fmt_num(t, 1))
# the manuscript's regression block: "coef$^{**}$" on one row, "(t)" beneath
coef_cell <- function(b, t, d = 3) paste0(fmt_num(b, d), stars(t))
t_cell    <- function(t, dt = 2) sprintf("(%s)", fmt_num(t, dt))
# write a caption-free fragment: first line "% label: tab:xxx", then the tabular block
write_fragment <- function(label, lines, file) {
  writeLines(c(paste0("% label: ", label), lines), file.path(TAB_DIR, file))
  cat(sprintf("-> %s (%s)\n", file, label)) }
tval <- function(m, nm) coeftable(m)[nm, "t value"]
big  <- function(n) formatC(n, format = "d", big.mark = ",")

# ----------------------------------------------------------------------------
#  Small statistical helpers
# ----------------------------------------------------------------------------
zscore <- function(x) {                                  # standardize (per-SD loadings)
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}
winsor <- function(x, p = .005) { q <- quantile(x, c(p, 1 - p), na.rm = TRUE); pmin(pmax(x, q[1]), q[2]) }

# panel mixes held and zero-weight rows; the belief is winsorized at the 0.5 and
# 99.5 percentiles of the HELD distribution and standardized by the held mean
# and standard deviation in every universe, so a loading is always "SD of held
# beliefs per SD of regressor" and comparable across universes. Under HELD this
# is exactly the global standardization of the shipped tables. Adds `out` in
# place; `col` is the alpha column, `held` the flag.
std_alpha <- function(dt, col = "alpha", out = "z_alpha", held = "held", wins = TRUE) {
  h  <- if (held %in% names(dt)) dt[[held]] else rep(TRUE, nrow(dt))
  h[is.na(h)] <- FALSE
  x  <- dt[[col]]
  xc <- if (wins) { qs <- quantile(x[h], c(.005, .995), na.rm = TRUE); pmin(pmax(x, qs[1]), qs[2]) } else x
  mu <- mean(xc[h], na.rm = TRUE); s <- sd(xc[h], na.rm = TRUE)
  set(dt, j = col, value = xc)                            # winsorized alpha (unless wins = FALSE)
  set(dt, j = out, value = (xc - mu) / s)
  invisible(dt[])
}

# Newey-West (L lags) t-statistics for a fitted lm (used in the portfolio tests).
nw_t <- function(fit, L = 4) {
  X <- model.matrix(fit); u <- resid(fit); n <- nrow(X); Xu <- X * u
  bread <- solve(crossprod(X)); meat <- crossprod(Xu)
  for (l in 1:L) { w <- 1 - l / (L + 1)
    G <- crossprod(Xu[(l + 1):n, , drop = FALSE], Xu[1:(n - l), , drop = FALSE]); meat <- meat + w * (G + t(G)) }
  coef(fit) / sqrt(diag(bread %*% meat %*% bread))
}

# Quarterly Fama-French-Carhart factors (compounded from the monthly file).
ff_quarterly <- function() {
  ff <- setDT(arrow::read_parquet(FF_FILE)); ff[, dt := as.Date(date)]
  ff[, yq := as.integer(format(dt, "%Y")) * 4L + (as.integer(format(dt, "%m")) - 1L) %/% 3L]
  ff[, lapply(.SD, function(x) prod(1 + x) - 1), by = yq, .SDcols = c("mktrf", "smb", "hml", "umd")]
}

# ----------------------------------------------------------------------------
#  Presentation: a refined publication theme + palette
# ----------------------------------------------------------------------------
PAL <- c(navy = "#1F3A5F", red = "#B0413E", teal = "#2C7A7B", gold = "#C08A1E",
         green = "#2F6B4F", slate = "#5A6B7B", grey = "#9AA5B1", ink = "#1A1A1A")

theme_paper <- function(base_size = 11.5) {
  theme_minimal(base_size = base_size) +
    theme(
      text             = element_text(colour = PAL[["ink"]]),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.28, colour = "grey90"),
      panel.grid.major.x = element_blank(),
      axis.line        = element_line(linewidth = 0.4, colour = "grey25"),
      axis.ticks       = element_line(linewidth = 0.3, colour = "grey45"),
      axis.ticks.length = unit(3, "pt"),
      axis.title       = element_text(colour = "grey20", size = base_size - 0.5),
      axis.title.x     = element_text(margin = margin(t = 6)),
      axis.title.y     = element_text(margin = margin(r = 6)),
      axis.text        = element_text(colour = "grey30"),
      plot.title       = element_text(face = "bold", size = base_size + 2, colour = PAL[["ink"]]),
      plot.subtitle    = element_text(colour = "grey38", size = base_size - 0.5, margin = margin(b = 9)),
      plot.caption     = element_text(colour = "grey45", size = base_size - 3, hjust = 0,
                                      lineheight = 1.05, margin = margin(t = 10)),
      legend.position  = "top",
      legend.justification = "left",
      legend.title     = element_blank(),
      legend.key.height = unit(10, "pt"),
      legend.text      = element_text(size = base_size - 1),
      strip.text       = element_text(face = "bold", colour = "grey20"),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.margin      = margin(11, 14, 9, 11)
    )
}
theme_set(theme_paper())

# ----------------------------------------------------------------------------
#  FIGURE HOUSE STYLE. Every exhibit in the paper follows one set of choices, so
#  that a reader can carry a convention from one figure to the next:
#    * navy is the primary series; further series take SERIES_COLS in order;
#    * an ordered x (deciles, holding-age buckets, quantiles) is drawn as a
#      shaded 95% band under a line with points, via ci_band() + profile();
#    * a categorical x (a list of specifications) is drawn as point estimates
#      with 95% whiskers, via estimates();
#    * every band and whisker is a 95% interval, and every zero or reference
#      line is the same thin grey rule, via ref_line().
#  Use these helpers rather than raw geoms, so the conventions cannot drift.
# ----------------------------------------------------------------------------
CI_ALPHA  <- 0.14          # shading of a 95% band
LW_SERIES <- 0.9           # a plotted series
LW_REF    <- 0.35          # a reference rule
LW_WHISK  <- 0.5           # a 95% whisker
PT_SERIES <- 1.9           # a point on a series
PT_RANGE  <- 0.6           # a point estimate carrying whiskers
REF_COL   <- "grey70"      # reference rules and zero lines

SERIES_COLS <- unname(PAL[c("navy", "red", "gold", "teal", "green")])

# 95% band around a fitted curve; mapping first, as in every ggplot2 geom
ci_band <- function(mapping = NULL, ..., fill = PAL[["navy"]])
  ggplot2::geom_ribbon(mapping = mapping, alpha = CI_ALPHA, fill = fill, colour = NA, ...)

# the series itself: line plus points, one colour
profile_line <- function(mapping = NULL, ..., colour = PAL[["navy"]])
  list(ggplot2::geom_line(mapping = mapping, colour = colour, linewidth = LW_SERIES, ...),
       ggplot2::geom_point(mapping = mapping, colour = colour, size = PT_SERIES, ...))

# a point estimate carrying its 95% whisker; expects aes(ymin=, ymax=)
estimates <- function(mapping = NULL, ..., colour = PAL[["navy"]])
  ggplot2::geom_pointrange(mapping = mapping, colour = colour,
                           linewidth = LW_WHISK, size = PT_RANGE, ...)

# a zero or reference rule
ref_line <- function(v = 0, ...)
  ggplot2::geom_hline(yintercept = v, colour = REF_COL, linewidth = LW_REF, ...)

save_fig <- function(plot, name, w = 7, h = 4.4) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = w, height = h, dpi = 320, bg = "white")
  invisible(plot)
}

# ----------------------------------------------------------------------------
#  LaTeX tables: a clean booktabs builder straight from coefficient tables.
#  (Avoids etable's FE-sized internals, which overflow on huge stock x quarter
#   fixed effects.) Reports the coefficient with significance stars and the
#   clustered t-statistic in parentheses.
# ----------------------------------------------------------------------------
COEF_LABELS <- c(
  z_first4 = "First-impression return", z_first8 = "First-impression return",
  z_rec = "Trailing return", z_rec4 = "Trailing return",
  z_mgr = "Manager first impression", z_fund = "Fund first impression",
  z_spell = "Position-entry return",
  z_mom4 = "Prior-year return", z_mom8 = "Two-year-prior return",
  z_init4 = "Purchase-window return", z_init2 = "Purchase-window return ($K{=}2$)",
  z_init8 = "Purchase-window return ($K{=}8$)",
  z_er_init4 = "Purchase-window return", z_er_rec4 = "Trailing return",
  z_seg_start = "First 4 quarters", z_seg_mid = "Middle quarters", z_seg_end = "Last 4 quarters",
  z_fe_mgr = "Forward E/P at manager first purchase",
  z_fe_fund = "Forward E/P at fund first purchase",
  z_fe_spell = "Forward E/P at position entry",
  z_fe_rec = "Recent forward E/P", z_eps_rev = "Recent forecast revision",
  z_ret_mgr = "Return, manager first purchase", z_ret_fund = "Return, fund first purchase",
  z_ret_spell = "Return, position entry", z_ret_rec = "Recent return",
  z_first = "First-impression return",
  zA_mono = "Monotone experienced return",
  labs_recent = "$|$Recent return$|$",
  z_first_ret_disp = "First-impression dispersion",
  z_first_ret_disp_ssn = "First-impression dispersion (seasoned)",
  z_first_eps_disp = "First-purchase earnings-yield dispersion",
  z_first_ret_disp_ann = "First-impression dispersion $\\times$ announcement",
  z_first_ret_disp_post = "First-impression dispersion $\\times$ post window",
  z_analyst_disp_ann = "Analyst-forecast dispersion $\\times$ announcement",
  z_analyst_disp_post = "Analyst-forecast dispersion $\\times$ post window",
  z_belief_disp_ann = "Belief dispersion $\\times$ announcement",
  z_belief_disp_post = "Belief dispersion $\\times$ post window",
  W_ann = "Announcement window $[-1,+1]$", W_post = "Post window $[+2,+10]$",
  news = "News", rnews = "News",
  "news:contra" = "News $\\times$ contradicts", "rnews:contraR" = "News $\\times$ contradicts",
  contra = "Contradicts the first impression", contraR = "Contradicts the first impression",
  z_lag = "Lagged belief", z_lag_gp = "Lagged belief",
  z_st_dis = "Social-media disagreement", z_st_msgs = "Social-media attention (log messages)",
  z_analyst_disp = "Analyst-forecast dispersion", z_DISP = "Analyst-forecast dispersion",
  z_belief_disp = "Belief dispersion", z_disp_idio = "Belief dispersion (idiosyncratic)",
  z_disp_fac = "Belief dispersion (factor)",
  z_PTIR = "Price-target-implied return", z_REC = "Recommendation", z_FEPS = "Forward E/P", z_EPS_REV = "EPS revision",
  S = "News shock", "S:A_f" = "News shock $\\times$ anchoring", A_f = "Anchoring",
  w_passive = "Lagged buy-and-hold weight", aw_lag_abs = "$|$Lagged active weight$|$",
  lrvol_trail = "Current volatility", logme = "Log size", logivar = "Log idiosyncratic variance",
  holding_age = "Holding age", z_n_mgr = "Number of managers",
  z_net_trade = "$|$Net trade$|$", z_perm_disp = "First-impression dispersion (permuted)")

`%||%` <- function(a, b) if (is.null(a)) b else a
`%+%`  <- function(a, b) paste0(a, b)

#  Column headers are numbered (1)..(k) and the descriptive labels in `headers`
#  go into a "Specification" row of the bottom panel.
#
#  a "% label: tab:xxx" comment followed by the tabular block alone. The float
#  wrapper, \caption, and \label live in the paper's .tex, where the caption is
#  edited; the fragment carries only the numbers, so regenerating an exhibit
#  never touches its caption. `title`/`notes`/`float`/`adjustbox` are accepted
#  for backward compatibility and documentation but are no longer emitted.
#  `overrides` renames coefficient rows for THIS table only (named character
#  vector, term -> printed label), for tables whose published row labels differ
#  from the global COEF_LABELS entry.
save_tex <- function(models, file, title = NULL, label = NULL, notes = NULL,
                     headers = names(models), keep = names(COEF_LABELS),
                     spec_label = "Specification", show_spec = TRUE, spec_rows = NULL,
                     dep_row = NULL, dep_head = NULL, within_r2 = FALSE, extra_rows = NULL,
                     float = "tbp", adjustbox = TRUE, merge_labels = FALSE,
                     overrides = NULL) {
  k <- length(models)
  cts <- lapply(models, function(m) { d <- as.data.frame(coeftable(m)); setNames(
    list(d[, 1], d[, 2], d[, 3], d[, 4], rownames(d)), c("b", "se", "t", "p", "term")) })
  terms <- unique(unlist(lapply(cts, `[[`, "term")))
  terms <- c(intersect(keep, terms), setdiff(terms, keep))
  lab_of <- function(tm) {
    if (!is.null(overrides) && tm %in% names(overrides)) return(overrides[[tm]])
    if (tm %in% names(COEF_LABELS)) COEF_LABELS[[tm]] else tm
  }
  #  merge_labels: regressors that print the same label (the same object built over
  #  a different window, say) share one row. Only legal when no column carries two
  #  of them; a collision is an error, not a silently dropped estimate.
  keys  <- if (merge_labels) vapply(terms, lab_of, character(1)) else terms
  star <- function(p) ifelse(p < .01, "$^{***}$", ifelse(p < .05, "$^{**}$", ifelse(p < .1, "$^{*}$", "")))
  body <- character()
  for (kk in unique(keys)) {
    tms <- terms[keys == kk]
    lab <- lab_of(tms[1])
    e <- t <- character(k)
    for (j in seq_len(k)) {
      i <- match(tms, cts[[j]]$term); i <- i[!is.na(i)]
      if (length(i) > 1L) stop(sprintf(
        "save_tex(%s): column %d carries %d regressors labelled '%s'; merge_labels cannot pool them",
        file, j, length(i), lab))
      if (length(i) == 1L) { e[j] <- sprintf("%.3f%s", cts[[j]]$b[i], star(cts[[j]]$p[i]))
                             t[j] <- sprintf("(%.2f)", cts[[j]]$t[i]) } else { e[j] <- t[j] <- "" }
    }
    body <- c(body, paste(lab, paste(e, collapse = " & "), sep = " & "),
              paste("", paste(t, collapse = " & "), sep = " & "))
  }
  fe_lab <- c(permno = "Stock", yq = "Quarter", fundno = "Fund", manager = "Manager",
              date = "Day", event = "Announcement")
  fe   <- sapply(models, function(m) {
    s <- gsub("\\^", " $\\\\times$ ", paste(m$fixef_vars, collapse = ", "))
    for (nm in names(fe_lab)) s <- gsub(paste0("\\b", nm, "\\b"), fe_lab[[nm]], s)
    # Paper convention for the fixed-effect cell: the time indices (quarter, day)
    # are lower-case except as the FIRST token of the cell, while entity effects
    # (Stock, Fund, Manager, Announcement) stay capitalized. So "Stock $\times$
    # quarter", "Manager, quarter", "Stock, day", but a standalone cell reads
    # "Quarter".
    s <- gsub("Quarter", "quarter", s, fixed = TRUE)
    s <- gsub("Day", "day", s, fixed = TRUE)
    s <- sub("^([a-z])", "\\U\\1", s, perl = TRUE)
    # two or more fixed effects stack on separate lines, so a multi-way cell does
    # not set the width of the whole table
    parts <- strsplit(s, ", ", fixed = TRUE)[[1]]
    if (length(parts) > 1L) s <- paste0("\\shortstack{", paste(parts, collapse = ",\\\\"), "}")
    s
  })
  nobs   <- sapply(models, function(m) formatC(m$nobs, format = "d", big.mark = ","))
  numhdr <- paste0("(", seq_len(k), ")")
  # the specification band placed directly under the coefficients: either custom
  # rows (spec_rows, each a full LaTeX row, e.g. two rows naming the window and the
  # belief) or the default single "Specification" row of column headers.
  spec_row <- if (!is.null(spec_rows)) spec_rows
              else if (show_spec) paste(c(spec_label, headers), collapse = " & ") %+% " \\\\" else NULL
  # optional bottom-panel rows so the published layouts regenerate from code: a
  # "Dependent variable" row, a within-R2 row, and free-form extra rows.
  dep_line <- if (!is.null(dep_row))
    paste(c("Dependent variable", dep_row), collapse = " & ") %+% " \\\\" else NULL
  wr2_line <- if (within_r2) {
    wr2 <- sapply(models, function(m)
      tryCatch(sprintf("%.3f", fixest::fitstat(m, "wr2")$wr2), error = function(e) ""))
    paste(c("Within $R^2$", wr2), collapse = " & ") %+% " \\\\" } else NULL
  # optional TOP dependent-variable band: spanning \multicolumn groups over the
  # numbered columns, underlined with \cmidrule, so the dependent variable of each
  # column group is read off the top of the table rather than a bottom row. Pass a
  # list of c(label, span), e.g. list(c("Offsetting churn", 3), c("Log turnover", 2)).
  dep_head_lines <- NULL
  if (!is.null(dep_head)) {
    labs  <- vapply(dep_head, function(g) g[[1]], character(1))
    spans <- vapply(dep_head, function(g) as.integer(g[[2]]), integer(1))
    if (sum(spans) != k) stop(sprintf(
      "save_tex(%s): dep_head spans sum to %d but the table has %d columns", file, sum(spans), k))
    mcols    <- sprintf("\\multicolumn{%d}{c}{%s}", spans, labs)
    span_row <- paste(c("", mcols), collapse = " & ") %+% " \\\\"
    starts   <- utils::head(cumsum(c(2L, spans)), -1L)   # first body column of each group (col 1 = label)
    ends     <- starts + spans - 1L
    cmid     <- paste0(sprintf("\\cmidrule(lr){%d-%d}", starts, ends), collapse = "")
    dep_head_lines <- c(span_row, cmid)
  }
  out <- c(sprintf("%% label: %s", label %||% "tab"),
           sprintf("\\begin{tabular}{l%s}", strrep("c", k)), "\\toprule",
           dep_head_lines,
           paste(c("", numhdr), collapse = " & ") %+% " \\\\", "\\midrule",
           paste0(body, " \\\\"), "\\midrule",
           spec_row,
           paste(c("Fixed effects", fe), collapse = " & ") %+% " \\\\",
           dep_line, extra_rows, wr2_line,
           paste(c("Observations", nobs), collapse = " & ") %+% " \\\\",
           "\\bottomrule", "\\end{tabular}")
  writeLines(out, file.path(TAB_DIR, file))
  invisible(file)
}

#  as_fragment: reduce a fully assembled table (float wrapper, adjustbox,
#  caption) to the shipped caption-free fragment -- the "% label:" comment plus
#  everything from the first \begin{tabular} through the last \end{tabular}.
#  Bespoke writers assemble their published layout as before and pass the lines
#  through this before writing, so captions in code are documentation only and
#  never ship.
as_fragment <- function(lines, label) {
  a <- grep("\\\\begin\\{tabular", lines)[1]
  b <- rev(grep("\\\\end\\{tabular", lines))[1]
  if (is.na(a) || is.na(b)) stop("as_fragment: no tabular block found")
  c(sprintf("%% label: %s", label), lines[a:b])
}

cat(sprintf("setup OK | universe: %s (%s) | base: %s | manager: %s | derived: %s | out: %s\n",
            UNIVERSE, UNIV_LABEL, BUILD_DIR, MGR_DIR, DERIV_DIR, TAB_DIR))

# Rcpp::sourceCpp sets the collation locale to "C" and does not restore it, which changes
source_cpp <- function(file, ...) {
  loc <- Sys.getlocale("LC_COLLATE")
  on.exit(if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))) Sys.setlocale("LC_COLLATE", ""), add = TRUE)
  Rcpp::sourceCpp(file, ...) }   # "" (the system default) when the saved name cannot be passed back, e.g. a non-ASCII name
