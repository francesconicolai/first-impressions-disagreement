# =============================================================================
#  ia_F_universe_comparison.R -- INTERNET APPENDIX tab:main_universe_comparison:
#  main results with and without zero positions.
#
#  The table repeats cells of other exhibits, so it is assembled from the
#  fragments that the generators of those exhibits write (output/tables), not
#  re-estimated: each cell is the coefficient and t-statistic that the cited
#  table prints, for the baseline table (column 1) and its positive-position
#  twin (column 2). The two derived rows are computed from those cells:
#  explained variation = 100 x the univariate within R^2 of first-impression
#  dispersion in tab:originvar(_held); incremental = 100 x its incremental within
#  R^2. The positive-position belief-dispersion magnitude (bp per SD, gamma = 1,
#  monthly x 12) is computed by ia_F_held_origin.R in the design of
#  tab:magnitudes ("Origin of disagreement", column 2) and read from
#  output/v5_iae/magnitude_origin_held.csv; the baseline value is that table's cell.
#
#  Needs (fragments): tab:validation, tab:primacy, tab:recency, tab:disagorigin,
#  tab:originvar, tab:magnitudes, tab:offsetting, tab:announcements, tab:noninfo,
#  tab:miller_reg and their _held twins; run it after all of their generators.
#  Output: output/tables/ta_main_universe_comparison.tex
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_e_helpers.R")

frag_index <- local({
  fs <- list.files(IAE_TAB_DIR, pattern = "[.]tex$", full.names = TRUE)
  labs <- vapply(fs, function(f) { l <- readLines(f, n = 1L, warn = FALSE); m <- regmatches(l, regexpr("tab:[A-Za-z0-9_]+", l))
    if (length(m) && grepl("^%\\s*label:", l)) m else NA_character_ }, "")
  setNames(fs[!is.na(labs)], labs[!is.na(labs)]) })
frag_rows <- function(label) {
  f <- frag_index[label]; if (is.na(f)) stop("no fragment for ", label, " in ", IAE_TAB_DIR)
  x <- trimws(readLines(f, warn = FALSE)); x <- x[grepl("&", x)]
  lapply(strsplit(sub("\\s*\\\\\\\\\\s*$", "", x), "&", fixed = TRUE), trimws) }
# cell (coefficient, t) of the k-th data column in the row whose label is `row` (n-th match)
cell_of <- function(label, row, k, nth = 1L) {
  R <- frag_rows(label); hit <- which(sub("^\\\\quad\\s+", "", vapply(R, `[`, "", 1)) == sub("^\\\\quad\\s+", "", row))
  if (length(hit) < nth) stop(sprintf("row '%s' not found in %s", row, label))
  i <- hit[nth]; c(R[[i]][k + 1L], R[[i + 1L]][k + 1L]) }
pct_of <- function(label, k) { R <- frag_rows(label); i <- which(vapply(R, `[`, "", 1) == "First-impression dispersion")[1]
  sprintf("%.1f", 100 * as.numeric(R[[i]][k + 1L])) }

rowpair <- function(result, src_a, src_h, a, h)
  c(paste0(result, " & ", src_a, " & ", src_h, " & ", a[1], " & ", h[1], EOL), paste0(" & & & ", a[2], " & ", h[2], EOL))
both <- function(result, lab, row, k, ref = NULL, nth = 1L) {
  sa <- sprintf("\\ref{tab:%s}, %s", lab, if (is.null(ref)) k else ref)
  sh <- sprintf("\\ref{tab:%s_held}, %s", lab, if (is.null(ref)) k else ref)
  rowpair(result, sa, sh, cell_of(paste0("tab:", lab), row, k, nth), cell_of(paste0("tab:", lab, "_held"), row, k, nth)) }

mh <- fread(file.path(IAE_OUT, "magnitude_origin_held.csv"))
mag_h <- c(coef_cell(mh$b, mh$t, 1), t_cell(mh$t))
mag_a <- cell_of("tab:magnitudes", "Origin of disagreement", 2)

FI <- "First-impression dispersion"
lines <- c("\\begin{tabular}{lllcc}", "\\toprule",
  paste0(" & \\multicolumn{2}{c}{Source table (column)} & \\shortstack{Including\\\\eligible zeros} & \\shortstack{Positive\\\\positions only}", EOL),
  "\\cmidrule(lr){2-3}",
  paste0("Result & Baseline & Positive positions & (1) & (2)", EOL), "\\midrule",
  "\\multicolumn{5}{l}{\\textbf{Panel A: Recovered beliefs and personal histories}}\\\\",
  both("Perceived alpha on the price-target return", "validation", "Price-target-implied return", 2, ref = "B2"),
  both("First-impression return, four quarters", "primacy", "First-impression return", 1),
  both("\\quad eight quarters", "primacy", "First-impression return", 2),
  both("Recent return, full controls", "recency", "Trailing return", 4),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{5}{l}{\\textbf{Panel B: Origins and magnitude of disagreement}}\\\\",
  both(FI, "disagorigin", FI, 1),
  both("\\quad with expectations controls", "disagorigin", FI, 3),
  both("\\quad with stock and quarter effects", "disagorigin", FI, 6),
  both("First-full-year dispersion", "disagorigin", "First-full-year dispersion", 5),
  paste0("Explained variation (per cent) & \\ref{tab:originvar} & \\ref{tab:originvar_held} & ", pct_of("tab:originvar", 1), " & ", pct_of("tab:originvar_held", 1), EOL),
  paste0("Incremental explained variation (pp) & \\ref{tab:originvar} & \\ref{tab:originvar_held} & ", pct_of("tab:originvar", 2), " & ", pct_of("tab:originvar_held", 2), EOL),
  rowpair("Belief-dispersion increase (annual bp)", "\\ref{tab:magnitudes}", "note", mag_a, mag_h),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{5}{l}{\\textbf{Panel C: Trading, volatility and earnings news}}\\\\",
  both("Offsetting churn", "offsetting", FI, 1),
  both("Turnover, full controls", "offsetting", FI, 5),
  both("Announcement-turnover interaction", "announcements", "First-impression dispersion $\\times$ announcement", 1),
  both("Future volatility on first-impression dispersion", "noninfo", FI, 2),
  both("\\quad on belief dispersion", "noninfo", "Belief dispersion", 1),
  both("Future earnings news on first-impression dispersion", "noninfo", FI, 4),
  both("\\quad on belief dispersion", "noninfo", "Belief dispersion", 3),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{5}{l}{\\textbf{Panel D: Subsequent returns}}\\\\",
  both(FI, "miller_reg", "Predetermined first-impression dispersion", 1),
  both("\\quad $\\times$ declining breadth", "miller_reg", "\\quad $\\times$ declining breadth", 1),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:main_universe_comparison", lines, "ta_main_universe_comparison.tex")
