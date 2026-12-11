# =============================================================================
#  ia_A_data_construction.R -- Internet Appendix Table IA.1: sample construction.
#
#  The stage-by-stage counts of how the analysis panels are built: the holdings
#  funnel (cleaned -> diversified equity), the manager coverage (the MFLINKS link
#  rate), the solo-managed manager-stock-quarter belief frame, the disagreement
#  sample, and the Morningstar crosswalk coverage.
#
#  Output: output/tables/t0_construction.tex
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
cm <- function(x) formatC(x, format = "d", big.mark = ",")

apU <- read_panel("alpha_panel", c("fundno","yq","permno","n_holdings","held"))
ap  <- apU[held == TRUE]                       # held positions; the zero-weight rows are counted separately below
# The cleaned holdings panel BEFORE the factor-beta merge: alpha_panel is an inner
# join on factor_betas, which requires 24 monthly returns, so it is already a
# smaller universe. Report both, since the drop is not random.
hp  <- read_panel("holdings_panel", c("fundno","yq","permno"))
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager"))
# disagreement population of tab:disagorigin (completed_origin() in
# 00_ia_b_helpers.R).
source("00_ia_b_helpers.R")
dp  <- completed_origin(broad = TRUE, counts = TRUE); cnt <- attr(dp, "counts")
car <- read_mgr("manager_careers", c("manager","n_funds"))
xw  <- tryCatch(read_mgr("xwalk_ms_crsp", c("SecId","wficn","method")), error = function(e) NULL)

div <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
zer <- apU[held == FALSE & n_holdings %between% c(MIN_HOLD, MAX_HOLD)]   # zero-weight universe rows (A/B only)
fq_all <- unique(div[, .(fundno, yq)])
fq_mgr <- merge(fq_all, unique(mfq[, .(fundno, yq)]), by = c("fundno","yq"))
cov_fq <- nrow(fq_mgr) / nrow(fq_all)
yr <- range(ap$yq) %/% 4

cat(sprintf("\nsample %d-%d | cleaned %s obs / %s funds / %s stocks\n", yr[1], yr[2],
            cm(nrow(ap)), cm(uniqueN(ap$fundno)), cm(uniqueN(ap$permno))))
cat(sprintf("manager coverage of belief fund-quarters: %.0f%%\n", 100 * cov_fq))
cat(sprintf("completed manager-stock-quarters %s | disagreement stock-qtrs %s (mean %.0f mgrs)\n",
            cm(cnt$mgr_rows), cm(nrow(dp)), mean(dp$n_mgr)))

R3 <- function(lab, a, b, c) sprintf("%s & %s & %s & %s \\\\", lab, a, b, c)
# bold panel headers separated by heavy rules, as in the manuscript
sec <- function(t, first = FALSE) c(if (!first) "\\midrule[\\heavyrulewidth]",
                                    sprintf("\\multicolumn{4}{l}{\\textbf{%s}}\\\\", t))

rowsA <- c(
  sec("Panel A: Holdings (fund-stock-quarter)", first = TRUE),
  R3("\\quad Cleaned U.S.-equity holdings", cm(uniqueN(hp$fundno)), cm(uniqueN(hp$permno)), cm(nrow(hp))),
  R3("\\quad \\dots\\ with an estimated factor model", cm(uniqueN(ap$fundno)), cm(uniqueN(ap$permno)), cm(nrow(ap))),
  R3("\\quad Diversified equity (10--499 holdings)", cm(uniqueN(div$fundno)), cm(uniqueN(div$permno)), cm(nrow(div))),
  # the baseline universe: diversified-equity positions plus eligible zero positions
  if (nrow(zer)) R3("\\quad Including eligible zero positions",
                    cm(uniqueN(c(div$fundno, zer$fundno))), cm(uniqueN(c(div$permno, zer$permno))),
                    cm(nrow(div) + nrow(zer))) else character())
rowsB <- c(
  sec("Panel B: Manager coverage"),
  R3("\\quad Belief fund-quarters", "", "", cm(nrow(fq_all))),
  R3(sprintf("\\quad \\dots\\ with a named manager (%.0f\\%%)", 100 * cov_fq), "", "", cm(nrow(fq_mgr))),
  R3("\\quad Distinct managers", "", "", cm(uniqueN(mfq$manager))),
  # completed-history manager-stock-quarters (concurrent funds averaged once per
  # manager, both return windows complete), before the three-manager screen
  R3("\\quad Completed manager-stock-quarters", "", cm(cnt$mgr_stocks), cm(cnt$mgr_rows)))
rowsC <- c(
  sec("Panel C: Disagreement sample (stock-quarter)"),
  R3(sprintf("\\quad Stock-quarters with $\\geq %d$ managers", MIN_MGR), "", cm(uniqueN(dp$permno)), cm(nrow(dp))),
  R3("\\quad \\quad mean managers per stock-quarter", "", "", sprintf("%.0f", mean(dp$n_mgr))))
rowsD <- if (!is.null(xw)) c(
  sec("Panel D: Morningstar crosswalk"),
  R3("\\quad Morningstar share classes matched to CRSP", "", "", cm(nrow(xw))),
  R3(sprintf("\\quad \\dots\\ linked to a fund number (%.0f\\%%)", 100 * mean(!is.na(xw$wficn))), "", "", cm(sum(!is.na(xw$wficn)))),
  R3("\\quad Managers with dated tenure spells", "", "", cm(uniqueN(car$manager)))) else character()

out <- c("\\begin{table}[htbp]\\centering",
  "\\begin{tabular}{lrrr}", "\\toprule",
  "Construction stage & Funds & Stocks & Count \\\\", "\\midrule",
  rowsA, rowsB, rowsC, rowsD, "\\bottomrule", "\\end{tabular}",
  sprintf("\\caption{\\label{tab:construction} {\\color{ChadRed} Sample construction, %d--%d.}\\\\", yr[1], yr[2]),
  paste0("\\footnotesize Stage-by-stage counts of the panels built in Internet Appendix~\\ref{app:data}. Holdings are cleaned Thomson s12 equity positions matched to CRSP; the second row adds the requirement that the stock have an estimated factor model (twenty-four monthly returns), which the inversion needs; diversified equity keeps fund-quarters with ",
    MIN_HOLD, "--", MAX_HOLD, " identified stocks. Manager coverage is the share of belief fund-quarters that the MFLINKS link resolves to a named Morningstar manager. The manager-stock-quarter frame keeps solo-managed fund-quarters; the disagreement sample keeps stock-quarters held by at least ", MIN_MGR, " solo-managed, manager-matched funds. Counts are over the full ", yr[1], "--", yr[2], " sample.}"),
  "\\end{table}")
writeLines(as_fragment(out, "tab:construction"), file.path(TAB_DIR, "t0_construction.tex"))
cat(sprintf("-> t0_construction.tex\n"))
