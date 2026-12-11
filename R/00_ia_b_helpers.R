# =============================================================================
#  00_ia_b_helpers.R -- shared helpers for the Internet Appendix
#  exhibits on the belief measure and early primacy (group "iab").
#
#  Sourced by the Internet Appendix A/B scripts after 00_setup.R. Contains only
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

# one regression block: "label & b1 & b2 \\" then " & (t1) & (t2) \\" for each
# term; a model without the term leaves the cell empty. `d` coefficient
# decimals, `dt` t-statistic decimals.
reg_rows <- function(models, labels, d = 3, dt = 2) {
  out <- character()
  for (v in names(labels)) {
    b <- t <- character(length(models))
    for (j in seq_along(models)) {
      ct <- coeftable(models[[j]])
      if (v %in% rownames(ct)) { b[j] <- coef_cell(ct[v, 1], ct[v, 3], d); t[j] <- t_cell(ct[v, 3], dt) }
    }
    out <- c(out, sprintf("%s & %s \\\\", labels[[v]], paste(b, collapse = " & ")),
             sprintf(" & %s \\\\", paste(t, collapse = " & ")))
  }
  out
}
# as reg_rows, but each printed row may pool several term names (the first one
# a model carries is used): rows = list("News" = c("news", "rnews"), ...)
reg_rows_pooled <- function(models, rows, d = 3, dt = 2) {
  out <- character()
  for (lab in names(rows)) {
    b <- t <- character(length(models))
    for (j in seq_along(models)) {
      ct <- coeftable(models[[j]]); v <- intersect(rows[[lab]], rownames(ct))
      if (length(v)) { v <- v[1]; b[j] <- coef_cell(ct[v, 1], ct[v, 3], d); t[j] <- t_cell(ct[v, 3], dt) }
    }
    out <- c(out, sprintf("%s & %s \\\\", lab, paste(b, collapse = " & ")),
             sprintf(" & %s \\\\", paste(t, collapse = " & ")))
  }
  out
}
row_of <- function(label, cells) sprintf("%s & %s \\\\", label, paste(cells, collapse = " & "))

# -----------------------------------------------------------------------------
#  Completed-history disagreement sample (tab:disagorigin baseline population).
#  Managers with finite static alpha, both additive components, both completed
#  return windows (entry year ret_mgr, first full year ret_mgr1), belief date at
#  least five quarters after the manager's career-first purchase; concurrent
#  funds averaged once per manager; >= 3 managers per stock-quarter. Belief and
#  component dispersions are divided by the quarter's cross-manager SD of the
#  manager means (within-quarter z-scores are invariant to it); raw_sd keeps the
#  monthly gamma = 1 SD for economic units.
#  broad = TRUE returns the broad aggregate (before requiring the table
#  controls); otherwise the common table sample of tab:disagorigin (all seven
#  columns' variables finite, degenerate quarters removed) with z_ columns.
# -----------------------------------------------------------------------------
completed_origin <- function(broad = FALSE, counts = FALSE) {
  cols <- c("manager","permno","yq","held","alpha_static","alpha_idio","alpha_fac",
            "ret_mgr","ret_mgr1","fe_mgr","ret_rec","mgr_first_ever")
  m <- read_deriv("manager_belief_panel", cols)
  n_input <- nrow(m)
  m <- m[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) &
         is.finite(ret_mgr) & is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
  m <- m[, .(a = mean(alpha_static), i = mean(alpha_idio), f = mean(alpha_fac), held = any(held),
             r0 = first(ret_mgr), r1 = first(ret_mgr1), eps = first(fe_mgr), rec = first(ret_rec)),
         by = .(manager, permno, yq)]
  cnt <- list(input_rows = n_input, mgr_rows = nrow(m), mgr_stocks = uniqueN(m$permno))
  scales <- m[, .(alpha_sd = sd(a), idio_sd = sd(i), factor_sd = sd(f)), by = yq]
  d <- m[, .(belief_disp = sd(a), disp_idio = sd(i), disp_fac = sd(f),
             first_ret_disp = sd(r0), first_ret_disp_y1 = sd(r1), first_eps_disp = sd(eps, na.rm = TRUE),
             recent_ret = first(rec), n_mgr = .N, n_mgr_held = sum(held), raw_sd = sd(a)),
         by = .(permno, yq)][n_mgr >= 3L]
  rm(m); gc(verbose = FALSE)
  stock <- read_deriv("disagreement_panel", c("permno","yq","analyst_disp"))
  d <- merge(d, stock, by = c("permno","yq"), all.x = TRUE)
  d <- merge(d, scales, by = "yq")
  d[, `:=`(belief_disp = belief_disp / alpha_sd, disp_idio = disp_idio / idio_sd, disp_fac = disp_fac / factor_sd)]
  if (counts) attr(d, "counts") <- cnt
  if (broad) return(d[])
  zs <- function(x) (x - mean(x)) / sd(x)
  needed <- c("belief_disp","disp_idio","disp_fac","first_ret_disp","first_ret_disp_y1",
              "first_eps_disp","analyst_disp","recent_ret")
  d <- d[Reduce(`&`, lapply(d[, ..needed], is.finite))]
  zvars <- setdiff(needed, "recent_ret")
  for (v in zvars) d[, (paste0("z_", v)) := zs(get(v)), by = yq]
  d[, labs_recent := zs(abs(recent_ret)), by = yq]
  d[, raw_sd_annual_bp := 1e4 * ALPHA_ANN * raw_sd]       # gamma = 1, monthly x 12, basis points
  good <- Reduce(`&`, lapply(d[, c(paste0("z_", zvars), "labs_recent"), with = FALSE], is.finite))
  d[good][]
}
