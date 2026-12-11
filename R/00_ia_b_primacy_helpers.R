# =============================================================================
#  00_ia_b_primacy_helpers.R -- small fragment helpers shared by the Internet Appendix
#  primacy-robustness scripts (group iac). Sourced after 00_setup.R.
#
#  reg_rows(): the manuscript's regression block, one row "label & coef$^{**}$ ..."
#  and one row " & (t) ..." per regressor; a column without the regressor prints
#  an empty cell. `models` is a list of fixest fits (or NULL entries), `vars` the
#  coefficient names (one per row, or a list giving the name per column), `labs`
#  the printed labels, `dt` the t-statistic decimals.
# =============================================================================
reg_rows <- function(models, vars, labs, d = 3, dt = 2) {
  out <- character()
  for (i in seq_along(labs)) {
    v <- vars[[i]]
    get1 <- function(j) {
      m <- models[[j]]; vj <- if (length(v) > 1L) v[j] else v
      if (is.null(m) || is.na(vj) || !vj %in% names(coef(m))) return(c("", ""))
      c(coef_cell(coef(m)[[vj]], tval(m, vj), d), t_cell(tval(m, vj), dt))
    }
    cells <- sapply(seq_along(models), get1)
    out <- c(out, paste0(labs[i], " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                  paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
  }
  out
}
# a row of cells from a vector of strings
tex_row <- function(lab, cells) paste0(lab, " & ", paste(cells, collapse = " & "), " \\\\")
nobs_cells <- function(models) sapply(models, function(m) if (is.null(m)) "" else big(m$nobs))
