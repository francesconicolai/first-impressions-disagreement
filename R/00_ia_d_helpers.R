# =============================================================================
#  00_ia_d_helpers.R -- shared helpers for the Internet Appendix exhibits on the
#  manager-carried first impression and on disagreement.
#  Sourced by the Internet Appendix D scripts after 00_setup.R; runs nothing by itself.
#
#  IAD_CACHE holds the stock-quarter and manager panels that 08_build_disag_extensions.R
#  constructs from the derived and build panels (it is rebuilt by that script).
#  Francesco Nicolai & Simona Risteska
# =============================================================================
setDTthreads(2); setFixest_nthreads(2); arrow::set_cpu_count(2)
IAD_CACHE <- file.path(DERIV_DIR, "v5_iad")
dir.create(IAD_CACHE, showWarnings = FALSE, recursive = TRUE)
iad_file  <- function(name) file.path(IAD_CACHE, paste0(name, ".parquet"))
iad_read  <- function(name, cols = NULL) {
  f <- iad_file(name)
  if (!file.exists(f)) stop("missing ", f, ": run 08_build_disag_extensions.R first")
  x <- if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = dplyr::all_of(cols))
  setDT(x); x[] }
iad_write <- function(x, name) { arrow::write_parquet(x, iad_file(name)); invisible(x) }
# manager belief panel of a named universe (A: held + eligible zeros; HELD: positive positions)
iad_mb_path <- function(u) file.path(DERIV_DIR, paste0("manager_belief_panel", if (u == "HELD") "" else paste0("_", u), ".parquet"))
iad_read_mb <- function(u, cols) { x <- arrow::read_parquet(iad_mb_path(u), col_select = dplyr::all_of(cols)); setDT(x); x[] }

iad_t0 <- Sys.time()
say <- function(...) { cat(sprintf("[%5.1f min] ", as.numeric(Sys.time() - iad_t0, units = "mins")), sprintf(...), "\n", sep = ""); flush.console() }
zs  <- function(x) (x - mean(x)) / sd(x)                 # plain z-score
EOL <- " \\\\"
# significance stars from a p-value (from fixest p-values)
pstars <- function(p) ifelse(p < .01, "$^{***}$", ifelse(p < .05, "$^{**}$", ifelse(p < .1, "$^{*}$", "")))
pcell  <- function(b, p, d = 3) paste0(fmt_num(b, d), pstars(p))
# regression on a stock-quarter panel: quarter FE by default, two-way (stock, quarter) clustering
dfit <- function(y, x, d, fe = "yq", iv = NULL) {
  f <- paste(y, "~", x, "|", fe); if (!is.null(iv)) f <- paste(f, "|", iv)
  m <- feols(as.formula(f), d, cluster = ~ permno + yq, fixef.tol = 1e-10); stopifnot(nobs(m) == nrow(d)); m }
dext <- function(m, v) { co <- unname(coeftable(m)[v, ])
  data.table(term = v, b = co[1], se = co[2], t = co[3], p = co[4], N = nobs(m),
             wr2 = tryCatch(fitstat(m, "wr2")$wr2, error = function(e) NA_real_)) }
# Rcpp helpers (permutation, split halves, dispersion statistics)
iad_cpp <- function() {
  if (exists("iad_permute_dispersion", mode = "function")) return(invisible())
  if (.Platform$OS.type == "windows" && dir.exists("C:/rtools44"))
    Sys.setenv(PATH = paste("C:/rtools44/usr/bin", "C:/rtools44/x86_64-w64-mingw32.static.posix/bin", Sys.getenv("PATH"), sep = .Platform$path.sep))
  source_cpp(file.path(PKG_ROOT, "R", "ia_D_disag.cpp"), env = globalenv())
}

# Random-date placebo kernel (ia_D_placebo_sim.cpp): exact fixed-effect
# projections prepared once; only the placebo regressor is recomputed in each draw.
iad_pl_cpp <- function() {
  if (exists("pl_run", mode = "function")) return(invisible())
  if (.Platform$OS.type == "windows" && dir.exists("C:/rtools44"))
    Sys.setenv(PATH = paste("C:/rtools44/usr/bin", "C:/rtools44/x86_64-w64-mingw32.static.posix/bin", Sys.getenv("PATH"), sep = .Platform$path.sep))
  source_cpp(file.path(PKG_ROOT, "R", "ia_D_placebo_sim.cpp"), env = globalenv())
}
# One fixed-effect specification on the regression rows: quarter effects (two_way = FALSE)
# or stock and quarter effects, with the dependent variable y and optional controls C.
iad_pl_spec <- function(y, stock, quarter, two_way, C = NULL) {
  q <- match(quarter, sort(unique(quarter))) - 1L; nq <- tabulate(q + 1L)
  if (two_way) {
    s <- match(stock, unique(stock)) - 1L; ns <- tabulate(s + 1L)
    A <- Matrix::sparseMatrix(i = s + 1L, j = q + 1L, x = 1, dims = c(length(ns), length(nq)))
    K <- as.matrix(Matrix::Diagonal(x = nq) - Matrix::t(A) %*% Matrix::Diagonal(x = 1 / ns) %*% A)
    Kinv <- solve(K[-1, -1, drop = FALSE])
  } else { s <- integer(length(q)); ns <- 1; Kinv <- numeric(0) }
  sp <- list(two_way = two_way, T = length(nq), S = length(ns), q = q, s = s, nq = as.numeric(nq), ns = as.numeric(ns), Kinv = as.numeric(Kinv))
  sp$yd <- pl_demean(y, sp)
  if (is.null(C)) { sp$p <- 0L; sp$Cd <- numeric(0); sp$H <- numeric(0); sp$ry <- sp$yd } else {
    Cd <- apply(as.matrix(C), 2, pl_demean, spec = sp); H <- solve(crossprod(Cd))
    sp$p <- ncol(Cd); sp$Cd <- as.numeric(Cd); sp$H <- as.numeric(H); sp$ry <- as.numeric(sp$yd - Cd %*% (H %*% crossprod(Cd, sp$yd))) }
  sp }
