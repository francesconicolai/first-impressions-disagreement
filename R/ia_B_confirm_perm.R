# =============================================================================
#  ia_B_confirm_perm.R -- within-stock-quarter permutation test for the
#  contradiction interaction of IA Table tab:confirmatory (EPS-news sample).
#  The contradiction flag is reshuffled across managers within each
#  stock-quarter cell, and the within-cell OLS coefficient on news x contradicts
#  (controlling for the contradiction indicator and the lagged belief; cell fixed
#  effects, no manager effects) is re-estimated. 10,000 draws by default
#  (CONFIRM_PERM_DRAWS), seed 414; two-sided p = (1 + #|perm| >= |real|) / (draws + 1).
#
#  The sample is the one ia_B_updating.R builds for the table: its panel and
#  EPS-sample lines are evaluated here (the tab:overreact block is skipped), so
#  the two cannot diverge. The draws run in C++ (ia_B_confirm_perm.cpp) from
#  sufficient statistics on integer cell blocks, in parallel with OpenMP; each
#  draw has its own generator (MT19937-64 seeded with {414, draw}), so the result
#  does not depend on the number of threads (CONFIRM_PERM_THREADS, default all
#  cores but one). The real coefficient and three draws are checked against a
#  run used one sequential generator, so individual draws differ from it.)
#  Output: output/v5_iab/confirm_permutation.csv and the p-value on the console.
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
t_start <- Sys.time()
src <- readLines("ia_B_updating.R")
i_over <- grep("^## ---- tab:overreact", src); i_conf <- grep("^## ---- tab:confirmatory", src)
i_e    <- grep("^e  <- mb\\[eval\\(base\\) & is.finite\\(news\\)\\]", src)
stopifnot(length(i_over) == 1L, length(i_conf) == 1L, length(i_e) == 1L, i_over < i_conf, i_conf < i_e)
keep <- c(seq_len(i_over - 1L), i_conf:i_e)
keep <- keep[!grepl("^r4 <- build_r4f\\(\\)", src[keep])]          # forward returns: tab:overreact only
eval(parse(text = src[keep]))
cat(sprintf("sample built in %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

## ---- permutation frame: integer stock-quarter cells with at least two managers ----
p <- e[, .(permno, yq, dz_static, news, contra, z_lag)]
rm(e, mb); gc(verbose = FALSE)
p[, n := .N, by = .(permno, yq)]; p <- p[n >= 2L][, n := NULL]
setorder(p, permno, yq)                                             # rows of a cell are contiguous
p[, cell := rleid(permno, yq)]
stopifnot(max(p[, max(news) - min(news), by = cell]$V1) < 1e-12)   # news is constant within a cell
p[, `:=`(Y = dz_static - mean(dz_static), Z = z_lag - mean(z_lag)), by = cell]
counts <- p[, .N, by = cell]$N

## ---- the C++ kernel -------------------------------------------------------------
if (.Platform$OS.type == "windows" && dir.exists("C:/rtools44"))
  Sys.setenv(PATH = paste("C:/rtools44/usr/bin", "C:/rtools44/x86_64-w64-mingw32.static.posix/bin", Sys.getenv("PATH"), sep = .Platform$path.sep))
source_cpp(file.path(PKG_ROOT, "R", "ia_B_confirm_perm.cpp"))
ND <- as.integer(Sys.getenv("CONFIRM_PERM_DRAWS", "10000")); SEED <- 414L
TH <- as.integer(Sys.getenv("CONFIRM_PERM_THREADS", max(1L, parallel::detectCores() - 1L)))
t_perm <- Sys.time()
ans <- cp_permute(p$Y, p$Z, p$news, as.integer(p$contra), as.integer(counts), ND, SEED, TH)
perm <- ans$draws; real <- ans$real
cat(sprintf("%d draws on %d threads in %.1f s\n", ND, ans$threads, as.numeric(difftime(Sys.time(), t_perm, units = "secs"))))

## ---- validation: the kernel against direct least squares --------------------------
direct <- function(flag) { fd <- flag - ave(flag, p$cell)
  X <- cbind(p$news * fd, fd, p$Z); unname(solve(crossprod(X), crossprod(X, p$Y))[1]) }
val <- data.table(draw = c(NA, 0:2), cpp = c(real, perm[1:3]),
                  R = c(direct(as.numeric(p$contra)),
                        sapply(0:2, function(k) direct(as.numeric(cp_draw_flag(p$Y, p$Z, p$news, as.integer(p$contra),
                                                                                as.integer(counts), k, SEED))))))
val[, error := abs(cpp - R)]; print(val)
stopifnot(max(val$error) < 1e-10 * max(1, abs(val$R)))

pval <- (1 + sum(abs(perm) >= abs(real))) / (ND + 1)
cat(sprintf("confirmatory permutation: real %+.5f | perm mean %+.5f sd %.5f | draws %d | two-sided p = %.3f | N %s | cells %s\n",
            real, mean(perm), sd(perm), ND, pval, big(nrow(p)), big(length(counts))))
dir.create(file.path(PKG_ROOT, "output", "v5_iab"), showWarnings = FALSE, recursive = TRUE)
fwrite(data.table(real = real, perm_mean = mean(perm), perm_sd = sd(perm), draws = ND, seed = SEED,
                  p_two_sided = pval, N = nrow(p), cells = length(counts)),
       file.path(PKG_ROOT, "output", "v5_iab", "confirm_permutation.csv"))
fwrite(data.table(draw = seq_len(ND) - 1L, b = perm), file.path(PKG_ROOT, "output", "v5_iab", "confirm_permutation_draws.csv"))
cat(sprintf("total %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
