# =============================================================================
#  ia_C_carried.R -- INTERNET APPENDIX: the manager-carried first impression
#  on the baseline universe (held positions plus eligible zeros).
#
#  Exhibits (fragments):
#    tab:carried_inference   ta6b_carried_inference.tex   clustering, concurrent holdings,
#                            manager block bootstrap (10,000), permutation placebo (10,000)
#    tab:carried_timing      ta6d_carried_timing.tex      anchor-window timing, manager-minus-
#                            fund difference (Wald and 10,000-draw bootstrap), composition
#    tab:carried_leftcensor  ta6c_carried_leftcensor.tex  managers and stocks observed from start
#    tab:mgrearnprim         ta5_earnings_primacy.tex     forward earnings yields at the anchors
#
#  Carried sample:
#  solo manager, career-first purchase before the current fund's first holding
#  (diff_fund), at least two career funds, no concurrent holding elsewhere (held
#  rows: the manager holds the stock in exactly one fund; zero rows: in none).
#  Position-entry return: held rows, the current spell's entry; zero rows, the
#  entry of the fund's most recent holding spell, which ended before the belief
#  quarter. Static belief on the held scale (std_alpha); the inertia-free (GP)
#  belief on positive positions, winsorized and standardized on them. Stock x
#  quarter FE; clustering by stock and manager unless stated.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); setFixest_nthreads(2)
t0 <- Sys.time()
say <- function(...) { cat(sprintf("[%5.1f min] ", as.numeric(Sys.time() - t0, units = "mins")), sprintf(...), "\n", sep = ""); flush.console() }
NPERM <- as.integer(Sys.getenv("NPERM", "10000")); NBOOT <- as.integer(Sys.getenv("NBOOT", "10000"))

## ---- 1. carried sample --------------------------------------------------------------------
mb <- read_deriv("manager_belief_panel",
  c("manager","fundno","yq","permno","held","alpha_static","alpha_gp","diff_fund","n_fund_now",
    "n_career_funds","ret_mgr","ret_fund","ret_spell","ret_rec","mgr_first_ever","fund_first_ever","spell_first_ever",
    "fe_mgr","fe_fund","fe_spell"))
mb[, fundno := as.integer(fundno)]
mb <- mb[!is.na(alpha_static) & !is.na(ret_mgr) & !is.na(ret_fund) & !is.na(ret_rec) &
         (!held | (!is.na(alpha_gp) & !is.na(ret_spell)))]
seq_ok <- quote((held & n_fund_now %in% 1L) | (!held & is.na(n_fund_now)))
base_rows <- mb[diff_fund == TRUE & n_career_funds >= 2L]
d    <- base_rows[eval(seq_ok)]
conc <- base_rows[(held & n_fund_now > 1L) | (!held & n_fund_now >= 1L)]
rm(mb, base_rows); gc()

# the fund's most recent holding spell in the stock before a zero row
r4 <- build_r4f(); ib <- read_panel("ibes_signals", c("permno","yq","FEPS"))
hp <- read_panel("holdings_panel", c("fundno","permno","yq","spell_id","spell_start_yq"))
hp[, fundno := as.integer(fundno)]
sp <- hp[, .(s_start = spell_start_yq[1], s_end = max(yq)), by = .(fundno, permno, spell_id)]; rm(hp); gc()
setkey(sp, fundno, permno, s_end)
lastspell <- function(z) {
  z <- copy(z); z[, key_q := yq - 1L]
  j <- sp[z[, .(fundno, permno, s_end = key_q)], on = .(fundno, permno, s_end), roll = Inf]
  stopifnot(nrow(j) == nrow(z))
  z[, spell_first_ever := j$s_start]
  z[, ret_spell := NULL]
  z <- merge(z, r4[, .(permno, spell_first_ever = yq, ret_spell = r4f)], by = c("permno","spell_first_ever"), all.x = TRUE)
  z[, fe_spell := NULL]
  z <- merge(z, ib[, .(permno, spell_first_ever = yq, fe_spell = FEPS)], by = c("permno","spell_first_ever"), all.x = TRUE)
  z[, key_q := NULL]; z }
fix0 <- function(x) { z <- lastspell(x[held == FALSE]); h <- x[held == TRUE]
  out <- rbind(h, z, use.names = TRUE, fill = TRUE); out[!is.na(ret_spell)] }
n0 <- nrow(d); d <- fix0(d); conc <- fix0(conc)
say("carried sample: %s rows (%s held, %s zero); %s zero rows without a prior spell return",
    big(nrow(d)), big(sum(d$held)), big(sum(!d$held)), big(n0 - nrow(d)))

prep <- function(x) { x <- copy(x); std_alpha(x, col = "alpha_static", out = "z_a")
  for (v in c("ret_mgr","ret_fund","ret_spell")) x[, (paste0("z_", sub("ret_", "", v))) := zscore(get(v)), by = yq]
  x }
prepG <- function(x) { x <- copy(x[held == TRUE]); qs <- quantile(x$alpha_gp, c(.005,.995), na.rm = TRUE)
  x[, z_a := zscore(pmin(pmax(alpha_gp, qs[1]), qs[2]))]
  for (v in c("ret_mgr","ret_fund","ret_spell")) x[, (paste0("z_", sub("ret_", "", v))) := zscore(get(v)), by = yq]
  x }
F3 <- z_a ~ z_mgr + z_fund + z_spell | permno^yq
fit <- function(x, cl = ~ permno + manager) feols(F3, x, cluster = cl)
dS <- prep(d); dG <- prepG(d)
mS <- fit(dS); mG <- fit(dG)
say("baseline: static %.4f (t %.2f, N %s, managers %s) | GP %.4f (t %.2f, N %s, managers %s)",
    coef(mS)["z_mgr"], tval(mS, "z_mgr"), big(mS$nobs), big(uniqueN(dS$manager)),
    coef(mG)["z_mgr"], tval(mG, "z_mgr"), big(mG$nobs), big(uniqueN(dG$manager)))

## ---- 2. inference: clustering, concurrency, bootstrap, permutation -----------------------------
CLUS <- list(sm = ~permno + manager, s = ~permno, m = ~manager, sxq = ~permno^yq, q = ~yq)
cl <- lapply(CLUS, function(cc) list(S = summary(mS, cluster = cc), G = summary(mG, cluster = cc)))
mc <- fit(prep(conc)); mcG <- fit(prepG(conc))
say("concurrent: static %.4f (t %.2f) | GP %.4f (t %.2f)", coef(mc)["z_mgr"], tval(mc, "z_mgr"), coef(mcG)["z_mgr"], tval(mcG, "z_mgr"))
# one pass over the rows per draw from sufficient statistics of the single stock x
# quarter fixed effect, in parallel (SIM_THREADS, default all cores but one); draw d
# uses its own MT19937-64 generator seeded with {seed, d}, so results do not depend
# on the thread count. Seeds as before (bootstrap 4242, permutation 42); the earlier
# R loops used R's generator, so individual draws differ from them. Each kernel is
# checked against feols on the actual data and on one draw.
if (.Platform$OS.type == "windows" && dir.exists("C:/rtools44"))
  Sys.setenv(PATH = paste("C:/rtools44/usr/bin", "C:/rtools44/x86_64-w64-mingw32.static.posix/bin", Sys.getenv("PATH"), sep = .Platform$path.sep))
source_cpp(file.path(PKG_ROOT, "R", "ia_C_carried_sim.cpp"))
NTH <- as.integer(Sys.getenv("SIM_THREADS", max(1L, parallel::detectCores() - 1L)))
V3 <- c("z_mgr", "z_fund", "z_spell")
boot <- function(x, seed = 4242L) {                     # manager block bootstrap (carried_zeros_boot1000*.R)
  mid <- match(x$manager, unique(x$manager)) - 1L; nm <- max(mid) + 1L   # every manager of x can be drawn
  ok <- is.finite(x$z_a) & is.finite(x$z_mgr) & is.finite(x$z_fund) & is.finite(x$z_spell)   # the rows feols uses
  k <- x[ok]; k[, cid := .GRP - 1L, by = .(permno, yq)]; nc <- max(k$cid) + 1L
  X <- as.matrix(k[, ..V3])
  B <- cs_boot(k$z_a, X, k$cid, mid[ok], nc, nm, NBOOT, seed, NTH)
  b1 <- cs_fit(k$z_a, X, k$cid, nc, rep(1, nrow(k))); w0 <- cs_boot_weights(mid[ok], nm, seed, 0L)
  f1 <- coef(feols(F3, x))[V3]; f0 <- coef(feols(F3, k[rep(seq_len(nrow(k)), w0)]))[V3]
  say("bootstrap kernel check: actual %.2e, draw 0 %.2e", max(abs(b1 - f1)), max(abs(B[1, ] - f0)))
  stopifnot(max(abs(b1 - f1)) < 1e-8, max(abs(B[1, ] - f0)) < 1e-8)
  list(bb = B[, 1], bd = B[, 1] - B[, 2]) }
BS <- boot(dS); say("static bootstrap: CI [%.4f, %.4f], share > 0 %.1f%% | difference CI [%+.4f, %+.4f], share > 0 %.1f%%",
  quantile(BS$bb, .025, na.rm = TRUE), quantile(BS$bb, .975, na.rm = TRUE), 100 * mean(BS$bb > 0, na.rm = TRUE),
  quantile(BS$bd, .025, na.rm = TRUE), quantile(BS$bd, .975, na.rm = TRUE), 100 * mean(BS$bd > 0, na.rm = TRUE))
BG <- boot(dG); say("GP bootstrap: difference CI [%+.4f, %+.4f], share > 0 %.1f%%",
  quantile(BG$bd, .025, na.rm = TRUE), quantile(BG$bd, .975, na.rm = TRUE), 100 * mean(BG$bd > 0, na.rm = TRUE))
# permutation placebo: manager first-impression returns reassigned across managers within stock
b0 <- coef(mS)["z_mgr"]; dP <- copy(dS)
stopifnot(all(is.finite(dP$z_a) & is.finite(dP$z_fund) & is.finite(dP$z_spell) & is.finite(dP$ret_mgr)))
sl <- dP[, .(val = ret_mgr[1L]), by = .(permno, manager)]; setorder(sl, permno); sl[, sid := .I - 1L]   # one slot per stock-manager
bl <- sl[, .(bstart = min(sid), bcount = .N), by = permno]
dP[sl, on = .(permno, manager), sid := i.sid]
dP[, cid := .GRP - 1L, by = .(permno, yq)]; dP[, qid := .GRP - 1L, by = yq]
dP[, `:=`(yd = z_a - mean(z_a), q1 = z_fund - mean(z_fund), q2 = z_spell - mean(z_spell)), by = cid]
Qm <- cbind(dP$q1, dP$q2); Ginv <- solve(crossprod(Qm))
yt <- as.numeric(dP$yd - Qm %*% (Ginv %*% crossprod(Qm, dP$yd)))
PR <- cs_perm(yt, dP$q1, dP$q2, Ginv, dP$sid, sl$val, bl$bstart, bl$bcount, dP$cid, max(dP$cid) + 1L,
              dP$qid, max(dP$qid) + 1L, NPERM, 42L, NTH)
dP[, mpl := cs_perm_values(sid, sl$val, bl$bstart, bl$bcount, 42L, 0L)]; dP[, z_mpl := zscore(mpl), by = yq]
f0 <- coef(feols(z_a ~ z_mpl + z_fund + z_spell | permno^yq, dP))["z_mpl"]
say("permutation kernel check: actual %.2e, draw 0 %.2e", abs(PR$real - b0), abs(PR$draws[1] - f0))
stopifnot(abs(PR$real - b0) < 1e-8, abs(PR$draws[1] - f0) < 1e-8)
pb <- PR$draws
p_perm <- (1 + sum(abs(pb) >= abs(b0))) / (1 + NPERM); rm(dP, Qm, yt, sl, bl)
say("permutation: mean %.4f, max %.4f, p = %.3f", mean(pb), max(pb), p_perm)

## ---- 3. left-censoring (four-quarter buffer) ------------------------------------------------
q0 <- read_mgr("manager_fund_quarter", "yq")[, min(yq)]
car <- read_mgr("manager_careers", c("manager", "first_start"))
car[, fs_yq := as.integer(format(as.Date(first_start), "%Y")) * 4L + (as.integer(format(as.Date(first_start), "%m")) - 1L) %/% 3L]
sn <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "crsp_stock", "stocknames.parquet"), col_select = c("permno", "namedt")))
sn[, nd := as.Date(namedt)]
birth <- sn[!is.na(nd), .(begdt_yq = min(as.integer(format(nd, "%Y")) * 4L + (as.integer(format(nd, "%m")) - 1L) %/% 3L)), by = permno]
dl <- merge(merge(d, car[, .(manager, fs_yq)], by = "manager", all.x = TRUE), birth, by = "permno", all.x = TRUE)
LC <- list(mS = fit(prep(dl[fs_yq > q0 + 4L])), sS = fit(prep(dl[begdt_yq > q0 + 4L])),
           mG = fit(prepG(dl[fs_yq > q0 + 4L])), sG = fit(prepG(dl[begdt_yq > q0 + 4L])))
rm(dl, sn, birth, car); gc()

## ---- 4. timing and composition --------------------------------------------------------------
sq <- read_panel("stock_qret", c("permno","yq","qret"))[!is.na(qret)]; sq[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
rng <- sq[, .(lo = min(yq), hi = max(yq)), by = permno]; grid <- rng[, .(q = seq(lo, hi)), by = permno]
grid <- merge(grid, sq[, .(permno, q = yq, lgr)], by = c("permno","q"), all.x = TRUE); grid[is.na(lgr), lgr := 0]
setorder(grid, permno, q); grid[, cum := cumsum(lgr), by = permno]; cumtab <- grid[, .(permno, q, cum)]; rm(grid, rng, sq)
addcum <- function(x, datecol, out) { x[, qq := get(datecol)]
  x <- merge(x, setnames(copy(cumtab), c("permno","q","cum"), c("permno","qq",out)), by = c("permno","qq"), all.x = TRUE); x[, qq := NULL]; x }
tdvar <- function(x, startcol, out) { x[, s0 := get(startcol)]; x[, eq := pmin(s0 + 3L, yq)]; x[, sm1 := s0 - 1L]
  x <- addcum(x, "eq", "c_e"); x <- addcum(x, "sm1", "c_s"); x[, k := eq - s0 + 1L]
  x[, (out) := fifelse(s0 > yq, NA_real_, (c_e - c_s) * (4 / k))]; x[, c("s0","eq","sm1","c_e","c_s","k") := NULL]; x }
dt <- copy(d); dt <- tdvar(dt, "spell_first_ever", "ret_spell_td"); dt <- tdvar(dt, "fund_first_ever", "ret_fund_td"); dt <- tdvar(dt, "mgr_first_ever", "ret_mgr_td")
mfq <- read_mgr("manager_fund_quarter", c("manager","fundno","yq","mgr_start_yq")); mfq[, fundno := as.integer(fundno)]
f3 <- function(x, y, vm, vf, vs) feols(as.formula(sprintf("%s ~ %s + %s + %s | permno^yq", y, vm, vf, vs)), x, cluster = ~ permno + manager)
TD <- c("ret_mgr","ret_fund","ret_spell","ret_mgr_td","ret_fund_td","ret_spell_td")
# static belief on held + zeros: belief on the held scale and anchors standardized on the full sample
tS <- copy(dt); std_alpha(tS, col = "alpha_static", out = "z_a")
for (v in TD) tS[, (paste0("z_", v)) := zscore(get(v)), by = yq]
# inertia-free belief on positive positions (a6d_carried_timing.R): one common scale on held rows
tG <- copy(dt[held == TRUE]); qs <- quantile(tG$alpha_gp, c(.005, .995), na.rm = TRUE)
tG[, z_a := zscore(pmin(pmax(alpha_gp, qs[1]), qs[2]))]
for (v in c(TD, "ret_rec")) tG[, (paste0("z_", v)) := zscore(get(v)), by = yq]
rm(dt); gc()
KA <- list(base = c("z_ret_mgr","z_ret_fund","z_ret_spell"), local = c("z_ret_mgr","z_ret_fund_td","z_ret_spell_td"),
           all = c("z_ret_mgr_td","z_ret_fund_td","z_ret_spell_td"))
TA <- list(); TC <- list()
for (b in c("S","G")) {
  x <- if (b == "S") tS else tG
  dc <- x[!is.na(ret_fund_td) & !is.na(ret_spell_td) & !is.na(ret_mgr_td)]
  TA[[b]] <- lapply(KA, function(k) f3(dc, "z_a", k[1], k[2], k[3]))
  dc <- merge(dc, mfq, by = c("manager","fundno","yq"), all.x = TRUE); dc[, inherited := spell_first_ever < mgr_start_yq]
  TC[[b]] <- list(self = f3(dc[inherited == FALSE], "z_a", "z_ret_mgr", "z_ret_fund_td", "z_ret_spell_td"),
                  inh  = f3(dc[inherited == TRUE],  "z_a", "z_ret_mgr", "z_ret_fund_td", "z_ret_spell_td"),
                  n_self = dc[, mean(inherited == FALSE, na.rm = TRUE)])
  # holding-age profile of the manager loading, first two quarters after re-purchase
  if (b == "S") { da <- dc[inherited == FALSE]
  } else { da <- merge(x[!is.na(ret_fund_td) & !is.na(ret_spell_td)], mfq, by = c("manager","fundno","yq"), all.x = TRUE) }
  da[, bkt := cut(yq - spell_first_ever, c(-1, 1, 3, 7, Inf), labels = c("0-1","2-3","4-7","8+"))]
  TC[[b]]$age <- feols(z_a ~ i(bkt, z_ret_mgr) + bkt + z_ret_fund_td + z_ret_spell_td | permno^yq, da, cluster = ~ permno + manager)
  say("timing %s: N %s | self-initiated share %.1f%%", b, big(TA[[b]]$base$nobs), 100 * TC[[b]]$n_self)
}
wald <- function(m) { V <- vcov(m); b <- coef(m); df <- b["z_mgr"] - b["z_fund"]
  se <- sqrt(V["z_mgr","z_mgr"] + V["z_fund","z_fund"] - 2 * V["z_mgr","z_fund"]); c(dif = unname(df), t = unname(df / se), p = unname(2 * pnorm(-abs(df / se)))) }
WS <- wald(mS); WG <- wald(mG)
say("Wald manager - fund: static %+.4f (t %.2f, p %.3f) | GP %+.4f (t %.2f, p %.3f)", WS["dif"], WS["t"], WS["p"], WG["dif"], WG["t"], WG["p"])

## ---- 5. forward earnings yields at the anchors (carried_zeros_earn.R) -----------------------
e <- d[is.finite(fe_mgr) & is.finite(fe_fund) & is.finite(fe_spell)]
eS <- prep(e); for (v in c("fe_mgr","fe_fund","fe_spell")) eS[, (paste0("z_", v)) := zscore(get(v)), by = yq]
eG <- prepG(e); for (v in c("fe_mgr","fe_fund","fe_spell")) eG[, (paste0("z_", v)) := zscore(get(v)), by = yq]
E1 <- feols(z_a ~ z_fe_mgr + z_fe_fund + z_fe_spell | permno^yq, eS, cluster = ~ permno + manager)
E2 <- feols(z_a ~ z_fe_mgr + z_fe_fund + z_fe_spell + z_mgr + z_fund + z_spell | permno^yq, eS, cluster = ~ permno + manager)
E3 <- feols(z_a ~ z_fe_mgr + z_fe_fund + z_fe_spell + z_mgr + z_fund + z_spell | permno^yq, eG, cluster = ~ permno + manager)

## ---- 6. fragments -------------------------------------------------------------------------------
b_ <- function(m, v) unname(coef(m)[v]); t_ <- function(m, v) unname(tval(m, v))
cc <- function(m, v) coef_cell(b_(m, v), t_(m, v)); tc <- function(m, v, dt = 2) t_cell(t_(m, v), dt)
pairrow <- function(lab, mS_, mG_, v = "z_mgr") c(sprintf("%s & %s & %s \\\\", lab, cc(mS_, v), cc(mG_, v)),
                                                   sprintf(" & %s & %s \\\\", tc(mS_, v), tc(mG_, v)))
q2 <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
write_fragment("tab:carried_inference", c(
  "\\begin{tabular}{lcc}", "\\toprule",
  "& Static belief, & Inertia-free belief, \\\\", "& held + zeros & positive positions \\\\", "\\midrule",
  "\\multicolumn{3}{l}{\\textbf{Panel A: Alternative clustering schemes}}\\\\",
  pairrow("\\quad Stock and manager (baseline)", cl$sm$S, cl$sm$G), pairrow("\\quad Stock", cl$s$S, cl$s$G),
  pairrow("\\quad Manager", cl$m$S, cl$m$G), pairrow("\\quad Stock $\\times$ quarter", cl$sxq$S, cl$sxq$G),
  pairrow("\\quad Quarter", cl$q$S, cl$q$G),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel B: Concurrent holdings}}\\\\",
  pairrow("\\quad Sequential movers (baseline)", mS, mG), pairrow("\\quad Concurrent / sub-advisory holdings", mc, mcG),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel C: Manager bootstrap and permutation placebo, static belief}}\\\\",
  sprintf("\\quad Bootstrap 95\\%% confidence interval & $[%s,\\ %s]$ & \\\\", fmt_num(q2(BS$bb, .025)), fmt_num(q2(BS$bb, .975))),
  sprintf("\\quad Share of bootstrap draws $>0$ & %.1f\\%% & \\\\", 100 * mean(BS$bb > 0, na.rm = TRUE)),
  sprintf("\\quad Permutation placebo, $p$-value & %s & \\\\", if (p_perm < 0.001) "$<0.001$" else sprintf("%.3f", p_perm)),
  "\\midrule",
  sprintf("Observations (baseline) & %s & %s \\\\", big(mS$nobs), big(mG$nobs)),
  sprintf("Distinct managers & %s & %s \\\\", big(uniqueN(dS$manager)), big(uniqueN(dG$manager))),
  "\\bottomrule", "\\end{tabular}"), "ta6b_carried_inference.tex")

rowA <- function(lab, k) { mS_ <- TA$S[[k]]; mG_ <- TA$G[[k]]; v <- KA[[k]]
  c(sprintf("%s & %s \\\\", lab, paste(c(sapply(v, cc, m = mS_), sapply(v, cc, m = mG_)), collapse = " & ")),
    sprintf(" & %s \\\\", paste(c(sapply(v, function(z) tc(mS_, z)), sapply(v, function(z) tc(mG_, z, 1))), collapse = " & "))) }
rowC <- function(lab, mS_, mG_, v = "z_ret_mgr") c(sprintf("%s & %s & & & %s & & \\\\", lab, cc(mS_, v), cc(mG_, v)),
                                                    sprintf(" & %s & & & %s & & \\\\", tc(mS_, v), tc(mG_, v, 1)))
ci3 <- function(x) sprintf("$[%+.3f,\\ %+.3f]$", q2(x, .025), q2(x, .975))
write_fragment("tab:carried_timing", c(
  "\\begin{tabular}{lcccccc}", "\\toprule",
  " & \\multicolumn{3}{c}{Static belief, held + zeros} & \\multicolumn{3}{c}{Inertia-free belief, positive positions} \\\\",
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
  " & Manager & Fund & Position & Manager & Fund & Position \\\\", "\\midrule",
  "\\multicolumn{7}{l}{\\textbf{Panel A: Timing of anchor windows}}\\\\",
  rowA("\\quad Full four-quarter windows", "base"), rowA("\\quad Fund and position windows truncated", "local"),
  rowA("\\quad All anchor windows truncated", "all"),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{7}{l}{\\textbf{Panel B: Manager-minus-fund loading difference}}\\\\",
  sprintf("\\quad Difference in loadings & \\multicolumn{3}{c}{$%+.3f$ ($t=%.2f$, $p=%.2f$)} & \\multicolumn{3}{c}{$%+.3f$ ($t=%.2f$, $p=%.2f$)} \\\\",
          WS["dif"], WS["t"], WS["p"], WG["dif"], WG["t"], WG["p"]),
  sprintf("\\quad Manager bootstrap, 95\\%% CI & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", ci3(BS$bd), ci3(BG$bd)),
  sprintf("\\quad Share of bootstrap draws $>0$ & \\multicolumn{3}{c}{%.1f\\%%} & \\multicolumn{3}{c}{%.1f\\%%} \\\\",
          100 * mean(BS$bd > 0, na.rm = TRUE), 100 * mean(BG$bd > 0, na.rm = TRUE)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{7}{l}{\\textbf{Panel C: Position origin and re-entry timing}}\\\\",
  rowC("\\quad Self-initiated re-purchases", TC$S$self, TC$G$self), rowC("\\quad Inherited on arrival", TC$S$inh, TC$G$inh),
  rowC("\\quad Re-purchase window (holding age 0--1)", TC$S$age, TC$G$age, "bkt::0-1:z_ret_mgr"),
  "\\bottomrule", "\\end{tabular}"), "ta6d_carried_timing.tex")

lcrow <- function(lab, mS_, mG_) c(sprintf("%s & %s & %s & %s & %s \\\\", lab, cc(mS_, "z_mgr"), big(mS_$nobs), cc(mG_, "z_mgr"), big(mG_$nobs)),
                                   sprintf(" & %s & & %s & \\\\", tc(mS_, "z_mgr"), tc(mG_, "z_mgr")))
write_fragment("tab:carried_leftcensor", c(
  "\\begin{tabular}{lcccc}", "\\toprule",
  " & Static belief, & & Inertia-free belief, & \\\\", " & held + zeros & $N$ & positive positions & $N$ \\\\", "\\midrule",
  lcrow("Baseline sample", mS, mG), lcrow("Managers observed from career start", LC$mS, LC$mG),
  lcrow("Stocks observed from listing", LC$sS, LC$sG),
  "\\bottomrule", "\\end{tabular}"), "ta6c_carried_leftcensor.tex")

EM <- list(E1, E2, E3)
erow <- function(lab, v) { b <- sapply(EM, function(m) if (v %in% names(coef(m))) cc(m, v) else "")
  t <- sapply(EM, function(m) if (v %in% names(coef(m))) tc(m, v) else "")
  c(sprintf("%s & %s \\\\", lab, paste(b, collapse = " & ")), sprintf("& %s \\\\", paste(t, collapse = " & "))) }
write_fragment("tab:mgrearnprim", c(
  "\\begin{tabular}{lccc}", "\\toprule",
  " & (1) & (2) & (3) \\\\", "Sample & Held + zeros & Held + zeros & Held \\\\", "Belief & Static & Static & Inertia-free \\\\",
  "Specification & Earnings only & $+$ Return anchors & $+$ Return anchors \\\\", "\\midrule",
  erow("Forward E/P at manager first purchase", "z_fe_mgr"), erow("Forward E/P at fund first purchase", "z_fe_fund"),
  erow("Forward E/P at position entry", "z_fe_spell"), erow("Manager first-impression return", "z_mgr"),
  erow("Fund first-impression return", "z_fund"), erow("Position-entry return", "z_spell"),
  "\\midrule",
  "Fixed effects & Stock $\\times$ quarter & Stock $\\times$ quarter & Stock $\\times$ quarter \\\\",
  sprintf("Observations & %s \\\\", paste(sapply(EM, function(m) big(m$nobs)), collapse = " & ")),
  "\\bottomrule", "\\end{tabular}"), "ta5_earnings_primacy.tex")
say("done")
