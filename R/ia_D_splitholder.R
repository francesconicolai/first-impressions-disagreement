# =============================================================================
#  ia_D_splitholder.R -- INTERNET APPENDIX tab:splitholder: split-holder tests
#  of the origin-of-disagreement relation (universe A).
#
#  Each stock-quarter's eligible managers
#  with completed histories are divided at random into two balanced halves (ten
#  independent splits per minimum group size; seeds 580 + 100 x (2 x minimum) + k;
#  ia_D_disag.cpp). Both directions of each split are stacked; coefficients,
#  t-statistics, and within R^2 are averages over the ten splits. Quarter FE;
#  stock-and-quarter clustering. Output: output/tables/ta24_splitholder.tex.
#  Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R"); iad_cpp()

m <- iad_read("completed_managers_A", c("manager","permno","yq","za","r0"))
d <- iad_read("table_common_sample_A", c("permno","yq","n_mgr","belief_disp","first_ret_disp","analyst_disp"))
mm <- merge(m, d[, .(permno, yq)], by = c("permno","yq")); rm(m)
results <- list(); metrics <- list()
for (nmin in c(6L, 4L)) {
  keys <- d[n_mgr >= nmin]; setorder(keys, permno, yq)
  s <- merge(mm, keys[, .(permno, yq)], by = c("permno","yq")); setorder(s, permno, yq, manager)
  nc <- s[, .N, by = .(permno, yq)]; stopifnot(identical(nc$N, as.integer(keys$n_mgr)))
  keys[, `:=`(y = zs(belief_disp), x = zs(first_ret_disp)), by = yq]
  full <- dext(dfit("y", "x", keys), "x"); full[, `:=`(nmin = nmin, draw = 0L, model = "full")]; results[[length(results) + 1L]] <- full
  rel <- list()
  for (k in 1:10) {
    val <- iad_split_once(s$za, s$r0, as.integer(nc$N), as.integer(580 + 100 * nmin + k))
    a <- copy(keys[, .(permno, yq, analyst_disp)]); a[, `:=`(dispA = val[, 1], dispB = val[, 2], frdA = val[, 3], frdB = val[, 4])]
    rel[[k]] <- data.table(draw = k, belief = cor(a$dispA, a$dispB), history = cor(a$frdA, a$frdB))
    st <- rbind(a[, .(permno, yq, analyst_disp, disp = dispA, own = frdA, other = frdB)],
                a[, .(permno, yq, analyst_disp, disp = dispB, own = frdB, other = frdA)])
    for (v in c("disp","own","other","analyst_disp")) st[, (paste0("z_", v)) := zs(get(v)), by = yq]
    mods <- list(same = dfit("z_disp", "z_own", st), cross = dfit("z_disp", "z_other", st),
                 iv = dfit("z_disp", "1", st, iv = "z_own ~ z_other"), analyst = dfit("z_disp", "z_analyst_disp", st),
                 joint = dfit("z_disp", "z_other + z_analyst_disp", st))
    terms <- c(same = "z_own", cross = "z_other", iv = "fit_z_own", analyst = "z_analyst_disp", joint = "z_other")
    for (nm in names(mods)) { z <- dext(mods[[nm]], terms[[nm]]); z[, `:=`(nmin = nmin, draw = k, model = nm)]; results[[length(results) + 1L]] <- z }
  }
  threshold <- nmin; rr <- rbindlist(rel); z <- rbindlist(results)[nmin == threshold & draw > 0]
  metrics[[length(metrics) + 1L]] <- data.table(nmin = nmin, N = nrow(keys), reliability_belief = mean(rr$belief), reliability_history = mean(rr$history),
    cross_wr2 = mean(z[model == "cross", wr2]), analyst_wr2 = mean(z[model == "analyst", wr2]),
    incremental_history = mean(z[model == "joint", wr2]) - mean(z[model == "analyst", wr2]))
  say("split cohort %d: %s stock-quarters", nmin, big(nrow(keys))); rm(s); gc()
}
agg <- rbindlist(results)[, lapply(.SD, mean), by = .(nmin, model), .SDcols = c("b","t","wr2")]
mt <- rbindlist(metrics); print(agg); print(mt)
rr <- function(modname, label) { z <- agg[model == modname][match(c(6L, 4L), nmin)]
  c(paste0("\\quad ", label, " & ", fmt_num(z$b[1]), " & ", fmt_num(z$b[2]), EOL),
    paste0(" & ", t_cell(z$t[1], 1), " & ", t_cell(z$t[2], 1), EOL)) }
mm_ <- function(v, label) { z <- mt[match(c(6L, 4L), nmin)]; paste0("\\quad ", label, " & ", fmt_num(z[[v]][1]), " & ", fmt_num(z[[v]][2]), EOL) }
write_fragment("tab:splitholder", c(
  "\\begin{tabular}{lcc}", "\\toprule",
  paste0(" & $\\geq 3$ managers per half & $\\geq 2$ managers per half", EOL), "\\midrule",
  paste0("\\multicolumn{3}{l}{\\textbf{Panel A: Split-sample loadings and reliability}}", EOL),
  rr("full", "All-manager loading"), rr("same", "Same-half loading"), rr("cross", "Cross-half loading"),
  mm_("cross_wr2", "Cross-half within $R^2$"), mm_("reliability_belief", "Reliability: belief dispersion"),
  mm_("reliability_history", "Reliability: first-impression dispersion"), rr("iv", "2SLS"),
  "\\midrule[\\heavyrulewidth]",
  paste0("\\multicolumn{3}{l}{\\textbf{Panel B: Explained variation on identical samples and splits}}", EOL),
  rr("cross", "First-impression dispersion, other half"), mm_("cross_wr2", "Within $R^2$"),
  rr("analyst", "Analyst-forecast dispersion"), mm_("analyst_wr2", "Within $R^2$"),
  mm_("incremental_history", "Incremental $R^2$ from first impressions"),
  "\\midrule", paste0("Stock-quarter observations & ", big(mt[nmin == 6, N]), " & ", big(mt[nmin == 4, N]), EOL),
  "\\bottomrule", "\\end{tabular}"), "ta24_splitholder.tex")
