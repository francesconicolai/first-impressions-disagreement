// ia_D_placebo_sim.cpp -- random entry (or initiation) dates on the same stock:
// the placebo kernels of IA Table tab:placebo_entry (ia_D_placebo_entry.R) and of the
// analyst initiation-date placebo (ia_D_analyst.R).
//
// Each draw gives every pair (manager or analyst x stock) a first-impression return
// drawn uniformly from the stock's own return history, recomputes the cross-sectional SD
// within each group (stock-quarter), standardizes it within quarter, and computes the
// loading of the (fixed) dependent variable on it under two fixed-effect specifications
// (A: quarter; D: stock and quarter), without and with fixed controls.
// Only the regressor changes across draws, so everything else is prepared once in R:
//   nc loading = y_d'z / (z'M z),   c loading = r_y'z / (z'M z - (C_d'z)' H (C_d'z)),
// with y_d = M y, C_d = M C, H = (C_d'C_d)^-1 and r_y = y_d - C_d H C_d'y_d.
// M for quarter effects subtracts quarter means. M for stock and quarter effects is exact
// (no iteration): demean within stock, then remove the quarter dummies (first quarter
// dropped) with Kinv = (Q'M_s Q)^-1, i.e. M v = M_s v - M_s Q Kinv Q'M_s v.
// Draw d uses std::mt19937_64 seeded with seed_seq{seed, d}, so results do not depend on
// the number of OpenMP threads.
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <random>
#include <vector>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

struct Spec {                       // one fixed-effect specification on the regression rows
  bool two_way; int T, S;           // quarters, stocks
  std::vector<int> q, s; std::vector<double> nq, ns, Kinv;   // Kinv: (T-1) x (T-1), column-major
  std::vector<double> yd, ry, Cd, H; int p;                 // Cd: n x p column-major; H: p x p
};

static void demean(const Spec& F, const double* v, double* out, int n, std::vector<double>& ws) {
  // ws needs max(T, S) * 2 + T doubles
  double* qm = ws.data(); double* sm = qm + F.T; double* g = sm + F.S;
  if (!F.two_way) {
    std::fill(qm, qm + F.T, 0.); for (int i = 0; i < n; i++) qm[F.q[i]] += v[i];
    for (int t = 0; t < F.T; t++) qm[t] /= F.nq[t];
    for (int i = 0; i < n; i++) out[i] = v[i] - qm[F.q[i]]; return; }
  std::fill(sm, sm + F.S, 0.); for (int i = 0; i < n; i++) sm[F.s[i]] += v[i];
  for (int s = 0; s < F.S; s++) sm[s] /= F.ns[s];
  std::fill(qm, qm + F.T, 0.);
  for (int i = 0; i < n; i++) { out[i] = v[i] - sm[F.s[i]]; qm[F.q[i]] += out[i]; }   // qm = Q'M_s v
  const int T1 = F.T - 1; std::fill(g, g + F.T, 0.);
  for (int a = 0; a < T1; a++) { double acc = 0; for (int b = 0; b < T1; b++) acc += F.Kinv[a + (size_t)T1 * b] * qm[b + 1]; g[a + 1] = acc; }
  std::fill(sm, sm + F.S, 0.); for (int i = 0; i < n; i++) sm[F.s[i]] += g[F.q[i]];
  for (int s = 0; s < F.S; s++) sm[s] /= F.ns[s];
  for (int i = 0; i < n; i++) out[i] -= g[F.q[i]] - sm[F.s[i]];
}

static Spec make_spec(List L) {
  Spec F; F.two_way = as<bool>(L["two_way"]); F.T = as<int>(L["T"]); F.S = as<int>(L["S"]);
  IntegerVector q = L["q"], s = L["s"]; NumericVector nq = L["nq"], ns = L["ns"], K = L["Kinv"];
  F.q.assign(q.begin(), q.end()); F.s.assign(s.begin(), s.end()); F.nq.assign(nq.begin(), nq.end());
  F.ns.assign(ns.begin(), ns.end()); F.Kinv.assign(K.begin(), K.end()); return F;
}

// exported demeaning, used in R to prepare y_d and C_d with the same operator
// [[Rcpp::export]]
NumericVector pl_demean(NumericVector v, List spec) {
  Spec F = make_spec(spec); const int n = v.size(); std::vector<double> ws(2 * (size_t)std::max(F.T, F.S) + F.T), x(v.begin(), v.end());
  NumericVector out(n); demean(F, x.data(), out.begin(), n, ws); return out;
}

struct Pl {
  std::vector<double> r4, truth, given; std::vector<int> off, np, rpair, rgid, gq, okg; int G, TQ, ngiven = 0;
};

// group SDs and within-quarter standardized dispersion z on the regression rows; returns
// false if any regression row is not finite (the regression sample would change)
static bool draw_z(const Pl& P, int seed, int d, std::vector<double>& val, std::vector<double>& s1, std::vector<double>& s2,
                   std::vector<double>& cnt, std::vector<double>& disp, std::vector<double>& qs, std::vector<double>& z) {
  const int NP = P.off.size();
  if (d < 0) std::copy(P.truth.begin(), P.truth.end(), val.begin());
  else if (P.ngiven > 0) std::copy(P.given.begin() + (size_t)NP * d, P.given.begin() + (size_t)NP * (d + 1), val.begin());
  else { std::seed_seq sq{(unsigned)seed, (unsigned)d}; std::mt19937_64 rng(sq);
    for (int p = 0; p < NP; p++) { std::uniform_int_distribution<int> U(0, P.np[p] - 1); val[p] = P.r4[P.off[p] + U(rng)]; } }
  std::fill(s1.begin(), s1.end(), 0.); std::fill(s2.begin(), s2.end(), 0.); std::fill(cnt.begin(), cnt.end(), 0.);
  for (size_t i = 0; i < P.rpair.size(); i++) { double r = val[P.rpair[i]]; int g = P.rgid[i]; s1[g] += r; s2[g] += r * r; cnt[g] += 1; }
  std::fill(qs.begin(), qs.end(), 0.);
  for (int g = 0; g < P.G; g++) { double n = cnt[g];
    disp[g] = n >= 2 ? std::sqrt(std::max(0., (s2[g] - s1[g] * s1[g] / n) / (n - 1))) : NAN;
    if (std::isfinite(disp[g])) { double* a = &qs[3 * (size_t)P.gq[g]]; a[0] += 1; a[1] += disp[g]; a[2] += disp[g] * disp[g]; } }
  for (int t = 0; t < P.TQ; t++) { double* a = &qs[3 * (size_t)t]; double m = a[1] / a[0];
    a[1] = m; a[2] = std::sqrt(std::max(0., (a[2] - a[0] * m * m) / (a[0] - 1))); }
  bool ok = true;
  for (size_t i = 0; i < P.okg.size(); i++) { int g = P.okg[i]; const double* a = &qs[3 * (size_t)P.gq[g]];
    z[i] = (disp[g] - a[1]) / a[2]; if (!std::isfinite(z[i])) ok = false; }
  return ok;
}

// Runs the actual assignment (draw -1) and draws 0..draws-1. specs: list of spec lists,
// each with y_d, r_y, C_d, H, p. Returns a (draws + 1) x (2 * length(specs)) matrix
// (row 1: actual; columns: nc then c loading of each spec) and the number of draws whose
// regression rows were not all finite (must be zero).
// [[Rcpp::export]]
List pl_run(NumericVector r4vals, IntegerVector pair_off, IntegerVector pair_np, NumericVector pair_truth,
            IntegerVector row_pair, IntegerVector row_gid, int G, IntegerVector g_quarter, int n_quarter,
            IntegerVector ok_gid, List specs, int draws, int seed, int threads = 1,
            Nullable<NumericMatrix> given_values = R_NilValue) {
  Pl P;
  if (given_values.isNotNull()) {       // pair values supplied by the caller (one column per draw), for verification
    NumericMatrix gv(given_values); P.given.assign(gv.begin(), gv.end()); P.ngiven = gv.ncol(); draws = gv.ncol(); } P.r4.assign(r4vals.begin(), r4vals.end()); P.off.assign(pair_off.begin(), pair_off.end()); P.np.assign(pair_np.begin(), pair_np.end());
  P.truth.assign(pair_truth.begin(), pair_truth.end()); P.rpair.assign(row_pair.begin(), row_pair.end()); P.rgid.assign(row_gid.begin(), row_gid.end());
  P.gq.assign(g_quarter.begin(), g_quarter.end()); P.okg.assign(ok_gid.begin(), ok_gid.end()); P.G = G; P.TQ = n_quarter;
  const int n = P.okg.size(), NS = specs.size(); std::vector<Spec> SP;
  for (int k = 0; k < NS; k++) { List L = specs[k]; Spec F = make_spec(L); NumericVector yd = L["yd"], ry = L["ry"], Cd = L["Cd"], H = L["H"];
    F.yd.assign(yd.begin(), yd.end()); F.ry.assign(ry.begin(), ry.end()); F.Cd.assign(Cd.begin(), Cd.end()); F.H.assign(H.begin(), H.end());
    F.p = as<int>(L["p"]); SP.push_back(F); }
  int wmax = 0; for (auto& F : SP) wmax = std::max(wmax, 2 * std::max(F.T, F.S) + F.T);
  std::vector<double> out((size_t)(draws + 1) * 2 * NS); int bad = 0;
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
  #pragma omp parallel reduction(+:bad)
#endif
  { std::vector<double> val(P.off.size()), s1(G), s2(G), cnt(G), disp(G), qs(3 * (size_t)P.TQ), z(n), xd(n), ws(wmax), cz(8);
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 4)
#endif
    for (int d = -1; d < draws; d++) {
      if (!draw_z(P, seed, d, val, s1, s2, cnt, disp, qs, z)) { bad++; continue; }
      for (int k = 0; k < NS; k++) { const Spec& F = SP[k];
        demean(F, z.data(), xd.data(), n, ws);
        double xx = 0, yz = 0, rz = 0; for (int i = 0; i < n; i++) { xx += xd[i] * xd[i]; yz += F.yd[i] * z[i]; rz += F.ry[i] * z[i]; }
        double q = 0;
        if (F.p > 0) { cz.assign(F.p, 0.);
          for (int j = 0; j < F.p; j++) { double a = 0; for (int i = 0; i < n; i++) a += F.Cd[i + (size_t)n * j] * z[i]; cz[j] = a; }
          for (int a = 0; a < F.p; a++) for (int b = 0; b < F.p; b++) q += cz[a] * F.H[a + (size_t)F.p * b] * cz[b]; }
        size_t row = d + 1; out[row + (size_t)(draws + 1) * (2 * k)] = yz / xx;
        out[row + (size_t)(draws + 1) * (2 * k + 1)] = F.p > 0 ? rz / (xx - q) : NAN; } } }
  NumericMatrix res(draws + 1, 2 * NS); std::copy(out.begin(), out.end(), res.begin());
  return List::create(_["coef"] = res, _["bad_draws"] = bad);
}
