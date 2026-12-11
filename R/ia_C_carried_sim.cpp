// ia_C_carried_sim.cpp -- manager block bootstrap and within-stock permutation
// placebo for IA Table tab:carried_inference / tab:carried_timing (ia_C_carried.R).
//
// Both regressions are y ~ x1 + x2 + x3 | cell with one fixed effect (stock x quarter).
// Bootstrap: resampling managers with replacement gives every row an integer weight
// (the number of times its manager is drawn); OLS on the duplicated rows equals
// weighted OLS, and with one fixed effect the within transformation is a weighted
// cell mean, so each draw is one pass over the rows plus a 3x3 solve.
// Permutation: only x1 changes (manager first-impression returns reassigned across the
// stock's managers, then standardized by quarter). With y and (x2, x3) demeaned and y
// partialled on (x2, x3) once, the coefficient is z'y~ / (z'Mz), one pass per draw.
// Draw d uses std::mt19937_64 seeded with seed_seq{seed, d}: results do not depend on
// the number of OpenMP threads.
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <random>
#include <algorithm>
#include <vector>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static inline std::mt19937_64 cs_rng(int seed, int d) { std::seed_seq sq{(unsigned)seed, (unsigned)d}; return std::mt19937_64(sq); }

// solve the 3x3 system A b = r (Gaussian elimination with partial pivoting); NaN if singular
static void solve3(double A[3][3], double r[3], double b[3]) {
  double M[3][4]; for (int i = 0; i < 3; i++) { for (int j = 0; j < 3; j++) M[i][j] = A[i][j]; M[i][3] = r[i]; }
  for (int c = 0; c < 3; c++) {
    int p = c; for (int i = c + 1; i < 3; i++) if (std::fabs(M[i][c]) > std::fabs(M[p][c])) p = i;
    if (std::fabs(M[p][c]) < 1e-300) { b[0] = b[1] = b[2] = NAN; return; }
    if (p != c) for (int j = 0; j < 4; j++) std::swap(M[p][j], M[c][j]);
    for (int i = 0; i < 3; i++) if (i != c) { double f = M[i][c] / M[c][c]; for (int j = c; j < 4; j++) M[i][j] -= f * M[c][j]; }
  }
  for (int i = 0; i < 3; i++) b[i] = M[i][3] / M[i][i];
}

// weighted within-cell OLS of y on the three columns of X
static void wfit(const double* y, const double* X, const int* cell, const std::vector<double>& w, int N, int C,
                 std::vector<double>& acc, double b[3]) {
  std::fill(acc.begin(), acc.end(), 0.);                 // per cell: w, wy, wx1, wx2, wx3
  double Sxx[3][3] = {{0}}, Sxy[3] = {0};
  for (int i = 0; i < N; i++) { double wi = w[i]; if (wi == 0) continue;
    double x[3] = {X[i], X[N + i], X[2 * N + i]}; double* a = &acc[5 * (size_t)cell[i]];
    a[0] += wi; a[1] += wi * y[i]; for (int k = 0; k < 3; k++) { a[2 + k] += wi * x[k]; Sxy[k] += wi * x[k] * y[i];
      for (int l = 0; l <= k; l++) Sxx[k][l] += wi * x[k] * x[l]; } }
  for (int c = 0; c < C; c++) { const double* a = &acc[5 * (size_t)c]; if (a[0] <= 0) continue;
    for (int k = 0; k < 3; k++) { Sxy[k] -= a[2 + k] * a[1] / a[0]; for (int l = 0; l <= k; l++) Sxx[k][l] -= a[2 + k] * a[2 + l] / a[0]; } }
  for (int k = 0; k < 3; k++) for (int l = k + 1; l < 3; l++) Sxx[k][l] = Sxx[l][k];
  solve3(Sxx, Sxy, b);
}

static void boot_weights(const int* mgr, int N, int M, int seed, int d, std::vector<int>& cnt, std::vector<double>& w) {
  auto rng = cs_rng(seed, d); std::uniform_int_distribution<int> U(0, M - 1);
  std::fill(cnt.begin(), cnt.end(), 0); for (int j = 0; j < M; j++) cnt[U(rng)]++;
  for (int i = 0; i < N; i++) w[i] = cnt[mgr[i]];
}

// Bootstrap: returns a draws x 3 matrix of coefficients (x1, x2, x3). mgr and cell are 0-based.
// [[Rcpp::export]]
NumericMatrix cs_boot(NumericVector y, NumericMatrix X, IntegerVector cell, IntegerVector mgr, int n_cell, int n_mgr,
                      int draws, int seed, int threads = 1) {
  const int N = y.size(); std::vector<double> Y(y.begin(), y.end()), XX(X.begin(), X.end());
  std::vector<int> CL(cell.begin(), cell.end()), MG(mgr.begin(), mgr.end()); std::vector<double> out(3 * (size_t)draws);
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
  #pragma omp parallel
#endif
  { std::vector<double> acc(5 * (size_t)n_cell), w(N); std::vector<int> cnt(n_mgr);
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 4)
#endif
    for (int d = 0; d < draws; d++) { boot_weights(MG.data(), N, n_mgr, seed, d, cnt, w); double b[3];
      wfit(Y.data(), XX.data(), CL.data(), w, N, n_cell, acc, b); for (int k = 0; k < 3; k++) out[d + (size_t)draws * k] = b[k]; } }
  NumericMatrix res(draws, 3); std::copy(out.begin(), out.end(), res.begin()); return res;
}

// The row weights of one bootstrap draw, and the unweighted fit (all weights one), for validation.
// [[Rcpp::export]]
NumericVector cs_boot_weights(IntegerVector mgr, int n_mgr, int seed, int draw) {
  const int N = mgr.size(); std::vector<int> MG(mgr.begin(), mgr.end()), cnt(n_mgr); std::vector<double> w(N);
  boot_weights(MG.data(), N, n_mgr, seed, draw, cnt, w); return wrap(w);
}
// [[Rcpp::export]]
NumericVector cs_fit(NumericVector y, NumericMatrix X, IntegerVector cell, int n_cell, NumericVector w) {
  const int N = y.size(); std::vector<double> Y(y.begin(), y.end()), XX(X.begin(), X.end()), W(w.begin(), w.end()), acc(5 * (size_t)n_cell);
  std::vector<int> CL(cell.begin(), cell.end()); double b[3]; wfit(Y.data(), XX.data(), CL.data(), W, N, n_cell, acc, b);
  return NumericVector::create(b[0], b[1], b[2]);
}

struct PermData {
  std::vector<double> yt, q1, q2, val; std::vector<int> slot, bstart, bcount, cell, qtr; int N, C, Q; double G[2][2];
};

// values of the permuted regressor for draw d (d < 0: the actual assignment)
static void perm_values(const PermData& P, int seed, int d, std::vector<double>& v) {
  std::copy(P.val.begin(), P.val.end(), v.begin());
  if (d >= 0) { auto rng = cs_rng(seed, d);
    for (size_t b = 0; b < P.bstart.size(); b++) std::shuffle(v.begin() + P.bstart[b], v.begin() + P.bstart[b] + P.bcount[b], rng); }
}

static double perm_coef(const PermData& P, const std::vector<double>& v, std::vector<double>& qs, std::vector<double>& cs, std::vector<double>& z) {
  const int N = P.N; std::fill(qs.begin(), qs.end(), 0.);         // per quarter: n, sum, sum of squares
  for (int i = 0; i < N; i++) { double x = v[P.slot[i]]; double* a = &qs[3 * (size_t)P.qtr[i]]; a[0] += 1; a[1] += x; a[2] += x * x; }
  for (int q = 0; q < P.Q; q++) { double* a = &qs[3 * (size_t)q]; double m = a[1] / a[0];
    double sd = std::sqrt(std::max(0., (a[2] - a[0] * m * m) / (a[0] - 1))); a[1] = m; a[2] = sd; }
  std::fill(cs.begin(), cs.end(), 0.);                            // per cell: n, sum of z
  double zz = 0, zy = 0, z1 = 0, z2 = 0;
  for (int i = 0; i < N; i++) { const double* a = &qs[3 * (size_t)P.qtr[i]]; double zi = (v[P.slot[i]] - a[1]) / a[2]; z[i] = zi;
    cs[2 * (size_t)P.cell[i]] += 1; cs[2 * (size_t)P.cell[i] + 1] += zi; zz += zi * zi; zy += zi * P.yt[i]; z1 += zi * P.q1[i]; z2 += zi * P.q2[i]; }
  for (int c = 0; c < P.C; c++) { double n = cs[2 * (size_t)c]; if (n > 0) zz -= cs[2 * (size_t)c + 1] * cs[2 * (size_t)c + 1] / n; }
  double qg = z1 * (P.G[0][0] * z1 + P.G[0][1] * z2) + z2 * (P.G[1][0] * z1 + P.G[1][1] * z2);
  return zy / (zz - qg);
}

static PermData perm_setup(NumericVector yt, NumericVector q1, NumericVector q2, NumericMatrix Ginv, IntegerVector slot,
                           NumericVector val, IntegerVector bstart, IntegerVector bcount, IntegerVector cell, int n_cell,
                           IntegerVector qtr, int n_qtr) {
  PermData P; P.yt.assign(yt.begin(), yt.end()); P.q1.assign(q1.begin(), q1.end()); P.q2.assign(q2.begin(), q2.end());
  P.slot.assign(slot.begin(), slot.end()); P.val.assign(val.begin(), val.end()); P.bstart.assign(bstart.begin(), bstart.end());
  P.bcount.assign(bcount.begin(), bcount.end()); P.cell.assign(cell.begin(), cell.end()); P.qtr.assign(qtr.begin(), qtr.end());
  P.N = yt.size(); P.C = n_cell; P.Q = n_qtr; for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) P.G[i][j] = Ginv(i, j);
  return P;
}

// Permutation: yt = y demeaned within cell and partialled on (q1, q2), the cell-demeaned
// fixed regressors; Ginv = inverse of [q1 q2]'[q1 q2]. slot maps rows to (stock, manager)
// slots whose values val are stored in contiguous stock blocks (bstart, bcount).
// Returns the actual coefficient and the draws.
// [[Rcpp::export]]
List cs_perm(NumericVector yt, NumericVector q1, NumericVector q2, NumericMatrix Ginv, IntegerVector slot, NumericVector val,
             IntegerVector bstart, IntegerVector bcount, IntegerVector cell, int n_cell, IntegerVector qtr, int n_qtr,
             int draws, int seed, int threads = 1) {
  const PermData P = perm_setup(yt, q1, q2, Ginv, slot, val, bstart, bcount, cell, n_cell, qtr, n_qtr);
  std::vector<double> out(draws); double real;
  { std::vector<double> v(P.val.size()), qs(3 * (size_t)P.Q), cs(2 * (size_t)P.C), z(P.N); perm_values(P, seed, -1, v); real = perm_coef(P, v, qs, cs, z); }
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
  #pragma omp parallel
#endif
  { std::vector<double> v(P.val.size()), qs(3 * (size_t)P.Q), cs(2 * (size_t)P.C), z(P.N);
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 4)
#endif
    for (int d = 0; d < draws; d++) { perm_values(P, seed, d, v); out[d] = perm_coef(P, v, qs, cs, z); } }
  return List::create(_["real"] = real, _["draws"] = wrap(out));
}

// The permuted (unstandardized) regressor of one draw, by row, for validation.
// [[Rcpp::export]]
NumericVector cs_perm_values(IntegerVector slot, NumericVector val, IntegerVector bstart, IntegerVector bcount, int seed, int draw) {
  PermData P; P.val.assign(val.begin(), val.end()); P.bstart.assign(bstart.begin(), bstart.end()); P.bcount.assign(bcount.begin(), bcount.end());
  std::vector<double> v(P.val.size()); perm_values(P, seed, draw, v);
  NumericVector out(slot.size()); for (int i = 0; i < slot.size(); i++) out[i] = v[slot[i]]; return out;
}
