// Ported without change of algorithm from
// Compiled with Rcpp::sourceCpp (Rtools44 g++), so std::mt19937_64 and std::shuffle
// reproduce the draws of the original compiled helpers.
#include <Rcpp.h>
#include <random>
#include <algorithm>
#include <numeric>
using namespace Rcpp;

// Exact stratified uniform permutations; sufficient statistics implement the
// quarter-FE regression of quarter-standardized dispersion on dispersion.
// [[Rcpp::export]]
List iad_permute_dispersion(NumericVector returns, IntegerVector cell,
  IntegerVector starts, IntegerVector counts, IntegerVector quarter,
  NumericVector y, int draws = 1000, int seed = 1) {
  const int M = returns.size(), C = counts.size(), Q = max(quarter) + 1;
  std::vector<double> r(returns.begin(), returns.end()), s(C), ss(C), v(C), qs(Q), qss(Q), qxy(Q);
  std::vector<int> qn(Q); for (int c = 0; c < C; c++) qn[quarter[c]]++;
  NumericVector coef(draws); NumericMatrix validation(C, std::min(draws, 3));
  std::mt19937_64 rng(seed);
  for (int k = 0; k < draws; k++) {
    if (k % 100 == 0) Rcpp::checkUserInterrupt();
    std::copy(returns.begin(), returns.end(), r.begin());      // each draw starts from the original values
    for (int j = 0; j < starts.size() - 1; j++) std::shuffle(r.begin() + starts[j], r.begin() + starts[j + 1], rng);
    std::fill(s.begin(), s.end(), 0.); std::fill(ss.begin(), ss.end(), 0.);
    for (int j = 0; j < M; j++) { int c = cell[j]; s[c] += r[j]; ss[c] += r[j] * r[j]; }
    std::fill(qs.begin(), qs.end(), 0.); std::fill(qss.begin(), qss.end(), 0.); std::fill(qxy.begin(), qxy.end(), 0.);
    for (int c = 0; c < C; c++) { double z = std::sqrt(std::max(0., (ss[c] - s[c] * s[c] / counts[c]) / (counts[c] - 1.))); v[c] = z;
      int q = quarter[c]; qs[q] += z; qss[q] += z * z; qxy[q] += z * y[c]; if (k < 3) validation(c, k) = z; }
    double numer = 0.; int denom = 0;
    for (int q = 0; q < Q; q++) { double sd = std::sqrt(std::max(0., (qss[q] - qs[q] * qs[q] / qn[q]) / (qn[q] - 1.)));
      if (sd > 0) { numer += qxy[q] / sd; denom += qn[q] - 1; } }
    coef[k] = numer / denom;
  }
  return List::create(_["coefficients"] = coef, _["validation_dispersion"] = validation);
}

// One balanced random split of every cell's managers into two halves: belief SD and
// history SD in each half (columns: belief A, belief B, history A, history B).
// [[Rcpp::export]]
NumericMatrix iad_split_once(NumericVector a, NumericVector r, IntegerVector n, int seed) {
  std::mt19937_64 rng(seed); int C = n.size(), start = 0; NumericMatrix out(C, 4);
  for (int c = 0; c < C; c++) {
    int nc = n[c]; std::vector<int> ids(nc); std::iota(ids.begin(), ids.end(), 0); std::shuffle(ids.begin(), ids.end(), rng);
    double sa[2] = {0, 0}, ss[2] = {0, 0}, sr[2] = {0, 0}, rr[2] = {0, 0}; int nh[2] = {0, 0};
    for (int j = 0; j < nc; j++) { int h = j % 2, k = start + ids[j]; nh[h]++; sa[h] += a[k]; ss[h] += a[k] * a[k]; sr[h] += r[k]; rr[h] += r[k] * r[k]; }
    for (int h = 0; h < 2; h++) { out(c, h) = std::sqrt(std::max(0., (ss[h] - sa[h] * sa[h] / nh[h]) / (nh[h] - 1.)));
      out(c, 2 + h) = std::sqrt(std::max(0., (rr[h] - sr[h] * sr[h] / nh[h]) / (nh[h] - 1.))); }
    start += nc;
  }
  return out;
}

static double iad_quant(const std::vector<double>& x, double p) { double h = (x.size() - 1) * p; int i = (int)h;
  return x[i] + (h - i) * (x[std::min(i + 1, (int)x.size() - 1)] - x[i]); }

// Dispersion statistics of the entry-year returns r within consecutive cells of sizes n
// (columns: SD, variance, mean absolute deviation from the median, IQR, Gini mean
// difference, SD of the first-full-year returns r1).
// [[Rcpp::export]]
NumericMatrix iad_spreads(NumericVector r, NumericVector r1, IntegerVector n) {
  NumericMatrix out(n.size(), 6); int start = 0;
  for (int c = 0; c < n.size(); c++) {
    int N = n[c]; std::vector<double> x(r.begin() + start, r.begin() + start + N); std::sort(x.begin(), x.end());
    double s = 0, ss = 0, s1 = 0, ss1 = 0, mad = 0, g = 0, med = iad_quant(x, .5);
    for (int j = 0; j < N; j++) { s += x[j]; s1 += r1[start + j]; mad += std::abs(x[j] - med); g += (2. * (j + 1) - N - 1) * x[j]; }
    for (int j = 0; j < N; j++) { ss += (x[j] - s / N) * (x[j] - s / N); ss1 += (r1[start + j] - s1 / N) * (r1[start + j] - s1 / N); }
    out(c, 0) = x.front() == x.back() ? 0 : std::sqrt(ss / (N - 1)); out(c, 1) = out(c, 0) * out(c, 0); out(c, 2) = mad / N;
    out(c, 3) = iad_quant(x, .75) - iad_quant(x, .25); out(c, 4) = 2 * g / (N * (double)N); out(c, 5) = std::sqrt(ss1 / (N - 1));
    start += N;
  }
  for (int c = 0; c < n.size(); c++) out(c, 4) = std::max(0., out(c, 4));
  return out;
}
