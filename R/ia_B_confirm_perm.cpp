// ia_B_confirm_perm.cpp -- within-stock-quarter permutation of the contradiction
// flag for IA Table tab:confirmatory (ia_B_confirm_perm.R).
//
// Statistic: the within-cell OLS coefficient on news x contradicts in a regression of
// the belief revision Y on (news x contradicts, contradicts, lagged belief Z), with
// cell (stock-quarter) fixed effects. News is constant within a cell, so after
// demeaning within cells the two flag regressors are news_c * (f - fbar_c) and
// (f - fbar_c). A permutation keeps each cell's flag count, so the flag-only Gram
// terms (A, B, C) are fixed; only the cross products with Z and Y change (D, E, U, V).
// The coefficient follows from Frisch-Waugh (partialling Z out) and a 2x2 solve.
//
// Each draw d uses its own generator, std::mt19937_64 seeded with seed_seq{seed, d},
// so the draws are identical whatever the number of OpenMP threads.
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <random>
#include <algorithm>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

struct CPData {
  std::vector<double> Y, Z, news; std::vector<int> flag, start, count;
  double A = 0, B = 0, C = 0, F = 0, W = 0;
};

static CPData cp_setup(NumericVector Y, NumericVector Z, NumericVector news, IntegerVector flag, IntegerVector counts) {
  CPData d; d.Y.assign(Y.begin(), Y.end()); d.Z.assign(Z.begin(), Z.end()); d.news.assign(news.begin(), news.end());
  d.flag.assign(flag.begin(), flag.end()); d.count.assign(counts.begin(), counts.end());
  int s = 0; d.start.resize(d.count.size());
  for (size_t c = 0; c < d.count.size(); c++) {
    d.start[c] = s; int n = d.count[c], k = 0;
    for (int j = s; j < s + n; j++) { k += d.flag[j]; d.F += d.Z[j] * d.Z[j]; d.W += d.Z[j] * d.Y[j]; }
    double v = d.news[s], ss = k * (1. - k / (double)n);          // sum of squared demeaned flags in the cell
    d.A += v * v * ss; d.B += v * ss; d.C += ss; s += n;
  }
  return d;
}

// Y and Z are already demeaned within cells, so sums with the raw flag equal sums with
// the demeaned flag.
static double cp_coef(const CPData& d, const std::vector<int>& f) {
  double D = 0, E = 0, U = 0, V = 0; const size_t M = f.size();
  for (size_t j = 0; j < M; j++) if (f[j]) { D += d.news[j] * d.Z[j]; E += d.Z[j]; U += d.news[j] * d.Y[j]; V += d.Y[j]; }
  double aa = d.A - D * D / d.F, bb = d.B - D * E / d.F, cc = d.C - E * E / d.F,
         uu = U - D * d.W / d.F, vv = V - E * d.W / d.F;
  return (uu * cc - vv * bb) / (aa * cc - bb * bb);
}

static void cp_shuffle(const CPData& d, std::vector<int>& f, int seed, int draw) {
  std::seed_seq sq{(unsigned)seed, (unsigned)draw}; std::mt19937_64 rng(sq);
  std::copy(d.flag.begin(), d.flag.end(), f.begin());
  for (size_t c = 0; c < d.count.size(); c++) std::shuffle(f.begin() + d.start[c], f.begin() + d.start[c] + d.count[c], rng);
}

// [[Rcpp::export]]
List cp_permute(NumericVector Y, NumericVector Z, NumericVector news, IntegerVector flag, IntegerVector counts,
                int draws = 1000, int seed = 414, int threads = 1) {
  const CPData d = cp_setup(Y, Z, news, flag, counts);
  const double real = cp_coef(d, d.flag);
  std::vector<double> out(draws);
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
  #pragma omp parallel
#endif
  {
    std::vector<int> f(d.flag.size());
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 8)
#endif
    for (int k = 0; k < draws; k++) { cp_shuffle(d, f, seed, k); out[k] = cp_coef(d, f); }
  }
  int nt = 1;
#ifdef _OPENMP
  nt = threads > 0 ? threads : omp_get_max_threads();
#endif
  return List::create(_["real"] = real, _["draws"] = wrap(out), _["threads"] = nt);
}

// The shuffled flag of one draw (for validating draws against a direct regression in R).
// [[Rcpp::export]]
IntegerVector cp_draw_flag(NumericVector Y, NumericVector Z, NumericVector news, IntegerVector flag, IntegerVector counts,
                           int draw, int seed = 414) {
  const CPData d = cp_setup(Y, Z, news, flag, counts);
  std::vector<int> f(d.flag.size()); cp_shuffle(d, f, seed, draw);
  return wrap(f);
}
