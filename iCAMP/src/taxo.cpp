// C++17 implementations of vegan::decostand() (14 sample-preserving methods),
// vegan::vegdist() (all 22 methods, matched to vegan 2.6.10), and the general
// multi-threaded taxonomic null model engine enabled by options(iCAMP.cpp.taxo = TRUE).
#include "null.h"
#include <climits>
#include <cstring>
#include <numeric>
#include <string>
using namespace Rcpp;

namespace {

constexpr double ZAP = 1e-15;

// Method codes match vegan 2.6.10 vegdist.c exactly
enum VegMethod : int {
  VM_MANHATTAN = 1,
  VM_EUCLIDEAN = 2,
  VM_CANBERRA = 3,
  VM_BRAY = 4,
  VM_KULCZYNSKI = 5,
  VM_GOWER = 6,
  VM_MORISITA = 7,
  VM_HORN = 8,
  VM_MOUNTFORD = 9,
  VM_JACCARD = 10,
  VM_RAUP = 11,
  VM_MILLAR = 12,        // "binomial"
  VM_CHAO = 13,
  VM_GOWERDZ = 14,       // "altGower"
  VM_CAO = 15,
  VM_MAHALANOBIS = 16,
  VM_CLARK = 17,
  VM_CHISQUARE = 18,
  VM_CHORD = 19,
  VM_HELLINGER = 20,
  VM_AITCHISON = 21,
  VM_RAITCHISON = 22
};

// Transform codes match vegan 2.6.10 decostand() (excluding row-dropping "alr")
enum DecoMethod : int {
  DM_NONE = 0,
  DM_TOTAL = 1,
  DM_MAX = 2,
  DM_FREQUENCY = 3,
  DM_NORMALIZE = 4,
  DM_RANGE = 5,
  DM_RANK = 6,
  DM_RRANK = 7,
  DM_STANDARDIZE = 8,
  DM_PA = 9,
  DM_CHISQUARE = 10,
  DM_HELLINGER = 11,
  DM_LOG = 12,
  DM_CLR = 13,
  DM_RCLR = 14
};

inline size_t n_pairs_taxo(int N) {
  const size_t np = (size_t)N * (N - 1) / 2;
  if (np > (size_t)INT_MAX) stop("too many samples.");
  return np;
}

// ---- Thread-safe hypergeometric CDF P(X <= q) for Raup-Crick (no R API calls) ----
double phyper_ts(int q, int m, int n, int k) {
  const int N = m + n;
  const int xmin = std::max(0, k - n);
  const int xmax = std::min(k, m);
  if (q < xmin) return 0.0;
  if (q >= xmax) return 1.0;
  auto log_pmf = [&](int x) -> LD {
    return std::lgamma((LD)m + 1) - std::lgamma((LD)x + 1) - std::lgamma((LD)(m - x) + 1)
         + std::lgamma((LD)n + 1) - std::lgamma((LD)(k - x) + 1) - std::lgamma((LD)(n - k + x) + 1)
         - std::lgamma((LD)N + 1) + std::lgamma((LD)k + 1) + std::lgamma((LD)(N - k) + 1);
  };
  const int mode = (int)(((long long)(k + 1) * (m + 1)) / (N + 2));
  if (q <= mode) {
    LD p = std::exp(log_pmf(q));
    LD sum = p;
    for (int x = q; x > xmin; x--) {
      p *= ((LD)x * (LD)(n - k + x)) / ((LD)(m - x + 1) * (LD)(k - x + 1));
      sum += p;
      if (p <= sum * 1e-30L) break;
    }
    if (sum > 1.0L) sum = 1.0L;
    return (double)sum;
  } else {
    const int x0 = q + 1;
    LD p = std::exp(log_pmf(x0));
    LD upper = p;
    for (int x = x0; x < xmax; x++) {
      p *= ((LD)(m - x) * (LD)(k - x)) / ((LD)(x + 1) * (LD)(n - k + x + 1));
      upper += p;
      if (p <= upper * 1e-30L) break;
    }
    LD res = 1.0L - upper;
    if (res < 0.0L) res = 0.0L;
    return (double)res;
  }
}

// ---- Thread-safe symmetric eigensolver (Householder tridiagonalization + implicit QL) ----
// Input: symmetric n x n matrix A in column-major order (overwritten with eigenvectors, column k = eigenvector k).
// Output: d[0..n-1] sorted in descending order, columns of A reordered accordingly.
bool sym_eigen_desc(std::vector<double> &A, int n, std::vector<double> &d) {
  d.assign(n, 0.0);
  if (n <= 0) return true;
  if (n == 1) {
    d[0] = A[0];
    A[0] = 1.0;
    return !ISNAN(d[0]) && R_FINITE(d[0]);
  }
  std::vector<double> e(n, 0.0);
  auto at = [&](int r, int c) -> double & { return A[(size_t)c * n + r]; };

  // 1. Householder reduction to tridiagonal form (EISPACK tred2)
  for (int i = n - 1; i > 0; i--) {
    const int l = i - 1;
    double h = 0.0, scale = 0.0;
    if (l > 0) {
      for (int k = 0; k <= l; k++) scale += std::fabs(at(i, k));
      if (scale == 0.0) {
        e[i] = at(i, l);
      } else {
        for (int k = 0; k <= l; k++) {
          at(i, k) /= scale;
          h += at(i, k) * at(i, k);
        }
        double f = at(i, l);
        double g = (f >= 0.0 ? -std::sqrt(h) : std::sqrt(h));
        e[i] = scale * g;
        h -= f * g;
        at(i, l) = f - g;
        f = 0.0;
        for (int j = 0; j <= l; j++) {
          at(j, i) = at(i, j) / h;
          g = 0.0;
          for (int k = 0; k <= j; k++) g += at(j, k) * at(i, k);
          for (int k = j + 1; k <= l; k++) g += at(k, j) * at(i, k);
          e[j] = g / h;
          f += e[j] * at(i, j);
        }
        const double hh = f / (h + h);
        for (int j = 0; j <= l; j++) {
          f = at(i, j);
          g = e[j] - hh * f;
          e[j] = g;
          for (int k = 0; k <= j; k++) at(j, k) -= (f * e[k] + g * at(i, k));
        }
      }
    } else {
      e[i] = at(i, l);
    }
    d[i] = h;
  }
  d[0] = 0.0;
  e[0] = 0.0;
  for (int i = 0; i < n; i++) {
    const int l = i - 1;
    if (d[i] != 0.0) {
      for (int j = 0; j <= l; j++) {
        double g = 0.0;
        for (int k = 0; k <= l; k++) g += at(i, k) * at(k, j);
        for (int k = 0; k <= l; k++) at(k, j) -= g * at(k, i);
      }
    }
    d[i] = at(i, i);
    at(i, i) = 1.0;
    for (int j = 0; j <= l; j++) at(j, i) = at(i, j) = 0.0;
  }

  // 2. Implicit QL algorithm with Wilkinson shifts (EISPACK tql2)
  for (int i = 1; i < n; i++) e[i - 1] = e[i];
  e[n - 1] = 0.0;
  for (int l = 0; l < n; l++) {
    int iter = 0;
    int m;
    do {
      for (m = l; m < n - 1; m++) {
        const double dd = std::fabs(d[m]) + std::fabs(d[m + 1]);
        if (std::fabs(e[m]) + dd == dd) break;
      }
      if (m != l) {
        if (++iter > 60) return false;
        double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
        double r = std::hypot(g, 1.0);
        g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? std::fabs(r) : -std::fabs(r)));
        double s = 1.0, c = 1.0, p = 0.0;
        int i;
        for (i = m - 1; i >= l; i--) {
          double f = s * e[i];
          const double b = c * e[i];
          r = std::hypot(f, g);
          e[i + 1] = r;
          if (r == 0.0) {
            d[i + 1] -= p;
            e[m] = 0.0;
            break;
          }
          s = f / r;
          c = g / r;
          g = d[i + 1] - p;
          r = (d[i] - g) * s + 2.0 * c * b;
          p = s * r;
          d[i + 1] = g + p;
          g = c * r - b;
          for (int k = 0; k < n; k++) {
            f = at(k, i + 1);
            at(k, i + 1) = s * at(k, i) + c * f;
            at(k, i) = c * at(k, i) - s * f;
          }
        }
        if (r == 0.0 && i >= l) continue;
        d[l] -= p;
        e[l] = g;
        e[m] = 0.0;
      }
    } while (m != l);
  }

  // 3. Sort eigenvalues descending and permute eigenvector columns
  for (int i = 0; i < n - 1; i++) {
    int k = i;
    double p = d[i];
    for (int j = i + 1; j < n; j++) if (d[j] > p) { p = d[j]; k = j; }
    if (k != i) {
      d[k] = d[i];
      d[i] = p;
      for (int r = 0; r < n; r++) std::swap(at(r, i), at(r, k));
    }
  }
  return true;
}

// ---- vegan::decostand() in-place on column-major N x P double matrix ----
// Returns empty string on success, or error message (e.g. clr with <= 0).
std::string apply_decostand(double *X, int N, int P, int method, double logbase) {
  if (method == DM_NONE || N <= 0 || P <= 0) return "";
  auto at = [&](int i, int j) -> double & { return X[(size_t)j * N + i]; };

  // Compute k = min(x) if any x < 0, else DBL_EPSILON (matching decostand.R)
  double minv = HUGE_VAL;
  for (size_t idx = 0; idx < (size_t)N * P; idx++) {
    if (!ISNAN(X[idx]) && X[idx] < minv) minv = X[idx];
  }
  const double k = (minv < 0.0) ? minv : DBL_EPSILON;

  switch (method) {
    case DM_TOTAL:
    case DM_HELLINGER: {
      for (int i = 0; i < N; i++) {
        LD s = 0.0;
        for (int j = 0; j < P; j++) {
          const double v = at(i, j);
          if (!ISNAN(v)) s += v;
        }
        const double denom = std::max(k, (double)s);
        for (int j = 0; j < P; j++) {
          const double v = at(i, j) / denom;
          at(i, j) = (method == DM_HELLINGER) ? std::sqrt(v) : v;
        }
      }
      return "";
    }
    case DM_MAX: {
      for (int j = 0; j < P; j++) {
        double mx = -HUGE_VAL;
        bool any = false;
        for (int i = 0; i < N; i++) {
          const double v = at(i, j);
          if (!ISNAN(v)) { if (!any || v > mx) mx = v; any = true; }
        }
        const double denom = any ? std::max(k, mx) : k;
        for (int i = 0; i < N; i++) at(i, j) /= denom;
      }
      return "";
    }
    case DM_FREQUENCY: {
      for (int j = 0; j < P; j++) {
        LD s = 0.0;
        int fre = 0;
        for (int i = 0; i < N; i++) {
          const double v = at(i, j);
          if (!ISNAN(v)) { s += v; if (v > 0.0) fre++; }
        }
        const double denom = std::max(k, (double)s);
        const double sc = (double)fre / denom;
        for (int i = 0; i < N; i++) at(i, j) *= sc;
      }
      return "";
    }
    case DM_NORMALIZE: {
      for (int i = 0; i < N; i++) {
        LD s2 = 0.0;
        for (int j = 0; j < P; j++) {
          const double v = at(i, j);
          if (!ISNAN(v)) s2 += (LD)(v * v);
        }
        const double denom = std::max(DBL_EPSILON, std::sqrt((double)s2));
        for (int j = 0; j < P; j++) at(i, j) /= denom;
      }
      return "";
    }
    case DM_RANGE: {
      for (int j = 0; j < P; j++) {
        double mn = HUGE_VAL, mx = -HUGE_VAL;
        bool any = false;
        for (int i = 0; i < N; i++) {
          const double v = at(i, j);
          if (!ISNAN(v)) {
            if (!any || v < mn) mn = v;
            if (!any || v > mx) mx = v;
            any = true;
          }
        }
        if (!any) continue;
        const double ran = std::max(k, mx - mn);
        for (int i = 0; i < N; i++) at(i, j) = (at(i, j) - mn) / ran;
      }
      return "";
    }
    case DM_RANK:
    case DM_RRANK: {
      std::vector<int> nz;
      nz.reserve(P);
      for (int i = 0; i < N; i++) {
        nz.clear();
        for (int j = 0; j < P; j++) {
          const double v = at(i, j);
          if (!ISNAN(v) && v != 0.0) nz.push_back(j);
        }
        const int m = (int)nz.size();
        if (m == 0) {
          if (method == DM_RRANK) {
            for (int j = 0; j < P; j++) if (!ISNAN(at(i, j))) at(i, j) = R_NaN;
          }
          continue;
        }
        std::sort(nz.begin(), nz.end(), [&](int a, int b) { return at(i, a) < at(i, b); });
        int a = 0;
        while (a < m) {
          int b = a + 1;
          while (b < m && at(i, nz[b]) == at(i, nz[a])) b++;
          // 1-based average rank: ((a+1) + b) / 2.0
          const double rk = 0.5 * ((double)(a + 1) + (double)b);
          const double outv = (method == DM_RRANK) ? (rk / (double)m) : rk;
          for (int t = a; t < b; t++) at(i, nz[t]) = outv;
          a = b;
        }
      }
      return "";
    }
    case DM_STANDARDIZE: {
      for (int j = 0; j < P; j++) {
        LD s = 0.0;
        int cnt = 0;
        for (int i = 0; i < N; i++) {
          const double v = at(i, j);
          if (!ISNAN(v)) { s += v; cnt++; }
        }
        if (cnt == 0) {
          for (int i = 0; i < N; i++) at(i, j) = R_NaN;
          continue;
        }
        const double mean = (double)(s / cnt);
        if (cnt < 2) {
          for (int i = 0; i < N; i++) at(i, j) = NA_REAL;
          continue;
        }
        LD ss = 0.0;
        for (int i = 0; i < N; i++) {
          const double v = at(i, j);
          if (!ISNAN(v)) { const LD d = (LD)v - mean; ss += d * d; }
        }
        const double sd = std::sqrt((double)(ss / (cnt - 1)));
        for (int i = 0; i < N; i++) at(i, j) = (at(i, j) - mean) / sd;
      }
      return "";
    }
    case DM_PA: {
      for (size_t idx = 0; idx < (size_t)N * P; idx++) {
        if (!ISNAN(X[idx])) X[idx] = (X[idx] > 0.0) ? 1.0 : 0.0;
      }
      return "";
    }
    case DM_CHISQUARE: {
      std::vector<double> rs(N), cs(P);
      LD tot = 0.0;
      for (int i = 0; i < N; i++) {
        LD s = 0.0;
        for (int j = 0; j < P; j++) { const double v = at(i, j); if (!ISNAN(v)) s += v; }
        rs[i] = std::max(k, (double)s);
      }
      for (int j = 0; j < P; j++) {
        LD s = 0.0;
        for (int i = 0; i < N; i++) { const double v = at(i, j); if (!ISNAN(v)) { s += v; tot += v; } }
        cs[j] = std::sqrt(std::max(k, (double)s));
      }
      const double stot = std::sqrt((double)tot);
      for (int j = 0; j < P; j++) {
        for (int i = 0; i < N; i++) {
          at(i, j) = (at(i, j) / rs[i]) / cs[j] * stot;
        }
      }
      return "";
    }
    case DM_LOG: {
      // Match decostand.R: !isTRUE(all.equal(as.integer(x), as.vector(x)))
      const double tol = std::sqrt(DBL_EPSILON);
      LD abs_diff = 0.0, abs_int = 0.0;
      size_t n_fin = 0;
      bool ovf = false;
      double minpos = HUGE_VAL;
      for (size_t idx = 0; idx < (size_t)N * P; idx++) {
        const double v = X[idx];
        if (ISNAN(v)) continue;
        if (v > 0.0 && v < minpos) minpos = v;
        if (v < -(double)INT_MAX || v > (double)INT_MAX) { ovf = true; continue; }
        const double iv = (double)(int)v;
        abs_diff += std::fabs(iv - v);
        abs_int += std::fabs(iv);
        n_fin++;
      }
      bool is_int = !ovf;
      if (is_int && n_fin > 0) {
        const double mdiff = (double)(abs_diff / n_fin);
        const double mscale = (double)(abs_int / n_fin);
        const double rel = (mscale > tol) ? (mdiff / mscale) : mdiff;
        if (rel > tol) is_int = false;
      }
      if (!is_int && minpos < HUGE_VAL && minpos > 0.0) {
        for (size_t idx = 0; idx < (size_t)N * P; idx++) if (!ISNAN(X[idx])) X[idx] /= minpos;
      }
      const double inv_logb = (logbase == 2.0 || logbase == 10.0) ? 0.0 : (1.0 / std::log(logbase));
      for (size_t idx = 0; idx < (size_t)N * P; idx++) {
        const double v = X[idx];
        if (!ISNAN(v) && v > 0.0) {
          if (logbase == 2.0) X[idx] = std::log2(v) + 1.0;
          else if (logbase == 10.0) X[idx] = std::log10(v) + 1.0;
          else X[idx] = std::log(v) * inv_logb + 1.0;
        }
      }
      return "";
    }
    case DM_CLR: {
      for (size_t idx = 0; idx < (size_t)N * P; idx++) {
        if (!ISNAN(X[idx]) && X[idx] <= 0.0)
          return "'clr' cannot be used with non-positive data";
      }
      for (int i = 0; i < N; i++) {
        LD s = 0.0; int cnt = 0;
        for (int j = 0; j < P; j++) {
          const double v = at(i, j);
          if (!ISNAN(v)) { const double lv = std::log(v); at(i, j) = lv; s += lv; cnt++; }
        }
        const double m = cnt > 0 ? (double)(s / cnt) : R_NaN;
        for (int j = 0; j < P; j++) if (!ISNAN(at(i, j))) at(i, j) -= m;
      }
      return "";
    }
    case DM_RCLR: {
      for (size_t idx = 0; idx < (size_t)N * P; idx++) {
        if (!ISNAN(X[idx]) && X[idx] < 0.0)
          return "'rclr' cannot be used with negative data";
      }
      for (int i = 0; i < N; i++) {
        LD s = 0.0; int cnt = 0;
        for (int j = 0; j < P; j++) {
          const double v = at(i, j);
          if (!ISNAN(v) && v > 0.0) { s += std::log(v); cnt++; }
        }
        const double m = cnt > 0 ? (double)(s / cnt) : R_NaN;
        for (int j = 0; j < P; j++) {
          const double v = at(i, j);
          if (ISNAN(v)) continue;
          if (v > 0.0) at(i, j) = std::log(v) - m;
          else at(i, j) = ISNAN(m) ? R_NaN : 0.0; // log(0) - finite = -Inf -> 0; log(0) - NaN = NaN
        }
      }
      return "";
    }
    default:
      return "unsupported transform method";
  }
}

// ---- Exact port of vegan 2.6.10 vegdist.c pairwise distance kernels ----
// X is column-major N x S.
double veg_pair(const double *x, int nr, int nc, int i1, int i2, int method) {
  switch (method) {
    case VM_MANHATTAN: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) { dist += std::fabs(x[i1] - x[i2]); count++; }
      }
      return count == 0 ? NA_REAL : dist;
    }
    case VM_GOWER: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) { dist += std::fabs(x[i1] - x[i2]); count++; }
      }
      if (count == 0) return NA_REAL;
      return dist / (double)count;
    }
    case VM_GOWERDZ: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          if (x[i1] > 0.0 || x[i2] > 0.0) { dist += std::fabs(x[i1] - x[i2]); count++; }
        }
      }
      if (count == 0) return NA_REAL;
      return dist / (double)count;
    }
    case VM_EUCLIDEAN:
    case VM_MAHALANOBIS:
    case VM_CHISQUARE:
    case VM_AITCHISON:
    case VM_RAITCHISON: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          const double dev = x[i1] - x[i2];
          dist += dev * dev;
          count++;
        }
      }
      return count == 0 ? NA_REAL : std::sqrt(dist);
    }
    case VM_CHORD: {
      double cp = 0.0, ss1 = 0.0, ss2 = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          count++;
          cp += x[i1] * x[i2];
          ss1 += x[i1] * x[i1];
          ss2 += x[i2] * x[i2];
        }
      }
      if (count == 0) return NA_REAL;
      const double dist = 2.0 * (1.0 - cp / std::sqrt(ss1 * ss2));
      return std::sqrt(dist);
    }
    case VM_HELLINGER: {
      double cp = 0.0, ss1 = 0.0, ss2 = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          count++;
          cp += std::sqrt(x[i1] * x[i2]);
          ss1 += x[i1];
          ss2 += x[i2];
        }
      }
      if (count == 0) return NA_REAL;
      const double dist = 2.0 * (1.0 - cp / std::sqrt(ss1 * ss2));
      return std::sqrt(dist);
    }
    case VM_CANBERRA: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          if (x[i1] != 0.0 || x[i2] != 0.0) {
            count++;
            const double denom = std::fabs(x[i1]) + std::fabs(x[i2]);
            if (denom > 0.0) dist += std::fabs(x[i1] - x[i2]) / denom;
            else dist += R_PosInf;
          }
        }
      }
      return count == 0 ? NA_REAL : dist / (double)count;
    }
    case VM_CLARK: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          if (x[i1] != 0.0 || x[i2] != 0.0) {
            count++;
            const double denom = x[i1] + x[i2];
            if (denom > 0.0) {
              const double t1 = (x[i1] - x[i2]) / denom;
              dist += t1 * t1;
            } else dist += R_PosInf;
          }
        }
      }
      return count == 0 ? NA_REAL : std::sqrt(dist / (double)count);
    }
    case VM_BRAY:
    case VM_JACCARD: {
      double dist = 0.0, total = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          dist += std::fabs(x[i1] - x[i2]);
          total += x[i1] + x[i2];
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      const double b = dist / total;
      return (method == VM_JACCARD) ? (2.0 * b / (1.0 + b)) : b;
    }
    case VM_KULCZYNSKI: {
      double sim = 0.0, t1 = 0.0, t2 = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          sim += (x[i1] < x[i2]) ? x[i1] : x[i2];
          t1 += x[i1];
          t2 += x[i2];
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      double dist = 1.0 - sim / t1 / 2.0 - sim / t2 / 2.0;
      if (dist < 0.0) dist = 0.0;
      return dist;
    }
    case VM_MORISITA: {
      double sim = 0.0, t1 = 0.0, t2 = 0.0, tlam1 = 0.0, tlam2 = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          sim += x[i1] * x[i2];
          t1 += x[i1]; t2 += x[i2];
          tlam1 += x[i1] * (x[i1] - 1.0);
          tlam2 += x[i2] * (x[i2] - 1.0);
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      double dist = 1.0 - 2.0 * sim / (tlam1 / t1 / (t1 - 1.0) + tlam2 / t2 / (t2 - 1.0)) / t1 / t2;
      if (dist < 0.0) dist = 0.0;
      return dist;
    }
    case VM_HORN: {
      double sim = 0.0, t1 = 0.0, t2 = 0.0, sq1 = 0.0, sq2 = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          sim += x[i1] * x[i2];
          t1 += x[i1]; t2 += x[i2];
          sq1 += x[i1] * x[i1];
          sq2 += x[i2] * x[i2];
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      double dist = 1.0 - 2.0 * sim / (sq1 / t1 / t1 + sq2 / t2 / t2) / t1 / t2;
      if (dist < 0.0) dist = 0.0;
      return dist;
    }
    case VM_MOUNTFORD: {
      int sim = 0, t1 = 0, t2 = 0, count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          if (x[i1] > 0.0 && x[i2] > 0.0) sim++;
          if (x[i1] > 0.0) t1++;
          if (x[i2] > 0.0) t2++;
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      double dist;
      if (t1 == 0 || t2 == 0) dist = NA_REAL;
      else if (sim == 0) dist = 0.0;
      else if (sim == t1 || sim == t2) dist = M_LN2;
      else {
        const double J = (double)sim, A = (double)t1, B = (double)t2;
        dist = 2.0 * J / (2.0 * A * B - (A + B) * J);
        for (int it = 0; it < 20; it++) {
          const double oldist = dist;
          const double fun = std::exp(dist * A) + std::exp(dist * B) - std::exp(dist * (A + B - J)) - 1.0;
          const double der = A * std::exp(dist * A) + B * std::exp(dist * B) - (A + B - J) * std::exp(dist * (A + B - J));
          dist -= fun / der;
          if (std::fabs(oldist - dist) / oldist < 1e-5 || std::fabs(oldist - dist) < 1e-12) break;
        }
      }
      return M_LN2 - dist;
    }
    case VM_RAUP: {
      int sim = 0, t1 = 0, t2 = 0, count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          if (x[i1] > 0.0 && x[i2] > 0.0) sim++;
          if (x[i1] > 0.0) t1++;
          if (x[i2] > 0.0) t2++;
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      const int A = (t1 < t2) ? t1 : t2;
      const int B = (t1 < t2) ? t2 : t1;
      return 1.0 - phyper_ts(sim - 1, A, count - A, B);
    }
    case VM_MILLAR: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          const double nk = x[i1] + x[i2];
          if (nk == 0.0) continue;
          const double lognk = std::log(nk);
          const double t1 = (x[i1] > 0.0) ? x[i1] * (std::log(x[i1]) - lognk) : 0.0;
          const double t2 = (x[i2] > 0.0) ? x[i2] * (std::log(x[i2]) - lognk) : 0.0;
          dist += (t1 + t2 + nk * M_LN2) / nk;
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      if (dist < 0.0) dist = 0.0;
      return dist;
    }
    case VM_CHAO: {
      double ionce = 0, itwice = 0, jonce = 0, jtwice = 0, itot = 0, jtot = 0;
      double ishare = 0, jshare = 0, ishar1 = 0, jshar1 = 0;
      int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          count++;
          itot += x[i1]; jtot += x[i2];
          if (x[i1] > 0.0 && x[i2] > 0.0) {
            ishare += x[i1]; jshare += x[i2];
            if (std::fabs(x[i2] - 1.0) < 0.01) { ishar1 += x[i1]; jonce += 1.0; }
            else if (std::fabs(x[i2] - 2.0) < 0.01) { jtwice += 1.0; }
            if (std::fabs(x[i1] - 1.0) < 0.01) { jshar1 += x[i2]; ionce += 1.0; }
            else if (std::fabs(x[i1] - 2.0) < 0.01) { itwice += 1.0; }
          }
        }
      }
      if (count == 0) return NA_REAL;
      double U = ishare / itot;
      if (ishar1 > 0.0) {
        if (jonce < 1.0) jonce = 1.0;
        if (jtwice < 1.0) jtwice = 1.0;
        U += (jtot - 1.0) / jtot * jonce / jtwice / 2.0 * ishar1 / itot;
      }
      if (U > 1.0) U = 1.0;
      double V = jshare / jtot;
      if (jshar1 > 0.0) {
        if (ionce < 1.0) ionce = 1.0;
        if (itwice < 1.0) itwice = 1.0;
        V += (itot - 1.0) / itot * ionce / itwice / 2.0 * jshar1 / jtot;
      }
      if (V > 1.0) V = 1.0;
      double dist = (U <= 0.0 || V <= 0.0) ? 1.0 : (1.0 - U * V / (U + V - U * V));
      if (dist < 0.0) dist = 0.0;
      return dist;
    }
    case VM_CAO: {
      double dist = 0.0; int count = 0;
      for (int j = 0; j < nc; j++, i1 += nr, i2 += nr) {
        if (!ISNAN(x[i1]) && !ISNAN(x[i2])) {
          if (x[i1] == 0.0 && x[i2] == 0.0) continue;
          const double x1 = (x[i1] < 0.1) ? 0.1 : x[i1];
          const double x2 = (x[i2] < 0.1) ? 0.1 : x[i2];
          const double t1 = x1 + x2;
          const double t2 = x1 * std::log(x2) + x2 * std::log(x1);
          dist += std::log(t1) - M_LN2 - t2 / t1;
          count++;
        }
      }
      if (count == 0) return NA_REAL;
      if (dist < 0.0) dist = 0.0;
      return dist / (double)count;
    }
    default:
      return NA_REAL;
  }
}

// Compute Mahalanobis whitened coordinates Y (N x K, column-major) so that Euclidean
// distance between rows of Y equals vegan::vegdist(X, "mahalanobis").
// Uses N x N Gram matrix when N <= S (exact via SVD identity) and S x S cov when N > S.
std::string mahalanobis_coords(const double *X, int N, int S, std::vector<double> &Y, int &K) {
  K = 0;
  if (N < 2 || S < 1) { Y.assign((size_t)N, R_NaN); K = 1; return ""; }
  std::vector<double> xc((size_t)N * S);
  for (int j = 0; j < S; j++) {
    LD sum = 0.0;
    for (int i = 0; i < N; i++) {
      const double v = X[(size_t)j * N + i];
      if (ISNAN(v) || !R_FINITE(v)) return "infinite or missing values in 'mahalanobis'";
      sum += v;
    }
    const double mean = (double)(sum / N);
    for (int i = 0; i < N; i++) xc[(size_t)j * N + i] = X[(size_t)j * N + i] - mean;
  }
  const double tol = std::sqrt(DBL_EPSILON);
  const double inv_df = 1.0 / (double)(N - 1);
  if (N <= S) {
    // Gram matrix G = (xc * xc^T) / (N - 1), N x N symmetric
    std::vector<double> G((size_t)N * N, 0.0);
    for (int j = 0; j < S; j++) {
      const double *col = &xc[(size_t)j * N];
      for (int c = 0; c < N; c++) {
        const double vc = col[c];
        if (vc == 0.0) continue;
        for (int r = 0; r <= c; r++) G[(size_t)c * N + r] += col[r] * vc;
      }
    }
    for (int c = 0; c < N; c++) {
      for (int r = 0; r <= c; r++) {
        const double v = G[(size_t)c * N + r] * inv_df;
        G[(size_t)c * N + r] = v;
        G[(size_t)r * N + c] = v;
      }
    }
    std::vector<double> evals;
    if (!sym_eigen_desc(G, N, evals)) return "mahalanobis eigendecomposition did not converge";
    const double cut = std::max(tol, tol * evals[0]);
    for (int m = 0; m < N; m++) if (evals[m] > cut) K++;
    if (K == 0) { Y.assign((size_t)N, 0.0); K = 1; return ""; }
    Y.resize((size_t)N * K);
    const double sc = std::sqrt((double)(N - 1));
    int col_out = 0;
    for (int m = 0; m < N; m++) if (evals[m] > cut) {
      for (int i = 0; i < N; i++) Y[(size_t)col_out * N + i] = sc * G[(size_t)m * N + i];
      col_out++;
    }
    return "";
  } else {
    // Covariance matrix C = (xc^T * xc) / (N - 1), S x S symmetric
    std::vector<double> C((size_t)S * S, 0.0);
    for (int c = 0; c < S; c++) {
      const double *colc = &xc[(size_t)c * N];
      for (int r = 0; r <= c; r++) {
        const double *colr = &xc[(size_t)r * N];
        LD acc = 0.0;
        for (int i = 0; i < N; i++) acc += (LD)colr[i] * (LD)colc[i];
        const double v = (double)(acc * inv_df);
        C[(size_t)c * S + r] = v;
        C[(size_t)r * S + c] = v;
      }
    }
    std::vector<double> evals;
    if (!sym_eigen_desc(C, S, evals)) return "mahalanobis eigendecomposition did not converge";
    const double cut = std::max(tol, tol * evals[0]);
    for (int m = 0; m < S; m++) if (evals[m] > cut) K++;
    if (K == 0) { Y.assign((size_t)N, 0.0); K = 1; return ""; }
    Y.assign((size_t)N * K, 0.0);
    int col_out = 0;
    for (int m = 0; m < S; m++) if (evals[m] > cut) {
      const double inv_s = 1.0 / std::sqrt(evals[m]);
      for (int j = 0; j < S; j++) {
        const double w = C[(size_t)m * S + j] * inv_s;
        if (w == 0.0) continue;
        const double *xcol = &xc[(size_t)j * N];
        double *ycol = &Y[(size_t)col_out * N];
        for (int i = 0; i < N; i++) ycol[i] += xcol[i] * w;
      }
      col_out++;
    }
    return "";
  }
}

// Compute all pairwise distances for column-major N x S matrix X into out[0..np).
// workbuf is reusable per-thread scratch space.
std::string vegdist_compute(const double *X, int N, int S, int method, bool na_zero,
                            double *out, std::vector<double> &workbuf) {
  const double *src = X;
  int nc = S;
  if (method == VM_GOWER || method == VM_CHISQUARE || method == VM_AITCHISON || method == VM_RAITCHISON) {
    workbuf.assign(X, X + (size_t)N * S);
    const int dm = (method == VM_GOWER) ? DM_RANGE :
                   (method == VM_CHISQUARE) ? DM_CHISQUARE :
                   (method == VM_AITCHISON) ? DM_CLR : DM_RCLR;
    std::string err = apply_decostand(workbuf.data(), N, S, dm, 2.0);
    if (!err.empty()) return err;
    src = workbuf.data();
  } else if (method == VM_MAHALANOBIS) {
    int K = 0;
    std::string err = mahalanobis_coords(X, N, S, workbuf, K);
    if (!err.empty()) return err;
    src = workbuf.data();
    nc = K;
  }
  size_t q = 0;
  for (int j = 0; j < N; j++) {
    for (int i = j + 1; i < N; i++, q++) {
      double d = veg_pair(src, N, nc, i, j, method);
      if (!ISNAN(d) && d < ZAP) d = 0.0;
      if (na_zero && ISNAN(d)) d = 0.0;
      out[q] = d;
    }
  }
  return "";
}

SEXP pack_taxo(const Accum &ac, bool keep, SEXP obs, SEXP rnd) {
  const size_t np = ac.np;
  IntegerVector gt(np), lt(np);
  LogicalVector zero(np);
  for (size_t p = 0; p < np; p++) {
    if (ac.has_nan(p)) { gt[p] = NA_INTEGER; lt[p] = NA_INTEGER; }
    else { gt[p] = ac.gt[p]; lt[p] = ac.lt[p]; }
    zero[p] = ac.rand > 1 && ac.constant(p);
  }
  List out = List::create(_["obs"] = obs, _["gt"] = gt, _["lt"] = lt, _["zero"] = zero,
                          _["rand"] = keep ? rnd : R_NilValue, _["nrand"] = ac.rand);
  if (ac.moments) {
    NumericVector m(np), s(np);
    for (size_t p = 0; p < np; p++) ac.stats(p, m[p], s[p]);
    out["mean"] = m; out["sd"] = s;
  }
  return out;
}

}  // namespace

// Standalone test/helper exports for unit verification against vegan::decostand / vegan::vegdist
// [[Rcpp::export(name=".decostand_cpp")]]
NumericMatrix decostand_cpp(NumericMatrix x, int method, double logbase) {
  NumericMatrix out = clone(x);
  std::string err = apply_decostand(out.begin(), out.nrow(), out.ncol(), method, logbase);
  if (!err.empty()) stop("%s", err.c_str());
  return out;
}

// [[Rcpp::export(name=".vegdist_cpp")]]
NumericVector vegdist_cpp(NumericMatrix x, int method, bool na_zero, int nthread) {
  const int N = x.nrow(), S = x.ncol();
  const size_t np = n_pairs_taxo(N);
  NumericVector out(np);
  std::vector<double> buf;
  const double *src = x.begin();
  int nc = S;
  if (method == VM_GOWER || method == VM_CHISQUARE || method == VM_AITCHISON || method == VM_RAITCHISON) {
    buf.assign(src, src + (size_t)N * S);
    const int dm = (method == VM_GOWER) ? DM_RANGE :
                   (method == VM_CHISQUARE) ? DM_CHISQUARE :
                   (method == VM_AITCHISON) ? DM_CLR : DM_RCLR;
    std::string err = apply_decostand(buf.data(), N, S, dm, 2.0);
    if (!err.empty()) stop("%s", err.c_str());
    src = buf.data();
  } else if (method == VM_MAHALANOBIS) {
    int K = 0;
    std::string err = mahalanobis_coords(src, N, S, buf, K);
    if (!err.empty()) stop("%s", err.c_str());
    src = buf.data();
    nc = K;
  }
  const int nt = n_threads(nthread);
  double *op = out.begin();
  if (nt == 1 || np < 512) {
    size_t q = 0;
    for (int j = 0; j < N; j++) {
      for (int i = j + 1; i < N; i++, q++) {
        double d = veg_pair(src, N, nc, i, j, method);
        if (!ISNAN(d) && d < ZAP) d = 0.0;
        if (na_zero && ISNAN(d)) d = 0.0;
        op[q] = d;
      }
    }
  } else {
    Guard gd;
#pragma omp parallel for schedule(dynamic, 4) num_threads(nt)
    for (int j = 0; j < N - 1; j++) gd.run([&] {
      size_t q = pair_id(j + 1, j, N);
      for (int i = j + 1; i < N; i++, q++) {
        double d = veg_pair(src, N, nc, i, j, method);
        if (!ISNAN(d) && d < ZAP) d = 0.0;
        if (na_zero && ISNAN(d)) d = 0.0;
        op[q] = d;
      }
    });
    gd.rethrow();
  }
  return out;
}

// Generate a batch of random community matrices [it0, it0 + count) on C++ threads.
// Used safely by the custom-R-function transform.method path (never calls R from OpenMP!).
// [[Rcpp::export(name=".rc_draw_batch_cpp")]]
List rc_draw_batch_cpp(int N, int P, NumericMatrix prob_sp, NumericMatrix prob_ab,
                       IntegerVector group, IntegerVector Si, NumericVector Ni,
                       bool dirichlet, bool plus1, int it0, int count,
                       NumericVector seed, int nthread) {
  const int G = prob_sp.ncol();
  if (prob_sp.nrow() != P || prob_ab.nrow() != P || prob_ab.ncol() != G ||
      group.size() != N || Si.size() != N || Ni.size() != N) stop("dimensions do not match.");
  std::vector<ComSampler> cs(G);
  for (int g = 0; g < G; g++) cs[g].init(P, prob_sp.begin() + (size_t)P * g, prob_ab.begin() + (size_t)P * g, dirichlet, plus1);
  const uint64_t sd = seed.size() == 2 ? (((uint64_t)seed[0] << 32) ^ (uint64_t)seed[1]) : 0;
  const int nt = n_threads(nthread);
  List out(count);
  std::vector<double *> ptrs(count);
  for (int b = 0; b < count; b++) {
    NumericMatrix m(N, P);
    out[b] = m;
    ptrs[b] = m.begin();
  }
  std::vector<ComSampler::Work> wks(nt);
  Guard gd;
#pragma omp parallel num_threads(nt)
  {
    ComSampler::Work &wk = wks[thread_id()];
#pragma omp for schedule(dynamic, 4)
    for (int q = 0; q < count * N; q++) gd.run([&] {
      const int b = q / N, i = q % N, it = it0 + b;
      Rng g(sd, it, i);
      cs[group[i]].draw(g, Si[i], Ni[i], wk);
      if (wk.fail) return;
      double *dst = ptrs[b];
      for (int j : wk.ids) dst[(size_t)j * N + i] = wk.cnt[j];
    });
  }
  gd.rethrow();
  for (const auto &wk : wks) if (wk.fail) stop("too few positive probabilities");
  return out;
}

// General multi-threaded C++ taxonomic null model for all 22 vegdist methods and
// all 14 sample-preserving decostand transforms (plus multi-bin & duplicate-species support).
// [[Rcpp::export(name=".rc_taxo_null_cpp")]]
List rc_taxo_null_cpp(NumericMatrix com, List obins, List nbins, int veg_method, int deco_method,
                      double logbase, bool na_zero, NumericMatrix prob_sp, NumericMatrix prob_ab,
                      IntegerVector group, IntegerVector Si, NumericVector Ni,
                      bool dirichlet, bool plus1, int rand, NumericVector seed,
                      bool moments, bool keep, int nthread, Nullable<List> inject) {
  const int N = com.nrow(), P0 = com.ncol(), P = prob_sp.nrow(), G = prob_sp.ncol(), B = obins.size();
  if (nbins.size() != B || prob_ab.nrow() != P || prob_ab.ncol() != G ||
      group.size() != N || Si.size() != N || Ni.size() != N) stop("dimensions do not match.");
  for (int g : group) if (g < 0 || g >= G) stop("wrong metacommunity.");
  const size_t np = n_pairs_taxo(N);
  const int nt = n_threads(nthread);

  std::vector<std::vector<int>> ob(B), nb(B);
  for (int u = 0; u < B; u++) {
    IntegerVector oi = obins[u], ni = nbins[u];
    ob[u].resize(oi.size());
    for (int k = 0; k < oi.size(); k++) {
      if (oi[k] == NA_INTEGER || oi[k] < 1 || oi[k] > P0) stop("wrong bin index.");
      ob[u][k] = oi[k] - 1;
    }
    nb[u].resize(ni.size());
    for (int k = 0; k < ni.size(); k++) {
      if (ni[k] == NA_INTEGER || ni[k] < 1 || ni[k] > P) stop("wrong bin index.");
      nb[u][k] = ni[k] - 1;
    }
  }

  // Observed: transform whole community first, then slice each bin and run vegdist
  std::vector<double> obs_com(com.begin(), com.end());
  {
    std::string err = apply_decostand(obs_com.data(), N, P0, deco_method, logbase);
    if (!err.empty()) stop("%s", err.c_str());
  }
  List obsl(B), rndl(B);
  std::vector<double *> op(B), rp(B, nullptr);
  std::vector<Accum> ac(B);
  for (int u = 0; u < B; u++) {
    NumericVector o(np); obsl[u] = o; op[u] = o.begin();
    if (keep) { NumericMatrix r((int)np, rand); rndl[u] = r; rp[u] = r.begin(); }
  }
  {
    std::string first_err;
    Guard gd;
#pragma omp parallel num_threads(nt)
    {
      std::vector<double> sub, work;
#pragma omp for schedule(dynamic, 1)
      for (int u = 0; u < B; u++) gd.run([&] {
        const int sb = (int)ob[u].size();
        sub.resize((size_t)N * sb);
        for (int k = 0; k < sb; k++) {
          std::memcpy(&sub[(size_t)k * N], &obs_com[(size_t)ob[u][k] * N], sizeof(double) * N);
        }
        std::string err = vegdist_compute(sub.data(), N, sb, veg_method, na_zero, op[u], work);
        if (!err.empty()) {
#pragma omp critical(icamp_taxo_err)
          { if (first_err.empty()) first_err = err; }
        }
        ac[u].init(np, rand, moments, op[u]);
      });
    }
    gd.rethrow();
    if (!first_err.empty()) stop("%s", first_err.c_str());
  }

  std::vector<ComSampler> cs(G);
  std::vector<NumericMatrix> inj;
  if (inject.isNotNull()) {
    List l(inject);
    for (int r = 0; r < l.size(); r++) inj.push_back(as<NumericMatrix>(l[r]));
    if ((int)inj.size() != rand) stop("inject: wrong length.");
    for (const NumericMatrix &m : inj) if (m.nrow() != N || m.ncol() != P) stop("inject: wrong size.");
  } else {
    for (int g = 0; g < G; g++) cs[g].init(P, prob_sp.begin() + (size_t)P * g, prob_ab.begin() + (size_t)P * g, dirichlet, plus1);
  }

  const uint64_t sd = seed.size() == 2 ? (((uint64_t)seed[0] << 32) ^ (uint64_t)seed[1]) : 0;
  // Batch size tuned to feed all threads while capping dist_buf at ~256 MB
  const size_t per_it = std::max((size_t)1, (size_t)B * np);
  const int max_b = (int)std::max((size_t)1, ((size_t)32 * 1024 * 1024) / per_it);
  const int batch = (nt == 1) ? 1 : std::max(1, std::min({rand, max_b, std::max(8, 2 * nt)}));
  std::vector<double> dist_buf((size_t)batch * B * np);
  struct Worker {
    ComSampler::Work wk;
    std::vector<double> mat, sub, work;
    std::string err;
  };
  std::vector<Worker> wv(nt);
  Guard gd;

  for (int b0 = 0, b1; b0 < rand; b0 = b1) {
    b1 = (rand - b0 > batch) ? (b0 + batch) : rand;
    const int nb_it = b1 - b0;
#pragma omp parallel num_threads(nt)
    {
      Worker &W = wv[thread_id()];
#pragma omp for schedule(dynamic, 1)
      for (int q = 0; q < nb_it; q++) gd.run([&] {
        if (!W.err.empty() || W.wk.fail) return;
        const int it = b0 + q;
        W.mat.assign((size_t)N * P, 0.0);
        if (!inj.empty()) {
          std::memcpy(W.mat.data(), inj[it].begin(), sizeof(double) * (size_t)N * P);
        } else {
          for (int i = 0; i < N; i++) {
            Rng g(sd, it, i);
            cs[group[i]].draw(g, Si[i], Ni[i], W.wk);
            if (W.wk.fail) return;
            for (int j : W.wk.ids) W.mat[(size_t)j * N + i] = W.wk.cnt[j];
          }
        }
        std::string err = apply_decostand(W.mat.data(), N, P, deco_method, logbase);
        if (!err.empty()) { W.err = err; return; }
        for (int u = 0; u < B; u++) {
          const int sb = (int)nb[u].size();
          W.sub.resize((size_t)N * sb);
          for (int k = 0; k < sb; k++) {
            std::memcpy(&W.sub[(size_t)k * N], &W.mat[(size_t)nb[u][k] * N], sizeof(double) * N);
          }
          double *dst = &dist_buf[((size_t)q * B + u) * np];
          err = vegdist_compute(W.sub.data(), N, sb, veg_method, na_zero, dst, W.work);
          if (!err.empty()) { W.err = err; return; }
        }
      });
      // Deterministic iteration-order reduction per bin (strictly thread-count invariant)
#pragma omp for schedule(dynamic, 1)
      for (int u = 0; u < B; u++) gd.run([&] {
        for (int q = 0; q < nb_it; q++) {
          const int it = b0 + q;
          const double *src = &dist_buf[((size_t)q * B + u) * np];
          ac[u].add(0, np, src, it);
          if (keep) std::memcpy(rp[u] + np * it, src, sizeof(double) * np);
        }
      });
    }
    gd.rethrow();
    for (const auto &W : wv) {
      if (W.wk.fail) stop("too few positive probabilities");
      if (!W.err.empty()) stop("%s", W.err.c_str());
    }
    checkUserInterrupt();
  }

  List out(B);
  for (int u = 0; u < B; u++) out[u] = pack_taxo(ac[u], keep, obsl[u], keep ? (SEXP)rndl[u] : R_NilValue);
  return out;
}

// Streaming state for custom R transform.method functions: R executes transform.method()
// safely on the main thread in batches, while C++ OpenMP computes vegdist and streaming Accum.
namespace {
struct TaxoCustomState {
  int B = 0, N = 0, rand = 0;
  size_t np = 0;
  bool keep = false;
  std::vector<Accum> ac;
  std::vector<std::vector<double>> obs, rnd;
};
}  // namespace

// [[Rcpp::export(name=".rc_taxo_custom_init_cpp")]]
SEXP rc_taxo_custom_init_cpp(NumericMatrix obs_com, List obins, int veg_method, bool na_zero,
                             int rand, bool moments, bool keep, int nthread) {
  const int N = obs_com.nrow(), P0 = obs_com.ncol(), B = obins.size();
  const size_t np = n_pairs_taxo(N);
  const int nt = n_threads(nthread);
  std::vector<std::vector<int>> ob(B);
  for (int u = 0; u < B; u++) {
    IntegerVector oi = obins[u];
    ob[u].resize(oi.size());
    for (int k = 0; k < oi.size(); k++) {
      if (oi[k] == NA_INTEGER || oi[k] < 1 || oi[k] > P0) stop("wrong bin index.");
      ob[u][k] = oi[k] - 1;
    }
  }
  auto *st = new TaxoCustomState();
  XPtr<TaxoCustomState> xp(st, true);
  st->B = B; st->N = N; st->rand = rand; st->np = np; st->keep = keep;
  st->ac.resize(B); st->obs.resize(B);
  if (keep) st->rnd.resize(B);
  for (int u = 0; u < B; u++) {
    st->obs[u].resize(np);
    if (keep) st->rnd[u].resize(np * (size_t)rand);
  }
  const double *src = obs_com.begin();
  std::string first_err;
  Guard gd;
#pragma omp parallel num_threads(nt)
  {
    std::vector<double> sub, work;
#pragma omp for schedule(dynamic, 1)
    for (int u = 0; u < B; u++) gd.run([&] {
      const int sb = (int)ob[u].size();
      sub.resize((size_t)N * sb);
      for (int k = 0; k < sb; k++) {
        std::memcpy(&sub[(size_t)k * N], &src[(size_t)ob[u][k] * N], sizeof(double) * N);
      }
      std::string err = vegdist_compute(sub.data(), N, sb, veg_method, na_zero, st->obs[u].data(), work);
      if (!err.empty()) {
#pragma omp critical(icamp_taxo_cerr)
        { if (first_err.empty()) first_err = err; }
      }
      st->ac[u].init(np, rand, moments, st->obs[u].data());
    });
  }
  gd.rethrow();
  if (!first_err.empty()) stop("%s", first_err.c_str());
  return xp;
}

// [[Rcpp::export(name=".rc_taxo_custom_add_cpp")]]
void rc_taxo_custom_add_cpp(SEXP xp_sexp, List t_mats, List nbins, int veg_method,
                            bool na_zero, int it0, int nthread) {
  XPtr<TaxoCustomState> xp(xp_sexp);
  TaxoCustomState &st = *xp;
  const int B = st.B, N = st.N, M = t_mats.size();
  const size_t np = st.np;
  if (nbins.size() != B) stop("dimensions do not match.");
  if (M == 0) return;
  if (it0 < 0 || it0 + M > st.rand) stop("iteration range out of bounds.");
  std::vector<NumericMatrix> mats;
  mats.reserve(M);
  int P = -1;
  for (int q = 0; q < M; q++) {
    NumericMatrix m = as<NumericMatrix>(t_mats[q]);
    if (m.nrow() != N) stop("custom transform.method changed the number of samples.");
    if (P < 0) P = m.ncol();
    else if (m.ncol() != P) stop("custom transform.method returned inconsistent column counts.");
    mats.push_back(m);
  }
  std::vector<std::vector<int>> nb(B);
  for (int u = 0; u < B; u++) {
    IntegerVector ni = nbins[u];
    nb[u].resize(ni.size());
    for (int k = 0; k < ni.size(); k++) {
      if (ni[k] == NA_INTEGER || ni[k] < 1 || ni[k] > P) stop("wrong bin index.");
      nb[u][k] = ni[k] - 1;
    }
  }
  const int nt = n_threads(nthread);
  std::vector<double> dist_buf((size_t)M * B * np);
  std::string first_err;
  Guard gd;
#pragma omp parallel num_threads(nt)
  {
    std::vector<double> sub, work;
#pragma omp for schedule(dynamic, 1)
    for (int task = 0; task < M * B; task++) gd.run([&] {
      const int q = task / B, u = task % B;
      const int sb = (int)nb[u].size();
      const double *src = mats[q].begin();
      sub.resize((size_t)N * sb);
      for (int k = 0; k < sb; k++) {
        std::memcpy(&sub[(size_t)k * N], &src[(size_t)nb[u][k] * N], sizeof(double) * N);
      }
      double *dst = &dist_buf[((size_t)q * B + u) * np];
      std::string err = vegdist_compute(sub.data(), N, sb, veg_method, na_zero, dst, work);
      if (!err.empty()) {
#pragma omp critical(icamp_taxo_cerr2)
        { if (first_err.empty()) first_err = err; }
      }
    });
#pragma omp for schedule(dynamic, 1)
    for (int u = 0; u < B; u++) gd.run([&] {
      for (int q = 0; q < M; q++) {
        const int it = it0 + q;
        const double *src = &dist_buf[((size_t)q * B + u) * np];
        st.ac[u].add(0, np, src, it);
        if (st.keep) std::memcpy(&st.rnd[u][np * it], src, sizeof(double) * np);
      }
    });
  }
  gd.rethrow();
  if (!first_err.empty()) stop("%s", first_err.c_str());
}

// [[Rcpp::export(name=".rc_taxo_custom_pack_cpp")]]
List rc_taxo_custom_pack_cpp(SEXP xp_sexp) {
  XPtr<TaxoCustomState> xp(xp_sexp);
  TaxoCustomState &st = *xp;
  const int B = st.B;
  const size_t np = st.np;
  List out(B);
  for (int u = 0; u < B; u++) {
    NumericVector o(st.obs[u].begin(), st.obs[u].end());
    SEXP rsexp = R_NilValue;
    if (st.keep) {
      NumericMatrix rm((int)np, st.rand);
      std::memcpy(rm.begin(), st.rnd[u].data(), sizeof(double) * np * (size_t)st.rand);
      rsexp = rm;
    }
    out[u] = pack_taxo(st.ac[u], st.keep, o, rsexp);
  }
  return out;
}
