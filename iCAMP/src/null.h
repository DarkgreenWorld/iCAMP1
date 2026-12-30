// Null-model kernels shared by the exported functions.
#ifndef ICAMP_NULL_H
#define ICAMP_NULL_H
#include "common.h"
#include <Rcpp.h>

const double *big_ptr(SEXP address, int &S);  // in tree.cpp

// Statistics of every sample pair over the randomizations, updated in the order of iterations.
struct Accum {
  size_t np; int rand; bool moments;
  const double *obs;
  std::vector<int> gt, lt;          // number of null values below / above the observed one
  std::vector<double> ref;          // first null value
  std::vector<unsigned char> flag;  // bit 0: varies, bit 1: has_nan, bit 2: has_pinf, bit 3: has_ninf
  std::vector<LD> s1, s2;           // sum of (x - ref); sum of squares around the running mean
  void init(size_t np_, int rand_, bool m, const double *o) {
    np = np_; rand = rand_; moments = m; obs = o;
    gt.assign(np, 0); lt.assign(np, 0); ref.assign(np, 0.0); flag.assign(np, 0);
    if (m) { s1.assign(np, 0); s2.assign(np, 0); }
  }
  // values of the pairs [a, a+n) in iteration `it`: v[0..n)
  void add(size_t a, size_t n, const double *v, int it) {
    const double *o = obs + a; int *g = gt.data() + a, *l = lt.data() + a;
    double *r = ref.data() + a; unsigned char *fl = flag.data() + a;
    if (it == 0) {
      for (size_t p = 0; p < n; p++) {
        const double x = v[p];
        r[p] = x;
        if (ISNAN(x)) fl[p] |= 2;
        else if (!R_FINITE(x)) fl[p] |= (x > 0 ? 4 : 8);
      }
    }
    for (size_t p = 0; p < n; p++) {
      const double x = v[p];
      if (ISNAN(x)) { fl[p] |= 2; continue; }
      if (!R_FINITE(x)) fl[p] |= (x > 0 ? 4 : 8);
      if (x != r[p]) fl[p] |= 1;
      g[p] += o[p] > x;
      l[p] += o[p] < x;
    }
    if (!moments || it == 0) return;
    // Youngs & Cramer (1971): no cancellation, whatever the first value is
    const LD k = (LD)it + 1, c = 1 / (k * it);
    for (size_t p = 0; p < n; p++) {
      if (fl[p] & 14) continue;
      const LD d = (LD)v[p] - r[p], t = s1[a + p] + d, e = k * d - t;
      s1[a + p] = t; s2[a + p] += e * e * c;
    }
  }
  // same rounding steps as mean() and sd() in R: sd is taken around the mean rounded to double
  void stats(size_t p, double &mean, double &sd) const {
    const unsigned char f = flag[p];
    if (f & 2) { mean = R_NaN; sd = rand < 2 ? NA_REAL : R_NaN; return; }
    if (f & 12) {
      mean = ((f & 12) == 12) ? R_NaN : ((f & 4) ? R_PosInf : R_NegInf);
      sd = rand < 2 ? NA_REAL : R_NaN;
      return;
    }
    const LD m = (LD)ref[p] + s1[p] / rand;
    mean = (double)m;
    if (rand < 2) { sd = NA_REAL; return; }
    // true mean minus rounded mean; ref - mean is exact when the null values differ in their last digits only
    const LD dl = ((LD)ref[p] - mean) + s1[p] / rand, ss = s2[p] + dl * dl * rand;
    sd = (f & 1) ? std::sqrt((double)(ss / (rand - 1))) : 0.0;  // sqrt(var), var rounded to double
  }
  // sd(...) == 0 in R: also if the variance is too small for a double (NaN/Inf -> sd is NaN, not 0)
  bool constant(size_t p) const {
    const unsigned char f = flag[p];
    if (f & 14) return false;
    if (!(f & 1)) return true;
    if (!moments) return false;
    double m, s; stats(p, m, s);
    return s == 0;
  }
  bool has_nan(size_t p) const { return (flag[p] & 2) != 0 || ISNAN(obs[p]); }
};

// One bin of one community: for sample i, positions pos[ptr[i]..ptr[i+1]) with weights w,
// listed in the order in which R would add them up.
struct Rows {
  std::vector<size_t> ptr;
  std::vector<int> pos;
  std::vector<double> w;
};

// Sorted nearest neighbours of each species, to find the nearest present relative quickly.
struct Knn {
  int S = 0, K = 0;
  std::vector<int> id;
  std::vector<double> d;
  void build(const double *D, int S_, int K_, int nt);
};

struct PairWork {
  std::vector<double> tmp, tr, acc, full;
  std::vector<char> present;
};

// betaMNTD on a big.matrix: is it faster to build the neighbour table? per: species per sample
inline bool knn_pays(double per, int S) { return S >= 1000 && per * 0.25 > 2.0 / (per / S); }

// Mean (mntd=false) or nearest (mntd=true) distances between all pairs of samples.
//   out[pair_id(i,k)] = (r(i,k) + r(k,i)) / 2,  r(i,k) = sum_j c(i,j) * wr(k,j)
//   c(i,j) = sum_l wl(i,l) * D(l,j)    or    min_{l present in i} D(l,j), 0 if j is present in i
//   (excl: min over the other species, for all j)
// D is stored so that D(l, .) is contiguous. All sums run in the order given by Rows, as in the
// reference BLAS used by R, so the results are the same to the last bit.
// denom: NULL, or the number of species of each sample (unweighted betaMNTD).
void pair_dist(const Rows &x, int N, const double *D, int S, bool mntd, bool excl, const Knn *knn,
               const double *denom, PairWork &wk, double *out);

// Weighted sampling and random communities (null model "taxa shuffle" of the Bray-Curtis part)
struct Alias {
  std::vector<double> pr; std::vector<int> al, id;
  std::vector<int> sm, lg;
  LD total = 0;
  void build(const double *w, const int *ids, int n);
  int draw(Rng &g) const {
    uint32_t k = g.below((uint32_t)id.size());
    return g.unif() < pr[k] ? id[k] : id[al[k]];
  }
};
int rbinom_core(Rng &g, int n, double p);
double rgamma_small(Rng &g, double a);

struct ComSampler {
  int P; const double *psp, *pab;
  bool dirichlet, single_plus1;
  Alias base;
  struct Work {
    std::vector<char> mark; std::vector<double> cnt, wt; std::vector<LD> suf; std::vector<int> ids, rest; Alias a, b; bool fail = false;
  };
  void init(int P_, const double *psp_, const double *pab_, bool dir, bool sp1);
  // fills wk.ids with the species and wk.cnt[species] with their abundance
  void draw(Rng &g, int Si, double Ni, Work &wk) const;
};
#endif
