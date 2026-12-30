#include "null.h"
#include <memory>
#include <climits>
using namespace Rcpp;

namespace {
size_t n_pairs(int N) {
  const size_t np = (size_t)N * (N - 1) / 2;
  if (np > (size_t)INT_MAX) stop("too many samples.");      // more rows than an R matrix can have
  return np;
}

Rows rows_of(const NumericMatrix &w) {
  const int N = w.nrow(), S = w.ncol();
  Rows r; r.ptr.assign(N + 1, 0);
  const double *x = w.begin();
  for (int j = 0; j < S; j++) for (int i = 0; i < N; i++) if (x[(size_t)N * j + i] != 0) r.ptr[i + 1]++;
  for (int i = 0; i < N; i++) r.ptr[i + 1] += r.ptr[i];
  r.pos.resize(r.ptr[N]); r.w.resize(r.ptr[N]);
  std::vector<size_t> f(r.ptr.begin(), r.ptr.end() - 1);
  for (int j = 0; j < S; j++) for (int i = 0; i < N; i++) {
    double v = x[(size_t)N * j + i];
    if (v != 0) { r.pos[f[i]] = j; r.w[f[i]++] = v; }
  }
  return r;
}

// pointer to D with D(l,.) contiguous; transposed copy only if D is not symmetric
struct DistMat {
  std::vector<double> buf; const double *p; int S; bool sym;
  explicit DistMat(const NumericMatrix &D) {
    S = D.nrow(); const double *x = D.begin(); sym = true;
    for (int j = 0; sym && j < S; j++) for (int i = 0; i < j; i++)
      if (x[(size_t)S * j + i] != x[(size_t)S * i + j]) { sym = false; break; }
    p = x;
    if (!sym) {
      buf.resize((size_t)S * S);
      for (int j = 0; j < S; j++) for (int i = 0; i < S; i++) buf[(size_t)S * i + j] = x[(size_t)S * j + i];
      p = buf.data();
    }
  }
};

// neighbour table for betaMNTD when scanning all present species would be slower
bool want_knn(const DistMat &D, double nnz, int N, int &K) {
  if (!D.sym || D.S < 1000) return false;
  double per = nnz / N, dens = per / D.S;
  if (dens <= 0) return false;
  K = std::min(D.S, std::max(16, std::min(256, (int)(5 / dens))));
  return per * 0.25 > 2.0 / dens;
}

SEXP pack(const Accum &ac, bool keep, SEXP obs, SEXP rnd) {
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

// run all randomizations of one bin; rowsAt(it, rows, denom) prepares iteration `it`;
// top: called outside of any OpenMP region
template <class F>
void run_bin(int N, int rand, const double *D, int S, bool mntd, bool excl, const Knn *knn, bool usedenom,
             F rowsAt, Accum &ac, double *keep, int nt, bool top) {
  const size_t np = ac.np;
  const int B = nt == 1 ? 1 : std::max(1, std::min(rand, nt * 4));
  std::vector<double> buf;
  if (!keep) buf.resize(np * B);
  struct Local { Rows r; std::vector<double> dn; PairWork wk; };
  std::vector<Local> loc(nt);
  Guard gd;
  for (int b0 = 0, b1; b0 < rand; b0 = b1) {
    b1 = rand - b0 > B ? b0 + B : rand;
    auto val = [&](int it) { return keep ? keep + np * it : buf.data() + np * (it - b0); };
#pragma omp parallel num_threads(nt) if (nt > 1)
    {
      Local &L = loc[nt > 1 ? thread_id() : 0];
#pragma omp for schedule(dynamic, 1)
      for (int it = b0; it < b1; it++) gd.run([&] {
        rowsAt(it, L.r, L.dn);
        pair_dist(L.r, N, D, S, mntd, excl, knn, usedenom ? L.dn.data() : nullptr, L.wk, val(it));
      });
#pragma omp for schedule(static)
      for (long long c = 0; c < (long long)((np + 4095) / 4096); c++) {
        const size_t a = (size_t)c * 4096, n = std::min(np - a, (size_t)4096);
        for (int it = b0; it < b1; it++) ac.add(a, n, val(it) + a, it);
      }
    }
    gd.rethrow();
    if (top) checkUserInterrupt();
  }
}

// MPD or MNTD of one sample with species pos[0..m) and weights wt; c: working space
double single_dist(const double *D, int S, const int *pos, const double *wt, int m, bool mntd, bool weighted, std::vector<double> &c) {
  if (m == 0) return R_NaN;
  LD s = 0;
  if (mntd) {
    c.assign(m, HUGE_VAL);
    for (int l = 0; l < m; l++) { const double *d = D + (size_t)S * pos[l]; for (int t = 0; t < m; t++) if (t != l) c[t] = std::min(c[t], d[pos[t]]); }
    if (weighted) { if (m > 1) for (int t = 0; t < m; t++) s += c[t] * wt[t]; return (double)s; }
    if (m == 1) return R_PosInf;
    for (int t = 0; t < m; t++) s += c[t];
    s /= m; LD z = 0; for (int t = 0; t < m; t++) z += c[t] - s;
    return (double)(s + z / m);
  }
  c.assign(m, 0.0);
  for (int l = 0; l < m; l++) { const double *d = D + (size_t)S * pos[l]; for (int t = 0; t < m; t++) c[t] += wt[l] * d[pos[t]]; }
  for (int t = 0; t < m; t++) { double z = c[t] * wt[t]; s += z; }
  const double res = (double)s;
  return weighted ? res : res * ((double)m / (m - 1.0));
}

const double ZAP = 1e-15;   // vegan::vegdist() sets smaller distances to zero

double bray(const int *ia, const double *a, int na, const int *ib, const double *b, int nb) {
  double s = 0, t = 0; int x = 0, y = 0;
  while (x < na || y < nb) {
    const int p = x < na ? ia[x] : INT32_MAX, q = y < nb ? ib[y] : INT32_MAX;
    const double u = p <= q ? a[x] : 0.0, v = q <= p ? b[y] : 0.0;
    s += std::fabs(u - v); t += u + v;
    x += p <= q; y += q <= p;
  }
  return t > 0 ? s / t : 0.0;
}
}  // namespace

// Permutations as drawn by permute::shuffleSet(n, nset) with free permutation (R's generator)
// [[Rcpp::export(name=".shuffle_set_cpp")]]
IntegerMatrix shuffle_set_cpp(int n, int nset) {
  IntegerMatrix out(nset, n);
  std::vector<int> x(n);
  int *o = out.begin();
  for (int s = 0; s < nset; s++) {
    for (int i = 0; i < n; i++) x[i] = i;
    int m = n;
    for (int i = 0; i < n; i++) {
      int j = (int)R_unif_index((double)m);
      o[s + (size_t)nset * i] = x[j] + 1;
      x[j] = x[--m];
    }
  }
  return out;
}

// permutations from the C++ generator
// [[Rcpp::export(name=".shuffle_own_cpp")]]
IntegerMatrix shuffle_own_cpp(int n, int nset, NumericVector seed) {
  IntegerMatrix out(nset, n);
  int *o = out.begin();
  uint64_t sd = ((uint64_t)seed[0] << 32) ^ (uint64_t)seed[1];
  std::vector<int> x(n);
  for (int s = 0; s < nset; s++) {
    Rng g(sd, s, 0x5045524dULL);
    for (int i = 0; i < n; i++) x[i] = i;
    for (int i = n - 1; i > 0; i--) std::swap(x[i], x[g.below(i + 1)]);
    for (int i = 0; i < n; i++) o[s + (size_t)nset * i] = x[i] + 1;
  }
  return out;
}

// Phylogenetic null model within one bin: distances permuted among species.
// w: samples x species weights; perm: rand x species, null distance d*(j,j') = D(perm_j, perm_j')
// [[Rcpp::export(name=".within_null_cpp")]]
SEXP within_null_cpp(NumericMatrix w, NumericMatrix D, IntegerMatrix perm, bool mntd, bool unweighted,
                     bool exclude, bool moments, bool keep, int nthread) {
  const int N = w.nrow(), S = w.ncol(), R = perm.nrow();
  if (D.nrow() != S || D.ncol() != S || perm.ncol() != S) stop("dimensions do not match.");
  const size_t np = n_pairs(N);
  Rows x = rows_of(w);
  DistMat dm(D);
  std::vector<double> dn0(N);
  for (int i = 0; i < N; i++) dn0[i] = x.ptr[i + 1] - x.ptr[i];
  const bool ud = mntd && unweighted;
  int nt = n_threads(nthread), K = 0;
  Knn knn; bool uk = mntd && want_knn(dm, x.ptr[N], N, K);
  if (uk) knn.build(dm.p, S, K, nt);
  NumericVector obs(np);
  PairWork wk;
  pair_dist(x, N, dm.p, S, mntd, exclude, uk ? &knn : nullptr, ud ? dn0.data() : nullptr, wk, obs.begin());
  Accum ac; ac.init(np, R, moments, obs.begin());
  NumericMatrix rnd(keep ? (int)np : 0, keep ? R : 0);
  const int *pm = perm.begin();
  auto f = [&](int it, Rows &r, std::vector<double> &dn) {
    if (r.ptr.empty()) { r = x; dn = dn0; }
    for (size_t t = 0; t < x.pos.size(); t++) r.pos[t] = pm[it + (size_t)R * x.pos[t]] - 1;
  };
  run_bin(N, R, dm.p, S, mntd, exclude, uk ? &knn : nullptr, ud, f, ac, keep ? rnd.begin() : nullptr, nt, true);
  return pack(ac, keep, obs, rnd);
}

// Phylogenetic null model across all bins: species permuted among all bins.
// null community com*(i,c) = com(i, perm_c); bins: 1-based columns of com in each bin; Ds: distances
// usum: length 0 if unit.sum is NULL
// [[Rcpp::export(name=".across_null_cpp")]]
List across_null_cpp(NumericMatrix com, List bins, List Ds, IntegerMatrix perm, NumericVector usum,
                     bool mntd, bool weighted, bool exclude, bool moments, bool keep, int nthread) {
  const int N = com.nrow(), P = com.ncol(), R = perm.nrow(), B = bins.size();
  if (perm.ncol() != P) stop("dimensions do not match.");
  const size_t np = n_pairs(N);
  const bool hu = usum.size() > 0;
  // columns of com, non-zero entries only
  std::vector<size_t> cp(P + 1, 0); std::vector<int> ci; std::vector<double> cv;
  const double *x = com.begin();
  for (int j = 0; j < P; j++) {
    for (int i = 0; i < N; i++) { double v = x[(size_t)N * j + i]; if (v != 0) { ci.push_back(i); cv.push_back(weighted ? v : 1.0); } }
    cp[j + 1] = ci.size();
  }
  std::vector<std::vector<int>> bc(B);
  std::vector<std::unique_ptr<DistMat>> dm(B);
  std::vector<NumericMatrix> dkeep;
  std::vector<double> cost(B); double tot = 0;
  for (int u = 0; u < B; u++) {
    IntegerVector b = bins[u]; bc[u].assign(b.begin(), b.end());
    dkeep.push_back(as<NumericMatrix>(Ds[u]));
    dm[u].reset(new DistMat(dkeep.back()));
    if (dm[u]->S != (int)bc[u].size()) stop("dimensions do not match.");
    double nz = (double)ci.size() * bc[u].size() / P;
    cost[u] = nz * bc[u].size() * 0.3 + nz * N * 0.5 + np; tot += cost[u];
  }
  const int nt = n_threads(nthread);
  const int *pm = perm.begin();
  auto fill = [&](int u, int it, Rows &r, std::vector<double> &dn) {
    const std::vector<int> &b = bc[u]; const int m = (int)b.size();
    auto src = [&](int q) { int c = b[q] - 1; return it < 0 ? c : pm[it + (size_t)R * c] - 1; };
    r.ptr.assign(N + 1, 0);
    for (int q = 0; q < m; q++) { int s = src(q); for (size_t t = cp[s]; t < cp[s + 1]; t++) r.ptr[ci[t] + 1]++; }
    for (int i = 0; i < N; i++) r.ptr[i + 1] += r.ptr[i];
    r.pos.resize(r.ptr[N]); r.w.resize(r.ptr[N]);
    std::vector<size_t> f(r.ptr.begin(), r.ptr.end() - 1);
    for (int q = 0; q < m; q++) { int s = src(q); for (size_t t = cp[s]; t < cp[s + 1]; t++) { int i = ci[t]; r.pos[f[i]] = q; r.w[f[i]++] = cv[t]; } }
    dn.resize(N);
    for (int i = 0; i < N; i++) {
      const size_t a = r.ptr[i], e = r.ptr[i + 1];
      dn[i] = (double)(e - a);
      if (mntd && !weighted) continue;
      double sm;
      if (hu) sm = usum[i]; else { LD s = 0; for (size_t t = a; t < e; t++) s += r.w[t]; sm = (double)s; }
      for (size_t t = a; t < e; t++) r.w[t] /= sm;
    }
  };
  const bool ud = mntd && !weighted;
  std::vector<Accum> ac(B);
  List obsl(B), rndl(B);
  std::vector<double *> op(B), rp(B, nullptr);
  for (int u = 0; u < B; u++) {
    NumericVector o(np); obsl[u] = o; op[u] = o.begin();
    if (keep) { NumericMatrix r((int)np, R); rndl[u] = r; rp[u] = r.begin(); }
  }
  auto one = [&](int u, int inner, bool top) {
    Rows r; std::vector<double> dn; PairWork wk;
    fill(u, -1, r, dn);
    pair_dist(r, N, dm[u]->p, dm[u]->S, mntd, exclude, nullptr, ud ? dn.data() : nullptr, wk, op[u]);
    ac[u].init(np, R, moments, op[u]);
    run_bin(N, R, dm[u]->p, dm[u]->S, mntd, exclude, nullptr, ud,
            [&, u](int it, Rows &rr, std::vector<double> &d) { fill(u, it, rr, d); }, ac[u], rp[u], inner, top);
  };
  std::vector<int> ord, small;
  for (int u = 0; u < B; u++) ord.push_back(u);
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return cost[a] > cost[b]; });
  for (int u : ord) {
    if (nt == 1 || cost[u] > tot / (2.0 * nt)) one(u, nt, true); else small.push_back(u);
  }
  const int G = nt * 16;
  Guard gd;
  for (int s0 = 0; s0 < (int)small.size(); s0 += G) {
    const int s1 = std::min((int)small.size(), s0 + G);
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
    for (int s = s0; s < s1; s++) gd.run([&] { one(small[s], 1, false); });
    gd.rethrow();
    checkUserInterrupt();
  }
  List out(B);
  for (int u = 0; u < B; u++) out[u] = pack(ac[u], keep, obsl[u], keep ? (SEXP)rndl[u] : R_NilValue);
  return out;
}

// MPD (mntd=false) or MNTD of each sample; first column observed, then the randomizations.
// w: normalized weights
// [[Rcpp::export(name=".single_null_cpp")]]
NumericMatrix single_null_cpp(NumericMatrix w, NumericMatrix D, IntegerMatrix perm, bool mntd, bool weighted,
                              int nthread) {
  const int N = w.nrow(), S = w.ncol(), R = perm.nrow();
  if (D.nrow() != S || D.ncol() != S || perm.ncol() != S) stop("dimensions do not match.");
  if (R == INT_MAX) stop("too many randomizations.");
  Rows x = rows_of(w);
  DistMat dm(D);
  NumericMatrix out(N, R + 1);
  double *o = out.begin();
  const int *pm = perm.begin();
  const int nt = n_threads(nthread), step = 16 * nt;
  Guard gd;
  for (int b0 = 0, b1; b0 <= R; b0 = b1) {
  b1 = R - b0 >= step ? b0 + step : R + 1;
#pragma omp parallel num_threads(nt)
  {
    std::vector<int> pos; std::vector<double> c;
#pragma omp for schedule(static)
    for (int it = b0; it < b1; it++) gd.run([&] { for (int i = 0; i < N; i++) {
      const size_t a = x.ptr[i]; const int m = (int)(x.ptr[i + 1] - a);
      double &res = o[i + (size_t)N * it];
      pos.resize(m);
      for (int t = 0; t < m; t++) pos[t] = it ? pm[(it - 1) + (size_t)R * x.pos[a + t]] - 1 : x.pos[a + t];
      res = single_dist(dm.p, S, pos.data(), x.w.data() + a, m, mntd, weighted, c);
    } });
  }
  gd.rethrow();
  checkUserInterrupt();
  }
  return out;
}

// Bray-Curtis null model. com: samples x species; obins / nbins: 1-based column indices in each bin
// for observed and random communities (supports species appearing in multiple bins or repeated within a bin);
// prob_sp, prob_ab: sampling weights, one column per metacommunity; group: 0-based metacommunity of each sample
// metric 0: manhattan(x/unit.sum)/2, 1: bray on counts, 2: bray on x/rowSums(x),
// 3: bray on x/(sum of x in the bin)
// samples: 1-based subset of samples to compare; inject: random communities given by the tests
// [[Rcpp::export(name=".rc_null_cpp")]]
List rc_null_cpp(NumericMatrix com, List obins, List nbins, NumericVector usum, int metric,
                 NumericMatrix prob_sp, NumericMatrix prob_ab, IntegerVector group, IntegerVector Si,
                 NumericVector Ni, bool dirichlet, bool plus1, int rand, NumericVector seed,
                 bool moments, bool keep, IntegerVector samples, int nthread, Nullable<List> inject) {
  const int P0 = com.ncol(), P = prob_sp.nrow(), N0 = com.nrow(), N = samples.size(), B = obins.size(), G = prob_sp.ncol();
  if (nbins.size() != B || prob_ab.nrow() != P || prob_ab.ncol() != G ||
      group.size() != N0 || Si.size() != N0 || Ni.size() != N0) stop("dimensions do not match.");
  for (int g : group) if (g < 0 || g >= G) stop("wrong metacommunity.");
  const size_t np = n_pairs(N);
  const int nt = n_threads(nthread);
  std::vector<int> off(B + 1, 0);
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
    off[u + 1] = off[u] + std::max((int)ob[u].size(), (int)nb[u].size());
  }
  const int T = off[B];
  // CSR reverse map: species j -> all ranks off[u] + k where species j appears
  auto build_csr = [&](int nsp, const std::vector<std::vector<int>> &bs, std::vector<int> &ptr, std::vector<int> &lst) {
    ptr.assign(nsp + 1, 0);
    for (int u = 0; u < B; u++) for (int j : bs[u]) ptr[j + 1]++;
    for (int j = 0; j < nsp; j++) ptr[j + 1] += ptr[j];
    lst.resize(ptr[nsp]);
    std::vector<int> cur(ptr.begin(), ptr.end() - 1);
    for (int u = 0; u < B; u++) for (int k = 0; k < (int)bs[u].size(); k++) lst[cur[bs[u][k]]++] = off[u] + k;
  };
  std::vector<int> orank_ptr, orank_lst, nrank_ptr, nrank_lst;
  build_csr(P0, ob, orank_ptr, orank_lst);
  build_csr(P, nb, nrank_ptr, nrank_lst);
  std::vector<int> r2b(T);
  for (int u = 0; u < B; u++) for (int r = off[u]; r < off[u + 1]; r++) r2b[r] = u;

  struct Com { std::vector<int> r, ptr; std::vector<double> w; };   // species of a sample, by bin and position
  struct Tmp { std::vector<uint64_t> bits; std::vector<double> val; ComSampler::Work wk; };
  // values of species ids -> sorted by rank and scaled
  auto store = [&](const std::vector<int> &rptr, const std::vector<int> &rlst, const std::vector<int> &ids, const double *cnt, int i, Tmp &t, Com &c) {
    if (t.val.empty()) { t.val.assign(T, 0.0); t.bits.assign(T / 64 + 1, 0); }
    double sc = 1;
    if (metric == 0) sc = usum[i];
    else if (metric == 2) {
      LD s = 0; bool whole = true;
      for (int j : ids) { double v = cnt[j]; if (v != std::floor(v)) { whole = false; break; } s += v; }
      if (!whole) { std::vector<int> o(ids); std::sort(o.begin(), o.end()); s = 0; for (int j : o) s += cnt[j]; }
      sc = (double)s;
    }
    c.r.clear(); c.w.clear(); c.ptr.assign(B + 1, 0);
    if (sc == 0) return;
    for (int j : ids) {
      const double v = cnt[j];
      if (v == 0) continue;
      for (int q = rptr[j]; q < rptr[j + 1]; q++) {
        const int r = rlst[q];
        t.bits[r >> 6] |= 1ULL << (r & 63);
        t.val[r] = v;
      }
    }
    for (size_t k = 0; k < t.bits.size(); k++) {
      uint64_t m = t.bits[k]; t.bits[k] = 0;
      while (m) {
        int r = (int)(k * 64) + __builtin_ctzll(m); m &= m - 1;
        c.r.push_back(r); c.w.push_back(metric == 1 || metric == 3 ? t.val[r] : t.val[r] / sc); c.ptr[r2b[r] + 1]++;
      }
    }
    for (int u = 0; u < B; u++) c.ptr[u + 1] += c.ptr[u];
    if (metric == 3) for (int u = 0; u < B; u++) {
      LD s = 0; for (int q = c.ptr[u]; q < c.ptr[u + 1]; q++) s += c.w[q];
      const double z = (double)s; for (int q = c.ptr[u]; q < c.ptr[u + 1]; q++) c.w[q] /= z;
    }
  };
  // Sums of |a - b| of sample k and all samples i > k at once: species by species, so that each sum is taken in the
  // order of the species (those absent from both samples would add 0). By species: samples with it (i, w), and for the
  // species of k the values of all samples.
  struct Cols { std::vector<size_t> ptr, at; std::vector<int> i, sp; std::vector<double> w, s, row; };
  auto manhattan = [&](const Com *cm, int u, int k0, int k1, double *v, Cols &c) {
    const int r0 = off[u], S = off[u + 1] - r0;
    c.ptr.assign(S + 1, 0); c.s.resize(N); c.row.assign(N, 0.0);
    for (int i = k0; i < N; i++) for (int q = cm[i].ptr[u]; q < cm[i].ptr[u + 1]; q++) c.ptr[cm[i].r[q] - r0 + 1]++;
    c.sp.clear(); for (int r = 0; r < S; r++) { if (c.ptr[r + 1]) c.sp.push_back(r); c.ptr[r + 1] += c.ptr[r]; }
    c.at.assign(c.ptr.begin(), c.ptr.end()); c.i.resize(c.ptr[S]); c.w.resize(c.ptr[S]);
    for (int i = k0; i < N; i++) for (int q = cm[i].ptr[u]; q < cm[i].ptr[u + 1]; q++) { size_t &z = c.at[cm[i].r[q] - r0]; c.i[z] = i; c.w[z++] = cm[i].w[q]; }
    c.at.assign(c.ptr.begin(), c.ptr.end());      // first entry of the species with i > k
    double *s = c.s.data(), *x = c.row.data(); const int *id = c.i.data(); const double *w = c.w.data();
    for (int k = k0; k < k1; k++) {
      std::fill(s + k + 1, s + N, 0.0);
      for (int r : c.sp) {
        size_t z = c.at[r]; const size_t e = c.ptr[r + 1];
        if (z < e && id[z] == k) {      // species of k
          const double a = w[z]; c.at[r] = ++z;
          for (size_t q = z; q < e; q++) x[id[q]] = w[q];
          for (int i = k + 1; i < N; i++) s[i] += std::fabs(a - x[i]);
          for (size_t q = z; q < e; q++) x[id[q]] = 0.0;
        } else for (size_t q = z; q < e; q++) s[id[q]] += w[q];
      }
      for (int i = k + 1; i < N; i++) *v++ = s[i] < ZAP ? 0.0 : s[i] / 2;
    }
  };
  // values of pairs with column k in [k0,k1) of bin u
  auto pairs = [&](const Com *cm, int u, int k0, int k1, double *v, std::vector<double> &rs, Cols &cl) {
    if (metric == 0) { manhattan(cm, u, k0, k1, v, cl); return; }
    rs.resize(N);
    size_t p = 0;
    for (int k = k0; k < k1; k++) {
      const Com &a = cm[k]; const int a0 = a.ptr[u], na = a.ptr[u + 1] - a0;
      for (int i = k + 1; i < N; i++, p++) {
        const Com &b = cm[i]; const int b0 = b.ptr[u], nb = b.ptr[u + 1] - b0;
        if (na == 0 || nb == 0) v[p] = na + nb ? 1.0 : 0.0;
        else { double s = bray(&a.r[a0], &a.w[a0], na, &b.r[b0], &b.w[b0], nb); v[p] = s < ZAP ? 0.0 : s; }
      }
    }
  };
  // observed
  std::vector<Com> obsc(N);
  { Tmp t; std::vector<int> ids; std::vector<double> cnt(P0);
    for (int s = 0; s < N; s++) {
      int i = samples[s] - 1; ids.clear();
      for (int j = 0; j < P0; j++) { cnt[j] = com(i, j); if (cnt[j] != 0) ids.push_back(j); }
      store(orank_ptr, orank_lst, ids, cnt.data(), i, t, obsc[s]);
    } }
  std::vector<Accum> ac(B);
  List obsl(B), rndl(B);
  std::vector<double *> op(B), rp(B, nullptr);
  for (int u = 0; u < B; u++) {
    NumericVector o(np); obsl[u] = o; op[u] = o.begin();
    if (keep) { NumericMatrix r((int)np, rand); rndl[u] = r; rp[u] = r.begin(); }
  }
  // tasks: a bin and a range of columns k
  struct Task { int u, k0, k1; size_t p0, np; };
  std::vector<Task> tasks;
  const size_t lim = 16384;
  for (int u = 0; u < B; u++) {
    int k0 = 0;
    while (k0 < N - 1) {
      int k1 = k0; size_t c = 0;
      while (k1 < N - 1 && (c == 0 || c + (N - 1 - k1) <= lim)) { c += N - 1 - k1; k1++; }
      tasks.push_back({u, k0, k1, pair_id(k0 + 1, k0, N), c}); k0 = k1;
    }
  }
  Guard gd;
#pragma omp parallel num_threads(nt)
  { std::vector<double> rs; Cols cl;
#pragma omp for schedule(dynamic, 4)
    for (int t = 0; t < (int)tasks.size(); t++) gd.run([&] { pairs(obsc.data(), tasks[t].u, tasks[t].k0, tasks[t].k1, op[tasks[t].u] + tasks[t].p0, rs, cl); });
#pragma omp for schedule(dynamic, 4)
    for (int u = 0; u < B; u++) gd.run([&] { ac[u].init(np, rand, moments, op[u]); });
  }
  gd.rethrow();
  std::vector<ComSampler> cs(G);
  std::vector<NumericMatrix> inj;
  if (inject.isNotNull()) { List l(inject); for (int r = 0; r < l.size(); r++) inj.push_back(as<NumericMatrix>(l[r])); if ((int)inj.size() != rand) stop("inject: wrong length.");
    for (const NumericMatrix &m : inj) if (m.nrow() != N0 || m.ncol() != P) stop("inject: wrong size."); }
  else for (int g = 0; g < G; g++) cs[g].init(P, prob_sp.begin() + (size_t)P * g, prob_ab.begin() + (size_t)P * g, dirichlet, plus1);
  const uint64_t sd = seed.size() == 2 ? (((uint64_t)seed[0] << 32) ^ (uint64_t)seed[1]) : 0;
  const int batch = std::max(1, std::min(rand, std::max(16, 4 * nt)));
  std::vector<Com> cm((size_t)batch * N);
  std::vector<Tmp> tmp(nt);
  for (int b0 = 0, b1; b0 < rand; b0 = b1) {
    b1 = rand - b0 > batch ? b0 + batch : rand;
#pragma omp parallel num_threads(nt)
    {
      Tmp &t = tmp[thread_id()];
      std::vector<double> v, rs, cnt; std::vector<int> ids; Cols cl;
#pragma omp for schedule(dynamic, 8)
      for (int q = 0; q < (b1 - b0) * N; q++) gd.run([&] {
        const int it = b0 + q / N, s = q % N, i = samples[s] - 1;
        if (!inj.empty()) {
          const NumericMatrix &m = inj[it]; const double *mx = m.begin(); const size_t nr = m.nrow();
          cnt.resize(P); ids.clear();
          for (int j = 0; j < P; j++) { cnt[j] = mx[i + nr * j]; if (cnt[j] != 0) ids.push_back(j); }
          store(nrank_ptr, nrank_lst, ids, cnt.data(), i, t, cm[q]);
        } else {
          Rng g(sd, it, i);
          cs[group[i]].draw(g, Si[i], Ni[i], t.wk);
          store(nrank_ptr, nrank_lst, t.wk.ids, t.wk.cnt.data(), i, t, cm[q]);
        }
      });
#pragma omp for schedule(dynamic, 1)
      for (int x = 0; x < (int)tasks.size(); x++) gd.run([&] {
        const Task &k = tasks[x];
        v.resize(k.np);
        for (int it = b0; it < b1; it++) {
          pairs(&cm[(size_t)(it - b0) * N], k.u, k.k0, k.k1, v.data(), rs, cl);
          ac[k.u].add(k.p0, k.np, v.data(), it);
          if (keep) std::copy(v.begin(), v.end(), rp[k.u] + np * it + k.p0);
        }
      });
    }
    gd.rethrow();
    for (const Tmp &t : tmp) if (t.wk.fail) stop("too few positive probabilities");
    checkUserInterrupt();
  }
  List out(B);
  for (int u = 0; u < B; u++) out[u] = pack(ac[u], keep, obsl[u], keep ? (SEXP)rndl[u] : R_NilValue);
  return out;
}

// tests only: an exception thrown inside an OpenMP region must arrive in R as an error
// [[Rcpp::export(name=".guard_test_cpp")]]
int guard_test_cpp(int n, int bad, int nthread) {
  Guard gd; std::atomic<int> done{0}; const int nt = n_threads(nthread);
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
  for (int i = 0; i < n; i++) gd.run([&] { if (i == bad) throw std::bad_alloc(); done++; });
  gd.rethrow();
  return done;
}

// tests only: Rng::unif() for the smallest and the largest number the generator can give
// [[Rcpp::export(name=".unif_ends_cpp")]]
NumericVector unif_ends_cpp() {
  Rng a(1, 2, 3), b(1, 2, 3);
  a.s[0] = b.s[0] = 0; a.s[3] = 0; b.s[3] = ~(uint64_t)0;      // next() is 0 and 2^64-1
  return NumericVector::create(a.unif(), b.unif());
}

// draws of the samplers, for the distribution tests. what: 1 species set, 2 community, 3 binomial, 4 gamma
// [[Rcpp::export(name=".sampler_test_cpp")]]
NumericMatrix sampler_test_cpp(int what, int ndraw, NumericVector prob_sp, NumericVector prob_ab, int Si, double Ni,
                               bool dirichlet, NumericVector seed) {
  const int P = prob_sp.size();
  uint64_t sd = ((uint64_t)seed[0] << 32) ^ (uint64_t)seed[1];
  if (what >= 3) {
    NumericMatrix out(ndraw, 1); Rng g(sd, 1, 1);
    for (int r = 0; r < ndraw; r++) out[r] = what == 3 ? rbinom_core(g, (int)Ni, prob_sp[0]) : rgamma_small(g, prob_sp[0]);
    return out;
  }
  ComSampler cs; cs.init(P, prob_sp.begin(), prob_ab.begin(), dirichlet, true);
  ComSampler::Work wk;
  NumericMatrix out(ndraw, what == 1 ? Si : P);
  for (int r = 0; r < ndraw; r++) {
    Rng g(sd, r, 7);
    cs.draw(g, Si, Ni, wk);
    if (what == 2 && wk.fail) stop("too few positive probabilities");
    if (what == 1) for (int k = 0; k < Si; k++) out(r, k) = wk.ids[k] + 1;
    else for (int j : wk.ids) out(r, j) = wk.cnt[j];
  }
  return out;
}

// pairs in the order of as.dist -> full symmetric matrix
// [[Rcpp::export(name=".sym_cpp")]]
NumericMatrix sym_cpp(NumericVector v, int n, double diag, SEXP names) {
  NumericMatrix m(n, n);
  size_t p = 0;
  for (int k = 0; k < n; k++) { m(k, k) = diag; for (int i = k + 1; i < n; i++, p++) { m(i, k) = v[p]; m(k, i) = v[p]; } }
  if (!Rf_isNull(names)) { rownames(m) = CharacterVector(names); colnames(m) = CharacterVector(names); }
  return m;
}


// betaMNTD null model for whole communities (bNTI.big): species of the community table permuted,
// separately for each group of samples; distances read directly from the big.matrix.
// perms: one matrix (rand x P) per group; group: 0-based group of each sample; pdid: 1-based row of
// each column of com in the big.matrix
// [[Rcpp::export(name=".mntd_big_cpp")]]
SEXP mntd_big_cpp(NumericMatrix com, SEXP dist, IntegerVector pdid, List perms, IntegerVector group, bool weighted,
                  bool exclude, NumericVector usum, int rand, bool moments, bool keep, int nthread) {
  const int N = com.nrow(), P = com.ncol(), G = perms.size();
  const double *D; int S;
  if (TYPEOF(dist) == EXTPTRSXP) D = big_ptr(dist, S);
  else { NumericMatrix m(dist); D = m.begin(); S = m.nrow(); }
  std::vector<const int *> pm;
  for (int g = 0; g < G; g++) { IntegerMatrix m = perms[g]; if (m.nrow() != rand || m.ncol() != P) stop("dimensions do not match."); pm.push_back(m.begin()); }
  std::vector<std::vector<size_t>> cp(G, std::vector<size_t>(P + 1, 0));
  std::vector<std::vector<int>> ci(G); std::vector<std::vector<double>> cv(G);
  if (pdid.size() != P || group.size() != N) stop("dimensions do not match.");
  for (int j = 0; j < P; j++) if (pdid[j] == NA_INTEGER || pdid[j] < 1 || pdid[j] > S) stop("species out of the distance matrix.");
  const bool hu = usum.size() == N; double nnz = 0;
  for (int g = 0; g < G; g++) for (int j = 0; j < P; j++) {
    for (int i = 0; i < N; i++) if (group[i] == g && com(i, j) != 0) { ci[g].push_back(i); cv[g].push_back(weighted ? com(i, j) : 1.0); nnz++; }
    cp[g][j + 1] = ci[g].size();
  }
  const int nt = n_threads(nthread);
  auto fill = [&](int it, Rows &r, std::vector<double> &dn) {
    r.ptr.assign(N + 1, 0);
    auto src = [&](int g, int c) { return it < 0 ? c : pm[g][it + (size_t)rand * c] - 1; };
    for (int g = 0; g < G; g++) for (int c = 0; c < P; c++) { int s = src(g, c); for (size_t t = cp[g][s]; t < cp[g][s + 1]; t++) r.ptr[ci[g][t] + 1]++; }
    for (int i = 0; i < N; i++) r.ptr[i + 1] += r.ptr[i];
    r.pos.resize(r.ptr[N]); r.w.resize(r.ptr[N]); dn.resize(N);
    std::vector<size_t> f(r.ptr.begin(), r.ptr.end() - 1);
    for (int g = 0; g < G; g++) for (int c = 0; c < P; c++) { int s = src(g, c); for (size_t t = cp[g][s]; t < cp[g][s + 1]; t++) { int i = ci[g][t]; r.pos[f[i]] = pdid[c] - 1; r.w[f[i]++] = cv[g][t]; } }
    for (int i = 0; i < N; i++) {
      const size_t a = r.ptr[i], e = r.ptr[i + 1];
      dn[i] = (double)(e - a);
      if (!weighted) continue;
      // the total is added up again in the permuted order, as rowSums() does in v1.9.1
      double sm;
      if (hu) sm = usum[i]; else { LD s = 0; for (size_t t = a; t < e; t++) s += r.w[t]; sm = (double)s; }
      for (size_t t = a; t < e; t++) r.w[t] /= sm;
    }
  };
  Knn knn; bool uk = false;
  { double per = nnz / N, dens = per / S;
    if (knn_pays(per, S)) { uk = true; knn.build(D, S, std::max(16, std::min(256, (int)(5 / dens))), nt); } }
  checkUserInterrupt();
  const size_t np = n_pairs(N);
  NumericVector obs(np); NumericMatrix rnd(keep ? (int)np : 0, keep ? rand : 0);
  { Rows r; std::vector<double> dn; PairWork wk; fill(-1, r, dn);
    pair_dist(r, N, D, S, true, exclude, uk ? &knn : nullptr, weighted ? nullptr : dn.data(), wk, obs.begin()); }
  Accum ac; ac.init(np, rand, moments, obs.begin());
  run_bin(N, rand, D, S, true, exclude, uk ? &knn : nullptr, !weighted, fill, ac, keep ? rnd.begin() : nullptr, nt, true);
  return pack(ac, keep, obs, rnd);
}

// ---- metacommunities (*.cm functions) ---------------------------------------------------------
// In every iteration and metacommunity g, k[g] species are drawn without replacement from a pool of pool[g].
// One matrix (k[g] x rand, 1-based) per metacommunity. seed: length 0 = generator of R, the same draws in the
// same order as sample(pool, k) in v1.9.1
// [[Rcpp::export(name=".pool_draw_cpp")]]
List pool_draw_cpp(IntegerVector pool, IntegerVector k, int rand, NumericVector seed) {
  const int G = pool.size(); List out(G); std::vector<int *> o(G); int mx = 0;
  if (k.size() != G) stop("dimensions do not match.");
  for (int g = 0; g < G; g++) {
    if (k[g] < 0 || k[g] > pool[g]) stop("cannot take a sample larger than the population.");
    IntegerMatrix m(k[g], rand); out[g] = m; o[g] = m.begin(); mx = std::max(mx, pool[g]);
  }
  const bool own = seed.size() == 2;
  const uint64_t sd = own ? (((uint64_t)seed[0] << 32) ^ (uint64_t)seed[1]) : 0;
  std::vector<int> x(mx);
  for (int it = 0; it < rand; it++) {
    for (int g = 0; g < G; g++) {
      const int K = k[g]; int m = pool[g], *y = o[g] + (size_t)K * it;
      if (K == 0) continue;
      Rng r(sd, it, 0x504f4f4cULL + g);
      for (int i = 0; i < m; i++) x[i] = i;
      for (int i = 0; i < K; i++) {
        const int j = own ? (int)r.below((uint32_t)m) : (int)R_unif_index((double)m);
        y[i] = x[j] + 1; x[j] = x[--m];
      }
    }
    if ((it & 63) == 0) checkUserInterrupt();
  }
  return out;
}

namespace {
struct SpCols {                                    // non-zero entries of the columns of a matrix
  std::vector<size_t> p{0}; std::vector<int> i; std::vector<double> v;
};
struct PoolNull {
  int N, G; bool norm; const double *us;           // norm: weights divided by unit.sum or by their total
  SpCols all; std::vector<SpCols> gc;
  std::vector<std::vector<int>> pool; std::vector<const int *> dr; std::vector<int> K;
  struct Bin { std::vector<int> ocol, oid, nid, loc; double cost = 0; };  // loc: species of the pools -> place in the bin, -1 = not in it
  std::vector<Bin> bin;

  // rows of the samples: species l = 0..m-1 in this order, at place id[l] of the distance matrix;
  // src(l, g): column of cs[g] put on species l, -1 = none
  template <class F> void build(int m, int ng, F src, const SpCols *cs, const std::vector<int> &id, Rows &r, std::vector<double> &dn) const {
    r.ptr.assign(N + 1, 0);
    for (int l = 0; l < m; l++) for (int g = 0; g < ng; g++) { const int c = src(l, g); if (c >= 0) for (size_t t = cs[g].p[c]; t < cs[g].p[c + 1]; t++) r.ptr[cs[g].i[t] + 1]++; }
    for (int i = 0; i < N; i++) r.ptr[i + 1] += r.ptr[i];
    r.pos.resize(r.ptr[N]); r.w.resize(r.ptr[N]); dn.resize(N);
    std::vector<size_t> f(r.ptr.begin(), r.ptr.end() - 1);
    for (int l = 0; l < m; l++) for (int g = 0; g < ng; g++) {
      const int c = src(l, g);
      if (c >= 0) for (size_t t = cs[g].p[c]; t < cs[g].p[c + 1]; t++) { const int i = cs[g].i[t]; r.pos[f[i]] = id[l]; r.w[f[i]++] = cs[g].v[t]; }
    }
    for (int i = 0; i < N; i++) {
      const size_t a = r.ptr[i], e = r.ptr[i + 1];
      dn[i] = (double)(e - a);
      if (!norm) continue;
      double sm;                                   // added up in the order of this community, as rowSums() does
      if (us) sm = us[i]; else { LD s = 0; for (size_t t = a; t < e; t++) s += r.w[t]; sm = (double)s; }
      for (size_t t = a; t < e; t++) r.w[t] /= sm;
    }
  }
  void fill(int u, int it, Rows &r, std::vector<double> &dn) const {      // it < 0: observed
    const Bin &b = bin[u];
    if (it < 0) { build((int)b.ocol.size(), 1, [&](int l, int) { return b.ocol[l]; }, &all, b.oid, r, dn); return; }
    const int m = (int)b.nid.size();
    std::vector<int> s((size_t)m * G, -1);
    for (int g = 0; g < G; g++) {
      const int *d = dr[g] + (size_t)K[g] * it;
      for (int c = 0; c < K[g]; c++) { const int l = b.loc[pool[g][d[c] - 1]]; if (l >= 0) s[(size_t)l * G + g] = c; }
    }
    build(m, G, [&](int l, int g) { return s[(size_t)l * G + g]; }, gc.data(), b.nid, r, dn);
  }
};
}  // namespace

// Phylogenetic null models with metacommunities.
// com: samples x species; group: 0-based metacommunity of each sample; gcol: columns of com present in each
// metacommunity; pool: place of the species of each pool among all T species of the pools; draw: from
// .pool_draw_cpp. For each bin, obin / oid: columns of com and their places in the distance matrix, nbin / nid:
// the same for the species of the pools. dist: one distance matrix per bin, or the address of a big.matrix (one bin).
// single: MPD / MNTD of each sample (first column observed) instead of betaMPD / betaMNTD. All indices except group are 1-based.
// [[Rcpp::export(name=".pool_null_cpp")]]
SEXP pool_null_cpp(NumericMatrix com, IntegerVector group, List gcol, List pool, List draw, int T, List obin, List oid,
                   List nbin, List nid, SEXP dist, NumericVector usum, bool mntd, bool weighted, bool exclude, bool single,
                   int rand, bool moments, bool keep, int nthread) {
  const int N = com.nrow(), P = com.ncol(), G = gcol.size(), B = obin.size();
  if (group.size() != N || pool.size() != G || draw.size() != G || oid.size() != B || nbin.size() != B || nid.size() != B ||
      (usum.size() != 0 && usum.size() != N) || (single && B != 1)) stop("dimensions do not match.");
  const int nt = n_threads(nthread);
  PoolNull z; z.N = N; z.G = G; z.norm = !(mntd && !weighted); z.us = usum.size() ? usum.begin() : nullptr;
  auto from = [&](const IntegerVector &v, int mx) {
    std::vector<int> x(v.begin(), v.end());
    for (int &q : x) { if (q == NA_INTEGER || q < 1 || q > mx) stop("wrong index."); q--; }
    return x;
  };
  auto put = [&](SpCols &c, int j, int g) {
    const double *x = com.begin() + (size_t)N * j;
    for (int i = 0; i < N; i++) if (x[i] != 0 && (g < 0 || group[i] == g)) { c.i.push_back(i); c.v.push_back(weighted ? x[i] : 1.0); }
    c.p.push_back(c.i.size());
  };
  for (int j = 0; j < P; j++) put(z.all, j, -1);
  z.gc.resize(G); std::vector<IntegerMatrix> hold; double scan = 0;
  for (int g = 0; g < G; g++) {
    std::vector<int> c = from(gcol[g], P);
    for (int j : c) put(z.gc[g], j, g);
    z.pool.push_back(from(pool[g], T));
    hold.push_back(as<IntegerMatrix>(draw[g]));
    const IntegerMatrix &m = hold.back();
    if (m.nrow() != (int)c.size() || m.ncol() != rand) stop("dimensions do not match.");
    for (int q : m) if (q < 1 || q > (int)z.pool[g].size()) stop("wrong index.");
    z.dr.push_back(m.begin()); z.K.push_back((int)c.size()); scan += c.size();
  }
  // distances
  std::vector<const double *> D(B); std::vector<int> S(B); std::vector<std::unique_ptr<DistMat>> dm(B); std::vector<NumericMatrix> dkeep;
  const bool big = TYPEOF(dist) == EXTPTRSXP;
  if (big) { if (B != 1) stop("one bin only."); D[0] = big_ptr(dist, S[0]); }
  else {
    List d(dist); if (d.size() != B) stop("dimensions do not match.");
    for (int u = 0; u < B; u++) {
      dkeep.push_back(as<NumericMatrix>(d[u])); if (dkeep.back().nrow() != dkeep.back().ncol()) stop("dimensions do not match.");
      dm[u].reset(new DistMat(dkeep.back())); D[u] = dm[u]->p; S[u] = dm[u]->S;
    }
  }
  const double nnz = (double)z.all.i.size(); double tot = 0;
  z.bin.resize(B);
  const double np0 = 0.5 * N * (N - 1.0);
  for (int u = 0; u < B; u++) {
    PoolNull::Bin &b = z.bin[u];
    b.ocol = from(obin[u], P); b.oid = from(oid[u], S[u]); b.nid = from(nid[u], S[u]);
    std::vector<int> q = from(nbin[u], T);
    if (b.ocol.size() != b.oid.size() || q.size() != b.nid.size()) stop("dimensions do not match.");
    b.loc.assign(T, -1); for (int l = 0; l < (int)q.size(); l++) b.loc[q[l]] = l;
    const double nz = nnz * b.ocol.size() / P;
    b.cost = nz * S[u] * 0.3 + nz * N * 0.5 + np0 + scan; tot += b.cost;
  }
  if (single) {
    if (rand == INT_MAX) stop("too many randomizations.");
    NumericMatrix out(N, rand + 1); double *o = out.begin();
    Guard gd; const int step = 16 * nt;
    for (int b0 = 0, b1; b0 <= rand; b0 = b1) {
      b1 = rand - b0 >= step ? b0 + step : rand + 1;
#pragma omp parallel num_threads(nt)
      {
        Rows r; std::vector<double> dn, c;
#pragma omp for schedule(dynamic, 1)
        for (int it = b0; it < b1; it++) gd.run([&] {
          z.fill(0, it - 1, r, dn);
          for (int i = 0; i < N; i++) { const size_t a = r.ptr[i];
            o[i + (size_t)N * it] = single_dist(D[0], S[0], r.pos.data() + a, r.w.data() + a, (int)(r.ptr[i + 1] - a), mntd, weighted, c); }
        });
      }
      gd.rethrow();
      checkUserInterrupt();
    }
    return out;
  }
  const size_t np = n_pairs(N);
  // table of the nearest neighbours: only for a single bin
  Knn knn; bool uk = false;
  if (mntd && B == 1) {
    int k = 0;
    if (big) { const double per = nnz / N; uk = knn_pays(per, S[0]); k = std::max(16, std::min(256, (int)(5 / (per / S[0])))); }
    else uk = want_knn(*dm[0], nnz, N, k);
    if (uk) knn.build(D[0], S[0], k, nt);
    checkUserInterrupt();
  }
  const bool ud = mntd && !weighted;
  std::vector<Accum> ac(B);
  List obsl(B), rndl(B);
  std::vector<double *> op(B), rp(B, nullptr);
  for (int u = 0; u < B; u++) {
    NumericVector o(np); obsl[u] = o; op[u] = o.begin();
    if (keep) { NumericMatrix r((int)np, rand); rndl[u] = r; rp[u] = r.begin(); }
  }
  auto one = [&](int u, int inner, bool top) {
    Rows r; std::vector<double> dn; PairWork wk; const Knn *kn = uk ? &knn : nullptr;
    z.fill(u, -1, r, dn);
    pair_dist(r, N, D[u], S[u], mntd, exclude, kn, ud ? dn.data() : nullptr, wk, op[u]);
    ac[u].init(np, rand, moments, op[u]);
    run_bin(N, rand, D[u], S[u], mntd, exclude, kn, ud,
            [&, u](int it, Rows &rr, std::vector<double> &d) { z.fill(u, it, rr, d); }, ac[u], rp[u], inner, top);
  };
  std::vector<int> ord, small;
  for (int u = 0; u < B; u++) ord.push_back(u);
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return z.bin[a].cost > z.bin[b].cost; });
  for (int u : ord) {
    if (nt == 1 || z.bin[u].cost > tot / (2.0 * nt)) one(u, nt, true); else small.push_back(u);
  }
  const int step = nt * 16;
  Guard gd;
  for (int s0 = 0; s0 < (int)small.size(); s0 += step) {
    const int s1 = std::min((int)small.size(), s0 + step);
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
    for (int s = s0; s < s1; s++) gd.run([&] { one(small[s], 1, false); });
    gd.rethrow();
    checkUserInterrupt();
  }
  List out(B);
  for (int u = 0; u < B; u++) out[u] = pack(ac[u], keep, obsl[u], keep ? (SEXP)rndl[u] : R_NilValue);
  return out;
}
