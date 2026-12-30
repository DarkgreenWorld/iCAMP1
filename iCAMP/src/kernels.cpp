#include "null.h"
#include <cstring>

void Knn::build(const double *D, int S_, int K_, int nt) {
  S = S_; K = std::min(K_, S_);
  id.resize((size_t)S * K); d.resize((size_t)S * K);
  Guard gd;
#pragma omp parallel num_threads(nt)
  {
    std::vector<int> o;
#pragma omp for schedule(static)
    for (int q = 0; q < S; q++) gd.run([&] {
      o.resize(S);
      for (int i = 0; i < S; i++) o[i] = i;
      // D(l, q) for all l; D is symmetric whenever the neighbour table is used
      const double *x = D + (size_t)S * q;
      std::partial_sort(o.begin(), o.begin() + K, o.end(), [x](int a, int b) { return x[a] < x[b]; });
      for (int k = 0; k < K; k++) { id[(size_t)q * K + k] = o[k]; d[(size_t)q * K + k] = x[o[k]]; }
    });
  }
  gd.rethrow();
}

static inline void axpy(double *__restrict y, const double *__restrict x, double a, int n) {
  for (int i = 0; i < n; i++) y[i] += a * x[i];
}
static inline void vmin(double *__restrict y, const double *__restrict x, int n) {
  for (int i = 0; i < n; i++) y[i] = x[i] < y[i] ? x[i] : y[i];
}

void pair_dist(const Rows &x, int N, const double *D, int S, bool mntd, bool excl, const Knn *knn,
               const double *denom, PairWork &wk, double *out) {
  const int BL = 32;
  std::vector<double> &tmp = wk.tmp, &tr = wk.tr, &full = wk.full;
  tmp.resize((size_t)S * BL); tr.resize((size_t)S * BL);
  full.assign((size_t)N * N, 0.0);   // full[k*N+i] = r(i,k)
  for (int b0 = 0; b0 < N; b0 += BL) {
    const int nb = std::min(BL, N - b0);
    int single_sp[BL];
    bool any_single = false;
    for (int b = 0; b < nb; b++) {
      const int i = b0 + b; const size_t p0 = x.ptr[i], p1 = x.ptr[i + 1];
      single_sp[b] = (mntd && excl && (p1 - p0 == 1)) ? x.pos[p0] : -1;
      if (single_sp[b] >= 0) any_single = true;
      double *t = &tmp[(size_t)S * b];
      if (p0 == p1) { std::fill(t, t + S, 0.0); continue; }
      if (!mntd) {
        std::fill(t, t + S, 0.0);
        for (size_t p = p0; p < p1; p++) axpy(t, D + (size_t)S * x.pos[p], x.w[p], S);
      } else if (!knn) {
        std::fill(t, t + S, HUGE_VAL);
        for (size_t p = p0; p < p1; p++) {
          const int l = x.pos[p]; const double own = t[l];
          vmin(t, D + (size_t)S * l, S);
          if (excl) t[l] = own;                     // the species itself is not its own neighbour
        }
        if (!excl) for (size_t p = p0; p < p1; p++) t[x.pos[p]] = 0.0;
      } else {
        wk.present.assign(S, 0);
        char *pr = wk.present.data();
        for (size_t p = p0; p < p1; p++) pr[x.pos[p]] = 1;
        const int K = knn->K;
        for (int q = 0; q < S; q++) {
          if (pr[q] && !excl) { t[q] = 0.0; continue; }
          const int *id = &knn->id[(size_t)q * K]; int k = 0;
          while (k < K && (!pr[id[k]] || id[k] == q)) k++;
          if (k < K) { t[q] = knn->d[(size_t)q * K + k]; continue; }
          const double *dq = D + (size_t)S * q; double m = HUGE_VAL;
          for (size_t p = p0; p < p1; p++) if (x.pos[p] != q) m = std::min(m, dq[x.pos[p]]);
          t[q] = m;
        }
      }
    }
    // transpose the block, so that the sums below run over all samples of the block at once
    for (int s0 = 0; s0 < S; s0 += 64) {
      const int s1 = std::min(S, s0 + 64);
      for (int b = 0; b < nb; b++) {
        const double *t = &tmp[(size_t)S * b]; double *u = &tr[b];
        for (int s = s0; s < s1; s++) u[(size_t)s * BL] = t[s];
      }
    }
    for (int k = 0; k < N; k++) {
      double acc[BL];
      for (int b = 0; b < BL; b++) acc[b] = 0.0;
      if (!any_single) {
        for (size_t p = x.ptr[k]; p < x.ptr[k + 1]; p++) {
          const double *u = &tr[(size_t)x.pos[p] * BL]; const double w = x.w[p];
          for (int b = 0; b < BL; b++) acc[b] += u[b] * w;
        }
      } else {
        // When excl = true and sample i has a single species s0, comt[i, s0] = +Inf.
        // In R's dense matprod (comt %*% t(w)), (+Inf) * 0 = NaN whenever sample k lacks s0.
        uint32_t hit = 0;
        for (size_t p = x.ptr[k]; p < x.ptr[k + 1]; p++) {
          const int sp = x.pos[p];
          const double *u = &tr[(size_t)sp * BL]; const double w = x.w[p];
          for (int b = 0; b < nb; b++) {
            if (single_sp[b] == sp) hit |= (1u << b);
            acc[b] += u[b] * w;
          }
        }
        for (int b = 0; b < nb; b++) if (single_sp[b] >= 0 && !(hit & (1u << b))) acc[b] = R_NaN;
      }
      std::memcpy(&full[(size_t)k * N + b0], acc, sizeof(double) * nb);
    }
  }
  size_t q = 0;
  for (int k = 0; k < N; k++) for (int i = k + 1; i < N; i++, q++) {
    double s = full[(size_t)k * N + i] + full[(size_t)i * N + k];
    if (!denom) out[q] = s / 2;
    else { double dn = denom[i] + denom[k]; out[q] = dn > 0 ? s / dn : 0.0; }
  }
}

// ---- samplers -------------------------------------------------------------------------------
void Alias::build(const double *w, const int *ids, int n) {
  id.assign(ids, ids + n); pr.resize(n); al.resize(n); sm.clear(); lg.clear();
  total = 0;      // long double: the sum of weights near the largest double is finite
  for (int i = 0; i < n; i++) total += w[ids[i]];
  const double s = (double)total; const bool fits = s <= DBL_MAX;
  for (int i = 0; i < n; i++) {
    al[i] = i; pr[i] = fits ? w[ids[i]] / s * n : (double)(w[ids[i]] / total * n);      // in this order: w * n could overflow
    (pr[i] < 1.0 ? sm : lg).push_back(i);
  }
  while (!sm.empty() && !lg.empty()) {
    int s = sm.back(), l = lg.back(); sm.pop_back();
    al[s] = l; pr[l] = (pr[l] + pr[s]) - 1.0;
    if (pr[l] < 1.0) { lg.pop_back(); sm.push_back(l); }
  }
  for (int i : sm) pr[i] = 1.0;
  for (int i : lg) pr[i] = 1.0;
}

static double stirling(double k) {
  static const double t[10] = {0.0810614667953272, 0.0413406959554092, 0.0276779256849983, 0.02079067210376509,
    0.0166446911898211, 0.0138761288230707, 0.0118967099458917, 0.0104112652619720, 0.00925546218271273, 0.00833056343336287};
  if (k <= 9) return t[(int)k];
  double q = (k + 1) * (k + 1);
  return (1.0 / 12 - (1.0 / 360 - 1.0 / 1260 / q) / q) / (k + 1);
}

// Binomial(n, p): sequential inversion for small means, Hormann's BTRS rejection otherwise
int rbinom_core(Rng &g, int n, double p) {
  if (n <= 0 || p <= 0) return 0;
  if (p >= 1) return n;
  if (p > 0.5) return n - rbinom_core(g, n, 1 - p);
  const double q = 1 - p;
  if (n * p < 10) {
    const double s = p / q, f0 = std::exp(n * std::log1p(-p));
    for (;;) {
      double u = g.unif(), f = f0; int k = 0;
      while (u > f) { u -= f; k++; if (k > n) break; f *= s * (n - k + 1) / k; }
      if (k <= n) return k;
    }
  }
  const double spq = std::sqrt(n * p * q), b = 1.15 + 2.53 * spq, a = -0.0873 + 0.0248 * b + 0.01 * p,
    c = n * p + 0.5, vr = 0.92 - 4.2 / b, r = p / q, alpha = (2.83 + 5.1 / b) * spq, m = std::floor((n + 1) * p);
  for (;;) {
    double u = g.unif() - 0.5, v = g.unif(), us = 0.5 - std::fabs(u);
    if (us <= 0) continue;
    double k = std::floor((2 * a / us + b) * u + c);
    if (us >= 0.07 && v <= vr) return (int)k;
    if (k < 0 || k > n) continue;
    v = std::log(v * alpha / (a / (us * us) + b));
    double ub = (m + 0.5) * std::log((m + 1) / (r * (n - m + 1))) + (n + 1) * std::log((n - m + 1) / (n - k + 1)) +
      (k + 0.5) * std::log(r * (n - k + 1) / (k + 1)) + stirling(m) + stirling(n - m) - stirling(k) - stirling(n - k);
    if (v <= ub) return (int)k;
  }
}

// Gamma(a, 1) for a <= 1: Ahrens & Dieter (1974) GS, the algorithm used by rgamma() in R
double rgamma_small(Rng &g, double a) {
  if (!(a > 0)) return 0;      // too small for a double
  if (a >= 1) return -std::log(g.unif());
  const double e = 1.0 + 0.36787944117144233 * a;
  for (;;) {
    double p = e * g.unif(), x;
    if (p >= 1.0) {
      x = -std::log((e - p) / a);
      if (-std::log(g.unif()) >= (1.0 - a) * std::log(x)) return x;
    } else {
      x = std::exp(std::log(p) / a);
      if (-std::log(g.unif()) >= x) return x;
    }
  }
}

void ComSampler::init(int P_, const double *psp_, const double *pab_, bool dir, bool sp1) {
  P = P_; psp = psp_; pab = pab_; dirichlet = dir; single_plus1 = sp1;
  std::vector<int> ids;
  for (int j = 0; j < P; j++) if (psp[j] > 0) ids.push_back(j);
  base.build(psp, ids.data(), (int)ids.size());
}

void ComSampler::draw(Rng &g, int Si, double Ni, Work &wk) const {
  wk.ids.clear();
  if (Si <= 0) return;
  // Successive sampling without replacement, proportional to psp. Drawing with replacement and
  // skipping species already taken gives exactly the same law; the table is rebuilt from the
  // remaining species when more than half of its weight is gone.
  if ((int)wk.mark.size() < P) { wk.mark.assign(P, 0); wk.cnt.assign(P, 0.0); }
  const Alias *cur = &base; LD taken = 0; bool useb = false;
  while ((int)wk.ids.size() < Si) {
    if (taken > 0.5 * cur->total) {
      wk.rest.clear();
      for (int j : cur->id) if (!wk.mark[j]) wk.rest.push_back(j);
      Alias &nw = useb ? wk.b : wk.a; useb = !useb;
      nw.build(psp, wk.rest.data(), (int)wk.rest.size());
      cur = &nw; taken = 0;
    }
    int j = cur->draw(g);
    if (wk.mark[j]) continue;
    wk.mark[j] = 1; wk.ids.push_back(j); taken += psp[j];
  }
  for (int j : wk.ids) wk.mark[j] = 0;
  if (dirichlet) {
    if (Si == 1) { wk.cnt[wk.ids[0]] = 1; return; }
    LD sp = 0; for (int j : wk.ids) { if (!(pab[j] > 0)) { wk.fail = true; return; } sp += pab[j]; }
    double tot = 0;
    for (int j : wk.ids) tot += wk.cnt[j] = rgamma_small(g, (double)(pab[j] / sp));
    for (int j : wk.ids) wk.cnt[j] /= tot;
    return;
  }
  for (int j : wk.ids) wk.cnt[j] = 1;
  if (Si == 1) { wk.cnt[wk.ids[0]] = single_plus1 ? std::floor(Ni) + 1 : std::floor(Ni); return; }
  // the other individuals: Multinomial(n, pab over the chosen species); like sample() in R, no
  // positive probability is an error even if n is 0
  { double z = 0; for (int j : wk.ids) z += pab[j]; if (!(z > 0)) { wk.fail = true; return; } }
  int n = (int)(Ni - Si);
  if (n <= 0) return;
  if (n < 12.0 * Si) {
    Alias &t = useb ? wk.b : wk.a;
    t.build(pab, wk.ids.data(), Si);
    for (int x = 0; x < n; x++) wk.cnt[t.draw(g)] += 1;
  } else {
    wk.suf.resize(Si + 1); wk.suf[Si] = 0;
    for (int x = Si - 1; x >= 0; x--) wk.suf[x] = wk.suf[x + 1] + pab[wk.ids[x]];
    for (int x = 0; x < Si && n > 0; x++) {
      double w = pab[wk.ids[x]];
      if (w <= 0) continue;
      int k = wk.suf[x + 1] > 0 ? rbinom_core(g, n, (double)(w / wk.suf[x])) : n;
      wk.cnt[wk.ids[x]] += k; n -= k;
    }
  }
}
