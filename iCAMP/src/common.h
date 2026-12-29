// Shared helpers of the C++ core. No R API here.
#ifndef ICAMP_COMMON_H
#define ICAMP_COMMON_H
// a * b + c must be rounded twice, as in R: no fused multiply-add where the compiler could use one
// (arm64, -march=native). Without such instructions, e.g. in default builds for x86-64, there is nothing to turn off.
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && defined(__FP_FAST_FMA)
#pragma GCC optimize ("fp-contract=off")
#endif
#include <cfloat>
#include <cstdint>
#include <cstddef>
#include <cmath>
#include <vector>
#include <algorithm>
#include <atomic>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif

// R accumulates sum()/mean()/sd()/cumsum()/rowSums() in long double; do the same.
typedef long double LD;

inline int n_threads(int want) {
#ifdef _OPENMP
  int mx = omp_get_num_procs();
  if (want < 1) want = 1;
  return want > mx ? mx : want;
#else
  (void)want;
  return 1;
#endif
}
inline int thread_id() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

// An exception must not leave an OpenMP region: run() keeps the first one (e.g. out of memory),
// rethrow() raises it again after the region.
struct Guard {
  std::atomic<bool> bad{false};
  std::exception_ptr e;
  template <class F> void run(F f) {
    if (bad) return;
    try { f(); } catch (...) {
#pragma omp critical(icamp_guard)
      { if (!e) e = std::current_exception(); }
      bad = true;
    }
  }
  void rethrow() { if (e) std::rethrow_exception(e); }
};

// number of the pair (i > k) in the order of as.vector(as.dist(m)) for n samples
inline size_t pair_id(size_t i, size_t k, size_t n) {
  return k * n - k * (k + 1) / 2 + i - k - 1;
}

// xoshiro256++ seeded by splitmix64 from (seed, a, b): every (iteration, sample) has its own
// stream, so results do not depend on the number of threads.
struct Rng {
  uint64_t s[4];
  static uint64_t mix(uint64_t &x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  Rng(uint64_t seed, uint64_t a, uint64_t b) {
    uint64_t x = seed;
    uint64_t h = mix(x);
    x = h ^ (a * 0xd1342543de82ef95ULL + 1);
    h = mix(x);
    x = h ^ (b * 0xaf251af3b0f025b5ULL + 3);
    for (int i = 0; i < 4; i++) s[i] = mix(x);
  }
  static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  uint64_t next() {
    uint64_t r = rotl(s[0] + s[3], 23) + s[0], t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
  }
  // uniform on the open interval (0,1)
  double unif() { return ((double)(next() >> 12) + 0.5) * (1.0 / 4503599627370496.0); }
  // unbiased integer in [0,n), Lemire's method
  uint32_t below(uint32_t n) {
    uint64_t m = (next() >> 32) * (uint64_t)n;
    uint32_t l = (uint32_t)m;
    if (l < n) {
      uint32_t t = (uint32_t)(-n) % n;
      while (l < t) { m = (next() >> 32) * (uint64_t)n; l = (uint32_t)m; }
    }
    return (uint32_t)(m >> 32);
  }
};
#endif
