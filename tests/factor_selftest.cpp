// Self-test of the Cholesky factors that the solver uses from 192 unknowns: src/chol_tiles.hpp (double-double, by blocks of
// columns, with the vector operations of its solves) and src/doubles.hpp (the product and the factor in machine numbers).
// tests/factor_selftest.sh builds and runs it and compares the hashes it prints with tests/factor_selftest.expected
// (docs/DEVELOPING.md, "The tests").  -DFACTOR_SELFTEST_NO_MPFR leaves out the comparisons with MPFR; the library is then not
// linked (its header is still read).
//
// Each result is compared with exact sums (320 bits), those in machine numbers also bit for bit with plain loops that do the same
// operations in the same order, and each is computed with one, two, three and five threads, which must give the same bits.
// The data are made from raw 64-bit random draws with exact or correctly rounded operations only, so that they are the same
// with every compiler.  The hashes, of the results in machine numbers, say that this build computes the bits of the other
// machines.  (The double-double operations of src/dd.hpp may round their last digits differently with another compiler, which
// fuses products and sums or does not: of those results only the errors are judged.)
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include "../src/mp.hpp"
#include "../src/real.hpp"
#include "../src/syrk_tiles.hpp"
#include "../src/chol_tiles.hpp"
#include "../src/doubles.hpp"

struct Rng {
  std::mt19937_64 r;
  explicit Rng(unsigned seed) : r(seed) {}
  double uni() { return (double)(r() >> 11) * 0x1p-53; }        // [0, 1)
  double sym() { const double u = uni(); return u + u - 1.0; }  // [-1, 1)
};

static std::uint64_t mix(std::uint64_t h, const double v) {
  std::uint64_t w = 0x7ff8000000000000ull;   // (every NaN counts as one value)
  if (v == v) std::memcpy(&w, &v, sizeof w);
  h ^= w;
  h *= 0x9E3779B97F4A7C15ull;
  h ^= h >> 32;
  h *= 0xD6E8FEB86659FD93ull;
  h ^= h >> 32;
  return h;
}
static const std::uint64_t SEED = 1469598103934665603ull;

static FILE* hashes = nullptr;
static int failed = 0, total = 0;
static void report(const std::string& name, const bool ok, const std::string& what, const std::uint64_t h = 0) {
  ++total;
  if (!ok) ++failed;
  printf("%s %-58s %s\n", ok ? "ok  " : "FAIL", name.c_str(), what.c_str());
  if (hashes && h) fprintf(hashes, "%016llx  %s\n", (unsigned long long)h, name.c_str());
}
static std::string text(const char* form, const double v) {
  char b[128];
  snprintf(b, sizeof b, form, v);
  return b;
}
static const int THREADS[4] = {1, 2, 3, 5};

// ---- machine numbers: plain loops that do what src/doubles.hpp says -------------------------------------------------------
static void plain_syrk(const std::vector<double>& A, const long m, const int n, const double sign, double* S, const long ld) {
  for (long from = 0; from < m; from += doubles::SLAB) {
    const long to = std::min<long>(m, from + doubles::SLAB);
    for (int l = 0; l < n; ++l)
      for (int k = 0; k <= l; ++k) {
        double c = 0.0;
        for (long i = from; i < to; ++i) c = std::fma(A[(size_t)l * m + i], A[(size_t)k * m + i], c);
        S[(size_t)l * ld + k] += sign * c;
      }
  }
}
static bool plain_factor(double* S, const int n) {
  const int B = doubles::CHOL_NB;
  for (int j0 = 0; j0 < n; j0 += B) {
    const int j1 = std::min(n, j0 + B), nb = j1 - j0, N = n - j1;
    std::vector<double> inv(nb), W((size_t)N * nb);
    for (int j = j0; j < n; ++j)
      for (int k = j0; k < std::min(j + 1, j1); ++k) {
        double v = S[(size_t)j * n + k];
        for (int i = j0; i < k; ++i) v = std::fma(-S[(size_t)j * n + i], S[(size_t)k * n + i], v);
        if (k < j) v = v * inv[k - j0];
        else {
          if (!(v > 0) || !std::isfinite(v)) return false;
          v = std::sqrt(v);
          inv[k - j0] = 1.0 / v;
        }
        S[(size_t)j * n + k] = v;
      }
    for (int c = 0; c < N; ++c) for (int k = 0; k < nb; ++k) W[(size_t)c * nb + k] = S[(size_t)(j1 + c) * n + j0 + k];
    if (N) plain_syrk(W, nb, N, -1.0, S + (size_t)j1 * n + j1, n);
  }
  return true;
}
static bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}
static std::uint64_t hash_of(const std::vector<double>& v) {
  std::uint64_t h = SEED;
  for (const double x : v) h = mix(h, x);
  return h;
}

static void machine_products() {
  const long shapes[][2] = {{1, 1}, {1, 9}, {3, 40}, {191, 7}, {192, 8}, {193, 24}, {193, 25}, {500, 23}, {385, 97}, {64, 200}, {1000, 131}, {2000, 48}, {130, 33}};
  for (const auto& s : shapes)
    for (const double sign : {1.0, -1.0}) {
      const long m = s[0], ld = s[1] + (sign < 0 ? 5 : 0);
      const int n = (int)s[1];
      Rng r(1000 + (unsigned)(m * 7 + n));
      std::vector<double> A((size_t)m * n), S0((size_t)ld * n), pack;
      for (long i = 0; i < m; ++i) {
        const int e = (int)(r.r() % 41) - 20;
        for (int k = 0; k < n; ++k) A[(size_t)k * m + i] = std::ldexp(r.sym(), e);
      }
      for (double& v : S0) v = r.sym();
      std::vector<double> want = S0;
      plain_syrk(A, m, n, sign, want.data(), ld);
      bool ok = true;
      for (const int t : THREADS) {
        omp_set_num_threads(t);
        std::vector<double> S = S0;
        doubles::syrk_add(A.data(), m, n, sign, S.data(), ld, pack);
        ok = ok && same_bits(S, want);
      }
      report(std::string("machine numbers: S ") + (sign > 0 ? "+" : "-") + "= A^T A, " + std::to_string(m) + " x " + std::to_string(n), ok,
             ok ? "the bits of the plain loops, on 1, 2, 3 and 5 threads" : "NOT the bits of the plain loops", hash_of(want));
    }
}

// a positive definite matrix A^T A, A with more rows than columns and columns of sizes 1 down to 2^-spread
template <class T>
static std::vector<T> tall(const int n, const int m, const int spread, const unsigned seed) {
  Rng r(seed);
  std::vector<T> A((size_t)m * n);
  for (int k = 0; k < n; ++k) {
    const int e = n > 1 ? -(int)((long)spread * k / (n - 1)) : 0;
    for (int i = 0; i < m; ++i) {
      const double hi = std::ldexp(r.sym(), e), lo = hi * 0x1p-54 * r.sym();
      A[(size_t)k * m + i] = T(hi);
      if constexpr (sizeof(T) > sizeof(double)) {
        double s, t;
        ddi::two_sum(hi, lo, s, t);
        A[(size_t)k * m + i] = T(s, t);
      }
    }
  }
  return A;
}

static void machine_factor() {
  for (const int n : {1, 2, 31, 63, 64, 65, 100, 128, 129, 200, 333, 520}) {
    const int m = 2 * n + 10;
    const std::vector<double> A = tall<double>(n, m, 20, 2000 + n);
    std::vector<double> S((size_t)n * n, 0.0), pack;
    for (int l = 0; l < n; ++l) for (int k = l + 1; k < n; ++k) S[(size_t)l * n + k] = -7.25;   // (must stay)
    omp_set_num_threads(1);
    plain_syrk(A, m, n, 1.0, S.data(), n);
    std::vector<double> want = S;
    bool ok = plain_factor(want.data(), n);
    double lo = 0, hi = 0, dmin = std::numeric_limits<double>::infinity(), dmax = 0;
    for (int j = 0; j < n; ++j) { dmin = std::min(dmin, want[(size_t)j * n + j]); dmax = std::max(dmax, want[(size_t)j * n + j]); }
    std::vector<double> L;
    for (const int t : THREADS) {
      omp_set_num_threads(t);
      L = S;
      ok = doubles::factor(L.data(), n, &lo, &hi) && ok;
      ok = ok && same_bits(L, want) && lo == dmin && hi == dmax;
    }
    // the residual S - L L^T, relative to the diagonal; and S x = b
    double worst = 0, off = 0;
    for (int l = 0; l < n; ++l)
      for (int k = 0; k <= l; ++k) {
        dd s(S[(size_t)l * n + k]);
        for (int i = 0; i <= k; ++i) s = s - dd(L[(size_t)l * n + i]) * dd(L[(size_t)k * n + i]);
        worst = std::max(worst, std::fabs(s.hi) / std::sqrt(S[(size_t)l * n + l] * S[(size_t)k * n + k]));
      }
    Rng r(77 + n);
    std::vector<double> b(n), x;
    for (int i = 0; i < n; ++i) b[i] = std::ldexp(r.sym(), -(int)(20L * i / n));
    x = b;
    doubles::solve(L.data(), n, x.data());
    for (int i = 0; i < n; ++i) {
      dd s(b[i]);
      double size = std::fabs(b[i]);
      for (int k = 0; k < n; ++k) {
        const double a = k <= i ? S[(size_t)i * n + k] : S[(size_t)k * n + i];
        s = s - dd(a) * dd(x[k]);
        size += std::fabs(a * x[k]);
      }
      off = std::max(off, std::fabs(s.hi) / size);
    }
    ok = ok && worst < 0x1p-46;
    report("machine numbers: S = L L^T, n = " + std::to_string(n), ok, text("residual %.1e", worst) + (ok ? "; the bits of the plain loops, on 1, 2, 3 and 5 threads" : ", or NOT the bits of the plain loops"), hash_of(want));
    report("machine numbers: the solve, n = " + std::to_string(n), off < 0x1p-44, text("residual %.1e", off), hash_of(x));
  }
  // what must be refused
  const int n = 150;
  const std::vector<double> A = tall<double>(n, 2 * n, 4, 5);
  std::vector<double> S((size_t)n * n, 0.0);
  plain_syrk(A, 2 * n, n, 1.0, S.data(), n);
  bool ok = true;
  double lo, hi;
  omp_set_num_threads(3);
  for (const int at : {0, 40, 63, 64, 149})
    for (const double bad : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
      std::vector<double> L = S;
      L[(size_t)at * n + at] = bad;
      ok = ok && !doubles::factor(L.data(), n, &lo, &hi);
    }
  report("machine numbers: a pivot that is zero, negative, NaN, infinite", ok, ok ? "refused, 20 of 20" : "NOT refused");
}

#ifndef FACTOR_SELFTEST_NO_MPFR
static double size_of(const Mp& v) { return std::fabs(mpfr_get_d(v.v, MPFR_RNDN)); }
#endif

static void vectors() {
  Rng r(31);
  double worst = 0, off = 0;
  bool finite = true;
  for (int t = 0; t < 400; ++t) {
    const long m = t < 60 ? t : 60 + (long)(r.r() % 900);
    std::vector<dd> a(m), b(m), y(m);
    auto draw = [&](const int spread) {
      const double hi = std::ldexp(r.sym(), (int)(r.r() % (unsigned)(2 * spread + 1)) - spread), lo = hi * 0x1p-54 * r.sym();
      double s, e;
      ddi::two_sum(hi, lo, s, e);
      return dd(s, e);
    };
    const int spread = t % 3 == 0 ? 0 : t % 3 == 1 ? 20 : 60;
    for (long i = 0; i < m; ++i) a[i] = draw(spread);
    for (long i = 0; i < m; ++i) b[i] = draw(spread);
    for (long i = 0; i < m; ++i) y[i] = draw(spread);
    const dd al = draw(3), got = chol_tiles::dot(a.data(), b.data(), m);
#ifndef FACTOR_SELFTEST_NO_MPFR
    Mp sum(0), size(0);
    for (long i = 0; i < m; ++i) {
      const Mp p = to_mp(a[i]) * to_mp(b[i]);
      sum += p;
      size += abs(p);
    }
    if (m && !mpfr_zero_p(size.v)) worst = std::max(worst, size_of((to_mp(got) - sum) / size));
#endif
    if (m == 0 && !(got.hi == 0 && got.lo == 0)) finite = false;
    std::vector<dd> z = y;
    chol_tiles::axpy(al, a.data(), z.data(), m);
    for (long i = 0; i < m; ++i) {
#ifndef FACTOR_SELFTEST_NO_MPFR
      const Mp p = to_mp(al) * to_mp(a[i]), want = to_mp(y[i]) + p, scale = abs(p) + abs(to_mp(y[i]));
      if (!mpfr_zero_p(scale.v)) off = std::max(off, size_of((to_mp(z[i]) - want) / scale));
#endif
    }
  }
  report("double-double: 400 sums a.b", finite && worst < 0x1p-99, text("largest error %.1e of the sum of the sizes", worst));
  report("double-double: 400 times y + al x", off < 0x1p-101, text("largest error %.1e of |al x| + |y|", off));
}

static void double_double_factor() {
  const dd left(-0x1.5a5a5a5a5a5a5p+70, 0x1.3c3c3c3c3c3c3p-20);   // what stands above the diagonal, and must stay
  for (const int n : {1, 2, 5, 31, 32, 33, 63, 64, 65, 97, 128, 130, 193, 260, 410}) {
    const int m = n + 40, spread = n % 2 ? 26 : 90;
    const std::vector<dd> A = tall<dd>(n, m, spread, 3000 + n);
    std::vector<dd> S((size_t)n * n, left);
    omp_set_num_threads(2);
    syrk_tiles::syrk(A.data(), m, n, S.data());
    std::vector<dd> L, first;
    bool ok = true;
    double lo = 0, hi = 0;
    for (const int t : THREADS) {
      omp_set_num_threads(t);
      L = S;
      ok = chol_tiles::factor(L.data(), n, &lo, &hi) && ok;
      if (first.empty()) first = L;
      ok = ok && std::memcmp(first.data(), L.data(), L.size() * sizeof(dd)) == 0;
    }
    double dmin = std::numeric_limits<double>::infinity(), dmax = 0, worst = 0, off = 0;
    for (int j = 0; j < n; ++j) {
      dmin = std::min(dmin, L[(size_t)j * n + j].hi);
      dmax = std::max(dmax, L[(size_t)j * n + j].hi);
      for (int k = j + 1; k < n; ++k) ok = ok && std::memcmp(&L[(size_t)j * n + k], &left, sizeof(dd)) == 0;
    }
    ok = ok && lo == dmin && hi == dmax;
    omp_set_num_threads(4);
    Rng r(500 + n);
    std::vector<dd> b(n), x;
    for (int i = 0; i < n; ++i) b[i] = dd(std::ldexp(r.sym(), -(int)((long)spread * i / n)));
    x = b;
    chol_tiles::solve(L.data(), n, x.data());
#ifndef FACTOR_SELFTEST_NO_MPFR
#pragma omp parallel for schedule(dynamic, 1) reduction(max : worst, off)
    for (int l = 0; l < n; ++l) {
      const int stride = n > 200 ? 7 : 1;   // (every seventh entry of the larger ones)
      for (int k = l % stride; k <= l; k += stride) {
        Mp s = to_mp(S[(size_t)l * n + k]);
        for (int i = 0; i <= k; ++i) s -= to_mp(L[(size_t)l * n + i]) * to_mp(L[(size_t)k * n + i]);
        worst = std::max(worst, size_of(s) / std::sqrt(S[(size_t)l * n + l].hi * S[(size_t)k * n + k].hi));
      }
      Mp s = to_mp(b[l]), size = abs(s);
      for (int k = 0; k < n; ++k) {
        const Mp p = to_mp(k <= l ? S[(size_t)l * n + k] : S[(size_t)k * n + l]) * to_mp(x[k]);
        s -= p;
        size += abs(p);
      }
      off = std::max(off, size_of(s / size));
    }
#endif
    ok = ok && worst < 0x1p-96 && off < 0x1p-94;
    report("double-double: S = L L^T by blocks, n = " + std::to_string(n), ok, text("residual %.1e, ", worst) + text("of the solve %.1e", off));
  }
  const int n = 150;
  const std::vector<dd> A = tall<dd>(n, 2 * n, 4, 5);
  std::vector<dd> S((size_t)n * n);
  syrk_tiles::syrk(A.data(), 2 * n, n, S.data());
  bool ok = true;
  double lo, hi;
  for (const int at : {0, 40, 63, 64, 149})
    for (const double bad : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
      std::vector<dd> L = S;
      L[(size_t)at * n + at] = dd(bad);
      ok = ok && !chol_tiles::factor(L.data(), n, &lo, &hi);
    }
  report("double-double: a pivot that is zero, negative, NaN, infinite", ok, ok ? "refused, 20 of 20" : "NOT refused");
}

int main(int argc, char** argv) {
  for (int i = 1; i < argc; ++i)
    if (std::string(argv[i]) == "--hashes" && i + 1 < argc) hashes = fopen(argv[++i], "w");
#if defined(__AVX512F__)
  const char* const kernels = "AVX-512";
#elif defined(__AVX2__) && defined(__FMA__)
  const char* const kernels = "AVX2";
#elif defined(__ARM_NEON) && defined(__aarch64__)
  const char* const kernels = "NEON";
#else
  const char* const kernels = "plain";
#endif
  printf("factor_selftest: kernels %s, blocks of %d x %d in machine numbers\n", kernels, (int)doubles::LM, (int)doubles::KM);
  machine_products();
  machine_factor();
  Mp::prec = 320;
  vectors();
  double_double_factor();
  if (hashes) fclose(hashes);
  printf("%d of %d passed\n", total - failed, total);
  return failed ? 1 : 0;
}
