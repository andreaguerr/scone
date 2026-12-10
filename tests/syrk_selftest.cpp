// Self-test of the double-double product S = A^T A of src/syrk_tiles.hpp (the Schur product of scone).
//
//   tests/syrk_selftest.sh [--quick]            builds and runs it, and compares the hashes it prints
//                                               with tests/syrk_selftest.expected
//
// What is checked, for every case:
//   * every entry of the lower triangle against the exact sum (MPFR): the error must stay below 2^-94
//     in units of sqrt(S_kk S_ll), and an entry is finite exactly when its exact value is;
//   * the strict upper triangle of S is not touched;
//   * the result does not depend on the number of threads or on the tiling: the product is run with the
//     tilings that 1, 2, 3, 4, 8, 20, 40, 64 and 80 threads get (on as many of those threads as OpenMP
//     allows here), and all runs must give the same bits;
//   * how many blocks of 32 rows use the biased kernel, where a case is built for a given number;
//   * one hash of S, printed, to compare builds: the same hashes on another machine or with another
//     compiler mean that that build computes the same bits.
// Then many small hostile matrices are run, with a combined hash per family.
//
// The cases: 35 cases and 12,000 small matrices of general kinds; cases at the lower end of the
// window of the biased kernel (pieces of columns with norms 2^-400 to
// 2^-460 next to ordinary columns, in every lane of a strip and every row of a block; see SYRK_TAME_MIN
// in src/syrk_tiles.hpp); and 8,000 small matrices with exponents around that limit.
//
// Compile-time switches: SYRK_SELFTEST_NO_MPFR leaves the comparison with MPFR out (hashes, tilings and
// the upper triangle only; needs neither MPFR nor GMP); SYRK_SELFTEST_NO_MAIN leaves main() out, for a
// harness that wants the cases.
//
// All data are made from raw 64-bit random draws with exact or correctly rounded operations only (+, -,
// *, /, sqrt, fma, ldexp), and where a product is added to something the product is exact, so that
// fusing the two into one operation changes nothing: the matrices are the same with every compiler,
// library and contraction setting (the hashes are, with Apple clang, g++-15 and x86-64 code).  For the
// same reason no expression holds two draws: C++ does not say which operand of a product, or which
// argument of a call, is evaluated first, and two draws there would come in the compiler's order.
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <vector>
#ifndef SYRK_SELFTEST_NO_MPFR
#include "../src/mp.hpp"
#include "../src/real.hpp"
#endif
#include "../src/syrk_tiles.hpp"

// Random numbers that are the same with every compiler and library: raw 64-bit draws and exact arithmetic
// only (the standard distributions differ between libstdc++ and libc++).
struct Rng {
  std::mt19937_64 r;
  explicit Rng(unsigned seed) : r(seed) {}
  double uni() { return (double)(r() >> 11) * 0x1p-53; }                 // [0, 1)
  double sym() { const double u = uni(); return u + u - 1.0; }          // [-1, 1)
  double bell() { const double a = uni(), b = uni(), c = uni(), d = uni(); return ((a + b) + (c + d) - 2.0) * 1.75; }
  double pow2(int spread) { const int e = (int)(r() % (unsigned)(2 * spread + 1)) - spread; return std::ldexp(1.0 + uni(), e); }
};

static dd mkdd(double hi, double lo) {
  double s, e;
  ddi::two_sum(hi, lo, s, e);
  return dd(s, e);
}

struct Case {
  std::string name;
  long m;
  int n;
  std::function<void(std::vector<dd>&, long, int)> fill;
  long biased;   // blocks of rows that must use the biased kernel; -1: not prescribed
  Case(const std::string& nm, long m_, int n_, std::function<void(std::vector<dd>&, long, int)> f, long biased_ = -1)
      : name(nm), m(m_), n(n_), fill(std::move(f)), biased(biased_) {}
};

// ---- the hash ------------------------------------------------------------------------------------
// One step: h and w go in, and the result is a one-to-one function of either when the other is held
// fixed (xor, products by odd numbers and x ^= x >> 32 are all invertible), so a change in one word
// always changes the hash, and changes in several words cancel only by a 2^-64 accident.  (The
// simpler step h ^= w; h *= prime lets the top bit of a word reach only the top bit of h: an even
// number of flipped sign bits leaves it unchanged.)
static std::uint64_t mix(std::uint64_t h, const std::uint64_t w) {
  h ^= w;
  h *= 0x9E3779B97F4A7C15ull;
  h ^= h >> 32;
  h *= 0xD6E8FEB86659FD93ull;
  h ^= h >> 32;
  return h;
}
// Hash of the lower triangle: all 64 bits of both parts of every entry (the sign of a zero included),
// except that every NaN counts as one and the same value.  The bits of a NaN are not fixed by IEEE 754:
// x86 sets the sign bit of a NaN it generates, arm64 does not.
static std::uint64_t hash_lower(const std::vector<dd>& S, int n) {
  std::uint64_t h = 1469598103934665603ull;
  for (int l = 0; l < n; ++l)
    for (int k = 0; k <= l; ++k) {
      const double v[2] = {S[(size_t)l * n + k].hi, S[(size_t)l * n + k].lo};
      for (int q = 0; q < 2; ++q) {
        std::uint64_t w = 0x7ff8000000000000ull;
        if (v[q] == v[q]) std::memcpy(&w, &v[q], sizeof w);
        h = mix(h, w);
      }
    }
  return h;
}

// what the strict upper triangle holds before the call, and must still hold after it
static const dd SENTINEL(-0x1.5a5a5a5a5a5a5p+70, 0x1.3c3c3c3c3c3c3p-20);
static bool upper_untouched(const std::vector<dd>& S, int n) {
  for (int l = 0; l < n; ++l)
    for (int k = l + 1; k < n; ++k)
      if (std::memcmp(&S[(size_t)l * n + k], &SENTINEL, sizeof(dd)) != 0) return false;
  return true;
}

// Number of blocks of SYRK_NB rows that the routine runs with the biased kernel: those in which every
// piece of a column is tame or zero.  Decided with the routine's own function, and so with its limits.
static long count_biased(const std::vector<dd>& A, long m, int n) {
  if (!SYRK_BIAS) return 0;
  long nb = 0;
  for (long r0 = 0; r0 < m; r0 += SYRK_NB) {
    const int nr = (int)std::min<long>(SYRK_NB, m - r0);
    bool tame = true;
    for (int c = 0; c < n && tame; ++c)
      if (!(syrk_tiles::piece_scale(&A[(size_t)c * m + r0], nr) >= 0.0)) tame = false;
    if (tame) ++nb;
  }
  return nb;
}

#ifndef SYRK_SELFTEST_NO_MPFR
// the exact sums of the lower triangle (640 bits), and whether all their terms are finite
struct Exact {
  std::vector<Mp> E;
  std::vector<char> fin;
};
static void exact_sums(const std::vector<dd>& A, long m, int n, Exact& X) {
  Mp::prec = 640;
  X.E.assign((size_t)n * n, Mp());
  X.fin.assign((size_t)n * n, 1);
#pragma omp parallel for schedule(dynamic, 1)
  for (int l = 0; l < n; ++l) {
    Mp t, x, y;
    for (int k = 0; k <= l; ++k) {
      Mp acc(0);
      bool f = true;
      for (long i = 0; i < m; ++i) {
        const dd& a = A[(size_t)k * m + i];
        const dd& b = A[(size_t)l * m + i];
        if (!is_finite(a) || !is_finite(b)) { f = false; break; }
        x = to_mp(a);
        y = to_mp(b);
        mpfr_mul(t.v, x.v, y.v, MPFR_RNDN);
        mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
      }
      X.E[(size_t)l * n + k] = acc;
      X.fin[(size_t)l * n + k] = f ? 1 : 0;
    }
  }
}
// largest error over the lower triangle, log2 relative to sqrt(S_kk S_ll) (exact values); also checks
// that an entry is finite exactly when its exact value is finite
static bool check(const Exact& X, int n, const std::vector<dd>& S, double& worst, std::string& why) {
  const std::vector<Mp>& E = X.E;
  const std::vector<char>& fin = X.fin;
  worst = -1e9;
  bool ok = true;
  for (int l = 0; l < n && ok; ++l)
    for (int k = 0; k <= l; ++k) {
      const dd got = S[(size_t)l * n + k];
      const size_t id = (size_t)l * n + k;
      if (!fin[id]) {
        if (is_finite(got)) { ok = false; why = "finite entry where the data are not finite"; break; }
        continue;
      }
      // the exact value may be beyond the double range (hostile cases): then anything non-finite is right
      const double ex = mpfr_get_d(E[id].v, MPFR_RNDN);
      if (!std::isfinite(ex)) {
        if (is_finite(got)) { ok = false; why = "finite entry where the exact value overflows"; break; }
        continue;
      }
      if (!fin[(size_t)k * n + k] || !fin[(size_t)l * n + l]) continue;
      if (!is_finite(got)) {
        // tolerated only if a product overflows on the way although the sum is finite (never in these cases)
        ok = false; why = "non-finite entry where the exact value is finite"; break;
      }
      Mp d = to_mp(got) - E[id];
      if (mpfr_zero_p(d.v)) continue;
      Mp sc;
      mpfr_mul(sc.v, E[(size_t)k * n + k].v, E[(size_t)l * n + l].v, MPFR_RNDN);
      mpfr_sqrt(sc.v, sc.v, MPFR_RNDN);
      if (mpfr_zero_p(sc.v)) { ok = false; why = "nonzero error with zero scale"; break; }
      mpfr_div(d.v, d.v, sc.v, MPFR_RNDN);
      long e;
      const double fr = mpfr_get_d_2exp(&e, d.v, MPFR_RNDN);
      worst = std::max(worst, std::log2(std::fabs(fr)) + (double)e);
    }
  if (ok && worst > -94.0) { ok = false; why = "error above 2^-94"; }
  return ok;
}
#endif

// One small matrix of a hostile kind (constant, alternating, few distinct values, one huge entry per
// block, geometric decay, small integers, ...), with exponents around `centre` and rows spread over up to
// 2^+-(maxspread - 1).  (maxspread = 60 in the first three families of small matrices.)
static void fuzz_matrix(Rng& r, const int centre, const int maxspread, long& m, int& n, std::vector<dd>& A) {
  m = 1 + (long)(r.r() % 130);
  n = 1 + (int)(r.r() % 7);
  const int kind = (int)(r.r() % 8);
  const int spread = (int)(r.r() % (unsigned)maxspread);
  A.assign((size_t)m * n, dd());
  std::vector<double> w(m);
  for (long i = 0; i < m; ++i) w[i] = std::ldexp(1.0, centre + (int)(r.r() % (unsigned)(2 * spread + 1)) - spread);
  const double c0 = 1.0 + r.uni();
  for (int k = 0; k < n; ++k)
    for (long i = 0; i < m; ++i) {
      double hi;
      switch (kind) {
        case 0: hi = w[i] * r.sym(); break;
        case 1: hi = std::ldexp(c0, centre); break;
        case 2: hi = std::ldexp(c0, centre) * ((i + k) % 2 ? 1.0 : -1.0); break;
        case 3: hi = std::ldexp(1.0 + (double)((i * 7 + k * 3) % 5) * 0x1p-30, centre); break;
        case 4: hi = w[i] * c0; break;
        case 5: hi = (i % 32 == (k * 5) % 32) ? std::ldexp(c0, centre + 40) : std::ldexp(r.sym(), centre); break;
        case 6: hi = std::ldexp(1.0 + r.uni(), centre - (int)(i % 53)); break;
        default: {
          // Two draws, in two statements: the size first, then the sign.  (As the two operands of one
          // product they would be drawn in an order that C++ leaves to the compiler; this is the order of
          // the expected hashes.)
          const double size = std::ldexp((double)(1 + r.r() % 3), centre);
          hi = size * (r.uni() < 0.5 ? 1.0 : -1.0);
          break;
        }
      }
      A[(size_t)k * m + i] = mkdd(hi, kind == 1 ? hi * 0x1p-54 : hi * 0x1p-53 * r.sym());
    }
}
// Many of them: the largest error found, the number of matrices with an entry above 2^-94 or not finite
// (or with the upper triangle written), the number of blocks of rows on the biased kernel, and one hash
// of all results.
static long fuzz(const long trials, const int centre, const int maxspread, const unsigned seed, double& worst, std::uint64_t& hash,
                 long& biased, long& nblk) {
  Rng r(seed);
  long nbad = 0;
  worst = -1e9;
  hash = 1469598103934665603ull;
  biased = nblk = 0;
  std::string why;
  for (long t = 0; t < trials; ++t) {
    long m;
    int n;
    std::vector<dd> A;
    fuzz_matrix(r, centre, maxspread, m, n, A);
    biased += count_biased(A, m, n);
    nblk += (m + SYRK_NB - 1) / SYRK_NB;
    std::vector<dd> S((size_t)n * n, SENTINEL);
    omp_set_num_threads(1 + (int)(t % 3));
    syrk_tiles::syrk(A.data(), m, n, S.data());
    omp_set_num_threads(1);
    hash = mix(hash, hash_lower(S, n));
    bool ok = upper_untouched(S, n);
#ifndef SYRK_SELFTEST_NO_MPFR
    Exact X;
    exact_sums(A, m, n, X);
    double wst;
    if (!check(X, n, S, wst, why)) ok = false;
    worst = std::max(worst, wst);
#endif
    if (!ok) ++nbad;
  }
  return nbad;
}

// ---- cases at the lower end of the window of the biased kernel -------------------------------------
// The limit that these cases are built around.  It is written out here, not taken from the header: the
// window is part of what was verified, and a header with another limit must fail the cases below.
static const double WINDOW_MIN = 0x1p-914;   // smallest sum of squares of a tame piece (norm 2^-457)

// the sum of squares as syrk_tiles::piece_scale forms it (four chains of fma)
static double sumsq4(const std::vector<double>& v) {
  const int nr = (int)v.size();
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 4 <= nr; i += 4) {
    s0 = std::fma(v[i], v[i], s0);
    s1 = std::fma(v[i + 1], v[i + 1], s1);
    s2 = std::fma(v[i + 2], v[i + 2], s2);
    s3 = std::fma(v[i + 3], v[i + 3], s3);
  }
  for (; i < nr; ++i) s0 = std::fma(v[i], v[i], s0);
  return (s0 + s1) + (s2 + s3);
}

// One piece: the leading parts of nr consecutive entries of a column.
struct Piece {
  enum Kind { ORDINARY, TINY, DOMINANT, EDGE } kind;
  int e;          // TINY: norm about 2^-(e + 1/2);  DOMINANT: one entry of size 2^-e, the rest 2^-20 to 2^-77 of it
  int row;        // DOMINANT: the row of that entry (taken modulo the rows of the block)
  double g;       // EDGE: the sum of squares is WINDOW_MIN * g^2 to about 2^-49
};
static std::vector<double> make_piece(Rng& r, const Piece& p, const int nr, const int c) {
  std::vector<double> v(nr);
  switch (p.kind) {
    case Piece::ORDINARY:
      for (int i = 0; i < nr; ++i) v[i] = r.bell();
      break;
    case Piece::TINY:
      for (int i = 0; i < nr; ++i) v[i] = std::ldexp(r.bell(), -p.e - 3);
      break;
    case Piece::DOMINANT:
      for (int i = 0; i < nr; ++i) v[i] = std::ldexp(r.bell(), -p.e - 20 - 3 * ((7 * i + c) % 20));
      v[p.row % nr] = std::ldexp(1.0 + r.uni(), -p.e);
      break;
    case Piece::EDGE: {
      for (int i = 0; i < nr; ++i) v[i] = r.bell();
      const double t = std::sqrt(WINDOW_MIN / sumsq4(v));
      for (int i = 0; i < nr; ++i) v[i] = (v[i] * t) * p.g;
      break;
    }
  }
  return v;
}
// A matrix made of pieces: spec(block, column) says what each piece is.  Trailing parts: random, below
// half a unit in the last place of the leading part.
static std::function<void(std::vector<dd>&, long, int)> pieces(const unsigned seed, std::function<Piece(long, int)> spec) {
  return [seed, spec](std::vector<dd>& A, long m, int n) {
    Rng r(seed);
    for (int c = 0; c < n; ++c)
      for (long r0 = 0; r0 < m; r0 += 32) {
        const int nr = (int)std::min<long>(32, m - r0);
        const std::vector<double> v = make_piece(r, spec(r0 / 32, c), nr, c);
        for (int i = 0; i < nr; ++i) A[(size_t)c * m + r0 + i] = mkdd(v[i], v[i] * 0x1p-54 * r.sym());
      }
  };
}
// In the window cases with 131 columns the strips of 32 columns are [3, 35), [35, 67), [67, 99), [99, 131).
// A column is "small" if its lane in its strip is even in the strips 0 and 2 and odd in the strips 1 and
// 3: every lane holds small columns and ordinary ones, and so does every residue of the column modulo 32.
static bool small_column(const int c) { return c >= 3 && (((c - 3) % 32) + (c - 3) / 32) % 2 == 0; }

static std::vector<Case> make_cases(const bool quick) {
  std::vector<Case> cases;
  // ---- the first 35 cases ----
  auto harness_like = [](unsigned seed, int spread) {
    return [seed, spread](std::vector<dd>& A, long m, int n) {
      Rng r(seed);
      std::vector<double> w(m);
      for (long i = 0; i < m; ++i) w[i] = r.pow2(spread);
      for (int k = 0; k < n; ++k)
        for (long i = 0; i < m; ++i) {
          const double hi = w[i] * r.bell();
          A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-54 * r.sym());
        }
    };
  };
  const long shapes[][2] = {{1, 1}, {7, 5}, {3, 131}, {1000, 131}, {33, 70}, {64, 64}, {31, 9}, {129, 33}, {257, 17},
                            {100, 200}, {5, 300}, {2000, 67}, {32, 8}, {4, 2}, {65, 129}, {1, 40}, {700, 263}};
  for (auto& s : shapes) {
    if (quick && s[0] * s[1] * s[1] > 3000000) continue;
    cases.push_back({"random rows 2^+-20, " + std::to_string(s[0]) + " x " + std::to_string(s[1]), s[0], (int)s[1],
                     harness_like(100 + (unsigned)s[0], 20)});
  }
  cases.push_back({"random rows 2^+-150 (bias path, wide range)", 300, 41, harness_like(7, 150)});
  cases.push_back({"all entries 1/3", 500, 37, [](std::vector<dd>& A, long m, int n) {
                     const dd third = dd(1.0) / dd(3.0);
                     for (auto& a : A) a = third;
                   }});
  cases.push_back({"positive entries in [1,2)", 1000, 29, [](std::vector<dd>& A, long m, int n) {
                     Rng r(5);
                     for (auto& a : A) { const double hi = 1.0 + r.uni(); a = mkdd(hi, hi * 0x1p-54 * r.sym()); }
                   }});
  cases.push_back({"exact cancellation (columns +-, sum zero)", 512, 24, [](std::vector<dd>& A, long m, int n) {
                     Rng r(9);
                     for (long i = 0; i < m; i += 2) {
                       for (int k = 0; k < n; ++k) {
                         const double hi = 1.0 + r.uni();
                         const dd x = mkdd(hi, hi * 0x1p-54 * r.sym());
                         A[(size_t)k * m + i] = x;
                         A[(size_t)k * m + i + 1] = (k & 1) ? x : -x;   // odd and even columns: products cancel in pairs
                       }
                     }
                   }});
  cases.push_back({"one huge row per column, in different rows", 320, 33, [](std::vector<dd>& A, long m, int n) {
                     Rng r(11);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         double hi = r.bell();
                         if (i % 37 == k % 37) hi *= 0x1p+60;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});
  cases.push_back({"long columns, all entries 1/3", 22000, 9, [](std::vector<dd>& A, long m, int n) {
                     const dd third = dd(1.0) / dd(3.0);
                     for (auto& a : A) a = third;
                   }});
  cases.push_back({"long columns, all entries 1 + 2^-27 (errors of one sign)", 22000, 6, [](std::vector<dd>& A, long m, int n) {
                     for (auto& a : A) a = mkdd(1.0 + 0x1p-27, 0x1p-81);
                   }});
  cases.push_back({"long columns, positive entries in [1,2)", 22000, 10, [](std::vector<dd>& A, long m, int n) {
                     Rng r(41);
                     for (auto& a : A) { const double hi = 1.0 + r.uni(); a = mkdd(hi, hi * 0x1p-54 * r.sym()); }
                   }});
  cases.push_back({"long columns, random rows 2^+-20", 16001, 11, harness_like(43, 20)});
  cases.push_back({"zero matrix", 100, 19, [](std::vector<dd>& A, long, int) { for (auto& a : A) a = dd(0.0); }});
  cases.push_back({"zero columns, zero rows, zero blocks", 400, 45, [](std::vector<dd>& A, long m, int n) {
                     Rng r(13);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         double hi = r.bell();
                         if (k % 7 == 3 || i % 5 == 1 || (i >= 64 && i < 160 && k % 2 == 0) || (i >= 200 && i < 232)) hi = 0.0;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});
  // (with a window that ended at 2^-800 this case would be on the general path; the pieces of the columns
  // at 2^-450 have norms near 2^-447.5 and are tame: all 7 blocks use the biased kernel)
  cases.push_back({"tiny entries 2^-300, 2^-450 (bias path; squares below 2^-800)", 200, 21, [](std::vector<dd>& A, long m, int n) {
                     Rng r(17);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         // products down to ~2^-900: still above the range where the error terms of products underflow
                         const double hi = r.bell() * ((k & 1) ? 0x1p-300 : 0x1p-450);
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }, 7});
  cases.push_back({"small entries 2^-390 (bias path; squares just above 2^-800)", 200, 21, [](std::vector<dd>& A, long m, int n) {
                     Rng r(18);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         const double hi = r.bell() * 0x1p-390;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});
  cases.push_back({"large entries 2^+395 (bias path near its upper limit)", 200, 21, [](std::vector<dd>& A, long m, int n) {
                     Rng r(20);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         const double hi = r.bell() * 0x1p+395;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});
  cases.push_back({"huge entries ~2^+450 (general path: squares overflow)", 200, 21, [](std::vector<dd>& A, long m, int n) {
                     Rng r(19);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         const double hi = r.bell() * 0x1p+450;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});
  cases.push_back({"mixed: some blocks tame, some huge, some tiny", 384, 40, [](std::vector<dd>& A, long m, int n) {
                     Rng r(23);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         double sc = 1.0;
                         if (i / 32 == 2 && k % 3 == 0) sc = 0x1p+420;
                         if (i / 32 == 5 && k % 4 == 1) sc = 0x1p-420;
                         if (i / 32 == 7) sc = (k < 20) ? 0x1p+405 : 0x1p-10;
                         const double hi = r.bell() * sc;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});
  cases.push_back({"NaN and Inf entries", 300, 50, [](std::vector<dd>& A, long m, int n) {
                     Rng r(29);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         const double hi = r.bell();
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                     A[(size_t)3 * m + 17] = dd(std::nan(""));
                     A[(size_t)11 * m + 299] = dd(std::numeric_limits<double>::infinity());
                     A[(size_t)40 * m + 64] = dd(-std::numeric_limits<double>::infinity());
                     A[(size_t)49 * m + 0] = dd(1.0, std::nan(""));
                   }});
  cases.push_back({"subnormal and zero leading parts mixed with normal ones", 150, 18, [](std::vector<dd>& A, long m, int n) {
                     Rng r(31);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         double hi = r.bell();
                         if ((i + k) % 9 == 0) hi *= 0x1p-1040;   // subnormal
                         if ((i + k) % 11 == 0) hi = 0.0;
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-55);
                       }
                   }});

  // ---- the lower end of the window (limit: sum of squares 2^-914, norm 2^-457) ----
  // 64 small columns, in every lane, next to 67 ordinary ones.  The small columns are small in every row,
  // so that the entries between two of them (2^-800 to 2^-912) are checked to 2^-94 of their own size.
  cases.push_back({"window: columns of norm 2^-400 to 2^-452 next to ordinary ones", 295, 131,
                   pieces(51, [](long, int c) {
                     return small_column(c) ? Piece{Piece::TINY, 400 + (37 * c) % 53, 0, 1.0} : Piece{Piece::ORDINARY, 0, 0, 1.0};
                   }), 10});
  // one entry carries the piece, in every row of a block in turn; the other entries are 2^-20 to 2^-77 of
  // it, so that their products with each other are far below the last bit of the accumulator, down to
  // results that are denormal or zero
  cases.push_back({"window: one entry of 2^-400 to 2^-456 per piece, in every row of a block", 267, 131,
                   pieces(52, [](long b, int c) {
                     return small_column(c) ? Piece{Piece::DOMINANT, 400 + (int)((11 * c + 7 * b) % 57), (int)((c + 5 * b) % 32), 1.0}
                                            : Piece{Piece::ORDINARY, 0, 0, 1.0};
                   }), 9});
  // sums of squares 2^-11 and 2^-43 above the limit, in every piece of the small columns
  cases.push_back({"window: pieces just inside the limit", 295, 131,
                   pieces(53, [](long b, int c) {
                     return small_column(c) ? Piece{Piece::EDGE, 0, 0, (b + c) % 2 ? 1.0 + 0x1p-12 : 1.0 + 0x1p-44} : Piece{Piece::ORDINARY, 0, 0, 1.0};
                   }), 10});
  // the same, with the pieces of every third block as much below the limit: those blocks use the general kernel
  cases.push_back({"window: pieces just outside the limit in every third block", 295, 131,
                   pieces(53, [](long b, int c) {
                     if (!small_column(c)) return Piece{Piece::ORDINARY, 0, 0, 1.0};
                     const double d = (b + c) % 2 ? 0x1p-12 : 0x1p-44;
                     return Piece{Piece::EDGE, 0, 0, b % 3 == 1 ? 1.0 - d : 1.0 + d};
                   }), 7});
  cases.push_back({"window: columns of norm 2^-458 to 2^-460 (general kernel)", 295, 131,
                   pieces(55, [](long, int c) {
                     return small_column(c) ? Piece{Piece::TINY, 458 + c % 3, 0, 1.0} : Piece{Piece::ORDINARY, 0, 0, 1.0};
                   }), 0});
  // as in the matrices of the solver: columns of ordinary size that are tiny in the last rows only
  cases.push_back({"window: columns 10 to 40 tiny (2^-400 to 2^-454) in the last rows", 400, 45,
                   pieces(56, [](long b, int c) {
                     return b >= 9 && c >= 10 && c <= 40 ? Piece{Piece::TINY, 400 + (int)((9 * (c - 10)) / 5), 0, 1.0} : Piece{Piece::ORDINARY, 0, 0, 1.0};
                   }), 13});
  cases.push_back({"window: the same, three columns down to 2^-495 in the last two blocks", 400, 45,
                   pieces(56, [](long b, int c) {
                     if (b >= 11 && c >= 20 && c <= 22) return Piece{Piece::TINY, c == 20 ? 470 : c == 21 ? 482 : 495, 0, 1.0};
                     return b >= 9 && c >= 10 && c <= 40 ? Piece{Piece::TINY, 400 + (int)((9 * (c - 10)) / 5), 0, 1.0} : Piece{Piece::ORDINARY, 0, 0, 1.0};
                   }), 11});
  // Exactly at the limit.  Block 0: one entry 2^-457 in column 2 (sum of squares 2^-914: tame).  Block 1:
  // one entry in column 5, the double just below 2^-457 (not tame: the block uses the general kernel).
  // Block 2: 16 entries of +-2^-459 in column 3 (sum of squares 16 * 2^-918 = 2^-914: tame).
  cases.push_back({"window: single entries exactly at the limit and one bit below", 96, 8, [](std::vector<dd>& A, long m, int n) {
                     Rng r(57);
                     for (int k = 0; k < n; ++k)
                       for (long i = 0; i < m; ++i) {
                         const double hi = r.bell();
                         A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-54 * r.sym());
                       }
                     for (long i = 0; i < 32; ++i) A[(size_t)2 * m + i] = dd(i == 5 ? 0x1p-457 : 0.0);
                     for (long i = 32; i < 64; ++i) A[(size_t)5 * m + i] = dd(i == 40 ? std::nextafter(0x1p-457, 0.0) : 0.0);
                     for (long i = 64; i < 96; ++i) A[(size_t)3 * m + i] = dd(i % 2 ? 0.0 : (i % 4 ? -0x1p-459 : 0x1p-459));
                   }, 2});
  // the data with the largest errors found (constant columns), at the bottom of the window: pieces of norm 2^-454.1
  cases.push_back({"window: long columns, all entries 2^-455 / 3", 22000, 9, [](std::vector<dd>& A, long m, int n) {
                     const dd third = dd(1.0) / dd(3.0);
                     for (auto& a : A) a = dd(std::ldexp(third.hi, -455), std::ldexp(third.lo, -455));
                   }, 688});
  return cases;
}

// Scaling a matrix by a power of two scales every operation of the biased kernel exactly, unless a
// result is rounded differently because it has become denormal.  For rows of comparable size none does
// inside the window: S(2^-452 A) must be 2^-904 S(A), bit for bit.  (The pieces of the scaled matrix
// have norms 2^-449.9 to 2^-446.1; the bias of a block is at least 2^-898.5, and the errors of its sums,
// the smallest numbers the kernel works with, are near 2^-951: far above 2^-1022.)
static bool scaling_check(std::uint64_t& hash, long& biased, long& nblk) {
  const long m = 300;
  const int n = 41;
  std::vector<dd> A((size_t)m * n), As((size_t)m * n);
  Rng r(61);
  std::vector<double> w(m);
  for (long i = 0; i < m; ++i) w[i] = r.pow2(3);
  for (int k = 0; k < n; ++k)
    for (long i = 0; i < m; ++i) {
      const double hi = w[i] * r.bell();
      A[(size_t)k * m + i] = mkdd(hi, hi * 0x1p-54 * r.sym());
      As[(size_t)k * m + i] = dd(std::ldexp(A[(size_t)k * m + i].hi, -452), std::ldexp(A[(size_t)k * m + i].lo, -452));
    }
  std::vector<dd> S((size_t)n * n, SENTINEL), Ss((size_t)n * n, SENTINEL);
  syrk_tiles::syrk(A.data(), m, n, S.data());
  syrk_tiles::syrk(As.data(), m, n, Ss.data());
  biased = count_biased(As, m, n);
  nblk = (m + SYRK_NB - 1) / SYRK_NB;
  hash = hash_lower(Ss, n);
  for (int l = 0; l < n; ++l)
    for (int k = 0; k <= l; ++k) {
      const dd a = S[(size_t)l * n + k], b = Ss[(size_t)l * n + k];
      if (std::ldexp(a.hi, -904) != b.hi || std::ldexp(a.lo, -904) != b.lo) return false;
    }
  // it is the biased kernel that is under test: with the header as it stands every block must use it
  // (a build with -DSYRK_BIAS=0 checks the same property of the general kernel)
  return SYRK_BIAS == 0 || SYRK_NB != 32 || (biased == nblk && count_biased(A, m, n) == nblk);
}

#ifndef SYRK_SELFTEST_NO_MAIN
int main(int argc, char** argv) {
  bool quick = false;
  const char* hash_path = nullptr;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--quick")) quick = true;
    else if (!strcmp(argv[i], "--hashes") && i + 1 < argc) hash_path = argv[++i];
    else { fprintf(stderr, "usage: %s [--quick] [--hashes FILE]\n", argv[0]); return 2; }
  }
  FILE* hf = hash_path ? fopen(hash_path, "w") : nullptr;
  if (hash_path && !hf) { perror(hash_path); return 2; }
  auto put_hash = [&](const std::uint64_t h, const std::string& name) {
    if (hf) fprintf(hf, "%016llx  %s\n", (unsigned long long)h, name.c_str());
  };
  const int hw = std::max(1, omp_get_max_threads());   // the threads OpenMP gives here (OMP_NUM_THREADS)
#ifdef SYRK_SELFTEST_NO_MPFR
  printf("built without MPFR: hashes, tilings and the upper triangle only; the accuracy is NOT checked\n");
#endif
  std::vector<Case> cases = make_cases(quick);
  const int tilings[] = {1, 2, 3, 4, 8, 20, 40, 64, 80};
  int nfail = 0;
  double worst_all = -1e9, worst_base_all = -1e9;
  for (auto& c : cases) {
    std::vector<dd> A((size_t)c.m * c.n);
    c.fill(A, c.m, c.n);
    const long nblk = (c.m + SYRK_NB - 1) / SYRK_NB, biased = count_biased(A, c.m, c.n);
    std::uint64_t h0 = 0;
    double worst_case = -1e9, worst_base = -1e9;
    bool ok_case = true;
    std::string why;
#ifndef SYRK_SELFTEST_NO_MPFR
    Exact X;
    omp_set_num_threads(hw);
    exact_sums(A, c.m, c.n, X);
#endif
    for (int t : tilings) {
      omp_set_num_threads(std::min(t, hw));
      std::vector<dd> S((size_t)c.n * c.n, SENTINEL);
      syrk_tiles::syrk(A.data(), c.m, c.n, S.data(), t);
      const std::uint64_t h = hash_lower(S, c.n);
      if (!upper_untouched(S, c.n)) { ok_case = false; why = "the upper triangle was written (tiling of " + std::to_string(t) + " threads)"; }
      if (t == tilings[0]) {
        h0 = h;
#ifndef SYRK_SELFTEST_NO_MPFR
        if (!check(X, c.n, S, worst_case, why)) ok_case = false;
#endif
      } else if (h != h0) {
        ok_case = false;
        why = "result depends on the number of threads or on the tiling (" + std::to_string(t) + ")";
      }
    }
    // (the numbers are those of the header as it stands: 32 rows per block, biased kernel switched on)
    if (c.biased >= 0 && biased != c.biased && SYRK_BIAS != 0 && SYRK_NB == 32) {
      ok_case = false;
      why = "blocks on the biased kernel: " + std::to_string(biased) + ", the case is built for " + std::to_string(c.biased);
    }
    worst_all = std::max(worst_all, worst_case);
#ifndef SYRK_SELFTEST_NO_MPFR
    // for comparison: the error of the other routine (one dot_k per entry; --schur dot) on the same data
    {
      omp_set_num_threads(hw);
      std::vector<dd> S((size_t)c.n * c.n, SENTINEL);
#pragma omp parallel for schedule(dynamic, 1)
      for (int k = 0; k < c.n; ++k)
        for (int l = k; l < c.n; ++l) S[(size_t)l * c.n + k] = dot_k(&A[(size_t)k * c.m], &A[(size_t)l * c.m], c.m);
      std::string dummy;
      check(X, c.n, S, worst_base, dummy);
    }
    worst_base_all = std::max(worst_base_all, worst_base);
#endif
    printf("%-72s %5ld x %-4d  error 2^%-6.1f (dot_k: 2^%-6.1f) biased %3ld/%-3ld hash %016llx  %s%s\n", c.name.c_str(), c.m, c.n,
           std::max(worst_case, -999.9), std::max(worst_base, -999.9), biased, nblk, (unsigned long long)h0, ok_case ? "ok" : "FAIL: ",
           ok_case ? "" : why.c_str());
    fflush(stdout);
    put_hash(h0, c.name);
    if (!ok_case) ++nfail;
  }
  printf("largest error over all cases 2^%.1f (dot_k: 2^%.1f); %d of %d cases failed   (2^-999.9: no error at all, or not checked)\n",
         worst_all, worst_base_all, nfail, (int)cases.size());
  {
    omp_set_num_threads(std::min(4, hw));
    std::uint64_t h;
    long biased, nblk;
    const bool ok = scaling_check(h, biased, nblk);
    const std::string name = "scaling: S(2^-452 A) = 2^-904 S(A) bit for bit, 300 x 41";
    printf("%-72s biased %3ld/%-3ld hash %016llx  %s\n", name.c_str(), biased, nblk, (unsigned long long)h, ok ? "ok" : "FAIL");
    put_hash(h, name);
    if (!ok) ++nfail;
  }
  // exponents around 0, around 2^+-400 (2^400 is the upper limit of the biased kernel, with blocks on both
  // sides of it; 2^-400 is where a window symmetric about 1 would end), and around the lower limit of this
  // header (pieces of norm 2^-457: blocks on
  // both sides of it): entries of 2^-462 with rows spread over up to 2^+-15, and of 2^-460 with rows
  // spread over up to 2^+-5
  const int centres[] = {0, 395, -395, -462, -460};
  const int spreads[] = {60, 60, 60, 16, 6};
  const long ntr = quick ? 500 : 4000;
  for (int q = 0; q < 5; ++q) {
    double w;
    std::uint64_t h;
    long biased, nblk;
    const long bad = fuzz(ntr, centres[q], spreads[q], 1000u + (unsigned)q, w, h, biased, nblk);
    char name[160];
    snprintf(name, sizeof name, "fuzz: %ld small hostile matrices, exponents around %+d", ntr, centres[q]);
    printf("%s: largest error 2^%.1f, %ld failed, biased %ld/%ld, hash %016llx\n", name, std::max(w, -999.9), bad, biased, nblk,
           (unsigned long long)h);
    fflush(stdout);
    put_hash(h, name);
    if (bad) ++nfail;
  }
  if (hf) fclose(hf);
  printf("%s\n", nfail == 0 ? "SELFTEST PASS" : "SELFTEST FAIL");
  return nfail == 0 ? 0 : 1;
}
#endif
