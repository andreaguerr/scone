// Self-test of the QR route of scone: the fast routine for the triangular factor (src/qr_precond.hpp) and the
// check that the solver puts behind it (src/qr_check.hpp).
//
//   tests/qr_selftest.sh [--quick]              builds and runs it, and compares the hashes it prints
//                                               with tests/qr_selftest.expected
//
// The solver needs, for a tall matrix A of double-double numbers (m rows, n columns) and a number rho >= 0, the
// upper triangular R with R^T R = A^T A + rho I, and stores L = R^T.  The fast routine is quicker than the
// Gram-Schmidt loop of the solver (src/ipm.hpp, Ipm::schur()), and the solver does not take its word:
// it asks the routine only for rows that are many and tall enough (qr_check::asked: MIN_N unknowns, MIN_ROWS
// rows for each), checks the factor (src/qr_check.hpp) and takes the loop when the routine gives no factor or
// the check refuses it.  This program tests the two together, on matrices made here.
//
// What is checked, for every matrix:
//   * the routine is run on 1, 2, 3, 4 and all the threads that OpenMP gives: it must return the same answer
//     and, when it returns a factor, the same bits of it every time;
//   * every entry of the factor against a factor computed at 640 bits (MPFR): the error is the largest entry
//     of E = R Rref^-1 - I, a measure which does not depend on the scale of the
//     columns and is what the solver feels.  The factor must be finite, with a positive diagonal and zeros
//     above it;
//   * the number of the solver's check for that factor (with the vectors of the first factorisation of a
//     stage), and whether the rule accepts it; the number and the condition estimate must have the same bits
//     on one thread and on all;
//   * the same two things for the factor of the Gram-Schmidt loop on the same matrix (a copy of the loop of
//     src/ipm.hpp, Ipm::schur(), is in this file), for comparison;
//   * one hash, printed, to compare builds: of the answer of the routine and of the bits of its factor.  (Not
//     of the number of the check: it is computed with the double-double arithmetic of src/dd.hpp, whose last
//     bits depend on whether the compiler fuses a product with a sum.)
//
// Two kinds of matrix, and what each must show:
//   "taken"   matrices of the kind the solver sends: tall, rows of very different sizes, columns that nearly
//             depend on each other.  The routine answers with a factor or with "not here: use the loop" (it
//             declines a matrix on which it cannot tie its error to that of the loop: src/qr_precond.hpp lists
//             the reasons; on the matrices made here it declines those whose columns lean on each other by
//             more than about 2^-12, for the structure of their error).  Where it gives a factor: the error is
//             at most 16 times that of the loop, or 2^-88, and the check must accept the factor.  Where it
//             declines, the line says so and the loop's factor is the one the solver uses.  In both cases the
//             check must accept the factor of the loop, and must refuse it when it is spoilt by 16 times what
//             the rule allows (one row multiplied by 1 + 16 t; one entry off by 16 t of its diagonal entry; t
//             the largest number the rule accepts for that matrix), and when it is made wrong at order one
//             along a direction with two entries: eight such directions, the first of them the one that the
//             a check with two fixed vectors of signs cannot see, each with the vectors of
//             eight factorisations.  And the routine must give a factor for at least ANSWERED_MIN of these
//             matrices (ANSWERED_MIN_QUICK with --quick): a routine that declines everything would pass every
//             other test of this program and would have been tested on nothing.
//   "safe"    matrices that a routine of this kind can get wrong, and that one without the tests of this
//             routine does get wrong: few rows and a tiny rho (a wrong factor), rows 2^62 above the rest (no
//             factor where the loop gives one), square matrices (an error that is not tied to that of the loop),
//             columns that are zero or equal, numbers that are not finite.  The routine declines
//             them.  Whatever a routine returns, the solver must not end with a wrong factor: a factor that
//             the check accepts must have an error of at most 8 times the largest number that the rule
//             accepts for that matrix, and no factor may be accepted where the matrix has none.  The line
//             says what happened: the hashes of these cases are the ones that change with the routine.
// Then three families of small matrices of the second kind are run, with one combined hash per family
// (--verbose: one line for every matrix of a family).  Their tallies are given twice: for the matrices for
// which the solver asks the routine, and for the others, which the solver leaves to the loop and on which the
// routine and the check are run here all the same.  The check does NOT refuse every factor that is worse than
// the loop's (its rule allows 2^12 times a unit that the loop itself can stand below: src/qr_check.hpp), so
// the tallies count the factors that pass although they are more than 4 times less accurate than the loop's,
// and give the largest ratio.  For the matrices that the solver asks the routine for, that ratio is a test:
// at most 64.
//
// Last, what the check sees of an error along a single direction, as a function of its size (the paragraph
// "the vectors" of src/qr_check.hpp states a bound; here it is counted).
//
// The data are made from raw 64-bit random draws with exact or correctly rounded operations only, in the
// manner of tests/syrk_selftest.cpp: a product is never added to anything unless it is exact (a factor that
// is a power of two), and no expression holds two draws.  The matrices are then the same with every
// compiler, library and contraction setting.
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
#include "../src/mp.hpp"
#include "../src/real.hpp"
#include "../src/qr_precond.hpp"
#include "../src/qr_check.hpp"

// ---- random numbers and matrices -------------------------------------------------------------------
struct Rng {
  std::mt19937_64 r;
  explicit Rng(unsigned seed) : r(seed) {}
  double uni() { return (double)(r() >> 11) * 0x1p-53; }                 // [0, 1)
  double sym() { const double u = uni(); return u + u - 1.0; }          // [-1, 1)
  double bell() { const double a = uni(), b = uni(), c = uni(), d = uni(); return ((a + b) + (c + d) - 2.0) * 1.75; }
  int whole(int lo, int hi) { return lo + (int)(r() % (unsigned)(hi - lo + 1)); }   // lo .. hi
};

static dd mkdd(double hi, double lo) {
  double s, e;
  ddi::two_sum(hi, lo, s, e);
  return dd(s, e);
}

// A matrix of the kind the solver sends, m x n, column-major.  Row i has the size 2^e_i with e_i drawn from
// -rowspread .. rowspread; column 0 is random, and every later column is the one before it plus a fresh
// random column 2^-lean times its size: the columns nearly depend on each other, and the condition number
// of the matrix with its columns at unit length is about n 2^lean.  Trailing parts: random, below half a unit
// in the last place of the leading part.  (The scale of a row is a power of two, so the product is exact and
// the sum is one rounded addition.)
static std::vector<dd> graded(const long m, const int n, const int rowspread, const int lean, const unsigned seed) {
  Rng r(seed);
  std::vector<int> e(m);
  for (long i = 0; i < m; ++i) e[i] = rowspread > 0 ? r.whole(-rowspread, rowspread) : 0;
  std::vector<double> hi((size_t)m * n);
  for (int k = 0; k < n; ++k)
    for (long i = 0; i < m; ++i) {
      const double g = r.bell();
      const double fresh = std::ldexp(g, e[i] - (k > 0 ? lean : 0));
      hi[(size_t)k * m + i] = k > 0 ? hi[(size_t)(k - 1) * m + i] + fresh : fresh;
    }
  std::vector<dd> A((size_t)m * n);
  for (size_t q = 0; q < A.size(); ++q) {
    const double s = r.sym();
    const double lo = hi[q] * 0x1p-54 * s;
    A[q] = mkdd(hi[q], lo);
  }
  return A;
}
static void scale_all(std::vector<dd>& A, const int e) {
  for (dd& x : A) x = dd(std::ldexp(x.hi, e), std::ldexp(x.lo, e));
}
static void scale_row(std::vector<dd>& A, const long m, const int n, const long i, const int e) {
  for (int k = 0; k < n; ++k) { dd& x = A[(size_t)k * m + i]; x = dd(std::ldexp(x.hi, e), std::ldexp(x.lo, e)); }
}

// ---- the hash (that of tests/syrk_selftest.cpp) ---------------------------------------------------------
static std::uint64_t mix(std::uint64_t h, const std::uint64_t w) {
  h ^= w;
  h *= 0x9E3779B97F4A7C15ull;
  h ^= h >> 32;
  h *= 0xD6E8FEB86659FD93ull;
  h ^= h >> 32;
  return h;
}
static std::uint64_t bits_of(const double v) {   // every NaN counts as one value: its bits differ between machines
  std::uint64_t w = 0x7ff8000000000000ull;
  if (v == v) std::memcpy(&w, &v, sizeof w);
  return w;
}
static std::uint64_t hash_lower(const std::vector<dd>& L, const int n) {
  std::uint64_t h = 1469598103934665603ull;
  for (int i = 0; i < n; ++i)
    for (int k = 0; k <= i; ++k) {
      h = mix(h, bits_of(L[(size_t)i * n + k].hi));
      h = mix(h, bits_of(L[(size_t)i * n + k].lo));
    }
  return h;
}

// ---- the Gram-Schmidt loop of the solver (src/ipm.hpp, Ipm::schur(), route (b)), copied ---------------------
static bool loop_qr(dd* Ah, const long m, const int n, const double rho, dd* Sc) {
  typedef dd RF;
  std::vector<RF> reg;
  if (rho > 0) {
    reg.assign((size_t)n * n, RF(0));
    const RF sr = sqrt(RF(rho));
    for (int k = 0; k < n; ++k) reg[(size_t)k * n + k] = sr;
  }
  bool ok = true;
  for (int k = 0; k < n; ++k) {
    RF* ck = &Ah[(size_t)k * m];
    RF* gk = rho > 0 ? &reg[(size_t)k * n] : nullptr;
    RF nr2 = dot_k(ck, ck, m);
    if (gk) nr2 += dot_k(gk, gk, (long)n);
    if (!(nr2 > RF(0)) || !is_finite(nr2)) { ok = false; break; }
    const RF rkk = sqrt(nr2), inv = RF(1) / rkk;
    Sc[(size_t)k * n + k] = rkk;
    for (long i = 0; i < m; ++i) ck[i] *= inv;
    if (gk)
      for (int i = 0; i < n; ++i) gk[i] *= inv;
#pragma omp parallel for schedule(static)
    for (int j2 = k + 1; j2 < n; ++j2) {
      RF* cj = &Ah[(size_t)j2 * m];
      RF rkj = dot_k(ck, cj, m);
      if (gk) rkj += dot_k(gk, &reg[(size_t)j2 * n], (long)n);
      const RF f = -rkj;
      axpy_k(f, ck, cj, m);
      if (gk) axpy_k(f, gk, &reg[(size_t)j2 * n], (long)n);
      Sc[(size_t)j2 * n + k] = rkj;   // L = R^T
    }
  }
  for (int i = 0; i < n; ++i)
    for (int k = i + 1; k < n; ++k) Sc[(size_t)i * n + k] = RF(0);
  return ok;
}

// ---- the reference factor at 640 bits -------------------------------------------------------------------
static const int REF_BITS = 640;
// a double-double as an exact MPFR number, with as few bits as hold it exactly
static Mp exact_mp(const dd& x) {
  for (mpfr_prec_t p = 128; p <= 2048; p *= 2) {
    Mp r;
    mpfr_set_prec(r.v, p);
    mpfr_set_d(r.v, x.hi, MPFR_RNDN);
    if (mpfr_add_d(r.v, r.v, x.lo, MPFR_RNDN) == 0) return r;
  }
  Mp r;
  mpfr_set_prec(r.v, 2048);
  mpfr_set_d(r.v, x.hi, MPFR_RNDN);
  mpfr_add_d(r.v, r.v, x.lo, MPFR_RNDN);
  return r;
}
// Rref: upper triangular (Rref[k*n + j], j >= k), the Cholesky factor of G = A^T A + rho I, with the products
// exact and the sums and the factorisation at 640 bits.  false: the matrix has no such factor (an entry that is
// not finite, a pivot that is not positive).
static bool reference(const std::vector<dd>& A, const long m, const int n, const double rho, std::vector<Mp>& Rref) {
  for (const dd& x : A)
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo)) return false;
  if (!(rho >= 0) || !std::isfinite(rho)) return false;
  Mp::prec = REF_BITS;
  std::vector<Mp> G((size_t)n * n);
  std::vector<Mp> X((size_t)m * n);
#pragma omp parallel for schedule(static)
  for (long q = 0; q < (long)m * n; ++q) X[q] = exact_mp(A[q]);
#pragma omp parallel
  {
    Mp t;
#pragma omp for schedule(dynamic, 1)
    for (int k = 0; k < n; ++k)
      for (int l = k; l < n; ++l) {
        Mp acc;
        const Mp* a = &X[(size_t)k * m];
        const Mp* b = &X[(size_t)l * m];
        for (long i = 0; i < m; ++i) {
          mpfr_set_prec(t.v, mpfr_get_prec(a[i].v) + mpfr_get_prec(b[i].v));   // the product is exact
          mpfr_mul(t.v, a[i].v, b[i].v, MPFR_RNDN);
          mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
        }
        if (k == l && rho > 0) mpfr_add_d(acc.v, acc.v, rho, MPFR_RNDN);
        G[(size_t)k * n + l] = acc;
      }
  }
  X.clear(); X.shrink_to_fit();
  for (int k = 0; k < n; ++k) {
    if (!(mpfr_sgn(G[(size_t)k * n + k].v) > 0) || !is_finite(G[(size_t)k * n + k])) return false;
    const Mp d = sqrt(G[(size_t)k * n + k]);
    G[(size_t)k * n + k] = d;
    for (int j = k + 1; j < n; ++j) G[(size_t)k * n + j] /= d;
#pragma omp parallel
    {
      Mp t;
#pragma omp for schedule(static)
      for (int i = k + 1; i < n; ++i) {
        const Mp& f = G[(size_t)k * n + i];
        for (int j = i; j < n; ++j) {
          mpfr_mul(t.v, f.v, G[(size_t)k * n + j].v, MPFR_RNDN);
          mpfr_sub(G[(size_t)i * n + j].v, G[(size_t)i * n + j].v, t.v, MPFR_RNDN);
        }
      }
    }
  }
  Rref.swap(G);
  return true;
}
// Is L a factor in shape: every entry finite, the diagonal positive, zeros above it?
static bool shape_ok(const std::vector<dd>& L, const int n) {
  for (int i = 0; i < n; ++i) {
    if (!(L[(size_t)i * n + i] > dd(0))) return false;
    for (int k = 0; k < n; ++k) {
      if (!is_finite(L[(size_t)i * n + k])) return false;
      if (k > i && !(L[(size_t)i * n + k] == dd(0))) return false;
    }
  }
  return true;
}
// log2 of the largest entry of E = R Rref^-1 - I for L = R^T (-999 if E vanishes); L must be finite
static double error_log2(const std::vector<dd>& L, const int n, const std::vector<Mp>& Rref) {
  Mp::prec = 320;
  double gmax = 0;
#pragma omp parallel
  {
    std::vector<Mp> x(n);
    Mp t;
    double lm = 0;
#pragma omp for schedule(dynamic, 4) nowait
    for (int i = 0; i < n; ++i) {
      // row i of X = R Rref^-1:  X[i][j] = (R[i][j] - sum_{k = i..j-1} X[i][k] Rref[k][j]) / Rref[j][j]
      for (int j = i; j < n; ++j) {
        Mp acc = to_mp(L[(size_t)j * n + i]);   // R[i][j] = L[j][i]
        for (int k = i; k < j; ++k) {
          mpfr_mul(t.v, x[k].v, Rref[(size_t)k * n + j].v, MPFR_RNDN);
          mpfr_sub(acc.v, acc.v, t.v, MPFR_RNDN);
        }
        mpfr_div(x[j].v, acc.v, Rref[(size_t)j * n + j].v, MPFR_RNDN);
      }
      for (int j = i; j < n; ++j) {
        double v = to_double(x[j]);
        if (j == i) { mpfr_sub_ui(t.v, x[j].v, 1, MPFR_RNDN); v = to_double(t); }
        lm = std::max(lm, std::fabs(v));
      }
    }
#pragma omp critical
    { gmax = std::max(gmax, lm); }
  }
  return gmax > 0 ? std::log2(gmax) : -999.0;
}

// ---- the check of the solver, on the matrix as it was before the routine overwrote it -------------------
struct Checked {
  double number = -1, cond = -1;   // negative: not computed
  bool accepted = false;
};
// (draw: which vectors: the number of the factorisation in the life of a stage of the solver)
static Checked check_factor(const std::vector<dd>& A, const long m, const int n, const double rho, const std::vector<dd>& L, const std::uint64_t draw = 0) {
  Checked c;
  std::vector<dd> t(m);
  c.number = qr_check::residual(L.data(), n, draw, [&](const std::vector<dd>& u, std::vector<dd>& out) {
    qr_check::rows_times(A.data(), m, n, u, t);
    qr_check::rows_transposed_times(A.data(), m, n, t, out);
    if (rho > 0) {
      const dd rr(rho);
      for (int k = 0; k < n; ++k) out[k] += rr * u[k];
    }
  }, &c.cond);
  c.accepted = qr_check::accepted(c.number, c.cond);
  return c;
}
static double log2_or(const double x, const double none) { return x > 0 && std::isfinite(x) ? std::log2(x) : x == 0 ? -999.0 : none; }

// Eight directions (e_i - s e_j) / sqrt 2 of a factor of n unknowns: the one that two fixed vectors of signs
// cannot see (qr_check::unseen_pair; n >= 3), then seven others.
struct Pair { int i, j; double s; };
static std::vector<Pair> pairs_of(const int n) {
  std::vector<Pair> p;
  Pair u;
  if (qr_check::unseen_pair(n, u.i, u.j, u.s)) p.push_back(u);
  const Pair more[] = {{0, n - 1, 1.0}, {0, 1, -1.0}, {n / 2, n / 2 + 1, 1.0}, {n / 4, 3 * n / 4, -1.0}, {1, n - 2, 1.0}, {n - 2, n - 1, -1.0}, {n / 3, n / 3 + 1, 1.0}};
  for (const Pair& q : more)
    if (q.i >= 0 && q.i < q.j && q.j < n) p.push_back(q);
  return p;
}

// ---- one matrix through the routine, the loop, the reference and the check ---------------------------------
struct Outcome {
  bool got = false;            // the routine returned a factor
  bool same = true;            // ... the same answer and the same bits on every number of threads
  bool shape = false;          // the factor is finite, with a positive diagonal and zeros above it
  bool ref = false;            // the matrix has a factor (the reference exists)
  double e_fast = 999, e_loop = 999;   // log2 of the errors; 999: there is none to give
  bool loop_got = false;
  Checked fast, loop;
  bool check_same = true;      // the number of the check and its estimate have the same bits on 1 thread and on all
  bool spoilt_refused = true;  // (only where asked) the check refuses the factor of the loop spoilt by 16 times its rule
  long pair_trials = 0, pair_accepted = 0;   // (only where asked) ... and made wrong at order one along a direction with two entries
  std::uint64_t hash = 0;
  bool taken() const { return got && fast.accepted; }   // the solver would use the factor of the routine
};
static Outcome examine(const std::vector<dd>& A, const long m, const int n, const double rho, const int hw, const bool spoil) {
  Outcome o;
  std::vector<dd> L;
  const int tries[] = {hw, 1, 2, 3, 4};
  std::uint64_t h0 = 0;
  for (int q = 0; q < 5; ++q) {
    if (q > 0 && tries[q] > hw) continue;
    omp_set_num_threads(tries[q]);
    std::vector<dd> B(A), L2((size_t)n * n, dd(std::numeric_limits<double>::quiet_NaN()));
    const bool got = qr_precond::qr(B.data(), m, n, rho, L2.data());
    const std::uint64_t h = got ? hash_lower(L2, n) : 0;
    if (q == 0) { o.got = got; h0 = h; L.swap(L2); }
    else if (got != o.got || h != h0) o.same = false;
  }
  omp_set_num_threads(hw);
  std::vector<Mp> Rref;
  o.ref = reference(A, m, n, rho, Rref);
  if (o.got) {
    o.shape = shape_ok(L, n);
    if (o.shape && o.ref) o.e_fast = error_log2(L, n, Rref);
    o.fast = check_factor(A, m, n, rho, L);
    omp_set_num_threads(1);
    const Checked one = check_factor(A, m, n, rho, L);
    omp_set_num_threads(hw);
    if (bits_of(one.number) != bits_of(o.fast.number) || bits_of(one.cond) != bits_of(o.fast.cond)) o.check_same = false;
  }
  std::vector<dd> B(A), Ll((size_t)n * n, dd(std::numeric_limits<double>::quiet_NaN()));
  bool finite_in = true;
  for (const dd& x : A)
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo)) finite_in = false;
  o.loop_got = finite_in && rho >= 0 && loop_qr(B.data(), m, n, rho, Ll.data());
  if (o.loop_got) {
    if (o.ref && shape_ok(Ll, n)) o.e_loop = error_log2(Ll, n, Rref);
    o.loop = check_factor(A, m, n, rho, Ll);
    if (spoil && o.loop.accepted) {
      const double t = qr_check::threshold(o.loop.cond);
      const int i = n / 2, j = n / 3;
      std::vector<dd> S1(Ll), S2(Ll);
      const dd f = dd(1.0) + dd(16.0 * t);   // (in double-double: 16 t can be below the last bit of a double at 1)
      for (int k = 0; k <= i; ++k) S1[(size_t)i * n + k] *= f;
      if (check_factor(A, m, n, rho, S1).accepted) o.spoilt_refused = false;
      if (j < i) {
        S2[(size_t)i * n + j] += dd(16.0 * t) * Ll[(size_t)i * n + i];
        if (check_factor(A, m, n, rho, S2).accepted) o.spoilt_refused = false;
      }
      for (const Pair& q : pairs_of(n)) {
        std::vector<dd> S3(Ll);
        qr_check::spoil_along_pair(S3.data(), n, q.i, q.j, q.s);
        for (std::uint64_t draw = 0; draw < 8; ++draw) {
          ++o.pair_trials;
          if (check_factor(A, m, n, rho, S3, draw).accepted) ++o.pair_accepted;
        }
      }
    }
  }
  std::uint64_t h = 1469598103934665603ull;
  h = mix(h, o.got ? 1 : 0);
  if (o.got) h = mix(h, h0);
  o.hash = h;
  return o;
}

// What is said of a matrix of the second kind, and whether the solver is safe on it.  Not safe: a factor that the
// check accepts has an error of more than 8 times the largest number that the rule accepts for it, or is accepted
// where the matrix has no factor, or is not a factor in shape.  (Whether the solver asks the routine for a matrix
// of this shape or leaves it to the loop: the check is tested on all of them.)
static const double SAFE_BITS = 3.0;
// ... and, for a matrix that the solver asks the routine for: a factor that is taken is more than 64 times less
// accurate than the loop's, and above 2^-88.
static const double WORSE_BITS = 6.0;
static bool as_good_as_the_loop(const Outcome& o) { return o.shape && o.ref && o.e_fast <= std::max(o.e_loop + 2.0, -88.0); }
// log2 of the error of the routine's factor over that of the loop's; -999 where there is nothing to compare
// (no reference, no factor of the loop) or the routine's factor is at 2^-88 or better
static double against_the_loop(const Outcome& o) { return o.shape && o.ref && o.e_fast < 900 && o.e_loop < 900 && o.e_fast > -88.0 ? o.e_fast - o.e_loop : -999.0; }
static bool safe(const Outcome& o, const bool asked, std::string& what) {
  char b[240];
  if (!o.same) { what = "the answer depends on the number of threads"; return false; }
  if (!o.check_same) { what = "the number of the check depends on the number of threads"; return false; }
  if (!o.got) {
    what = o.loop_got && o.ref ? "no factor from the routine where the loop gives one: the loop computes it" : "no factor from the routine, and none from the loop";
    return true;
  }
  if (!o.fast.accepted) {
    if (!o.ref || !o.shape) snprintf(b, sizeof b, "the routine returns a factor of a matrix that has none, or not one in shape: the check refuses it");
    else if (as_good_as_the_loop(o)) snprintf(b, sizeof b, "the check refuses a factor that is as good as the loop's (error 2^%.1f): the loop computes it again", o.e_fast);
    else snprintf(b, sizeof b, "the routine returns a factor with an error of 2^%.1f (the loop: 2^%.1f): the check refuses it", o.e_fast, std::min(o.e_loop, 999.0));
    what = b;
    return true;
  }
  if (!o.ref || !o.shape) { what = "ACCEPTED a factor of a matrix that has none, or one that is not a factor in shape"; return false; }
  const double allowed = log2_or(qr_check::threshold(o.fast.cond), 999);
  if (o.e_fast > allowed + SAFE_BITS) {
    snprintf(b, sizeof b, "ACCEPTED a factor with an error of 2^%.1f where the rule allows 2^%.1f (the loop: 2^%.1f)", o.e_fast, allowed, std::min(o.e_loop, 999.0));
    what = b;
    return false;
  }
  if (asked && against_the_loop(o) > WORSE_BITS) {
    snprintf(b, sizeof b, "TAKEN by the solver: a factor with an error of 2^%.1f, more than 64 times that of the loop (2^%.1f)", o.e_fast, std::min(o.e_loop, 999.0));
    what = b;
    return false;
  }
  snprintf(b, sizeof b, "the check accepts the factor of the routine (error 2^%.1f, the loop: 2^%.1f)%s", o.e_fast, std::min(o.e_loop, 999.0),
           asked ? ": the solver takes it" : "; the solver does not ask the routine for these rows");
  what = b;
  return true;
}

// the fewest matrices of the first kind for which the routine must give a factor, in a full run and with --quick
static const int ANSWERED_MIN = 12, ANSWERED_MIN_QUICK = 9;

struct Case {
  std::string name;
  long m;
  int n;
  double rho;
  bool taken;      // the first kind: a factor of the routine must be good and must be taken; without one the loop's is tested
  bool medium;     // left out with --quick
  std::function<std::vector<dd>()> make;
};

static std::vector<Case> make_cases() {
  std::vector<Case> c;
  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  auto taken = [&](const char* name, long m, int n, double rho, bool medium, std::function<std::vector<dd>()> f) { c.push_back({name, m, n, rho, true, medium, f}); };
  auto hostile = [&](const char* name, long m, int n, double rho, std::function<std::vector<dd>()> f) { c.push_back({name, m, n, rho, false, false, f}); };
  // ---- the kind the solver sends ----
  taken("rows 2^+-10, columns leaning to 2^-6, 60 x 12", 60, 12, 0, false, [] { return graded(60, 12, 10, 6, 11); });
  taken("rows 2^+-20, columns leaning to 2^-20, 300 x 40", 300, 40, 0, false, [] { return graded(300, 40, 20, 20, 12); });
  taken("rows 2^+-20, columns leaning to 2^-34, 500 x 64", 500, 64, 0, false, [] { return graded(500, 64, 20, 34, 13); });
  taken("rows 2^+-5, columns leaning to 2^-48, 1000 x 97", 1000, 97, 0, false, [] { return graded(1000, 97, 5, 48, 14); });
  taken("rows 2^+-30, columns leaning to 2^-7, 700 x 263", 700, 263, 0, false, [] { return graded(700, 263, 30, 7, 15); });
  taken("rows of one size, columns leaning to 2^-25, 400 x 33", 400, 33, 0, false, [] { return graded(400, 33, 0, 25, 16); });
  taken("rows 2^+-20, columns leaning to 2^-18, 1000 x 97, rho 1e-6", 1000, 97, 1e-6, false, [] { return graded(1000, 97, 20, 18, 17); });
  taken("rows 2^+-20, columns leaning to 2^-20, 300 x 40, rho 1", 300, 40, 1.0, false, [] { return graded(300, 40, 20, 20, 12); });
  taken("the whole matrix times 2^-480, 700 x 70", 700, 70, 0, false, [] { std::vector<dd> A = graded(700, 70, 5, 20, 18); scale_all(A, -480); return A; });
  taken("the whole matrix times 2^+480, 700 x 70", 700, 70, 0, false, [] { std::vector<dd> A = graded(700, 70, 5, 20, 18); scale_all(A, 480); return A; });
  taken("every third row zero in the first 70 columns, 600 x 100", 600, 100, 0, false, [] {
    std::vector<dd> A = graded(600, 100, 4, 12, 19);
    for (long i = 0; i < 600; i += 3)
      for (int k = 0; k < 70; ++k) A[(size_t)k * 600 + i] = dd(0.0);
    for (int k = 0; k < 100; ++k) A[(size_t)k * 600 + 301] = dd(0.0);
    return A;
  });
  taken("rows 2^+-20, columns leaning to 2^-37, 2500 x 259", 2500, 259, 0, true, [] { return graded(2500, 259, 20, 37, 20); });
  taken("rows 2^+-15, columns leaning to 2^-23, 4099 x 131", 4099, 131, 0, true, [] { return graded(4099, 131, 15, 23, 21); });
  taken("rows 2^+-10, columns leaning to 2^-42, 3000 x 180", 3000, 180, 0, true, [] { return graded(3000, 180, 10, 42, 22); });
  // (the smallest that the solver asks the routine for: 32 unknowns, 4 rows for each)
  taken("rows 2^+-10, columns leaning to 2^-12, 128 x 32", 128, 32, 0, false, [] { return graded(128, 32, 10, 12, 23); });
  taken("rows 2^+-12, columns leaning to 2^-16, 1000 x 250", 1000, 250, 0, false, [] { return graded(1000, 250, 12, 16, 24); });
  // ---- the same kind with columns that lean less: the routine gives a factor for each of these ----
  taken("rows 2^+-10, columns leaning to 2^-3, 128 x 32", 128, 32, 0, false, [] { return graded(128, 32, 10, 3, 51); });
  taken("rows of one size, columns leaning to 2^-8, 400 x 33", 400, 33, 0, false, [] { return graded(400, 33, 0, 8, 52); });
  taken("rows 2^+-20, columns leaning to 2^-4, 300 x 40", 300, 40, 0, false, [] { return graded(300, 40, 20, 4, 53); });
  taken("rows 2^+-20, columns leaning to 2^-6, 1200 x 64", 1200, 64, 0, false, [] { return graded(1200, 64, 20, 6, 54); });
  taken("rows 2^+-20, columns leaning to 2^-12, 1200 x 64", 1200, 64, 0, false, [] { return graded(1200, 64, 20, 12, 54); });
  taken("rows 2^+-10, columns leaning to 2^-8, 2000 x 97", 2000, 97, 0, false, [] { return graded(2000, 97, 10, 8, 55); });
  taken("rows 2^+-10, columns leaning to 2^-8, 2000 x 97, rho 1e-6", 2000, 97, 1e-6, false, [] { return graded(2000, 97, 10, 8, 55); });
  taken("rows 2^+-10, columns leaning to 2^-8, 2000 x 97, rho 1", 2000, 97, 1.0, false, [] { return graded(2000, 97, 10, 8, 55); });
  taken("rows 2^+-12, columns leaning to 2^-4, 1000 x 250", 1000, 250, 0, false, [] { return graded(1000, 250, 12, 4, 56); });
  taken("columns leaning to 2^-6, the whole matrix times 2^-480, 700 x 70", 700, 70, 0, false, [] { std::vector<dd> A = graded(700, 70, 5, 6, 60); scale_all(A, -480); return A; });
  taken("columns leaning to 2^-6, the whole matrix times 2^+480, 700 x 70", 700, 70, 0, false, [] { std::vector<dd> A = graded(700, 70, 5, 6, 60); scale_all(A, 480); return A; });
  taken("rows 2^+-10, columns leaning to 2^-10, 3000 x 180", 3000, 180, 0, true, [] { return graded(3000, 180, 10, 10, 57); });
  taken("rows 2^+-20, columns leaning to 2^-5, 2500 x 259", 2500, 259, 0, true, [] { return graded(2500, 259, 20, 5, 58); });
  taken("rows 2^+-30, columns leaning to 2^-9, 4099 x 131", 4099, 131, 0, true, [] { return graded(4099, 131, 30, 9, 59); });
  // ---- where the routine fails, or may ----
  hostile("few rows and a tiny rho: 5 x 50, rows 2^20, rho 1e-24", 5, 50, 1e-24, [] { std::vector<dd> A = graded(5, 50, 0, 0, 31); scale_all(A, 20); return A; });
  hostile("few rows and a tiny rho: 9 x 40, rows 2^+-20, rho 1e-28", 9, 40, 1e-28, [] { return graded(9, 40, 20, 0, 32); });
  hostile("few rows and rho of their size: 3 x 5, rho 1", 3, 5, 1.0, [] { return graded(3, 5, 1, 0, 33); });
  hostile("one row 2^62 above the rest, 1000 x 40", 1000, 40, 0, [] { std::vector<dd> A = graded(1000, 40, 0, 4, 34); scale_row(A, 1000, 40, 500, 62); return A; });
  hostile("ten rows 2^70 above the rest, 1000 x 40", 1000, 40, 0, [] {
    std::vector<dd> A = graded(1000, 40, 0, 4, 35);
    for (long i = 0; i < 10; ++i) scale_row(A, 1000, 40, 37 + 91 * i, 70);
    return A;
  });
  hostile("square, 1 x 1", 1, 1, 0, [] { return graded(1, 1, 0, 0, 36); });
  hostile("square, 7 x 7", 7, 7, 0, [] { return graded(7, 7, 2, 0, 37); });
  hostile("square, 33 x 33, columns leaning to 2^-5", 33, 33, 0, [] { return graded(33, 33, 2, 5, 38); });
  hostile("nearly square, 65 x 64, columns leaning to 2^-14", 65, 64, 0, [] { return graded(65, 64, 2, 14, 39); });
  hostile("square, 200 x 200, columns leaning to 2^-3", 200, 200, 0, [] { return graded(200, 200, 3, 3, 40); });
  hostile("a zero column, 300 x 40", 300, 40, 0, [] { std::vector<dd> A = graded(300, 40, 5, 5, 41); for (long i = 0; i < 300; ++i) A[(size_t)17 * 300 + i] = dd(0.0); return A; });
  hostile("two equal columns, 300 x 40", 300, 40, 0, [] { std::vector<dd> A = graded(300, 40, 5, 5, 42); for (long i = 0; i < 300; ++i) A[(size_t)31 * 300 + i] = A[(size_t)9 * 300 + i]; return A; });
  hostile("a column that is 4 times another, 300 x 40", 300, 40, 0, [] {
    std::vector<dd> A = graded(300, 40, 5, 5, 43);
    for (long i = 0; i < 300; ++i) { const dd x = A[(size_t)9 * 300 + i]; A[(size_t)39 * 300 + i] = dd(x.hi * 4.0, x.lo * 4.0); }
    return A;
  });
  hostile("columns leaning to 2^-70, 300 x 40", 300, 40, 0, [] { return graded(300, 40, 5, 70, 44); });
  hostile("a NaN in the last row, 300 x 40", 300, 40, 0, [nan] { std::vector<dd> A = graded(300, 40, 5, 5, 45); A[(size_t)25 * 300 + 299] = dd(nan); return A; });
  hostile("a NaN in a trailing part, 300 x 40", 300, 40, 0, [nan] { std::vector<dd> A = graded(300, 40, 5, 5, 45); A[(size_t)3 * 300 + 17].lo = nan; return A; });
  hostile("an infinity, 300 x 40", 300, 40, 0, [inf] { std::vector<dd> A = graded(300, 40, 5, 5, 45); A[(size_t)39 * 300 + 123] = dd(-inf); return A; });
  hostile("fewer rows than columns, rho 0: 5 x 9", 5, 9, 0, [] { return graded(5, 9, 3, 0, 46); });
  hostile("a column of size 2^-700, 500 x 40", 500, 40, 0, [] {
    std::vector<dd> A = graded(500, 40, 5, 5, 47);
    for (long i = 0; i < 500; ++i) { dd& x = A[(size_t)7 * 500 + i]; x = dd(std::ldexp(x.hi, -700), std::ldexp(x.lo, -700)); }
    return A;
  });
  return c;
}

// A family of small matrices of the second kind: which is drawn by `draw` (it fills A, m, n, rho).  Counts what
// happened, apart for the matrices that the solver asks the routine for and for the others, and gives one hash of all.
struct Part {
  long n = 0, taken = 0, taken_worse = 0, refused_wrong = 0, refused_good = 0, none = 0;
  // log2 of the largest error of a factor that the check accepted, and of one that it refused; of the largest ratio
  // of the error of an accepted factor to that of the loop's (-999: none)
  double worst_taken = -999, worst_refused = -999, worst_ratio = -999;
  void add(const Part& p) {
    n += p.n; taken += p.taken; taken_worse += p.taken_worse; refused_wrong += p.refused_wrong; refused_good += p.refused_good; none += p.none;
    worst_taken = std::max(worst_taken, p.worst_taken); worst_refused = std::max(worst_refused, p.worst_refused); worst_ratio = std::max(worst_ratio, p.worst_ratio);
  }
  std::string text() const {
    char b[400], w[3][64];
    if (worst_taken > -900) snprintf(w[0], sizeof w[0], " (largest error 2^%.1f)", worst_taken); else w[0][0] = 0;
    if (worst_ratio > -900) snprintf(w[1], sizeof w[1], ", the worst 2^%.1f times", worst_ratio); else w[1][0] = 0;
    if (worst_refused > -900 && worst_refused < 900) snprintf(w[2], sizeof w[2], " (largest error 2^%.1f)", worst_refused); else w[2][0] = 0;
    snprintf(b, sizeof b, "accepted by the check %ld%s, %ld of them more than 4 times less accurate than the loop's%s; refused %ld that were worse than the loop's%s and %ld "
             "that were as good; no factor from the routine %ld", taken, w[0], taken_worse, taken_worse > 0 || worst_ratio > 2.0 ? w[1] : "", refused_wrong, w[2], refused_good, none);
    return b;
  }
};
struct Tally {
  long unsafe = 0;
  Part asked, other;
  std::uint64_t hash = 1469598103934665603ull;
  std::string first;
};
static Tally family(const long trials, const unsigned seed, const int hw, const bool verbose, const std::function<void(Rng&, std::vector<dd>&, long&, int&, double&)>& draw) {
  Tally t;
  Rng r(seed);
  for (long q = 0; q < trials; ++q) {
    std::vector<dd> A;
    long m = 0;
    int n = 0;
    double rho = 0;
    draw(r, A, m, n, rho);
    const Outcome o = examine(A, m, n, rho, hw, false);
    const bool asked = qr_check::asked(m, n);
    std::string what;
    const bool ok = safe(o, asked, what);
    Part& part = asked ? t.asked : t.other;
    ++part.n;
    if (!ok) { ++t.unsafe; if (t.first.empty()) t.first = "matrix " + std::to_string(q) + " (" + std::to_string(m) + " x " + std::to_string(n) + "): " + what; }
    if (!o.got) ++part.none;
    else if (o.fast.accepted) {
      ++part.taken;
      if (!as_good_as_the_loop(o)) ++part.taken_worse;
      part.worst_taken = std::max(part.worst_taken, o.e_fast);
      part.worst_ratio = std::max(part.worst_ratio, against_the_loop(o));
    } else if (as_good_as_the_loop(o)) ++part.refused_good;
    else { ++part.refused_wrong; part.worst_refused = std::max(part.worst_refused, o.e_fast); }
    t.hash = mix(t.hash, o.hash);
    if (verbose)
      printf("      %3ld: %ld x %d, rho %.0e: %s; check %s of %s allowed, condition %s; hash %016llx\n", q, m, n, rho, what.c_str(),
             o.got ? ("2^" + std::to_string(log2_or(o.fast.number, 999))).c_str() : "-", o.got ? ("2^" + std::to_string(log2_or(qr_check::threshold(o.fast.cond), 999))).c_str() : "-",
             o.got ? ("2^" + std::to_string(log2_or(o.fast.cond, 0))).c_str() : "-", (unsigned long long)o.hash);
  }
  return t;
}

// What the check sees of an error along one direction with two entries, as a function of its size.  The factor of
// the loop of the matrix is spoilt so that the largest entry of its error, in the measure of the check (L^-1 S L^-T
// - I), is 2^b times the largest number that the rule accepts for that factor (b < 0: an error of order one, a
// quarter), along each of the directions of pairs_of() and with the vectors of the first 64 factorisations of a
// stage; counted: how often the check accepts.  (One thread: the bits of the check do not depend on it.)
static const int NSEEN = 9;
static const double SEEN_BITS[NSEEN] = {0, 1, 2, 3, 4, 5, 8, 12, -1};
struct Seen { long trials = 0, accepted = 0; };
static void seen_along_pairs(const std::vector<dd>& A, const long m, const int n, const double rho, Seen* seen) {
  std::vector<dd> B(A), Ll((size_t)n * n);
  if (!loop_qr(B.data(), m, n, rho, Ll.data())) return;
  omp_set_num_threads(1);
  const double thr = qr_check::threshold(check_factor(A, m, n, rho, Ll).cond);
  for (int q = 0; q < NSEEN; ++q) {
    const double f = SEEN_BITS[q] < 0 ? 0.25 : std::ldexp(thr, (int)SEEN_BITS[q]);   // the largest entry of the error
    const double eps = 2.0 * f / (1.0 - 2.0 * f);
    for (const Pair& pr : pairs_of(n)) {
      std::vector<dd> S(Ll);
      qr_check::spoil_along_pair(S.data(), n, pr.i, pr.j, pr.s, eps);
      for (std::uint64_t draw = 0; draw < 64; ++draw) {
        ++seen[q].trials;
        if (check_factor(A, m, n, rho, S, draw).accepted) ++seen[q].accepted;
      }
    }
  }
}

int main(int argc, char** argv) {
  bool quick = false, verbose = false;
  const char* hash_path = nullptr;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--quick")) quick = true;
    else if (!strcmp(argv[i], "--verbose")) verbose = true;   // one line for every matrix of a family
    else if (!strcmp(argv[i], "--hashes") && i + 1 < argc) hash_path = argv[++i];
    else { fprintf(stderr, "usage: %s [--quick] [--verbose] [--hashes FILE]\n", argv[0]); return 2; }
  }
  FILE* hf = hash_path ? fopen(hash_path, "w") : nullptr;
  if (hash_path && !hf) { perror(hash_path); return 2; }
  auto put_hash = [&](const std::uint64_t h, const std::string& name) {
    if (hf) fprintf(hf, "%016llx  %s\n", (unsigned long long)h, name.c_str());
  };
  const int hw = std::max(1, omp_get_max_threads());   // the threads OpenMP gives here (OMP_NUM_THREADS)
  printf("threads %d; the solver asks the routine from %d unknowns and %ld rows for each; the rule of the check: a factor is accepted when its number is at most 2^%.0f times\n"
         "the condition estimate (or 2^%.0f), and at most 2^%.0f\n", hw, qr_check::MIN_N, qr_check::MIN_ROWS, std::log2(qr_check::TOL_REL), std::log2(qr_check::TOL_FLOOR),
         std::log2(qr_check::TOL));
  int nfail = 0, nrun = 0;
  {
    // The vectors of the check (qr_check::entry): every entry a size in [1/2, 1) with either sign, and other
    // vectors for every factorisation.  Over the two vectors of the first 4 factorisations, 10,000 entries each.
    long total = 0, outside = 0, plus = 0, same = 0;
    double mean = 0;
    for (std::uint64_t draw = 0; draw < 4; ++draw)
      for (int v = 0; v < qr_check::K; ++v)
        for (int k = 0; k < 10000; ++k) {
          const double e = qr_check::entry(draw, v, k), a = std::fabs(e);
          ++total;
          if (!(a >= 0.5 && a < 1.0)) ++outside;
          if (e > 0) ++plus;
          mean += a;
          if (e == qr_check::entry(draw + 1, v, k) || e == qr_check::entry(draw, v + 1, k)) ++same;
        }
    mean /= (double)total;
    const bool ok = outside == 0 && same == 0 && std::fabs((double)plus / (double)total - 0.5) < 0.02 && std::fabs(mean - 0.75) < 0.01;
    printf("the vectors of the check: %ld entries of the first 4 factorisations: %ld with a size outside [1/2, 1); %.1f %% positive; mean size %.4f; equal to the entry of the\n"
           "next factorisation or of the other vector at the same place: %ld  %s\n", total, outside, 100.0 * (double)plus / (double)total, mean, same, ok ? "ok" : "FAIL");
    if (!ok) ++nfail;
  }
  double worst_fast = -999, worst_loop = -999, worst_ratio_fast = -999, worst_ratio_loop = -999, worst_against_loop = -999;
  long pair_trials = 0, pair_accepted = 0;
  int answered = 0, declined = 0;   // matrices of the first kind: a factor from the routine; "not here" (the loop computes it)
  Seen seen[NSEEN];
  int nseen = 0;
  for (const Case& c : make_cases()) {
    if (quick && c.medium) continue;
    const std::vector<dd> A = c.make();
    const Outcome o = examine(A, c.m, c.n, c.rho, hw, c.taken);
    const bool asked = qr_check::asked(c.m, c.n);
    bool ok = true;
    std::string what;
    if (c.taken) {
      // in units of 2^-106 times the condition estimate: where the number of the check stands (the rule allows 2^12)
      const double rf = o.got ? log2_or(o.fast.number, 999) + 106.0 - log2_or(o.fast.cond, 0) : 999, rl = o.loop_got ? log2_or(o.loop.number, 999) + 106.0 - log2_or(o.loop.cond, 0) : 999;
      if (!o.same) { ok = false; what = "the answer of the routine depends on the number of threads"; }
      else if (!o.ref || !o.loop_got) { ok = false; what = "no reference factor, or none from the loop"; }
      else if (!o.loop.accepted) { ok = false; what = "the check refuses the factor of the loop"; }
      else if (!o.spoilt_refused) { ok = false; what = "the check accepts the factor of the loop spoilt by 16 times what its rule allows"; }
      else if (o.pair_accepted > 0) { ok = false; what = "the check accepts the factor of the loop made wrong at order one along a direction with two entries"; }
      else if (!o.got) what = "the routine declines: the loop computes the factor";   // (not a failure: counted, see ANSWERED_MIN)
      else if (!o.shape) { ok = false; what = "the factor is not finite, or its diagonal is not positive, or there is something above the diagonal"; }
      else if (o.e_fast > std::max(o.e_loop + 4.0, -88.0)) { ok = false; what = "the error of the routine is more than 16 times that of the loop, and above 2^-88"; }
      else if (!o.fast.accepted) { ok = false; what = "the check refuses the factor of the routine"; }
      else if (!o.check_same) { ok = false; what = "the number of the check depends on the number of threads"; }
      if (o.got) ++answered; else ++declined;
      worst_fast = std::max(worst_fast, o.e_fast < 900 ? o.e_fast : -999.0);
      if (o.e_fast < 900 && o.e_loop < 900 && o.e_fast > -88.0) worst_against_loop = std::max(worst_against_loop, o.e_fast - o.e_loop);
      worst_loop = std::max(worst_loop, o.e_loop < 900 ? o.e_loop : -999.0);
      if (rf < 900) worst_ratio_fast = std::max(worst_ratio_fast, rf);
      if (rl < 900) worst_ratio_loop = std::max(worst_ratio_loop, rl);
      pair_trials += o.pair_trials; pair_accepted += o.pair_accepted;
      if (o.got)
        printf("%-66s error 2^%-6.1f (loop 2^%-6.1f)  check 2^%-6.1f of 2^%-6.1f allowed (loop 2^%-6.1f), condition 2^%-5.1f  %s  hash %016llx  %s%s\n", c.name.c_str(),
               std::min(o.e_fast, 999.0), std::min(o.e_loop, 999.0), log2_or(o.fast.number, 999), log2_or(qr_check::threshold(o.fast.cond), 999),
               log2_or(o.loop.number, 999), log2_or(o.fast.cond, 0), asked ? "asked    " : "not asked", (unsigned long long)o.hash, ok ? "ok" : "FAIL: ", ok ? "" : what.c_str());
      else
        printf("%-66s no factor from the routine  (loop: error 2^%-6.1f, check 2^%-6.1f of 2^%-6.1f allowed, condition 2^%-5.1f)  %s  hash %016llx  %s%s\n", c.name.c_str(),
               std::min(o.e_loop, 999.0), log2_or(o.loop.number, 999), o.loop_got ? log2_or(qr_check::threshold(o.loop.cond), 999) : 999.0, log2_or(o.loop.cond, 0),
               asked ? "asked    " : "not asked", (unsigned long long)o.hash, ok ? "ok: " : "FAIL: ", what.c_str());
      if (ok && nseen < 3 && c.n <= 64) { seen_along_pairs(A, c.m, c.n, c.rho, seen); omp_set_num_threads(hw); ++nseen; }
    } else {
      ok = safe(o, asked, what);
      printf("%-66s %s  hash %016llx  %s\n", c.name.c_str(), what.c_str(), (unsigned long long)o.hash, ok ? "ok" : "FAIL");
    }
    fflush(stdout);
    put_hash(o.hash, c.name);
    ++nrun;
    if (!ok) ++nfail;
  }
  {
    // the routine must have answered enough of the matrices of the first kind for the lines above to be a test of it
    const int least = quick ? ANSWERED_MIN_QUICK : ANSWERED_MIN;
    const bool enough = answered >= least;
    printf("the matrices of the first kind: the routine gave a factor for %d and declined %d (the loop computes those); at least %d must be answered  %s\n", answered, declined,
           least, enough ? "ok" : "FAIL: the routine declines too many of them");
    ++nrun;
    if (!enough) ++nfail;
  }
  printf("the matrices of the first kind (\"asked\": the solver asks the routine for rows of this shape): largest error of the routine 2^%.1f, of the loop 2^%.1f; the routine\n"
         "against the loop on one matrix: at most 2^%.1f times its error; the number of the check, in units of 2^-106 times the condition estimate: at most 2^%.1f for the\n"
         "routine and 2^%.1f for the loop (the rule allows 2^12).  The factor of the loop made wrong at order one along a direction with two entries, among them the one that\n"
         "the first version of the check could not see: accepted in %ld of %ld trials.  %d of all %d cases failed\n", worst_fast, worst_loop, worst_against_loop, worst_ratio_fast,
         worst_ratio_loop, pair_accepted, pair_trials, nfail, nrun);
  // ---- an error along one direction, by its size: how often it passes -------------------------------------------
  {
    printf("an error along one direction with two entries, on the factor of the loop of the first %d matrices with at most 64 unknowns, by its size in units of the largest\n"
           "number that the rule accepts; accepted, of the trials (8 directions, the vectors of 64 factorisations), and the bound of src/qr_check.hpp, 2^(4 - 2 b):\n   ", nseen);
    bool curve_ok = true;
    for (int q = 0; q < NSEEN; ++q) {
      const double b = SEEN_BITS[q];
      const double bound = b < 0 ? 0.0 : std::min(1.0, std::ldexp(1.0, 4 - 2 * (int)b));
      // (the test: within the bound where the bound allows 20 trials or more to pass; none from 2^12 on)
      const bool within = (b < 0 || b >= 12) ? seen[q].accepted == 0 : (bound * (double)seen[q].trials < 20.0 || (double)seen[q].accepted <= bound * (double)seen[q].trials);
      if (!within) curve_ok = false;
      char label[32];
      if (b < 0) snprintf(label, sizeof label, "order one"); else snprintf(label, sizeof label, "2^%.0f", b);
      printf(" %s: %ld of %ld%s%s", label, seen[q].accepted, seen[q].trials, b < 0 ? "" : (" (bound " + std::to_string((long)std::floor(bound * (double)seen[q].trials)) + ")").c_str(),
             q + 1 < NSEEN ? ";" : "");
    }
    printf("  %s\n", curve_ok ? "ok" : "FAIL: more pass than the bound allows");
    ++nrun;
    if (!curve_ok) ++nfail;
  }
  // ---- three families of small matrices of the second kind ----
  struct Fam { const char* name; long trials; unsigned seed; std::function<void(Rng&, std::vector<dd>&, long&, int&, double&)> draw; };
  const long nt = quick ? 60 : 300;
  const Fam fams[] = {
      {"few rows and a tiny rho (1 to 10 rows, 20 to 60 columns, rho 1e-22 to 1e-30)", nt, 2001u,
       [](Rng& r, std::vector<dd>& A, long& m, int& n, double& rho) {
         static const double rhos[] = {1e-22, 1e-23, 1e-24, 1e-25, 1e-26, 1e-27, 1e-28, 1e-29, 1e-30};
         m = r.whole(1, 10);
         n = r.whole(20, 60);
         rho = rhos[r.whole(0, 8)];
         const int spread = r.whole(0, 20);
         const int up = r.whole(0, 30);
         const unsigned seed = (unsigned)r.whole(1, 1 << 30);
         A = graded(m, n, spread, 0, seed);
         scale_all(A, up);
       }},
      {"square and nearly square, 2 to 64 columns, columns leaning to 2^-24 at most", nt, 2002u,
       [](Rng& r, std::vector<dd>& A, long& m, int& n, double& rho) {
         n = r.whole(2, 64);
         m = n + r.whole(0, 2);
         rho = 0;
         const int spread = r.whole(0, 10);
         const int lean = r.whole(0, 24);
         const unsigned seed = (unsigned)r.whole(1, 1 << 30);
         A = graded(m, n, spread, lean, seed);
       }},
      {"tall, with 1 to 10 rows 2^55 to 2^75 above the rest (200 to 400 rows, 10 to 40 columns)", nt, 2003u,
       [](Rng& r, std::vector<dd>& A, long& m, int& n, double& rho) {
         m = r.whole(200, 400);
         n = r.whole(10, 40);
         rho = 0;
         const int lean = r.whole(0, 20);
         const int big = r.whole(1, 10);
         const int up = r.whole(55, 75);
         const unsigned seed = (unsigned)r.whole(1, 1 << 30);
         A = graded(m, n, 0, lean, seed);
         for (int q = 0; q < big; ++q) {
           const long i = r.whole(0, (int)m - 1);
           if (std::fabs(A[i].hi) < 0x1p40) scale_row(A, m, n, i, up);   // (a row is raised once)
         }
       }}};
  Part all_asked, all_other;
  for (const Fam& f : fams) {
    const Tally t = family(f.trials, f.seed, hw, verbose, f.draw);
    char name[200];
    snprintf(name, sizeof name, "family: %ld x %s", f.trials, f.name);
    printf("%s:\n", name);
    if (t.asked.n > 0) printf("    the solver asks the routine for %ld of them: %s\n", t.asked.n, t.asked.text().c_str());
    if (t.other.n > 0) printf("    %s%ld are left to the loop by the solver; the routine and the check on them all the same: %s\n", t.asked.n > 0 ? "the other " : "all ", t.other.n, t.other.text().c_str());
    printf("    NOT SAFE %ld; hash %016llx  %s%s\n", t.unsafe, (unsigned long long)t.hash, t.unsafe == 0 ? "ok" : "FAIL: ", t.unsafe == 0 ? "" : t.first.c_str());
    fflush(stdout);
    put_hash(t.hash, name);
    all_asked.add(t.asked); all_other.add(t.other);
    if (t.unsafe) ++nfail;
  }
  // (what the rule of the check does and does not do, in one place: for the README and for whoever replaces the routine)
  printf("the three families together: for the %ld matrices that the solver asks the routine for: %s.\n"
         "    For the %ld that it leaves to the loop, had it asked: %s.\n", all_asked.n, all_asked.text().c_str(), all_other.n, all_other.text().c_str());
  if (hf) fclose(hf);
  printf("%s\n", nfail == 0 ? "SELFTEST PASS" : "SELFTEST FAIL");
  return nfail == 0 ? 0 : 1;
}
