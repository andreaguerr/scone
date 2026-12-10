// The solver's side of the QR route (src/ipm.hpp, Ipm::schur(), route (b)): for which rows the fast routine is
// asked for the triangular factor, and the check of the factor that it returns.
//
// The route needs a lower-triangular L with  L L^T = S,  S = Ahat^T Ahat + rho I,  Ahat the scaled constraint
// rows.  The fast routine that computes it (src/qr_precond.hpp) is not taken at its word: for K vectors z the
// solver forms
//
//     u = L^-T z,      w = L^-1 (S u),      S u = Ahat^T (Ahat u) + rho u  from the rows themselves,
//
// and looks at the largest entry of w - z: "the number of the check".  With L L^T = S exactly, w = z.  In
// general w - z = F z with F = L^-1 S L^-T - I, a symmetric matrix.  For a factor that is off by a relative E
// (measured as E = R Rexact^-1 - I, with L = R^T), F = -(E + E^T) to first order: the
// entries of F are those of E, the diagonal twice.  Nothing of the routine enters the number: no estimate of
// its own, and not the array of rows that it was given.
//
// THE VECTORS.  Every entry of a vector has a random sign and a random size between 1/2 and 1, and the K vectors
// are drawn afresh for every factorisation: an entry is a mixing function of the number of the factorisation,
// of the vector and of the index, and of nothing else (no state: the bits of the number of the check do not
// depend on the number of threads, and every entry of every product is one sum in a fixed order).
//   Why sizes, and not signs alone.  Take a check with two fixed vectors of entries +1 and
// -1.  An error along a direction with two entries, e_i - s e_j, is invisible to a vector of signs whenever
// z_i z_j = s: to half of all such vectors and to a quarter of all pairs of them, however large the error; and
// with fixed vectors what is invisible once is invisible in every call of every run.  Such a factor can be
// built: wrong at order one, with a number at the level of rounding, accepted in
// every call (the fault 'blind' of the tests is that factor: unseen_pair() and spoil_along_pair() below).
//   With sizes that are drawn as well, no direction is invisible.  Let f be the largest entry of F, in row k
// and column l.  Entry k of F z is a number that does not depend on z_l, plus f z_l; z_l has one of two signs
// and a size that is uniform over an interval of length 1/2, so for either sign the sum lies within delta f of
// zero with probability at most 4 delta.  The number of the check is therefore below delta f with probability at
// most 4 delta for one vector and 16 delta^2 for two: a factor whose error is 2^b times the largest number
// that the rule accepts passes with probability at most 2^(4 - 2 b) per factorisation (one in 65,000 for
// b = 10, 2^-36 for b = 20; for the routine's failures, which know nothing of the mixing function, drawn
// numbers are as good as random ones).  And what passes once does not pass at the next factorisation, whose
// vectors are others.  (This is said of an error that does not depend on the vectors.  A factor that is built
// FROM the two vectors of its factorisation, wrong along a direction orthogonal to both, passes, as it would
// pass any check with a fixed number of vectors: K vectors leave n - K directions unseen in every call.)
//
// WHAT THE CHECK IS FOR.  It keeps a factor that is much worse than the Gram-Schmidt loop's out of the
// iteration, where it would cost steps, or a stage that gives up.  It is not what makes the bound right: the
// stopping test of the solver works on residuals that are measured from the rows, not through the factor, and
// the final check at high precision evaluates every constraint from the file.  (With 695 faulty factors of 45
// kinds put into real solves, 205 of them accepted by a check with two fixed vectors of signs, no run
// ended "optimal" with another bound.)
//
// The products and the two triangular solves are done in the type of the factor, so the number has a floor
// of its own: the rounding of that type times the condition number of the rows with their columns at unit
// length.  That is also the size of the error that the Gram-Schmidt loop leaves in its factor, so the number
// cannot tell a factor that is as good as the loop's from one that is better, nor from one that is a few
// times worse: the rule below refuses a factor from 2^6 to 2^11 times the loop's own number on, on the rows
// of bootstrap problems (docs/HOW_IT_WORKS.md, on the factorisation inside an iteration).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>
#include "real.hpp"

namespace qr_check {

// ---- for which rows the fast routine is asked ---------------------------------------------------------
// m rows and n unknowns: from MIN_N unknowns on, and from MIN_ROWS rows for every unknown.  Elsewhere the
// Gram-Schmidt loop computes the factor.  (The routine of
// src/qr_precond.hpp has the same two limits and declines other rows by itself; the solver does not ask it.)
//   * a routine of this kind is for tall matrices (the bootstrap problems at hand have more than ten rows per
//     unknown).  A version of the routine without this limit was found, on synthetic matrices, not to keep
//     its accuracy relative to the loop away from them: its error was more than 4 times the loop's in 6.0 % of
//     1290 square matrices (at worst 2^8.2 times), in 1.7 % of 300 with 1 to 2 rows per unknown, in 1 of 174
//     with 2 to 4, and in none of 222 with 4 or more; and with fewer rows than unknowns next to a tiny rho it
//     returned a factor that was wrong altogether and said that it was right.  The check below catches the
//     factors that are wrong, but it lets pass one that is up to 2^12 times less accurate than the loop's
//     where the loop does better than the rule assumes (seen with that version: 2^12.3, about 5,000 times, on
//     9 rows and 36 unknowns);
//   * one block of the routine is 32 columns, and inside a block its steps are those of ordinary double-double
//     arithmetic: the arithmetic that makes it more accurate than the loop acts between blocks.  A matrix of 32
//     columns is one block.  On one constructed kind of such matrices (a lower triangle with pivots spread over
//     2^20 to 2^50 on top of rows that are 2^50 to 2^100 times smaller) the routine returned, as good, factors
//     that are 8 to 17 times less accurate than the loop's, a few in 100,000, which is outside the rule that
//     the routine is held to (at most 8 times the loop's error); the same matrices with 33 and 34 columns came
//     within half a bit of that rule.  From two blocks on, 64 columns, no factor outside the rule was found, in
//     as many matrices of that kind as at 32 columns and in every other kind that was tried; and it is from
//     there on that the routine gains on the loop on a machine with many cores.  The solver therefore asks the
//     routine from 64 unknowns on, here and not in the routine, whose own lower limit stays at 32;
//   * on rows this small a factorisation is cheap either way, and at the limit of what a precision
//     ladder can solve a run that differs from the loop's in its last bits can end with another verdict (so
//     it was on 3 of 406 small files, and on 191 of 1,390 runs of small degenerate linear
//     programs at a gap of 1e-22, in both directions): where there is nothing to gain, the solver computes
//     what the Gram-Schmidt loop alone computes, bit for bit.
constexpr int MIN_N = 64;
constexpr long MIN_ROWS = 4;
inline bool asked(const long m, const int n) { return n >= MIN_N && m >= MIN_ROWS * (long)n; }
// After this many calls in a row in which the routine gave no factor that the solver took (it declined, or the check
// refused what it returned), a run of an entry of --work stops asking it and takes the Gram-Schmidt loop, as under
// --qr gs, until that run ends.  A call that ends without a factor costs a part of the loop's own time before the loop
// runs, and on some kinds of problem the routine declines every matrix of a run: without this limit such a run is
// slower with the routine than without it.  A factor that the solver takes sets the count back to zero.
constexpr int IN_VAIN_MAX = 3;

// ---- the rule ----------------------------------------------------------------------------------------
constexpr int K = 2;   // the number of vectors

// The rule for a factor in double-double.  It is accepted when the number of the check is
//   (a) at most TOL_REL times the condition estimate that the check returns, or at most TOL_FLOOR, and
//   (b) at most TOL.
// (a) is the threshold, and it is measured on the Gram-Schmidt loop, not derived.
// One number for all rows would not do: on the factorisations through QR of bootstrap
// problems the loop shows numbers from 2^-86 to 2^-44, and 2^-39 at a tighter gap, because the number grows
// with the condition of the rows along the path (estimates from 2^17 to 2^65).  In units of 2^-106 times the
// estimate it stays between 2^1.0 and 2^6.2 for the loop, and between 2^0.5 and 2^5.8 for the fast routine,
// which on the same rows is between 3.2 bits below the loop and 1.3 bits above it (207 factorisations, with
// the vectors of this file).  TOL_REL is 2^-106 times 2^12: 6 bits above the largest that the loop shows.  So
// the rule does NOT refuse every factor that is worse than the loop's: it refuses one whose number is more
// than 2^12 of that unit, which is 2^6 to 2^11 times what the loop gives on those rows, and more where the
// loop does better than that (the self-test has matrices, of a shape for which the routine is not asked,
// where the loop stands at 2^-1 of the unit).  A single number above the largest of the loop would let
// through a factor that had lost 40 of the 86 bits that the loop keeps on rows of condition 2^17, and would
// refuse every factor, the loop's own included, a little further along the path than the benchmark runs go.
// (b) is there because the estimate is taken from the factor under test.  A factor that passes (b) is right to
// 24 bits less the b bits of the paragraph on the vectors, and then its estimate is the true one to the same
// accuracy.  (A wrong factor can inflate the estimate that is taken from it, and so pass a test that rests on
// that estimate alone.)  It also keeps the fault 'row' of the tests, a row of the factor multiplied by
// 1 + 2^-20, refused at every condition.  Its price: where the loop's own number is above 2^-24, at a condition
// of 2^78 or so, every factor of the fast routine is refused and the loop computes the factor, as it does without
// that routine.
// A factor that is refused costs time, never correctness.
constexpr double TOL = 0x1p-24;
constexpr double TOL_REL = 0x1p-94;     // 2^-106 times 2^12
constexpr double TOL_FLOOR = 0x1p-88;   // (what the harness of the routine allows whatever the loop gives)
// the largest number with which a factor is accepted, given the condition estimate
inline double threshold(const double cond) {
  const double rel = TOL_REL * cond;
  return std::min(TOL, rel > TOL_FLOOR ? rel : TOL_FLOOR);   // (TOL_FLOOR for an estimate that is not a number)
}
inline bool accepted(const double number, const double cond) { return number <= threshold(cond); }   // (false for a number that is not one)
// (for the lines of SCONE_DEBUG: a number of the check, a threshold or an estimate as a power of two; "-" if it
// was not computed, which the callers mark by a negative value)
inline const char* power_of_two(const double x, char* buf, const size_t len) {
  if (x < 0) snprintf(buf, len, "-");
  else if (x == 0) snprintf(buf, len, "0");
  else if (!std::isfinite(x)) snprintf(buf, len, "not finite");
  else snprintf(buf, len, "2^%.1f", std::log2(x));
  return buf;
}

// ---- the vectors -------------------------------------------------------------------------------------
inline std::uint64_t mix64(std::uint64_t x) {   // the finaliser of splitmix64
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}
// Entry k of vector v of the factorisation number `draw`: a sign and a size in [1/2, 1), a function of the
// three arguments alone.  The size has 52 drawn bits and is exact: 1/2 plus a multiple of 2^-53.
inline double entry(const std::uint64_t draw, const int v, const int k) {
  const std::uint64_t x = mix64(mix64(draw + 0x9E3779B97F4A7C15ULL) ^ (((std::uint64_t)(v + 1) << 32) + (std::uint64_t)k));
  const double size = 0.5 + (double)((x >> 11) & ((1ULL << 52) - 1)) * 0x1p-53;
  return (x >> 63) ? size : -size;
}

// t = A v  for A of m rows and n columns, column-major: every entry of t is the sum over the columns in
// their order, whatever the number of threads (the rows are cut into pieces, a piece belongs to one thread).
template <class RF> void rows_times(const RF* A, const long m, const int n, const std::vector<RF>& v, std::vector<RF>& t) {
  const long CH = 512;
#pragma omp parallel for schedule(static)
  for (long i0 = 0; i0 < m; i0 += CH) {
    const long len = std::min(CH, m - i0);
    for (long i = i0; i < i0 + len; ++i) set_zero(t[i]);
    for (int k = 0; k < n; ++k) axpy_k(v[k], &A[(size_t)k * m + i0], &t[i0], len);
  }
}
// out = A^T t: one dot product per column.
template <class RF> void rows_transposed_times(const RF* A, const long m, const int n, const std::vector<RF>& t, std::vector<RF>& out) {
#pragma omp parallel for schedule(static)
  for (int k = 0; k < n; ++k) out[k] = dot_k(&A[(size_t)k * m], t.data(), m);
}

// The number of the check for the factor L (n x n, row-major, lower triangular).
//   draw: which vectors (the solver passes the number of the factorisation, counted over the life of a stage).
//   apply_S(u, out): out = S u, both std::vector<RF> of n entries.
//   *cond, if given: the largest of |u_k| times the length of row k of L, over the vectors.  With L = R^T that
//       is the largest entry of (R with its columns at unit length)^-1 z: an estimate, from this factor, of the
//       condition number of the rows with their columns at unit length.
// Returns infinity if an entry of w - z is not a number (a zero on the diagonal of L, an overflow).
template <class RF, class ApplyS> double residual(const RF* L, const int n, const std::uint64_t draw, ApplyS&& apply_S, double* cond = nullptr) {
  std::vector<RF> u(n), w(n);
  std::vector<double> len;
  if (cond) {
    len.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
      // (on the scale of the diagonal entry, so that the squares stay inside the range of a double)
      const double d = std::fabs(to_double(L[(size_t)i * n + i]));
      double s2 = 0;
      if (d > 0 && std::isfinite(d))
        for (int k = 0; k <= i; ++k) { const double x = to_double(L[(size_t)i * n + k]) / d; s2 += x * x; }
      len[i] = d * std::sqrt(s2);
    }
    *cond = 0;
  }
  double worst = 0;
  bool bad = false;
  for (int v = 0; v < K; ++v) {
    for (int k = 0; k < n; ++k) u[k] = RF(entry(draw, v, k));
    for (int i = n - 1; i >= 0; --i) {   // u = L^-T z
      u[i] /= L[(size_t)i * n + i];
      if (i > 0) { const RF f = -u[i]; axpy_k(f, &L[(size_t)i * n], u.data(), (long)i); }
    }
    if (cond)
      for (int k = 0; k < n; ++k) {
        const double c = std::fabs(to_double(u[k])) * len[k];
        if (c > *cond) *cond = c;
      }
    apply_S(u, w);
    for (int i = 0; i < n; ++i) {        // w = L^-1 (S u)
      if (i > 0) w[i] -= dot_k(&L[(size_t)i * n], w.data(), (long)i);
      w[i] /= L[(size_t)i * n + i];
    }
    for (int k = 0; k < n; ++k) {
      const double d = std::fabs(to_double(w[k] - RF(entry(draw, v, k))));
      if (!std::isfinite(d)) bad = true;
      else if (d > worst) worst = d;
    }
  }
  return bad ? std::numeric_limits<double>::infinity() : worst;
}

// ---- for the tests: a factor that a check with two fixed vectors of signs cannot tell from a right one ----
// The two fixed vectors of signs of such a check (entry k of vector v).
inline double fixed_sign(const int v, const int k) {
  std::uint64_t x = ((std::uint64_t)(v + 1) << 32) + (std::uint64_t)k + 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  x ^= x >> 31;
  return (x >> 63) ? 1.0 : -1.0;
}
// Two indices i < j and a sign s such that q = (e_i - s e_j) / sqrt 2 is orthogonal to both of those vectors
// (z_i z_j = s for both); looked for in the middle of the factor first.  false: there is no such pair (one or two
// unknowns; from three on there is one, checked up to 2000).
inline bool unseen_pair(const int n, int& i, int& j, double& s) {
  const auto fits = [](const int a, const int b) { return fixed_sign(0, a) * fixed_sign(0, b) == fixed_sign(1, a) * fixed_sign(1, b); };
  for (int pass = 0; pass < 2; ++pass)
    for (int a = pass == 0 ? n / 3 : 0; a < n; ++a)
      for (int b = pass == 0 ? std::max(a + 1, 2 * n / 3) : a + 1; b < n; ++b)
        if (fits(a, b)) { i = a; j = b; s = fixed_sign(0, a) * fixed_sign(0, b); return true; }
  return false;
}
// L <- L M, with M lower triangular and M^T M = I + eps q q^T, q = (e_i - s e_j) / sqrt 2, i < j, eps > 0.  If
// L L^T was S, the new L has L^-1 S L^-T - I = (M^T M)^-1 - I = -eps / (1 + eps) q q^T: an error along q alone,
// of eps / (2 (1 + eps)) in four entries of that matrix.  With eps = 1, the fault of the tests: 1/4 there, and
// 0.15 to 0.41 in three entries of the factor (R <- M^T R).  M is the identity but for the entries [i][i],
// [j][i] and [j][j]: with h = eps / 2,  M[j][j] = sqrt(1 + h),  M[j][i] = -s h / M[j][j],  M[i][i] =
// sqrt(1 + h - M[j][i]^2).
template <class RF> void spoil_along_pair(RF* L, const int n, const int i, const int j, const double s, const double eps = 1.0) {
  const RF h = RF(eps) * RF(0.5);
  const RF c = sqrt(RF(1.0) + h), b = RF(-s) * h / c, a = sqrt(RF(1.0) + h - b * b);
  for (int r = i; r < n; ++r) {
    RF* const row = &L[(size_t)r * n];
    if (r < j) { row[i] *= a; continue; }
    row[i] = row[i] * a + row[j] * b;
    row[j] *= c;
  }
}

}  // namespace qr_check
