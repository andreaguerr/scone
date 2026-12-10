// The solver's side of the QR route (src/ipm.hpp): for which rows the fast routine of src/qr_precond.hpp is asked
// for the triangular factor L, L L^T = S = Ahat^T Ahat + rho I, and the check of the factor that it returns.  The
// check keeps a bad factor from costing iterations; no bound rests on it, and a refused factor costs time only.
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
// From MIN_N unknowns and MIN_ROWS rows per unknown on; elsewhere the Gram-Schmidt loop computes the factor, bit for
// bit as under --qr gs.  The routine lost accuracy against the loop on squarer rows, and on one block of 32 columns
// (its own lower limit) gave factors outside its rule of 8 times the loop's error; from 64 columns on none was found.
constexpr int MIN_N = 64;
constexpr long MIN_ROWS = 4;
inline bool asked(const long m, const int n) { return n >= MIN_N && m >= MIN_ROWS * (long)n; }
// After this many calls in a row without a factor that was taken (declined, or refused by the check), a run of an
// entry of --work stops asking the routine and takes the loop (a call in vain costs time); a taken factor resets it.
constexpr int IN_VAIN_MAX = 3;

// ---- the rule ----------------------------------------------------------------------------------------
constexpr int K = 2;   // the number of vectors

// A factor in double-double is accepted when its number is at most max(TOL_REL x condition estimate, TOL_FLOOR) and
// at most TOL.  TOL_REL: on bootstrap rows the number of the Gram-Schmidt loop stayed below 2^6.2 x 2^-106 x the
// estimate.  TOL caps the threshold: the estimate comes from the factor under test, which a wrong factor can inflate.
constexpr double TOL = 0x1p-24;
constexpr double TOL_REL = 0x1p-94;     // 2^-106 times 2^12
constexpr double TOL_FLOOR = 0x1p-88;   // (the error that tests/qr_selftest.cpp allows the routine whatever the loop gives)
inline double threshold(const double cond) {
  const double rel = TOL_REL * cond;
  return std::min(TOL, rel > TOL_FLOOR ? rel : TOL_FLOOR);   // (TOL_FLOOR for an estimate that is not a number)
}
inline bool accepted(const double number, const double cond) { return number <= threshold(cond); }   // (false for a number that is not one)
// for the lines of SCONE_DEBUG: x as a power of two, "-" for a negative x (a value that was not computed)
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
// Entry k of vector v of factorisation `draw`: a sign and a size in [1/2, 1), a function of the three arguments alone
// (no state: the same bits on any number of threads).  Sizes as well as signs: with signs alone an error along
// e_i - s e_j, however large, is unseen whenever z_i z_j = s for both vectors; with sizes drawn afresh for each
// factorisation no direction stays unseen.
inline double entry(const std::uint64_t draw, const int v, const int k) {
  const std::uint64_t x = mix64(mix64(draw + 0x9E3779B97F4A7C15ULL) ^ (((std::uint64_t)(v + 1) << 32) + (std::uint64_t)k));
  const double size = 0.5 + (double)((x >> 11) & ((1ULL << 52) - 1)) * 0x1p-53;
  return (x >> 63) ? size : -size;
}

// t = A v, A m x n column-major: each entry of t sums the columns in their order, whatever the number of threads.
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

// The number of the check for L (n x n, row-major, lower triangular): for K vectors z, u = L^-T z, w = L^-1 (S u), the
// largest |w - z| (infinity if one is not a number).  apply_S(u, out) sets out = S u from the solver's own rows, so
// that nothing of the routine enters.  *cond, if given: the largest |u_k| times the length of row k of L, an estimate
// from this factor of the condition number of the rows with their columns at unit length.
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
// i < j and s with z_i z_j = s in both fixed vectors, so that e_i - s e_j is orthogonal to both; looked for in the
// middle of the factor first.  false if there is no such pair (n < 3; for 3 <= n <= 2000 there is one).
inline bool unseen_pair(const int n, int& i, int& j, double& s) {
  const auto fits = [](const int a, const int b) { return fixed_sign(0, a) * fixed_sign(0, b) == fixed_sign(1, a) * fixed_sign(1, b); };
  for (int pass = 0; pass < 2; ++pass)
    for (int a = pass == 0 ? n / 3 : 0; a < n; ++a)
      for (int b = pass == 0 ? std::max(a + 1, 2 * n / 3) : a + 1; b < n; ++b)
        if (fits(a, b)) { i = a; j = b; s = fixed_sign(0, a) * fixed_sign(0, b); return true; }
  return false;
}
// L <- L M, M lower triangular with M^T M = I + eps q q^T, q = (e_i - s e_j) / sqrt 2.  If L L^T was S, the new L has
// L^-1 S L^-T - I = -eps / (1 + eps) q q^T: an error along q alone, unseen by the fixed vectors of signs.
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
