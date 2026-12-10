// The triangular factor of a tall double-double matrix, through a factor in double precision.  The routine
// is written so that a return of "true" can be trusted: the tests that a factor must pass are listed below.
//
//   bool qr_precond::qr(const dd* A, long m, int n, double rho, dd* L,
//                       qr_precond::Info* info = nullptr, const qr_precond::Opt* opt = nullptr,
//                       qr_precond::Workspace* ws = nullptr);
//
//   A:   m x n double-doubles, column-major.  NOT modified, whatever the routine returns.
//   rho: >= 0; the matrix factorised is B = [A; sqrt(rho) I_n] (a copy of m + n rows is made when rho > 0).
//   L:   n x n, row-major.  On true L[i*n + k] = R[k][i] for k <= i, with B = Q R, R upper triangular with a
//        positive diagonal; the strict upper triangle of L is zero.  On false L may hold anything.
//   ws:  optional memory that the caller keeps between calls (one m x n double-double matrix); without it the
//        routine allocates and frees that matrix in every call.
//
//   true  means: a factor was computed and it passed every test listed below.
//   false means: "not factorised here, use the present loop".  It is returned
//        - outside the domain of the routine: fewer than QRP_N_MIN = 32 columns or fewer than QRP_ASPECT_MIN = 4
//          rows per column;
//        - for a zero column, a number that is not finite, an entry that is not a proper double-double (a trailing
//          part above 2^-50 of its leading part), a column outside 2^-600 .. 2^600, a bad rho, no memory, a build
//          with floating-point contraction;
//        - when the rough factor has a zero pivot or pivots out of range, or the corrected rows have no Cholesky
//          factor in double-double;
//        - when a pass is not accepted (the terms of the solves are larger than the columns they reproduce,
//          QRP_GROWTH_MAX; a column of the corrected rows is far too long, QRP_XLEN_MAX; the correction is too far
//          from the identity for the sensitivity of the factor; the rows solved with the cheap kernel weigh too
//          much) and the one second pass, made with the factor of the first pass as the rough factor, is not
//          accepted either;
//        - when the matrix has no full column rank at 106 bits (a pivot below 2^-96 of its column), or the largest
//          sensitivity of the factor is above QRP_SMAX_MAX = 2^72 (fewer than ten digits of the factor exist);
//        - when the columns that could hold the largest sensitivities are too many to examine;
//        - when the largest entries of the error would rest on too few rows of the factor, counting only rows in
//          which the present loop is certain to make rounding errors of the usual size (QRP_SCORE_MIN): on any
//          other matrix a comparison with the present loop has no meaning;
//        - when the finished factor fails the probe against A (QRP_PROBE_K).
//
// Method (NOTES.md has the error analysis and the measurements).
//
//  1. Columns are scaled by powers of two to unit size and rounded to double.  R0, the triangular factor of that
//     matrix, is computed by Householder reflections in double precision (chunks of rows reduced on their own and
//     merged pairwise).  Rows too small to change any column by 2^-54 of its norm are left out, unless fewer
//     than QRP_KEEP_MIN n rows would remain or a pivot of R0 falls below 2^-50 of its column: then R0 is computed
//     again from all rows.
//  2. A pass: U = the rough factor with unit diagonal (rows divided by the diagonal, columns by powers of two).
//     X = A U^-1 in double-double, row by row, into a matrix of its own.  Per block of 32 columns one of four
//     kernels: "bx" (8 operations per product, errors of the size of the terms), "bm" (14 operations, the sums
//     of the block exact to the third double: blocks whose products spread over more than 2^46, and, in matrices
//     with at least 16 rows per column, every block of the rows that weigh most), "gx" (no assumption at all),
//     and, in the first pass only, "bs" (5 operations, errors of the size of the bias) for rows of X that are
//     small; a row solved with "bs" whose norm then turns out not to be small is solved again accurately.
//     G = X^T X with syrk_tiles::syrk; Cholesky factor R1 of G in double-double; R = R1 U with every sum exact
//     to its third double ("bq", 20 operations per product) and one rounding per entry.
//  3. A pass is accepted when (a) the terms of the solves are not larger than the columns of A they add up to
//     (the growth, computed from the diagonal of G, U and the column norms of R, at most QRP_GROWTH_MAX: it is 1
//     when the rough factor is a factor of the leading doubles, and thousands when the rough factor is useless);
//     (b) no column of X is longer than QRP_XLEN_MAX (a pivot of the rough factor that is wrong by orders of
//     magnitude shows there); (c) the error that G can have, times a bound on its condition number, is below
//     2^-90, or below 2^-114 times the largest sensitivity of the factor (computed in double-double from the
//     factor itself), never above 2^-60; (d) the rows solved with "bs" weigh little.  If the first pass is not accepted, its factor, rounded
//     to double, becomes the rough factor of ONE second pass that starts again from A (no "bs" there); the result
//     of a second pass owes nothing to the first but its preconditioner.  If that is not accepted either: false.
//  4. Tests of the finished factor: rank (pivots), the largest sensitivity (at most 2^72), the structure of its
//     error (over how many rows of the factor the largest entries of the error matrix are spread, counting only
//     rows whose column of the orthogonal factor is not made of plus and minus powers of two: there the present
//     loop may make no rounding error at all), and a probe against the matrix itself: for a fixed vector z of
//     signs, R^-T (A^T (A (R^-1 z))) must be z.
//
// The bits of L and the return value are a function of A, m, n and rho alone: every number goes through the
// same operations in the same order whatever the number of threads, the slab height or the vector length.
// All fused operations are explicit std::fma calls and no other statement has the form a*b+c, so the code
// computes the same with -ffp-contract=off and with contraction inside an expression (Apple clang's default);
// it must not be compiled with -ffp-contract=fast (GCC's default!) or -ffast-math: the routine tests for the
// first at run time and returns false.
#pragma once
#include <omp.h>
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <string>
#include <vector>
#if __has_include("../qrinc/syrk_tiles.hpp")
#include "../qrinc/dd.hpp"
#include "../qrinc/syrk_tiles.hpp"
#else
#include "dd.hpp"
#include "syrk_tiles.hpp"
#endif

#ifdef __FAST_MATH__
#error "qr_precond.hpp must not be compiled with -ffast-math: its sums and products are meant as they stand"
#endif

#define QRP_VERSION 3

// ---- tunables -------------------------------------------------------------------------------------
// The first group changes speed only; the second group changes the bits of the result; the third group decides
// between true and false.
#ifndef QRP_MB
#define QRP_MB 32          // rows per slab of the substitution (a thread solves a slab from the first column to the last)
#endif
#ifndef QRP_QTILE
#define QRP_QTILE 64       // columns of the triangle updated at a time by the reflections of one panel
#endif
#ifndef QRP_PAR_MIN
#define QRP_PAR_MIN 2000000.0   // below this many multiply-adds (m n^2) one thread is used
#endif
// ---- these change the bits ----
#define QRP_W 32               // columns per block: terms between two folds of the substitution, and lanes of a panel
#ifndef QRP_QB
#define QRP_QB 32              // rows added at a time to the triangle of the double-precision factorisation
#endif
#ifndef QRP_ROW_DROP
#define QRP_ROW_DROP 0x1p-54   // rows whose entries are all below this over sqrt(m) (columns of unit size) are left out of
#endif                         //     the double-precision factorisation: together they change no column by 2^-54 of its norm
#ifndef QRP_KEEP_MIN
#define QRP_KEEP_MIN 4         // ... unless fewer than this many rows per column would remain,
#endif
#ifndef QRP_R0_PIVOT_MIN
#define QRP_R0_PIVOT_MIN 0x1p-50   // or a pivot of R0 falls below this times the norm of its column: then no row is left out
#endif
#ifndef QRP_QPANEL
#define QRP_QPANEL 32          // reflections made one by one before the columns to their right are updated four at a time
#endif
#ifndef QRP_CHUNKS_MAX
#define QRP_CHUNKS_MAX 16      // most chunks of rows of the double-precision factorisation (a power of two)
#endif
#ifndef QRP_CB
#define QRP_CB 32              // columns per panel of the Cholesky factorisation
#endif
#ifndef QRP_CHOL_SYRK_MIN
#define QRP_CHOL_SYRK_MIN 96   // trailing blocks of the Cholesky factorisation smaller than this are updated without syrk_tiles
#endif
#ifndef QRP_RANGE_MIN
#define QRP_RANGE_MIN 0x1p-46  // the kernel "bx" is used when every product of a block is at least this times the bias
#endif
#ifndef QRP_LEV_C
#define QRP_LEV_C 0.0025       // a row of X whose squared norm is estimated below this times n/m gets the cheap kernel
#endif
#ifndef QRP_LEV_PROBES
#define QRP_LEV_PROBES 8       // random combinations of the columns used for that estimate
#endif
#ifndef QRP_LEV_REDO
#define QRP_LEV_REDO 4.0       // a row solved with the cheap kernel whose squared norm is above this times QRP_LEV_C n/m is solved again
#endif
#ifndef QRP_HI_LEV
#define QRP_HI_LEV 0.25        // a row of X whose squared norm is estimated above this gets the kernel "bm" in every block,
#endif
#ifndef QRP_HI_ASPECT
#define QRP_HI_ASPECT 16       //     if the matrix has at least this many rows per column (there are about n such rows: with
#endif                         //     fewer rows per column they would cost more than a few percent)
// ---- these decide between true and false ----
#ifndef QRP_N_MIN
#define QRP_N_MIN 32           // fewer columns: false (the routine is not faster there)
#endif
#ifndef QRP_ASPECT_MIN
#define QRP_ASPECT_MIN 4       // fewer rows per column: false
#endif
#ifndef QRP_GROWTH_MAX
#define QRP_GROWTH_MAX 1.25    // a pass is accepted only if the terms of its solves, taken in the root of the sum of their squares,
#endif                         //     are at most this times the column of A they add up to (1 for a sound rough factor)
#ifndef QRP_XLEN_MAX
#define QRP_XLEN_MAX 0x1p20    // ... and only if no column of X is longer than this: with a rough factor that is a factor of the leading
#endif                         //     doubles a column of X is at most about 1 + 2^-53 times the sensitivity (2^19 at the limit 2^72;
                               //     2^16 at most on any pass accepted in the sweeps); a longer one means that a pivot of the rough
                               //     factor is wrong by orders of magnitude
#ifndef QRP_GROWTH_GIVE_UP
#define QRP_GROWTH_GIVE_UP 16.0   // a first pass whose growth is above this is not followed by a second one: false at once
#endif
#ifndef QRP_EPS_G
#define QRP_EPS_G 0x1p-97      // error of an entry of G = X^T X and of its factorisation, relative to its diagonal (see NOTES.md)
#endif
#ifndef QRP_E_TARGET
#define QRP_E_TARGET 0x1p-90   // error of the factor from G that is always accepted
#endif
#ifndef QRP_TAU_S
#define QRP_TAU_S 0x1p-114     // ... and this times the largest sensitivity of the finished factor is accepted too,
#endif
#ifndef QRP_TAU_CAP
#define QRP_TAU_CAP 0x1p-60    //     but never more than this (a bound on the condition number of G above 2^37 is not trusted)
#endif
#ifndef QRP_RANK_MIN
#define QRP_RANK_MIN 0x1p-96   // a pivot of the factor below this times the norm of its column: no factor is returned
#endif
#ifndef QRP_SMAX_MAX
#define QRP_SMAX_MAX 0x1p72    // largest sensitivity of a factor that is returned (its error is then about 2^-34; beyond, false)
#endif
#ifndef QRP_CHEAP_SHARE
#define QRP_CHEAP_SHARE 0x1p-13   // X far from orthonormal: largest share of the cheap rows in the weights of the rows
#endif
#ifndef QRP_SENS_FLOOR
#define QRP_SENS_FLOOR 0x1p15  // largest sensitivity below this: the error stays below 2^-88 and its structure is not examined
#endif
#ifndef QRP_SCORE_MIN
#define QRP_SCORE_MIN 18.0     // fewest bits of the score of the structure of the error (see sensitivity())
#endif
#ifndef QRP_JL
#define QRP_JL 8               // sign vectors used to find the columns of the inverse factor that matter
#endif
#ifndef QRP_CAND_MAX
#define QRP_CAND_MAX 16        // columns of the inverse factor examined first (those with the largest estimated norms),
#endif
#ifndef QRP_PIV_CAND
#define QRP_PIV_CAND 4         //     together with the columns with the weakest pivots (found without random vectors),
#endif
#ifndef QRP_CAND_EXTRA
#define QRP_CAND_EXTRA 1000000 //     and as many more as could hold a larger entry (a limit here would turn matrices with many
#endif                         //     equally sensitive columns into false; all n columns cost about n/(2m) of a call)
#ifndef QRP_COVER_SLACK
#define QRP_COVER_SLACK 2.0    // ... which a column could if this times its estimated norm is above the largest sensitivity found and a
#endif                         //     solve in double precision with its error bound does not prove the contrary
#ifndef QRP_ROWS_MAX
#define QRP_ROWS_MAX 16        // rows of the factor whose columns of the orthogonal factor are examined
#endif
#ifndef QRP_GENERIC_MIN
#define QRP_GENERIC_MIN 0x1p-30   // such a column counts only if at least this share of it (relative to the square of its largest
#endif                            //     entry) lies in entries that are not that largest entry times a power of two
#ifndef QRP_POW2_TOL
#define QRP_POW2_TOL 0x1p-20   // ... within this relative distance
#endif
#ifndef QRP_PROBES
#define QRP_PROBES 1           // vectors of the probe of the finished factor against A
#endif
#ifndef QRP_PROBE_K
#define QRP_PROBE_K 0x1p7      // the probe may miss z by this times sqrt(m) 2^-106 times the largest sensitivity (the sums over the
#endif                         //     m rows are what limits the probe itself; healthy factors reach 2^3.4 in these units),
#ifndef QRP_PROBE_ABS
#define QRP_PROBE_ABS 0x1p-84  //     or by this
#endif

#define QRP_VL SYRK_VL
#define QRP_SIMD SYRK_SIMD
#define QRP_INLINE SYRK_INLINE

namespace qr_precond {

typedef std::ptrdiff_t idx;

struct Info {
  int passes = 0;            // passes made (1 or 2); 2: the rough factor was replaced by the factor of the first pass
  int chunks = 0;            // chunks of rows of the double-precision factorisation
  int second_by_qr = 0;      // always 0 (kept for tools that read this structure)
  int redone_r0 = 0;         // 1: R0 was computed again from all rows
  int cheap_restart = 0;     // 1: the second pass was made because of the rows solved with the cheap kernel
  int refined = 0;           // 1: a second pass was made
  double dmin = 0;           // smallest pivot of R0 relative to the norm of its column
  double rmin = 0;           // smallest pivot of the double-double factor relative to the norm of its column
  double delta[2] = {0, 0};  // |corr(G) - I|_F of each pass
  double kappa[2] = {0, 0};  // bound on the condition number of corr(G)
  double eg[2] = {0, 0};     // QRP_EPS_G * kappa
  double gamma[2] = {0, 0};  // growth of the solves of each pass: largest root-sum-square of the terms of a column over its norm
  double xlen[2] = {0, 0};   // length of the longest column of the corrected rows X of each pass
  double tau = 0;            // what eg of the last pass was compared with
  double smax = 0;           // largest sensitivity of the finished factor (1 if not computed)
  double smax_ex = 0;        // ... among the columns examined in double-double
  double sdet = 0;           // largest |R[k][j]| / R[j][j]: a lower bound of the largest sensitivity that uses no random vector
  double cmax = 0;           // largest column norm of the inverse of the factor with unit columns, over the columns examined
  double score = 0;          // score of the structure of the error (bits); 1e9: not needed
  long ntop = 0;             // entries of the sensitivity matrix within a factor 4 of the largest
  double ptop_min = 0;       // smallest participation number among the rows examined (0: not computed)
  int cols_dd = 0;           // columns of the inverse examined in double-double
  int cols_screened = 0;     // columns of the inverse examined in double precision
  int covered = 1;           // 0: columns that could hold a larger sensitivity were left unexamined
  int rows_examined = 0;     // rows of the factor whose column of the orthogonal factor was examined
  int rows_generic = 0;      // ... of which count (not made of plus and minus powers of two)
  double wmin = 0;           // smallest share of such a column outside the powers of two (relative to its largest entry squared)
  double probe = 0;          // largest miss of the probe
  double probe_allowed = 0;  // what it was compared with
  long bx_blocks = 0, bs_blocks = 0, bq_blocks = 0, gx_blocks = 0, zero_blocks = 0;   // 32 x 32 blocks of the substitution by kernel (bq_blocks: "bm"), last pass
  long rows_cheap = 0;       // rows solved with the cheap kernel (first pass)
  long rows_redone = 0;      // ... of which solved again with the accurate kernels
  long rows_hi = 0;          // rows solved with "bm" in every block
  long rows_dropped = 0;     // rows left out of the double-precision factorisation
  double cheap_true_max = 0; // largest squared norm in the orthogonal factor found among the cheap rows, in units of QRP_LEV_C n/m (0: not examined)
  double cheap_share = 0;    // share of the cheap rows in the sum over the rows of (norm in X)^2 (norm in the orthogonal factor)^2
  double t[12] = {0};        // seconds: 0 scan, 1 QR, 2 pack U, 3 substitution, 4 syrk, 5 Cholesky, 6 condition, 7 product,
                             //          8 structure of the error, 9 probe, 10 checks of the cheap rows
  const char* why = "";      // reason of a false
  const char* why0 = "";     // why the first pass was not accepted, when a second one was made
};

// Switches for tests.  The defaults are what the solver gets; none of them is needed in production.
struct Opt {
  bool no_domain = false;     // skip the rule on m and n
  bool no_drop = false;       // leave no rows out of the double-precision factorisation
  bool no_cheap = false;      // no cheap kernel
  bool no_hi = false;         // no "bm" for the rows that weigh most
  bool force_second = false;  // never accept the first pass
  bool no_refine = false;     // never make a second pass (false instead)
  bool no_growth = false;     // skip the test of the growth of the solves
  bool no_cap = false;        // skip the limit on the largest sensitivity
  bool no_structure = false;  // skip the test of the structure of the error (the sensitivity is still computed)
  bool no_probe = false;      // skip the probe against A
  int fault = 0;              // 1: spoil one entry of the finished factor by 2^-40 before the tests (the probe must see it)
  bool full_score = false;    // not read (the score is always computed in full): setting it has no effect
};

// ---- memory -------------------------------------------------------------------------------------
template <class T> struct ABuf {
  T* p = nullptr;
  ABuf() {}
  explicit ABuf(size_t n) { alloc(n); }
  ABuf(const ABuf&) = delete;
  ABuf& operator=(const ABuf&) = delete;
  ~ABuf() { release(); }
  void alloc(size_t n) {
    release();
    void* q = nullptr;
    if (posix_memalign(&q, 128, std::max<size_t>(n, 1) * sizeof(T)) != 0) throw std::bad_alloc();
    p = (T*)q;
  }
  void release() { if (p) std::free((void*)p); p = nullptr; }
  T* get() const { return p; }
};

inline int round_up(int x, int g) { return (x + g - 1) / g * g; }
inline size_t tri(size_t b) { return b * (b + 1) / 2; }

// ---- error-free transformations and the few double-double operations used outside the kernels ------
QRP_INLINE void two_sum(const double a, const double b, double& s, double& e) {
  s = a + b;
  const double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
}
QRP_INLINE dd dd_norm(const double h, const double l) {
  double s, e;
  two_sum(h, l, s, e);
  return dd(s, e);
}
// a - b, a + b: both pairs of parts summed exactly, as in src/dd.hpp
QRP_INLINE dd dd_add(const dd& a, const dd& b) {
  double s1, s2, t1, t2;
  two_sum(a.hi, b.hi, s1, s2);
  two_sum(a.lo, b.lo, t1, t2);
  s2 = s2 + t1;
  double u1, u2;
  two_sum(s1, s2, u1, u2);
  u2 = u2 + t2;
  return dd_norm(u1, u2);
}
QRP_INLINE dd dd_sub(const dd& a, const dd& b) { return dd_add(a, dd(-b.hi, -b.lo)); }
QRP_INLINE dd dd_mul(const dd& a, const dd& b) {
  const double p = a.hi * b.hi;
  double e = std::fma(a.hi, b.hi, -p);
  e = std::fma(a.hi, b.lo, e);
  e = std::fma(a.lo, b.hi, e);
  return dd_norm(p, e);
}
// a0 - sum_{k < len} x[k] y[k]: exact products of the leading parts, exact sums, the rest in one double
QRP_INLINE dd dd_dot_sub(const dd& a0, const dd* x, const dd* y, const int len) {
  double h = a0.hi, l = a0.lo;
  for (int k = 0; k < len; ++k) {
    const double xh = -x[k].hi, xl = -x[k].lo;
    const double p = xh * y[k].hi;
    double c = std::fma(xh, y[k].hi, -p);
    c = std::fma(xh, y[k].lo, c);
    c = std::fma(xl, y[k].hi, c);
    double s, t;
    two_sum(h, p, s, t);
    h = s;
    const double tc = t + c;
    l = l + tc;
  }
  return dd_norm(h, l);
}
// sqrt and 1/a to double-double accuracy (a > 0, finite)
inline dd dd_sqrt(const dd& a) {
  const double x = std::sqrt(a.hi);
  // a - x^2, exactly enough: x^2 = p + e
  const double p = x * x;
  const double e = std::fma(x, x, -p);
  const dd r = dd_sub(a, dd_norm(p, e));
  const double corr = r.hi / (x + x);
  return dd_norm(x, corr);
}
inline dd dd_inv(const dd& a) {
  const double q1 = 1.0 / a.hi;
  // r = 1 - a q1
  const dd aq = dd_mul(a, dd(q1));
  const dd r = dd_sub(dd(1.0), aq);
  const double q2 = r.hi / a.hi;
  const dd aq2 = dd_mul(a, dd(q2));
  const dd r2 = dd_sub(r, aq2);
  const double q3 = r2.hi / a.hi;
  const dd q12 = dd_norm(q1, q2);
  return dd_add(q12, dd(q3));
}

// true when the compiler leaves a*b + c as written and std::fma is the fused operation
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline double fp_probe_muladd(const double a, const double b, const double c) {
  const double p = a * b;
  return p + c;
}
inline bool fp_environment_ok() {
  volatile double va = 1.0 + 0x1p-30, vb = 1.0 + 0x1p-30, vc = -(1.0 + 0x1p-29);
  const double a = va, b = vb, c = vc;
  if (fp_probe_muladd(a, b, c) != 0.0) return false;      // contracted: a*b + c was fused
  if (std::fma(a, b, c) != 0x1p-60) return false;         // fma is not the correctly rounded one
  if (std::fegetround() != FE_TONEAREST) return false;
  volatile double tiny = 0x1p-1000;
  const double sub = tiny * 0x1p-60;                       // 2^-1060: gradual underflow must be on
  if (sub != 0x1p-1060) return false;
  return true;
}

// =====================================================================================================
// 1. The factor in double precision
// =====================================================================================================
struct QrWork {
  ABuf<double> B;     // 2 QRP_QB rows of ld doubles
  ABuf<double> V;     // QRP_QPANEL reflections of QRP_QB entries
  ABuf<double> NV;    // the same, negated
  ABuf<double> wv, zv;   // 4 x QRP_QTILE each
  double tau[QRP_QPANEL + 4];
  long dropped = 0;
  void alloc(const idx ld) {
    B.alloc(2 * (size_t)QRP_QB * ld);
    V.alloc((size_t)(QRP_QPANEL + 4) * QRP_QB);
    NV.alloc((size_t)(QRP_QPANEL + 4) * QRP_QB);
    wv.alloc(4 * (size_t)std::max(QRP_QTILE, QRP_QPANEL) + 8);
    zv.alloc(4 * (size_t)std::max(QRP_QTILE, QRP_QPANEL) + 8);
  }
};

// One reflection H = I - tau [1; v][1; v]^T applied to the columns j0 <= j < j1 of [row of R; B]:
//   w = r + sum_i v_i B_i,   r -= tau w,   B_i -= (tau w) v_i.     nv = -v.
// Every column goes through the same operations in the same order, whatever j0, j1 and the vector length.
QRP_INLINE void qr_apply(const double* v, const double* nv, const double tau, const int nr, double* Rrow, double* B,
                         const idx ld, const idx j0, const idx j1, double* wv, double* zv) {
  const idx len = j1 - j0;
  double* const r = Rrow + j0;
  QRP_SIMD
  for (idx j = 0; j < len; ++j) wv[j] = r[j];
  int i = 0;
  for (; i + 4 <= nr; i += 4) {
    const double v0 = v[i], v1 = v[i + 1], v2 = v[i + 2], v3 = v[i + 3];
    const double* const b0 = B + (idx)i * ld + j0;
    const double* const b1 = b0 + ld;
    const double* const b2 = b1 + ld;
    const double* const b3 = b2 + ld;
    QRP_SIMD
    for (idx j = 0; j < len; ++j) {
      double w = wv[j];
      w = std::fma(v0, b0[j], w);
      w = std::fma(v1, b1[j], w);
      w = std::fma(v2, b2[j], w);
      w = std::fma(v3, b3[j], w);
      wv[j] = w;
    }
  }
  for (; i < nr; ++i) {
    const double v0 = v[i];
    const double* const b0 = B + (idx)i * ld + j0;
    QRP_SIMD
    for (idx j = 0; j < len; ++j) wv[j] = std::fma(v0, b0[j], wv[j]);
  }
  QRP_SIMD
  for (idx j = 0; j < len; ++j) {
    const double z = tau * wv[j];
    zv[j] = z;
    r[j] = r[j] - z;
  }
  for (i = 0; i + 4 <= nr; i += 4) {
    const double n0 = nv[i], n1 = nv[i + 1], n2 = nv[i + 2], n3 = nv[i + 3];
    double* const b0 = B + (idx)i * ld + j0;
    double* const b1 = b0 + ld;
    double* const b2 = b1 + ld;
    double* const b3 = b2 + ld;
    QRP_SIMD
    for (idx j = 0; j < len; ++j) {
      const double z = zv[j];
      b0[j] = std::fma(n0, z, b0[j]);
      b1[j] = std::fma(n1, z, b1[j]);
      b2[j] = std::fma(n2, z, b2[j]);
      b3[j] = std::fma(n3, z, b3[j]);
    }
  }
  for (; i < nr; ++i) {
    const double n0 = nv[i];
    double* const b0 = B + (idx)i * ld + j0;
    QRP_SIMD
    for (idx j = 0; j < len; ++j) b0[j] = std::fma(n0, zv[j], b0[j]);
  }
}

// Four reflections of a panel at once, on the columns j0 <= j < j1 (the columns right of the panel):
//   H4 H3 H2 H1 = I - U T^T U^T,  U = [unit vectors; V],  T upper triangular 4 x 4  (compact WY form):
//   W = rows of R + V^T B,   Z = T^T W,   rows of R -= Z,   B -= V Z.
// v, nv: the four vectors and their negatives (QRP_QB apart); a reflection that does nothing has tau = 0, v = 0.
// crow[q]: the row of R of reflection q, or -1 for a reflection that does not exist (the last group of a panel).
QRP_INLINE void qr_apply4(const double* v, const double* nv, const double* T, const int* crow, const int nr, double* R,
                          double* B, const idx ld, const idx j0, const idx j1, double* wv, double* zv) {
  const idx len = j1 - j0;
  const idx tw = std::max(QRP_QTILE, QRP_QPANEL);
  double* const w0 = wv;
  double* const w1 = wv + tw;
  double* const w2 = wv + 2 * tw;
  double* const w3 = wv + 3 * tw;
  double* const z0 = zv;
  double* const z1 = zv + tw;
  double* const z2 = zv + 2 * tw;
  double* const z3 = zv + 3 * tw;
  double* const wq[4] = {w0, w1, w2, w3};
  for (int q = 0; q < 4; ++q) {
    double* const w = wq[q];
    if (crow[q] >= 0) {
      const double* const r = R + (idx)crow[q] * ld + j0;
      QRP_SIMD
      for (idx j = 0; j < len; ++j) w[j] = r[j];
    } else {
      QRP_SIMD
      for (idx j = 0; j < len; ++j) w[j] = 0.0;
    }
  }
  // W += V^T B, two reflections and four rows at a time
  for (int q = 0; q < 4; q += 2) {
    const double* const va = v + (size_t)q * QRP_QB;
    const double* const vb = va + QRP_QB;
    double* const wa = wq[q];
    double* const wb = wq[q + 1];
    int i = 0;
    for (; i + 4 <= nr; i += 4) {
      const double a0 = va[i], a1 = va[i + 1], a2 = va[i + 2], a3 = va[i + 3];
      const double c0 = vb[i], c1 = vb[i + 1], c2 = vb[i + 2], c3 = vb[i + 3];
      const double* const b0 = B + (idx)i * ld + j0;
      const double* const b1 = b0 + ld;
      const double* const b2 = b1 + ld;
      const double* const b3 = b2 + ld;
      QRP_SIMD
      for (idx j = 0; j < len; ++j) {
        double x = wa[j], y = wb[j];
        const double e0 = b0[j], e1 = b1[j], e2 = b2[j], e3 = b3[j];
        x = std::fma(a0, e0, x);
        y = std::fma(c0, e0, y);
        x = std::fma(a1, e1, x);
        y = std::fma(c1, e1, y);
        x = std::fma(a2, e2, x);
        y = std::fma(c2, e2, y);
        x = std::fma(a3, e3, x);
        y = std::fma(c3, e3, y);
        wa[j] = x;
        wb[j] = y;
      }
    }
    for (; i < nr; ++i) {
      const double a0 = va[i], c0 = vb[i];
      const double* const b0 = B + (idx)i * ld + j0;
      QRP_SIMD
      for (idx j = 0; j < len; ++j) {
        const double e0 = b0[j];
        wa[j] = std::fma(a0, e0, wa[j]);
        wb[j] = std::fma(c0, e0, wb[j]);
      }
    }
  }
  // Z = T^T W
  {
    const double t00 = T[0], t01 = T[1], t02 = T[2], t03 = T[3], t11 = T[5], t12 = T[6], t13 = T[7], t22 = T[10], t23 = T[11],
                 t33 = T[15];
    QRP_SIMD
    for (idx j = 0; j < len; ++j) {
      const double a = w0[j], b = w1[j], c = w2[j], d = w3[j];
      const double za = t00 * a;
      const double zb0 = t01 * a;
      const double zb = std::fma(t11, b, zb0);
      const double zc0 = t02 * a;
      const double zc1 = std::fma(t12, b, zc0);
      const double zc = std::fma(t22, c, zc1);
      const double zd0 = t03 * a;
      const double zd1 = std::fma(t13, b, zd0);
      const double zd2 = std::fma(t23, c, zd1);
      const double zd = std::fma(t33, d, zd2);
      z0[j] = za;
      z1[j] = zb;
      z2[j] = zc;
      z3[j] = zd;
    }
  }
  const double* const zq[4] = {z0, z1, z2, z3};
  for (int q = 0; q < 4; ++q)
    if (crow[q] >= 0) {
      double* const r = R + (idx)crow[q] * ld + j0;
      const double* const z = zq[q];
      QRP_SIMD
      for (idx j = 0; j < len; ++j) r[j] = r[j] - z[j];
    }
  // B -= V Z, two rows at a time
  const double* const n0 = nv;
  const double* const n1 = nv + QRP_QB;
  const double* const n2 = nv + 2 * QRP_QB;
  const double* const n3 = nv + 3 * QRP_QB;
  int i = 0;
  for (; i + 2 <= nr; i += 2) {
    const double a0 = n0[i], a1 = n1[i], a2 = n2[i], a3 = n3[i];
    const double c0 = n0[i + 1], c1 = n1[i + 1], c2 = n2[i + 1], c3 = n3[i + 1];
    double* const b0 = B + (idx)i * ld + j0;
    double* const b1 = b0 + ld;
    QRP_SIMD
    for (idx j = 0; j < len; ++j) {
      const double za = z0[j], zb = z1[j], zc = z2[j], zd = z3[j];
      double x = b0[j], y = b1[j];
      x = std::fma(a0, za, x);
      y = std::fma(c0, za, y);
      x = std::fma(a1, zb, x);
      y = std::fma(c1, zb, y);
      x = std::fma(a2, zc, x);
      y = std::fma(c2, zc, y);
      x = std::fma(a3, zd, x);
      y = std::fma(c3, zd, y);
      b0[j] = x;
      b1[j] = y;
    }
  }
  for (; i < nr; ++i) {
    const double a0 = n0[i], a1 = n1[i], a2 = n2[i], a3 = n3[i];
    double* const b0 = B + (idx)i * ld + j0;
    QRP_SIMD
    for (idx j = 0; j < len; ++j) {
      double x = b0[j];
      x = std::fma(a0, z0[j], x);
      x = std::fma(a1, z1[j], x);
      x = std::fma(a2, z2[j], x);
      x = std::fma(a3, z3[j], x);
      b0[j] = x;
    }
  }
}

// sum_i x[i] y[i], four chains in a fixed order
QRP_INLINE double qr_dot(const double* x, const double* y, const int nr) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 4 <= nr; i += 4) {
    s0 = std::fma(x[i], y[i], s0);
    s1 = std::fma(x[i + 1], y[i + 1], s1);
    s2 = std::fma(x[i + 2], y[i + 2], s2);
    s3 = std::fma(x[i + 3], y[i + 3], s3);
  }
  for (; i < nr; ++i) s0 = std::fma(x[i], y[i], s0);
  const double sa = s0 + s1, sb = s2 + s3;
  return sa + sb;
}

// R (n x n upper triangular, row-major with row length ld) := triangular factor of [R; B], B: nr x n (row-major,
// row length ld, destroyed) whose columns before col0 are zero.  Inside a panel of QRP_QPANEL columns the
// reflections are made and applied one by one; to the columns right of the panel they are applied four at a time.
inline void qr_stream(double* R, const idx ld, const int n, double* B, const int nr, const int col0, QrWork& wk) {
  for (int K0 = (col0 / QRP_QPANEL) * QRP_QPANEL; K0 < n; K0 += QRP_QPANEL) {
    const int K1 = std::min(n, K0 + QRP_QPANEL);
    for (int c = K0; c < K1; ++c) {
      double* const v = wk.V.get() + (size_t)(c - K0) * QRP_QB;
      double* const nv = wk.NV.get() + (size_t)(c - K0) * QRP_QB;
      for (int i = 0; i < nr; ++i) v[i] = B[(idx)i * ld + c];
      const double sigma = qr_dot(v, v, nr);
      if (sigma == 0.0) {   // nothing below the diagonal in this column: no reflection
        wk.tau[c - K0] = 0.0;
        for (int i = 0; i < nr; ++i) { v[i] = 0.0; nv[i] = 0.0; }
        continue;
      }
      const double alpha = R[(idx)c * ld + c];
      const double mu = std::sqrt(std::fma(alpha, alpha, sigma));
      const double beta = alpha > 0.0 ? -mu : mu;
      const double v0 = alpha - beta;       // no cancellation: the signs differ
      const double tau = -v0 / beta;
      const double inv = 1.0 / v0;
      for (int i = 0; i < nr; ++i) {
        const double t = v[i] * inv;
        v[i] = t;
        nv[i] = -t;
      }
      wk.tau[c - K0] = tau;
      R[(idx)c * ld + c] = beta;
      if (c + 1 < K1) qr_apply(v, nv, tau, nr, R + (idx)c * ld, B, ld, c + 1, K1, wk.wv.get(), wk.zv.get());
    }
    if (K1 >= n) break;
    // reflections that do not exist, to fill the last group of four
    const int np = K1 - K0, np4 = (np + 3) / 4 * 4;
    for (int c = np; c < np4; ++c) {
      wk.tau[c] = 0.0;
      double* const v = wk.V.get() + (size_t)c * QRP_QB;
      double* const nv = wk.NV.get() + (size_t)c * QRP_QB;
      for (int i = 0; i < nr; ++i) { v[i] = 0.0; nv[i] = 0.0; }
    }
    for (int g = 0; g < np4; g += 4) {
      const double* const v = wk.V.get() + (size_t)g * QRP_QB;
      const double* const nv = wk.NV.get() + (size_t)g * QRP_QB;
      const double* const tau = wk.tau + g;
      if (tau[0] == 0.0 && tau[1] == 0.0 && tau[2] == 0.0 && tau[3] == 0.0) continue;
      // T of the compact WY form: T(0:j-1, j) = -tau_j T(0:j-1, 0:j-1) (V(:, 0:j-1)^T v_j), T(j, j) = tau_j
      double T[16];
      for (int q = 0; q < 16; ++q) T[q] = 0.0;
      T[0] = tau[0];
      for (int j = 1; j < 4; ++j) {
        double y[3];
        for (int a = 0; a < j; ++a) y[a] = qr_dot(v + (size_t)a * QRP_QB, v + (size_t)j * QRP_QB, nr);
        for (int a = 0; a < j; ++a) {
          double acc = 0.0;
          for (int b = a; b < j; ++b) acc = std::fma(T[4 * a + b], y[b], acc);
          const double mt = -tau[j];
          T[4 * a + j] = mt * acc;
        }
        T[4 * j + j] = tau[j];
      }
      int crow[4];
      for (int q = 0; q < 4; ++q) crow[q] = (g + q < np) ? K0 + g + q : -1;
      for (int T0 = K1; T0 < n; T0 += QRP_QTILE) {
        const int T1 = std::min(n, T0 + QRP_QTILE);
        qr_apply4(v, nv, T, crow, nr, R, B, ld, T0, T1, wk.wv.get(), wk.zv.get());
      }
    }
  }
}

// number of chunks of rows: the largest power of two <= m / (2n), at most QRP_CHUNKS_MAX, at least 1
inline int qr_chunks(const long m, const int n) {
  int p = 1;
  while (2 * p <= QRP_CHUNKS_MAX && (long)(2 * p) * 2 * n <= m) p *= 2;
  return p;
}

// R0 (n x n, row-major with row length ld, upper triangle; the rest of each row is not meaningful below the
// diagonal) of the m x n matrix hi(A) * 2^cexp[column].  Rs: nchunk triangles of n*ld doubles; the result is Rs[0].
// drop_rows: rows whose scaled entries are all below QRP_ROW_DROP / sqrt(m) are left out (counted in works[].dropped).
inline void qr_double(const dd* A, const long m, const int n, const int* cexp, const int nchunk, const idx ld,
                      std::vector<ABuf<double>>& Rs, std::vector<QrWork>& works, const int nth, const bool par,
                      const bool drop_rows) {
  std::vector<double> cs((size_t)n);
  for (int k = 0; k < n; ++k) cs[(size_t)k] = std::ldexp(1.0, cexp[k]);
  const double* const csp = cs.data();
  const double drop = drop_rows ? (double)QRP_ROW_DROP / std::sqrt((double)m) : 0.0;   // 0: every row is kept
  std::uint64_t dropbits;
  std::memcpy(&dropbits, &drop, sizeof dropbits);
#pragma omp parallel num_threads(nth) if (par)
  {
    QrWork& wk = works[(size_t)omp_get_thread_num()];
#pragma omp for schedule(dynamic, 1)
    for (int c = 0; c < nchunk; ++c) {
      double* const R = Rs[(size_t)c].get();
      std::fill(R, R + (size_t)n * ld, 0.0);
      const long i0 = m * c / nchunk, i1 = m * (c + 1) / nchunk;
      double* const B = wk.B.get();
      int fill = 0;   // rows waiting in B
      for (long ib = i0; ib < i1; ib += QRP_QB) {
        const int nr = (int)std::min<long>(QRP_QB, i1 - ib);
        for (int k = 0; k < n; ++k) {
          const dd* const col = A + (size_t)k * m + ib;
          const double s = csp[k];
          for (int r = 0; r < nr; ++r) B[(idx)(fill + r) * ld + k] = col[r].hi * s;
        }
        // keep the rows with an entry of at least `drop` (the comparison is made on the bit patterns of the absolute values)
        int kept = fill;
        for (int r = 0; r < nr; ++r) {
          const double* const row = B + (idx)(fill + r) * ld;
          std::uint64_t mb = 0;
#pragma omp simd reduction(max : mb)
          for (int k = 0; k < n; ++k) {
            std::uint64_t u;
            std::memcpy(&u, &row[k], sizeof u);
            u &= 0x7fffffffffffffffULL;
            mb = u > mb ? u : mb;
          }
          if (mb >= dropbits) {
            if (kept != fill + r) std::memcpy(B + (idx)kept * ld, row, (size_t)n * sizeof(double));
            ++kept;
          } else {
            ++wk.dropped;
          }
        }
        fill = kept;
        if (fill >= QRP_QB) {
          qr_stream(R, ld, n, B, QRP_QB, 0, wk);
          fill -= QRP_QB;
          for (int r = 0; r < fill; ++r) std::memcpy(B + (idx)r * ld, B + (idx)(QRP_QB + r) * ld, (size_t)n * sizeof(double));
        }
      }
      if (fill > 0) qr_stream(R, ld, n, B, fill, 0, wk);
    }
    for (int stride = 1; stride < nchunk; stride *= 2) {
      const int npair = (nchunk + 2 * stride - 1) / (2 * stride);
#pragma omp for schedule(dynamic, 1)
      for (int q = 0; q < npair; ++q) {
        const int a = q * 2 * stride, b = a + stride;
        if (b >= nchunk) continue;
        double* const Ra = Rs[(size_t)a].get();
        const double* const Rb = Rs[(size_t)b].get();
        double* const B = wk.B.get();
        for (int r0 = 0; r0 < n; r0 += QRP_QB) {
          const int nr = std::min(QRP_QB, n - r0);
          const int cstart = (r0 / QRP_QPANEL) * QRP_QPANEL;
          for (int rr = 0; rr < nr; ++rr) {
            const int row = r0 + rr;
            double* const brow = B + (idx)rr * ld;
            const double* const src = Rb + (idx)row * ld;
            for (int j = cstart; j < row; ++j) brow[j] = 0.0;
            for (int j = row; j < n; ++j) brow[j] = src[j];
          }
          qr_stream(Ra, ld, n, B, nr, r0, wk);
        }
      }
    }
  }
}

// =====================================================================================================
// 2. U, packed in panels of 32 x 32
// =====================================================================================================
// panel (kb, jb), kb <= jb: rows k = 32 kb + r, lanes j = 32 jb + l, row-major; entries with k >= j or beyond n are
// zero (U has a unit diagonal, which is not stored).
struct UPack {
  int n = 0, NB = 0;
  ABuf<double> P;            // 1024 doubles per panel; panel (kb, jb) at 1024 (tri(jb) + kb)
  ABuf<double> gam;          // 32 per panel: scale of the 32 entries of a lane (0: all zero)
  std::vector<double> ru;    // per panel: smallest |entry| / scale over its lanes (> 0), 0: outside the window, < 0: all zero
  std::vector<int> e;        // exponent of the diagonal of the triangle U was made from
  const double* panel(int kb, int jb) const { return P.get() + 1024 * (tri((size_t)jb) + (size_t)kb); }
  const double* scale(int kb, int jb) const { return gam.get() + 32 * (tri((size_t)jb) + (size_t)kb); }
  double ratio(int kb, int jb) const { return ru[tri((size_t)jb) + (size_t)kb]; }
};

// From the triangle T (row-major, row length ld, positive diagonal d_k = f_k 2^e_k, 1 <= f_k < 2):
//   U[k][j] = T[k][j] / f_k * 2^-e_j   (k < j).     false: a diagonal entry that is not positive and finite.
inline bool build_u(const double* T, const idx ld, const int n, UPack& U, const int nth, const bool par) {
  const int NB = (n + QRP_W - 1) / QRP_W;
  U.n = n;
  U.NB = NB;
  U.e.assign((size_t)n, 0);
  std::vector<double> f((size_t)n), sc((size_t)NB * QRP_W, 0.0);
  for (int k = 0; k < n; ++k) {
    const double d = T[(idx)k * ld + k];
    if (!(d > 0.0) || !(d <= DBL_MAX)) return false;
    const int e = std::ilogb(d);
    if (e < -400 || e > 400) return false;
    U.e[(size_t)k] = e;
    f[(size_t)k] = std::ldexp(d, -e);
    sc[(size_t)k] = std::ldexp(1.0, -e);
  }
  U.P.alloc(1024 * tri((size_t)NB));
  U.gam.alloc(32 * tri((size_t)NB));
  U.ru.assign(tri((size_t)NB), -1.0);
  double* const UP = U.P.get();
  double* const UG = U.gam.get();
  double* const UR = U.ru.data();
  const double* const fp = f.data();
  const double* const scp = sc.data();
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (par)
  for (int jb = 0; jb < NB; ++jb) {
    const int j0 = jb * QRP_W;
    for (int kb = 0; kb <= jb; ++kb) {
      const int k0 = kb * QRP_W;
      double* const P = UP + 1024 * (tri((size_t)jb) + (size_t)kb);
      double* const g = UG + 32 * (tri((size_t)jb) + (size_t)kb);
      for (int r = 0; r < QRP_W; ++r) {
        const int k = k0 + r;
        double* const row = P + (size_t)r * QRP_W;
        if (k >= n) {
          for (int l = 0; l < QRP_W; ++l) row[l] = 0.0;
          continue;
        }
        const double* const src = T + (idx)k * ld + j0;
        const double fk = fp[k];
        const double* const s = scp + j0;
        // lanes at or before the diagonal, and beyond the last column, are zero
        const int lfirst = std::max(0, k + 1 - j0), lend = std::min(QRP_W, n - j0);
        for (int l = 0; l < std::min(lfirst, QRP_W); ++l) row[l] = 0.0;
        for (int l = lfirst; l < lend; ++l) {
          const double q = src[l] / fk;
          row[l] = q * s[l];
        }
        for (int l = std::max(lfirst, lend); l < QRP_W; ++l) row[l] = 0.0;
      }
      // scales of the lanes (not used for the panel on the diagonal)
      double ss[QRP_W], mn[QRP_W];
      for (int l = 0; l < QRP_W; ++l) { ss[l] = 0.0; mn[l] = std::numeric_limits<double>::infinity(); }
      for (int r = 0; r < QRP_W; ++r) {
        const double* const row = P + (size_t)r * QRP_W;
        for (int l = 0; l < QRP_W; ++l) {
          const double u = row[l], a = std::fabs(u);
          ss[l] = std::fma(u, u, ss[l]);
          if (a != 0.0 && a < mn[l]) mn[l] = a;
        }
      }
      double ratio = std::numeric_limits<double>::infinity();
      bool tame = true, any = false;
      for (int l = 0; l < QRP_W; ++l) {
        if (ss[l] == 0.0 && mn[l] == std::numeric_limits<double>::infinity()) { g[l] = 0.0; continue; }   // a zero lane
        any = true;
        if (ss[l] >= 0x1p-600 && ss[l] <= 0x1p+600) {
          g[l] = syrk_tiles::round_up_8bits(std::sqrt(ss[l]) * 1.500002);
          ratio = std::min(ratio, mn[l] / g[l]);
        } else {
          g[l] = 0.0;
          tame = false;
        }
      }
      UR[tri((size_t)jb) + (size_t)kb] = !any ? -1.0 : (tame ? ratio : 0.0);
    }
  }
  return true;
}

// =====================================================================================================
// 3. The kernels of the substitution and of the product
// =====================================================================================================
// "bx": (h, lt, le)[j] += a_q * P[q][j] for four rows q of a panel, a_q = (ah, al) double-doubles.
// h starts from a bias B >= 2.25 sum |a b| (the sum over all 32 terms of the block), so that for every term
//     q = fl(ah b), e = ah b - q (exact), s = fl(h + q), t = (h - s) + q = h + q - s (exact),
// and the t of a block are multiples of the last bit of the smallest product and at most 2^-52 B each: their
// sums are exact (the block is given to this kernel only if all its products are within 2^45 of the bias).
// le takes e and the product with the trailing part of a: numbers of the size of 2^-53 q, not of 2^-53 B.
QRP_INLINE void bx_pass4(const double a0h, const double a0l, const double a1h, const double a1l, const double a2h,
                         const double a2l, const double a3h, const double a3l, const double* P, double* h, double* lt,
                         double* le, const idx j1) {
  const double* const p0 = P;
  const double* const p1 = P + QRP_W;
  const double* const p2 = P + 2 * QRP_W;
  const double* const p3 = P + 3 * QRP_W;
  // the negatives of the factors: fma(-a, b, q) = q - a b is minus the error of q = fl(a b), without a negation in the loop
  const double n0h = -a0h, n0l = -a0l, n1h = -a1h, n1l = -a1l, n2h = -a2h, n2l = -a2l, n3h = -a3h, n3l = -a3l;
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double h0 = h[j];
    const double b0 = p0[j], b1 = p1[j], b2 = p2[j], b3 = p3[j];
    const double q0 = a0h * b0;
    const double e0 = std::fma(n0h, b0, q0);    // -(a0h b0 - q0)
    const double s0 = h0 + q0;
    const double d0 = h0 - s0;
    const double t0 = d0 + q0;
    const double c0 = std::fma(n0l, b0, e0);    // -(error of q0 + a0l b0)
    const double q1 = a1h * b1;
    const double e1 = std::fma(n1h, b1, q1);
    const double s1 = s0 + q1;
    const double d1 = s0 - s1;
    const double t1 = d1 + q1;
    const double c1 = std::fma(n1l, b1, e1);
    const double q2 = a2h * b2;
    const double e2 = std::fma(n2h, b2, q2);
    const double s2 = s1 + q2;
    const double d2 = s1 - s2;
    const double t2 = d2 + q2;
    const double c2 = std::fma(n2l, b2, e2);
    const double q3 = a3h * b3;
    const double e3 = std::fma(n3h, b3, q3);
    const double s3 = s2 + q3;
    const double d3 = s2 - s3;
    const double t3 = d3 + q3;
    const double c3 = std::fma(n3l, b3, e3);
    h[j] = s3;
    const double ta = t0 + t1, tb = t2 + t3;
    const double tc = ta + tb;
    lt[j] = lt[j] + tc;
    const double ca = c0 + c1, cb = c2 + c3;
    const double cc = ca + cb;
    le[j] = le[j] - cc;
  }
}
QRP_INLINE void bx_init(double* h, double* lt, double* le, const double bk, const double* bl, const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    h[j] = bk * bl[j];   // the bias; exact: both factors have at most 8 significant bits
    lt[j] = 0.0;
    le[j] = 0.0;
  }
}
// master (mh, ml) += (h - B) + lt + le: the first two with exact sums, the rest in one double, exact renormalisation
QRP_INLINE void bx_fold(const double* h, const double* lt, const double* le, const double bk, const double* bl,
                        double* mh, double* ml, const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double B = bk * bl[j];
    const double hb = h[j] - B;   // exact: h is within [5/9, 13/9] of B
    const double H = mh[j];
    const double s1 = H + hb;
    const double z1 = s1 - H;
    const double f1 = (H - (s1 - z1)) + (hb - z1);
    const double T = lt[j];
    const double s2 = s1 + T;
    const double z2 = s2 - s1;
    const double f2 = (s1 - (s2 - z2)) + (T - z2);
    const double w0 = ml[j] + le[j];
    const double w1 = f1 + f2;
    const double w = w0 + w1;
    const double hi = s2 + w;
    const double z3 = hi - s2;
    const double lo = (s2 - (hi - z3)) + (w - z3);
    mh[j] = hi;
    ml[j] = lo;
  }
}

// "bs": the kernel of syrk_tiles for a product with a double (5 operations per product): s = fl(h + a b) by one
// fma, the rounding error of s by a second one, the trailing part of a by a third, all summed in one double.
// Its error is of the size of 2^-106 times the bias, not times the terms: it is used for the rows of X that are
// too small to matter at that level.
QRP_INLINE void bs_pass4(const double a0h, const double a0l, const double a1h, const double a1l, const double a2h,
                         const double a2l, const double a3h, const double a3l, const double* P, double* h, double* l,
                         const idx j1) {
  const double* const p0 = P;
  const double* const p1 = P + QRP_W;
  const double* const p2 = P + 2 * QRP_W;
  const double* const p3 = P + 3 * QRP_W;
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double h0 = h[j];
    const double b0 = p0[j], b1 = p1[j], b2 = p2[j], b3 = p3[j];
    const double s0 = std::fma(a0h, b0, h0);
    const double d0 = h0 - s0;
    const double y0 = std::fma(a0h, b0, d0);
    const double x0 = std::fma(a0l, b0, y0);
    const double s1 = std::fma(a1h, b1, s0);
    const double d1 = s0 - s1;
    const double y1 = std::fma(a1h, b1, d1);
    const double x1 = std::fma(a1l, b1, y1);
    const double s2 = std::fma(a2h, b2, s1);
    const double d2 = s1 - s2;
    const double y2 = std::fma(a2h, b2, d2);
    const double x2 = std::fma(a2l, b2, y2);
    const double s3 = std::fma(a3h, b3, s2);
    const double d3 = s2 - s3;
    const double y3 = std::fma(a3h, b3, d3);
    const double x3 = std::fma(a3l, b3, y3);
    h[j] = s3;
    const double xa = x0 + x1, xb = x2 + x3;
    const double xc = xa + xb;
    l[j] = l[j] + xc;
  }
}
QRP_INLINE void bs_init(double* h, double* l, const double bk, const double* bl, const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    h[j] = bk * bl[j];
    l[j] = 0.0;
  }
}
QRP_INLINE void bs_fold(const double* h, const double* l, const double bk, const double* bl, double* mh, double* ml,
                        const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double B = bk * bl[j];
    const double hb = h[j] - B;
    syrk_tiles::fold_one(hb, l[j], mh[j], ml[j]);
  }
}


// "bq": (h1, h2, a3)[j] += a_q * P[q][j] for four rows q of a panel, the sum of the block exact to its third double.
// h1 starts from the bias B of "bx" and takes the leading products exactly as there: q = fl(ah b), s = fl(h1 + q),
// t = h1 + q - s (exact).  The three numbers of the second order of every term, t, the error of q and fl(al b), go
// into h2, which starts from the bias B2 = 2^-45 B: their sum over the block is at most
//     32 * 2^-52 B (the t: half the last bit of a number below 2 B) + 2 * 2^-53 B / 2.25 < 2^-46.9 B,
// so h2 stays within [3/4, 5/4] B2 and every such addition has an exact error by the same argument.  Those errors,
// at most 2^-97 B each, and the error of fl(al b) are summed in a3: its additions lose at most 2^-136 B in a block.
// Nothing is assumed on the spread of the products, only that the bias exists (both pieces inside the window).
QRP_INLINE void bq_pass4(const double a0h, const double a0l, const double a1h, const double a1l, const double a2h,
                         const double a2l, const double a3h, const double a3l, const double* P, double* h1, double* h2,
                         double* a3, const idx j1) {
  const double* const p0 = P;
  const double* const p1 = P + QRP_W;
  const double* const p2 = P + 2 * QRP_W;
  const double* const p3 = P + 3 * QRP_W;
  const double n0h = -a0h, n0l = -a0l, n1h = -a1h, n1l = -a1l, n2h = -a2h, n2l = -a2l, n3h = -a3h, n3l = -a3l;
#define QRP_BQ_STEP(ah, al, nh, nl, b, x)                                                         \
  {                                                                                               \
    const double q_ = (ah) * (b);                                                                 \
    const double e_ = std::fma((nh), (b), q_);         /* q - ah b */                             \
    const double s_ = H1 + q_;                                                                    \
    const double d_ = H1 - s_;                                                                    \
    const double t_ = d_ + q_;                         /* h1 + q - s */                           \
    H1 = s_;                                                                                      \
    const double r_ = (al) * (b);                                                                 \
    const double f_ = std::fma((nl), (b), r_);         /* r - al b */                             \
    const double u1_ = H2 + t_;                                                                   \
    const double v1_ = H2 - u1_;                                                                  \
    const double w1_ = v1_ + t_;                                                                  \
    const double u2_ = u1_ - e_;                                                                  \
    const double v2_ = u1_ - u2_;                                                                 \
    const double w2_ = v2_ - e_;                                                                  \
    const double u3_ = u2_ + r_;                                                                  \
    const double v3_ = u2_ - u3_;                                                                 \
    const double w3_ = v3_ + r_;                                                                  \
    H2 = u3_;                                                                                     \
    const double y1_ = w1_ + w2_;                                                                 \
    const double y2_ = w3_ - f_;                                                                  \
    (x) = y1_ + y2_;                                                                              \
  }
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    double H1 = h1[j], H2 = h2[j];
    double x0, x1, x2, x3;
    QRP_BQ_STEP(a0h, a0l, n0h, n0l, p0[j], x0)
    QRP_BQ_STEP(a1h, a1l, n1h, n1l, p1[j], x1)
    QRP_BQ_STEP(a2h, a2l, n2h, n2l, p2[j], x2)
    QRP_BQ_STEP(a3h, a3l, n3h, n3l, p3[j], x3)
    h1[j] = H1;
    h2[j] = H2;
    const double xa = x0 + x1, xb = x2 + x3;
    const double xc = xa + xb;
    a3[j] = a3[j] + xc;
  }
#undef QRP_BQ_STEP
}
// "bm": as "bq", with the two numbers that come from the trailing part of a taken together and rounded once,
// c = fl(al b + error of q) as in "bx" (14 operations per product instead of 20).  The sums are exact as in "bq"; what
// is lost is the rounding of c, at most 2^-105 of the term, a third of that on average.  For the substitution.
QRP_INLINE void bm_pass4(const double a0h, const double a0l, const double a1h, const double a1l, const double a2h,
                         const double a2l, const double a3h, const double a3l, const double* P, double* h1, double* h2,
                         double* a3, const idx j1) {
  const double* const p0 = P;
  const double* const p1 = P + QRP_W;
  const double* const p2 = P + 2 * QRP_W;
  const double* const p3 = P + 3 * QRP_W;
  const double n0h = -a0h, n0l = -a0l, n1h = -a1h, n1l = -a1l, n2h = -a2h, n2l = -a2l, n3h = -a3h, n3l = -a3l;
#define QRP_BM_STEP(ah, nh, nl, b, x)                                                             \
  {                                                                                               \
    const double q_ = (ah) * (b);                                                                 \
    const double e_ = std::fma((nh), (b), q_);         /* q - ah b */                             \
    const double s_ = H1 + q_;                                                                    \
    const double d_ = H1 - s_;                                                                    \
    const double t_ = d_ + q_;                         /* h1 + q - s */                           \
    H1 = s_;                                                                                      \
    const double c_ = std::fma((nl), (b), e_);         /* -(al b + error of q), rounded */        \
    const double u1_ = H2 + t_;                                                                   \
    const double v1_ = H2 - u1_;                                                                  \
    const double w1_ = v1_ + t_;                                                                  \
    const double u2_ = u1_ - c_;                                                                  \
    const double v2_ = u1_ - u2_;                                                                 \
    const double w2_ = v2_ - c_;                                                                  \
    H2 = u2_;                                                                                     \
    (x) = w1_ + w2_;                                                                              \
  }
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    double H1 = h1[j], H2 = h2[j];
    double x0, x1, x2, x3;
    QRP_BM_STEP(a0h, n0h, n0l, p0[j], x0)
    QRP_BM_STEP(a1h, n1h, n1l, p1[j], x1)
    QRP_BM_STEP(a2h, n2h, n2l, p2[j], x2)
    QRP_BM_STEP(a3h, n3h, n3l, p3[j], x3)
    h1[j] = H1;
    h2[j] = H2;
    const double xa = x0 + x1, xb = x2 + x3;
    const double xc = xa + xb;
    a3[j] = a3[j] + xc;
  }
#undef QRP_BM_STEP
}
QRP_INLINE void bq_init(double* h1, double* h2, double* a3, const double bk, const double* bl, const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double B = bk * bl[j];   // exact: both factors have at most 8 significant bits
    h1[j] = B;
    h2[j] = B * 0x1p-45;
    a3[j] = 0.0;
  }
}
// master (mh, ml, m3) += (h1 - B) + (h2 - B2) + a3: the first two exactly, the third double takes what is left
QRP_INLINE void bq_fold3(const double* h1, const double* h2, const double* a3, const double bk, const double* bl,
                         double* mh, double* ml, double* m3, const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double B = bk * bl[j];
    const double hb1 = h1[j] - B;              // exact: h1 is within [5/9, 13/9] of B
    const double B2 = B * 0x1p-45;
    const double hb2 = h2[j] - B2;             // exact
    const double H = mh[j];
    const double s1 = H + hb1;
    const double z1 = s1 - H;
    const double f1 = (H - (s1 - z1)) + (hb1 - z1);
    const double s2 = s1 + hb2;
    const double z2 = s2 - s1;
    const double f2 = (s1 - (s2 - z2)) + (hb2 - z2);
    const double L0 = ml[j];
    const double w1 = L0 + f1;
    const double y1 = w1 - L0;
    const double r1 = (L0 - (w1 - y1)) + (f1 - y1);
    const double w2 = w1 + f2;
    const double y2 = w2 - w1;
    const double r2 = (w1 - (w2 - y2)) + (f2 - y2);
    const double r12 = r1 + r2;
    const double c3 = a3[j] + r12;
    m3[j] = m3[j] + c3;
    const double hi = s2 + w2;
    const double z3 = hi - s2;
    const double lo = (s2 - (hi - z3)) + (w2 - z3);
    mh[j] = hi;
    ml[j] = lo;
  }
}
// (mh, ml, m3) -> (mh, ml) with one rounding; m3 := 0
QRP_INLINE void round_m3(double* mh, double* ml, double* m3, const idx j1) {
  QRP_SIMD
  for (idx j = 0; j < j1; ++j) {
    const double v = ml[j] + m3[j];
    const double H = mh[j];
    const double hi = H + v;
    const double z = hi - H;
    const double lo = (H - (hi - z)) + (v - z);
    mh[j] = hi;
    ml[j] = lo;
    m3[j] = 0.0;
  }
}

// "gx": the kernel that assumes nothing.  (mh, ml, m3)[j] += a_q * P[q][j] for the 32 rows q of a panel, straight
// into the master: exact products of both parts of a, exact sums into the first two doubles, the rest in the third.
QRP_INLINE void gx_block(const dd* a, const double sign, const double* P, double* mh, double* ml, double* m3, const idx j1) {
  for (int q = 0; q < QRP_W; ++q) {
    const double ah = sign * a[q].hi, al = sign * a[q].lo;
    if (ah == 0.0 && al == 0.0) continue;
    const double nh = -ah, nl = -al;
    const double* const p = P + (size_t)q * QRP_W;
    QRP_SIMD
    for (idx j = 0; j < j1; ++j) {
      const double b = p[j];
      const double q1 = ah * b;
      const double e1 = std::fma(nh, b, q1);          // q1 - ah b
      const double q2 = al * b;
      const double e2 = std::fma(nl, b, q2);          // q2 - al b
      const double H = mh[j];
      const double s = H + q1;
      const double z = s - H;
      const double t = (H - (s - z)) + (q1 - z);
      const double L0 = ml[j];
      const double w1 = L0 + t;
      const double y1 = w1 - L0;
      const double r1 = (L0 - (w1 - y1)) + (t - y1);
      const double w2 = w1 - e1;
      const double y2 = w2 - w1;
      const double r2 = (w1 - (w2 - y2)) - (e1 + y2);
      const double w3 = w2 + q2;
      const double y3 = w3 - w2;
      const double r3 = (w2 - (w3 - y3)) + (q2 - y3);
      const double ra = r1 + r2;
      const double rb = r3 - e2;
      const double rc = ra + rb;
      m3[j] = m3[j] + rc;
      const double hi = s + w3;
      const double z3 = hi - s;
      const double lo = (s - (hi - z3)) + (w3 - z3);
      mh[j] = hi;
      ml[j] = lo;
    }
  }
}

// One step of the solve inside a block: (mh, ml)[j] += a * p[j] for the lanes j0 <= j < j1, with the exact product
// of the leading parts, an exact sum into mh, and the pair renormalised at every step (to let the
// trailing double grow until its lane becomes the pivot costs up to a bit of accuracy where the block is
// most of the matrix).  The renormalisation is the short one (hi = s + w, lo = w - (hi - s)): it is exact when
// |s| >= |w|; when the leading sum s has cancelled below w, which is of the second order, it loses at most the
// rounding error of s + w, a number of the size of 2^-106 times the terms, like the other errors of the step.
QRP_INLINE void tri_step(const double ah, const double al, const double* p, double* mh, double* ml, const idx j0,
                         const idx j1) {
  const double nh = -ah, nl = -al;
  QRP_SIMD
  for (idx j = j0; j < j1; ++j) {
    const double b = p[j];
    const double q = ah * b;
    const double e = std::fma(nh, b, q);   // -(ah b - q)
    const double H = mh[j];
    const double s = H + q;
    const double z = s - H;
    const double t = (H - (s - z)) + (q - z);
    const double c = std::fma(nl, b, e);   // -(error of q + al b)
    const double tc = t - c;
    const double w = ml[j] + tc;
    const double hi = s + w;
    const double z2 = hi - s;
    const double lo = w - z2;
    mh[j] = hi;
    ml[j] = lo;
  }
}
// The same step without the renormalisation (11 operations instead of 14): for the rows solved with the cheap kernel,
// whose sums carry errors of the size of the bias anyway.
QRP_INLINE void tri_step_cheap(const double ah, const double al, const double* p, double* mh, double* ml, const idx j0,
                               const idx j1) {
  const double nh = -ah, nl = -al;
  QRP_SIMD
  for (idx j = j0; j < j1; ++j) {
    const double b = p[j];
    const double q = ah * b;
    const double e = std::fma(nh, b, q);
    const double H = mh[j];
    const double s = H + q;
    const double z = s - H;
    const double t = (H - (s - z)) + (q - z);
    const double c = std::fma(nl, b, e);
    const double tc = t - c;
    ml[j] = ml[j] + tc;
    mh[j] = s;
  }
}

// Scale of the leading parts of the 32 numbers of a row in a block of columns (as syrk_tiles::piece_scale):
//   beta >= 1.5 sqrt(sum hi^2) with at most 8 significant bits, and rx = (smallest nonzero |hi|) / beta,
//   if 2^-400 <= sum hi^2 <= 2^400;   rx = 0 if the sum is outside (the general kernel is used);
//   rx = -1 if all 32 numbers are zero (the block contributes nothing).
QRP_INLINE void piece_stats(const dd* x, double& beta, double& rx) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  double amin = std::numeric_limits<double>::infinity();
  bool any = false;
  for (int i = 0; i < QRP_W; i += 4) {
    s0 = std::fma(x[i].hi, x[i].hi, s0);
    s1 = std::fma(x[i + 1].hi, x[i + 1].hi, s1);
    s2 = std::fma(x[i + 2].hi, x[i + 2].hi, s2);
    s3 = std::fma(x[i + 3].hi, x[i + 3].hi, s3);
  }
  for (int i = 0; i < QRP_W; ++i) {
    const double a = std::fabs(x[i].hi);
    if (a != 0.0 && a < amin) amin = a;
    if (!(x[i].hi == 0.0) || !(x[i].lo == 0.0)) any = true;
  }
  const double sa = s0 + s1, sb = s2 + s3;
  const double sig = sa + sb;
  beta = 0.0;
  if (!any) { rx = -1.0; return; }
  if (sig >= 0x1p-400 && sig <= 0x1p+400) {
    beta = syrk_tiles::round_up_8bits(std::sqrt(sig) * 1.500002);
    rx = amin / beta;
  } else {
    rx = 0.0;
  }
}

struct SubWork {
  ABuf<dd> XR;               // QRP_MB + 1 rows of NB*32 double-doubles (row-major): the rows of the slab, scaled; the last one
                             //     is for a row that is solved again
  ABuf<double> Mh, Ml, M3;   // (QRP_MB + 1) x 32: the block of columns being solved
  ABuf<double> beta, rx;     // (QRP_MB + 1) x NB
  ABuf<double> acc;          // 3 x 32
  ABuf<double> rs;           // 2 x (QRP_MB + 1): scale of a row and its inverse
  int cheap[QRP_MB + 1];     // the row is solved with the cheap kernel
  int hi[QRP_MB + 1];        // the row is solved with "bm" in every block
  int used3[QRP_MB + 1];     // the third double of the row is in use in the current block of columns
  long nbx = 0, nbs = 0, nbq = 0, ngx = 0, nzero = 0, ncheap = 0, nredo = 0, nhi = 0;
  char pad[64];
  void alloc(const int n, const int NB) {
    XR.alloc((size_t)(QRP_MB + 1) * (size_t)NB * QRP_W);
    Mh.alloc((size_t)(QRP_MB + 1) * QRP_W);
    Ml.alloc((size_t)(QRP_MB + 1) * QRP_W);
    M3.alloc((size_t)(QRP_MB + 1) * QRP_W);
    beta.alloc((size_t)(QRP_MB + 1) * NB);
    rx.alloc((size_t)(QRP_MB + 1) * NB);
    acc.alloc(3 * QRP_W + 16);
    rs.alloc(2 * (QRP_MB + 1));
    (void)n;
  }
};

// The rows r0 <= r < r0 + nr of wk.XR (scaled by wk.rs, flags in wk.cheap and wk.hi) := their solution x U = a, in place.
inline void solve_rows(SubWork& wk, const UPack& U, const int n, const int r0, const int nr) {
  const int NB = U.NB;
  const idx ldx = (idx)NB * QRP_W;   // row length of XR (padded to whole blocks)
  dd* const XR = wk.XR.get();
  double* const Mh = wk.Mh.get();
  double* const Ml = wk.Ml.get();
  double* const M3 = wk.M3.get();
  double* const beta = wk.beta.get();
  double* const rxv = wk.rx.get();
  double* const h = wk.acc.get();
  double* const a1 = h + QRP_W;
  double* const a2 = a1 + QRP_W;
  const double* const rs = wk.rs.get();
  for (int jb = 0; jb < NB; ++jb) {
    const int j0 = jb * QRP_W, wl = std::min(QRP_W, n - j0);
    const idx wlp = round_up(wl, QRP_VL);
    for (int r = r0; r < r0 + nr; ++r) {
      const dd* const src = XR + (idx)r * ldx + j0;
      double* const mh = Mh + (size_t)r * QRP_W;
      double* const ml = Ml + (size_t)r * QRP_W;
      const double s = rs[r];
      for (int l = 0; l < wl; ++l) {
        mh[l] = src[l].hi * s;
        ml[l] = src[l].lo * s;
      }
      for (int l = wl; l < QRP_W; ++l) {
        mh[l] = 0.0;
        ml[l] = 0.0;
      }
      wk.used3[r] = 0;
    }
    for (int kb = 0; kb < jb; ++kb) {
      const double ruv = U.ratio(kb, jb);
      if (ruv < 0.0) continue;   // a panel of zeros
      const double* const P = U.panel(kb, jb);
      const double* const bl = U.scale(kb, jb);
      for (int r = r0; r < r0 + nr; ++r) {
        const double rx = rxv[(size_t)r * NB + kb];
        if (rx < 0.0) { ++wk.nzero; continue; }   // 32 zeros
        const dd* const x = XR + (idx)r * ldx + kb * QRP_W;
        double* const mh = Mh + (size_t)r * QRP_W;
        double* const ml = Ml + (size_t)r * QRP_W;
        double* const m3 = M3 + (size_t)r * QRP_W;
        if (rx > 0.0 && ruv > 0.0) {
          const double bk = beta[(size_t)r * NB + kb];
          if (wk.cheap[r]) {
            bs_init(h, a1, bk, bl, wlp);
            for (int q = 0; q < QRP_W; q += 4)
              bs_pass4(-x[q].hi, -x[q].lo, -x[q + 1].hi, -x[q + 1].lo, -x[q + 2].hi, -x[q + 2].lo, -x[q + 3].hi,
                       -x[q + 3].lo, P + (size_t)q * QRP_W, h, a1, wlp);
            bs_fold(h, a1, bk, bl, mh, ml, wlp);
            ++wk.nbs;
          } else if (!wk.hi[r] && rx * ruv >= QRP_RANGE_MIN) {
            bx_init(h, a1, a2, bk, bl, wlp);
            for (int q = 0; q < QRP_W; q += 4)
              bx_pass4(-x[q].hi, -x[q].lo, -x[q + 1].hi, -x[q + 1].lo, -x[q + 2].hi, -x[q + 2].lo, -x[q + 3].hi,
                       -x[q + 3].lo, P + (size_t)q * QRP_W, h, a1, a2, wlp);
            bx_fold(h, a1, a2, bk, bl, mh, ml, wlp);
            ++wk.nbx;
          } else {
            bq_init(h, a1, a2, bk, bl, wlp);
            for (int q = 0; q < QRP_W; q += 4)
              bm_pass4(-x[q].hi, -x[q].lo, -x[q + 1].hi, -x[q + 1].lo, -x[q + 2].hi, -x[q + 2].lo, -x[q + 3].hi,
                       -x[q + 3].lo, P + (size_t)q * QRP_W, h, a1, a2, wlp);
            if (!wk.used3[r]) {
              for (int l = 0; l < QRP_W; ++l) m3[l] = 0.0;
              wk.used3[r] = 1;
            }
            bq_fold3(h, a1, a2, bk, bl, mh, ml, m3, wlp);
            ++wk.nbq;
          }
        } else {
          if (!wk.used3[r]) {
            for (int l = 0; l < QRP_W; ++l) m3[l] = 0.0;
            wk.used3[r] = 1;
          }
          gx_block(x, -1.0, P, mh, ml, m3, wlp);
          ++wk.ngx;
        }
      }
    }
    // the block against itself, and its numbers back into the rows
    const double* const D = U.panel(jb, jb);
    for (int r = r0; r < r0 + nr; ++r) {
      double* const mh = Mh + (size_t)r * QRP_W;
      double* const ml = Ml + (size_t)r * QRP_W;
      double* const m3 = M3 + (size_t)r * QRP_W;
      if (wk.used3[r]) round_m3(mh, ml, m3, wlp);
      dd* const dst = XR + (idx)r * ldx + j0;
      if (wk.cheap[r]) {
        for (int c = 0; c < wl; ++c) {
          double xh, xl;
          two_sum(mh[c], ml[c], xh, xl);
          dst[c].hi = xh;
          dst[c].lo = xl;
          if (c + 1 < wl) tri_step_cheap(-xh, -xl, D + (size_t)c * QRP_W, mh, ml, (idx)((c + 1) / QRP_VL * QRP_VL), wlp);
        }
      } else {
        for (int c = 0; c < wl; ++c) {
          double xh, xl;
          two_sum(mh[c], ml[c], xh, xl);
          dst[c].hi = xh;
          dst[c].lo = xl;
          if (c + 1 < wl) tri_step(-xh, -xl, D + (size_t)c * QRP_W, mh, ml, (idx)((c + 1) / QRP_VL * QRP_VL), wlp);
        }
      }
      for (int c = wl; c < QRP_W; ++c) {
        dst[c].hi = 0.0;
        dst[c].lo = 0.0;
      }
      if (jb + 1 < NB) piece_stats(dst, beta[(size_t)r * NB + jb], rxv[(size_t)r * NB + jb]);
    }
  }
}

// dst := X = (src diag(colscale)) U^-1, row by row (src and dst: m x n, column-major; they may be the same matrix).
// colscale: powers of two.
// lev (n x QRP_LEV_PROBES, or null): (leading parts of a scaled row) * lev is that row of A R0^-1 times a matrix of
// random signs, whose squared norm is QRP_LEV_PROBES times the squared norm of the row, up to a factor of about two.
// A row estimated below QRP_LEV_C n/m is solved with the kernel "bs" (use_cheap); if its squared norm then comes out
// above QRP_LEV_REDO QRP_LEV_C n/m it is solved again with the accurate kernels.  A row estimated above QRP_HI_LEV
// gets "bm" in every block (use_hi).  cheap_row (m bytes, or null): 1 for the rows that kept the cheap kernel.
inline void substitute(const dd* src, dd* dst, const long m, const int n, const double* colscale, const UPack& U,
                       const double* lev, unsigned char* cheap_row, std::vector<SubWork>& works, const int nth,
                       const bool par, const int mb, const bool use_cheap, const bool use_hi) {
  const double thr = (double)QRP_LEV_C * (double)n / (double)m;   // squared norm of a small row
  const double lev_min2 = (double)QRP_LEV_PROBES * thr;
  const double lev_hi2 = (double)QRP_LEV_PROBES * (double)QRP_HI_LEV;
  const double redo2 = (double)QRP_LEV_REDO * thr;
  const int NB = U.NB;
  const long nslab = (m + mb - 1) / mb;
  const idx ldx = (idx)NB * QRP_W;
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (par)
  for (long sl = 0; sl < nslab; ++sl) {
    SubWork& wk = works[(size_t)omp_get_thread_num()];
    const long i0 = sl * mb;
    const int nr = (int)std::min<long>(mb, m - i0);
    dd* const XR = wk.XR.get();
    double* const rs = wk.rs.get();
    double* const rsi = rs + (QRP_MB + 1);
    // the rows of the slab, with their columns scaled; scale of each row
    for (int k = 0; k < n; ++k) {
      const dd* const col = src + (size_t)k * m + i0;
      const double sc = colscale[k];
      for (int r = 0; r < nr; ++r) {
        XR[(idx)r * ldx + k].hi = col[r].hi * sc;
        XR[(idx)r * ldx + k].lo = col[r].lo * sc;
      }
    }
    for (int r = 0; r < nr; ++r) {
      const dd* const row = XR + (idx)r * ldx;
      double mx = 0.0;
      for (int k = 0; k < n; ++k) {
        const double a = std::fabs(row[k].hi);
        mx = a > mx ? a : mx;
      }
      int e = 0;
      if (mx > 0.0 && mx <= DBL_MAX) e = std::ilogb(mx) + 1;
      e = std::max(-1000, std::min(1000, e));
      rs[r] = std::ldexp(1.0, -e);
      rsi[r] = std::ldexp(1.0, e);
      // size of the row of X, from QRP_LEV_PROBES random combinations of its entries (double precision)
      wk.cheap[r] = 0;
      wk.hi[r] = 0;
      if (lev) {
        double z[QRP_LEV_PROBES];
        for (int q = 0; q < QRP_LEV_PROBES; ++q) z[q] = 0.0;
        for (int k = 0; k < n; ++k) {
          const double xk = row[k].hi;
          const double* const y = lev + (size_t)k * QRP_LEV_PROBES;
          for (int q = 0; q < QRP_LEV_PROBES; ++q) z[q] = std::fma(xk, y[q], z[q]);
        }
        double est2 = 0.0;
        for (int q = 0; q < QRP_LEV_PROBES; ++q) est2 = std::fma(z[q], z[q], est2);
        if (use_cheap && est2 < lev_min2) {
          wk.cheap[r] = 1;
        } else if (use_hi && !(est2 < lev_hi2)) {   // also when the estimate is not a number
          wk.hi[r] = 1;
          ++wk.nhi;
        }
      }
    }
    solve_rows(wk, U, n, 0, nr);
    // a cheap row must be small: its squared norm, from the leading parts of the solution
    for (int r = 0; r < nr; ++r) {
      if (!wk.cheap[r]) continue;
      const dd* const row = XR + (idx)r * ldx;   // padded with zeros to whole blocks
      double c8[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      for (idx k = 0; k < ldx; k += 8)
        for (int l = 0; l < 8; ++l) c8[l] = std::fma(row[k + l].hi, row[k + l].hi, c8[l]);
      const double ca = c8[0] + c8[1], cb = c8[2] + c8[3], cc = c8[4] + c8[5], cd = c8[6] + c8[7];
      const double ce = ca + cb, cf = cc + cd;
      const double ss = ce + cf;
      const double nrm = std::sqrt(ss) * rsi[r];
      const double nrm2 = nrm * nrm;
      if (nrm2 <= redo2) {
        ++wk.ncheap;
        continue;
      }
      // not small (or not a number): once more, with the accurate kernels, in the spare row of the buffer
      const int sp = QRP_MB;
      for (int k = 0; k < n; ++k) {
        const dd& a = src[(size_t)k * m + i0 + r];
        const double sc = colscale[k];
        XR[(idx)sp * ldx + k].hi = a.hi * sc;
        XR[(idx)sp * ldx + k].lo = a.lo * sc;
      }
      for (idx k = n; k < ldx; ++k) XR[(idx)sp * ldx + k] = dd(0.0);
      rs[sp] = rs[r];
      rsi[sp] = rsi[r];
      wk.cheap[sp] = 0;
      wk.hi[sp] = (use_hi && !(nrm2 < (double)QRP_HI_LEV)) ? 1 : 0;
      solve_rows(wk, U, n, sp, 1);
      for (int k = 0; k < n; ++k) XR[(idx)r * ldx + k] = XR[(idx)sp * ldx + k];
      wk.cheap[r] = 0;
      ++wk.nredo;
    }
    if (cheap_row)
      for (int r = 0; r < nr; ++r) cheap_row[i0 + r] = (unsigned char)wk.cheap[r];
    for (int k = 0; k < n; ++k) {
      dd* const col = dst + (size_t)k * m + i0;
      for (int r = 0; r < nr; ++r) {
        col[r].hi = XR[(idx)r * ldx + k].hi * rsi[r];
        col[r].lo = XR[(idx)r * ldx + k].lo * rsi[r];
      }
    }
  }
}

// out (n x n, row-major, upper triangle) = T * U, T upper triangular double-double (n x n row-major, zeros below
// the diagonal are not read), U unit upper triangular.  out may not be T.  Every block of 32 terms is summed exactly
// to its third double ("bq", or "gx" when a piece or a lane is outside the window of the bias), the three doubles of
// an entry are carried from block to block, and the entry is rounded once at the end.
inline void product(const dd* T, const int n, const UPack& U, dd* out, std::vector<SubWork>& works, const int nth,
                    const bool par) {
  const int NB = U.NB;
#pragma omp parallel for schedule(dynamic, 4) num_threads(nth) if (par)
  for (int k = 0; k < n; ++k) {
    SubWork& wk = works[(size_t)omp_get_thread_num()];
    dd* const x = wk.XR.get();   // row k, padded with zeros to whole blocks
    double* const mh = wk.Mh.get();
    double* const ml = wk.Ml.get();
    double* const m3 = wk.M3.get();
    double* const h = wk.acc.get();
    double* const a1 = h + QRP_W;
    double* const a2 = a1 + QRP_W;
    double* const beta = wk.beta.get();
    double* const rxv = wk.rx.get();
    const int kb0 = k / QRP_W;
    for (int p = kb0 * QRP_W; p < NB * QRP_W; ++p) x[p] = (p >= k && p < n) ? T[(size_t)k * n + p] : dd(0.0);
    for (int kb = kb0; kb < NB; ++kb) piece_stats(x + kb * QRP_W, beta[kb], rxv[kb]);
    for (int jb = kb0; jb < NB; ++jb) {
      const int j0 = jb * QRP_W, wl = std::min(QRP_W, n - j0);
      const idx wlp = round_up(wl, QRP_VL);
      for (int l = 0; l < QRP_W; ++l) {   // the unit diagonal of U
        mh[l] = x[j0 + l].hi;
        ml[l] = x[j0 + l].lo;
        m3[l] = 0.0;
      }
      for (int kb = kb0; kb <= jb; ++kb) {
        const double ruv = U.ratio(kb, jb);
        const double rx = rxv[kb];
        if (ruv < 0.0 || rx < 0.0) continue;   // a panel of zeros, or 32 zeros
        const dd* const xs = x + kb * QRP_W;
        const double* const P = U.panel(kb, jb);
        if (rx > 0.0 && ruv > 0.0) {
          const double bk = beta[kb];
          const double* const bl = U.scale(kb, jb);
          bq_init(h, a1, a2, bk, bl, wlp);
          for (int q = 0; q < QRP_W; q += 4)
            bq_pass4(xs[q].hi, xs[q].lo, xs[q + 1].hi, xs[q + 1].lo, xs[q + 2].hi, xs[q + 2].lo, xs[q + 3].hi,
                     xs[q + 3].lo, P + (size_t)q * QRP_W, h, a1, a2, wlp);
          bq_fold3(h, a1, a2, bk, bl, mh, ml, m3, wlp);
        } else {
          gx_block(xs, 1.0, P, mh, ml, m3, wlp);
        }
      }
      round_m3(mh, ml, m3, wlp);
      for (int l = 0; l < wl; ++l)
        if (j0 + l >= k) out[(size_t)k * n + j0 + l] = dd(mh[l], ml[l]);
    }
  }
}

// =====================================================================================================
// 4. Cholesky factor of G (lower triangle, row-major, in place) and the bound on its condition number
// =====================================================================================================
// gd: the diagonal of G before the factorisation.  delta = |corr(G) - I|_F.
inline void gram_stats(const dd* G, const int n, std::vector<double>& gd, double& delta, bool& ok) {
  gd.resize((size_t)n);
  std::vector<double> is((size_t)n);
  ok = true;
  for (int k = 0; k < n; ++k) {
    const double g = G[(size_t)k * n + k].hi;
    gd[(size_t)k] = g;
    if (!(g > 0.0) || !(g <= DBL_MAX)) { ok = false; is[(size_t)k] = 0.0; continue; }
    is[(size_t)k] = 1.0 / std::sqrt(g);
  }
  if (!ok) { delta = std::numeric_limits<double>::infinity(); return; }
  double sum = 0.0;
  for (int l = 0; l < n; ++l) {
    const dd* const row = G + (size_t)l * n;
    const double sl = is[(size_t)l];
    double rowsum = 0.0;
    for (int k = 0; k < l; ++k) {
      const double c = row[k].hi * is[(size_t)k];
      const double cc = c * sl;
      const double c2 = cc * cc;
      rowsum = rowsum + c2;
    }
    sum = sum + rowsum;
  }
  delta = std::sqrt(sum + sum);
  if (!(delta <= DBL_MAX)) ok = false;
}

inline bool chol_blocked(dd* G, const int n, std::vector<dd>& Tb, std::vector<dd>& S, const int nth, const bool par) {
  dd inv[QRP_CB];
  for (int j0 = 0; j0 < n; j0 += QRP_CB) {
    const int j1 = std::min(n, j0 + QRP_CB), wb = j1 - j0, nt = n - j1;
    for (int j = j0; j < j1; ++j) {
      dd* const rj = G + (size_t)j * n;
      const dd d = dd_dot_sub(rj[j], rj + j0, rj + j0, j - j0);
      if (!(d.hi > 0.0) || !(d.hi <= DBL_MAX)) return false;
      const dd l = dd_sqrt(d);
      rj[j] = l;
      inv[j - j0] = dd_inv(l);
      for (int i = j + 1; i < j1; ++i) {
        dd* const ri = G + (size_t)i * n;
        ri[j] = dd_mul(dd_dot_sub(ri[j], ri + j0, rj + j0, j - j0), inv[j - j0]);
      }
    }
    if (nt == 0) break;
    const bool use_syrk = nt >= QRP_CHOL_SYRK_MIN;
    const bool parp = par && (double)nt * wb * wb >= 20000.0;
    dd* const T = Tb.data();
#pragma omp parallel for schedule(static) num_threads(nth) if (parp)
    for (int i = j1; i < n; ++i) {
      dd* const ri = G + (size_t)i * n;
      for (int j = j0; j < j1; ++j) ri[j] = dd_mul(dd_dot_sub(ri[j], ri + j0, G + (size_t)j * n + j0, j - j0), inv[j - j0]);
      dd* const t = T + (size_t)(i - j1) * wb;
      for (int j = 0; j < wb; ++j) t[j] = ri[j0 + j];
    }
    if (use_syrk) {
      // S = T T^T: T, row-major with rows of wb numbers, is a wb x nt matrix stored by columns
      syrk_tiles::syrk(T, (long)wb, nt, S.data());
      const dd* const Sp = S.data();
#pragma omp parallel for schedule(dynamic, 16) num_threads(nth) if (par)
      for (int c2 = 0; c2 < nt; ++c2) {
        dd* const row = G + (size_t)(j1 + c2) * n + j1;
        const dd* const s = Sp + (size_t)c2 * nt;
        for (int c1 = 0; c1 <= c2; ++c1) row[c1] = dd_sub(row[c1], s[c1]);
      }
    } else {
      for (int c2 = 0; c2 < nt; ++c2) {
        dd* const row = G + (size_t)(j1 + c2) * n + j1;
        for (int c1 = 0; c1 <= c2; ++c1) row[c1] = dd_dot_sub(row[c1], T + (size_t)c2 * wb, T + (size_t)c1 * wb, wb);
      }
    }
  }
  return true;
}

// Bound on the condition number of C = corr(G) = Ls Ls^T, Ls = diag(gd)^-1/2 Lc, from the inverse of Lc computed in
// double precision:  cond(C) <= |C| |Ls^-1|^2 <= (1 + delta) min(|W|_F^2, |W|_1 |W|_inf),  W = Lc^-1 diag(gd)^1/2.
// The columns of W are independent (forward substitutions by columns, unit-stride updates); the norms are then
// summed in a fixed order, so the bound, and the decision taken from it, do not depend on the threads.
inline double cond_bound(const dd* Lc, const int n, const std::vector<double>& gd, const double delta, const int nth,
                         const bool par) {
  ABuf<double> Lcol((size_t)n * n), W((size_t)n * n);   // column-major: column k, rows i >= k, at k*n + i
  double* const lc = Lcol.get();
  double* const w = W.get();
#pragma omp parallel num_threads(nth) if (par)
  {
#pragma omp for schedule(static)
    for (int k = 0; k < n; ++k)
      for (int i = k; i < n; ++i) lc[(size_t)k * n + i] = Lc[(size_t)i * n + k].hi;
#pragma omp for schedule(dynamic, 8)
    for (int j = 0; j < n; ++j) {
      double* const x = w + (size_t)j * n;
      const double sq = std::sqrt(gd[(size_t)j]);
      for (int i = j + 1; i < n; ++i) x[i] = 0.0;
      x[j] = sq;
      for (int k = j; k < n; ++k) {
        const double* const col = lc + (size_t)k * n;
        const double xk = x[k] / col[k];
        x[k] = xk;
        const double f = -xk;
        QRP_SIMD
        for (int i = k + 1; i < n; ++i) x[i] = std::fma(f, col[i], x[i]);
      }
    }
  }
  std::vector<double> rowsum((size_t)n, 0.0);
  double fro = 0.0, colmax = 0.0;
  for (int j = 0; j < n; ++j) {
    const double* const x = w + (size_t)j * n;
    double cs = 0.0;
    for (int i = j; i < n; ++i) {
      const double a = std::fabs(x[i]);
      const double a2 = a * a;
      cs = cs + a;
      fro = fro + a2;
      rowsum[(size_t)i] = rowsum[(size_t)i] + a;
    }
    colmax = cs > colmax ? cs : colmax;
  }
  double rowmax = 0.0;
  for (int i = 0; i < n; ++i) rowmax = rowsum[(size_t)i] > rowmax ? rowsum[(size_t)i] : rowmax;
  const double w2 = std::min(fro, rowmax * colmax);
  const double kappa = (1.0 + delta) * w2;
  return kappa == kappa ? kappa : std::numeric_limits<double>::infinity();
}


// =====================================================================================================
// 5. Tests of the finished factor: triangular solves and products with A in double-double
// =====================================================================================================
inline dd dd_div(const dd& a, const dd& b) {
  const double q1 = a.hi / b.hi;
  dd r = dd_sub(a, dd_mul(b, dd(q1)));
  const double q2 = r.hi / b.hi;
  r = dd_sub(r, dd_mul(b, dd(q2)));
  const double q3 = r.hi / b.hi;
  return dd_add(dd_norm(q1, q2), dd(q3));
}
// x[0 .. jlast] := T^-1 x[0 .. jlast] for the leading block of T (upper triangular, n x n row-major)
inline void back_solve(const dd* T, const int n, const int jlast, dd* x) {
  for (int p = jlast; p >= 0; --p) {
    const dd* const row = T + (size_t)p * n;
    const dd s = dd_dot_sub(x[p], row + p + 1, x + p + 1, jlast - p);
    x[p] = dd_div(s, row[p]);
  }
}
// x := T^-T x, along the rows of T
inline void forward_solve_t(const dd* T, const int n, dd* x) {
  for (int k = 0; k < n; ++k) {
    const dd* const row = T + (size_t)k * n;
    const dd hk = dd_div(x[k], row[k]);
    x[k] = hk;
    const dd nh(-hk.hi, -hk.lo);
    for (int j = k + 1; j < n; ++j) x[j] = dd_add(x[j], dd_mul(row[j], nh));
  }
}
// log2(x) for x > 0, finite, from additions, multiplications and divisions only (error below 1e-13): the decisions
// of the routine must not depend on the logarithm of a C library
inline double det_log2(const double x) {
  int e = 0;
  double f = std::frexp(x, &e);   // x = f 2^e, 1/2 <= f < 1, exact
  if (f < 0.70710678118654752) { f = f * 2.0; e = e - 1; }
  const double t = (f - 1.0) / (f + 1.0);
  const double t2 = t * t;
  double p = 1.0 / 17.0;
  p = std::fma(p, t2, 1.0 / 15.0);
  p = std::fma(p, t2, 1.0 / 13.0);
  p = std::fma(p, t2, 1.0 / 11.0);
  p = std::fma(p, t2, 1.0 / 9.0);
  p = std::fma(p, t2, 1.0 / 7.0);
  p = std::fma(p, t2, 1.0 / 5.0);
  p = std::fma(p, t2, 1.0 / 3.0);
  p = std::fma(p, t2, 1.0);
  const double l = t * p;
  const double r = l * 2.8853900817779268;   // 2 / ln 2
  return (double)e + r;
}
// n signs from a fixed generator (splitmix64)
inline void sign_vector(const std::uint64_t seed, const int n, double* z) {
  std::uint64_t st = 0x9E3779B97F4A7C15ULL * (seed + 1);
  for (int j = 0; j < n; ++j) {
    st += 0x9E3779B97F4A7C15ULL;
    std::uint64_t w = st;
    w = (w ^ (w >> 30)) * 0xBF58476D1CE4E5B9ULL;
    w = (w ^ (w >> 27)) * 0x94D049BB133111EBULL;
    w = w ^ (w >> 31);
    z[j] = (w >> 63) ? 1.0 : -1.0;
  }
}
// One step of a double-double sum of products: (sh, sl) += (ah, al) * (bh, bl)
#define QRP_DD_FMA(ah, al, bh, bl, sh, sl)                    \
  {                                                           \
    const double p_ = (ah) * (bh);                            \
    double e_ = std::fma((ah), (bh), -p_);                    \
    e_ = std::fma((ah), (bl), e_);                            \
    e_ = std::fma((al), (bh), e_);                            \
    const double H_ = (sh);                                   \
    const double s_ = H_ + p_;                                \
    const double z_ = s_ - H_;                                \
    const double t_ = (H_ - (s_ - z_)) + (p_ - z_);           \
    const double v_ = (sl) + t_;                              \
    const double w_ = v_ + e_;                                \
    const double hi_ = s_ + w_;                               \
    const double y_ = hi_ - s_;                               \
    (sl) = (s_ - (hi_ - y_)) + (w_ - y_);                     \
    (sh) = hi_;                                               \
  }
// y = A u (A: m x n column-major).  Every y[i] takes the columns in their order: the same bits for any number of threads.
inline void mat_vec(const dd* A, const long m, const int n, const dd* u, dd* y, const int nth, const bool par) {
  const long CH = 512;
  const long nch = (m + CH - 1) / CH;
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
  for (long c = 0; c < nch; ++c) {
    const long i0 = c * CH, i1 = std::min(m, i0 + CH);
    double yh[512], yl[512];
    const long len = i1 - i0;
    for (long i = 0; i < len; ++i) { yh[i] = 0.0; yl[i] = 0.0; }
    for (int j = 0; j < n; ++j) {
      const double uh = u[j].hi, ul = u[j].lo;
      if (uh == 0.0 && ul == 0.0) continue;
      const dd* const col = A + (size_t)j * m + i0;
      QRP_SIMD
      for (long i = 0; i < len; ++i) QRP_DD_FMA(col[i].hi, col[i].lo, uh, ul, yh[i], yl[i])
    }
    for (long i = 0; i < len; ++i) y[i0 + i] = dd(yh[i], yl[i]);
  }
}
// g = A^T y, every g[j] with eight chains over the rows, combined in a fixed order
inline void mat_tvec(const dd* A, const long m, const int n, const dd* y, dd* g, const int nth, const bool par) {
#pragma omp parallel for schedule(dynamic, 4) num_threads(nth) if (par)
  for (int j = 0; j < n; ++j) {
    const dd* const col = A + (size_t)j * m;
    double sh[8], sl[8];
    for (int l = 0; l < 8; ++l) { sh[l] = 0.0; sl[l] = 0.0; }
    long i = 0;
    for (; i + 8 <= m; i += 8) {
      const dd* const a = col + i;
      const dd* const b = y + i;
      QRP_SIMD
      for (int l = 0; l < 8; ++l) QRP_DD_FMA(a[l].hi, a[l].lo, b[l].hi, b[l].lo, sh[l], sl[l])
    }
    for (int l = 0; i < m; ++i, ++l) QRP_DD_FMA(col[i].hi, col[i].lo, y[i].hi, y[i].lo, sh[l], sl[l])
    const dd s01 = dd_add(dd(sh[0], sl[0]), dd(sh[1], sl[1])), s23 = dd_add(dd(sh[2], sl[2]), dd(sh[3], sl[3]));
    const dd s45 = dd_add(dd(sh[4], sl[4]), dd(sh[5], sl[5])), s67 = dd_add(dd(sh[6], sl[6]), dd(sh[7], sl[7]));
    g[j] = dd_add(dd_add(s01, s23), dd_add(s45, s67));
  }
}

// D[j] = norm of column j of the leading parts of T (upper triangular, n x n row-major); false if one is not
// positive and finite.  sdet = the largest |T[k][j]| / T[j][j], k < j: every sensitivity s[k][j] (below) is at least
// |T[k][j]| / T[j][j], so this is a lower bound of the largest sensitivity that owes nothing to a random vector.
inline bool column_norms(const dd* T, const int n, std::vector<double>& D, double& sdet) {
  D.assign((size_t)n, 0.0);
  std::vector<double> cm((size_t)n, 0.0);   // largest |entry| above the diagonal
  for (int k = 0; k < n; ++k) {
    const dd* const row = T + (size_t)k * n;
    D[(size_t)k] = std::fma(row[k].hi, row[k].hi, D[(size_t)k]);
    for (int j = k + 1; j < n; ++j) {
      const double a = std::fabs(row[j].hi);
      D[(size_t)j] = std::fma(a, a, D[(size_t)j]);
      cm[(size_t)j] = a > cm[(size_t)j] ? a : cm[(size_t)j];
    }
  }
  sdet = 0.0;
  for (int j = 0; j < n; ++j) {
    D[(size_t)j] = std::sqrt(D[(size_t)j]);
    if (!(D[(size_t)j] > 0.0) || !(D[(size_t)j] <= DBL_MAX)) return false;
    const double d = T[(size_t)j * n + j].hi;
    if (!(d > 0.0)) return false;
    const double r = cm[(size_t)j] / d;
    if (!(r <= DBL_MAX)) return false;
    sdet = r > sdet ? r : sdet;
  }
  return true;
}

// The growth of the solves of a pass.  Column j of the scaled matrix is a_j = x_j + sum_{k < j} x_k U[k][j], where
// the x_k are the columns of the corrected rows X; the rounding errors of the solves are of the size of 2^-106
// times these terms.  With gd[k] = |x_k|^2 (the diagonal of G = X^T X) and D[j] = |a_j| (the norm of column j of
// the factor),
//     gamma_j^2 = (gd[j] + sum_{k < j} gd[k] U[k][j]^2) / D[j]^2
// is the sum of the squares of all the terms of column j over the square of what they add up to: 1 when the
// columns of X are orthogonal, about 1 whenever the rough factor is a factor of the leading doubles of A (also
// when A is so ill-conditioned that X is far from orthonormal: the long columns of X then carry small weights), and
// thousands to billions when the rough factor is useless and the solves cancel.  Returns the largest gamma_j.
inline double solve_growth(const std::vector<double>& gd, const UPack& U, const double* D, const int n) {
  std::vector<double> g2((size_t)U.NB * QRP_W, 0.0);
  for (int j = 0; j < n; ++j) g2[(size_t)j] = gd[(size_t)j];
  for (int jb = 0; jb < U.NB; ++jb)
    for (int kb = 0; kb <= jb; ++kb) {
      if (U.ratio(kb, jb) < 0.0) continue;   // a panel of zeros
      const double* const P = U.panel(kb, jb);
      double* const dst = g2.data() + (size_t)jb * QRP_W;
      for (int r = 0; r < QRP_W; ++r) {
        const int k = kb * QRP_W + r;
        if (k >= n) break;
        const double gk = gd[(size_t)k];
        const double* const row = P + (size_t)r * QRP_W;   // zero at and before the diagonal and beyond the last column
        for (int l = 0; l < QRP_W; ++l) {
          const double t = gk * row[l];
          dst[l] = std::fma(t, row[l], dst[l]);
        }
      }
    }
  double gmax = 0.0;
  for (int j = 0; j < n; ++j) {
    const double g = std::sqrt(g2[(size_t)j]) / D[j];
    if (!(g <= DBL_MAX)) return std::numeric_limits<double>::infinity();
    gmax = g > gmax ? g : gmax;
  }
  return gmax;
}

// sum_i (x[i] y[i])^2, four chains in a fixed order
QRP_INLINE double dotsq4(const double* x, const double* y, const int len) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 4 <= len; i += 4) {
    const double a0 = x[i] * y[i], a1 = x[i + 1] * y[i + 1], a2 = x[i + 2] * y[i + 2], a3 = x[i + 3] * y[i + 3];
    s0 = std::fma(a0, a0, s0);
    s1 = std::fma(a1, a1, s1);
    s2 = std::fma(a2, a2, s2);
    s3 = std::fma(a3, a3, s3);
  }
  for (; i < len; ++i) {
    const double a0 = x[i] * y[i];
    s0 = std::fma(a0, a0, s0);
  }
  const double sa = s0 + s1, sb = s2 + s3;
  return sa + sb;
}
// An upper bound of the largest sensitivity among the entries of column j of the inverse of T, from a solve in double
// precision.  Th: the leading parts of T (upper triangular, n x n row-major doubles).  The computed solution yh of
// T y = e_j satisfies |y - yh| <= g |T^-1| |T| |yh| with g = (2 (j + 1) + 4) 2^-53 (the classical bound for
// substitution; the factor 2 and the 4 cover the rounding of this bound and the trailing parts of T).  With nu[l]
// the norm of row l of T,
//     (|T^-1| |T| |yh|)[p]  <=  rho[p] sqrt(j + 1) |yh|_2,     rho[p] = norm of row p of T^-1 diag(nu),
// by the Cauchy-Schwarz inequality; rho, the row norms of the inverse of T with unit ROWS, is given by the caller
// (estimated with sign vectors in double-double, with a factor 4 of safety).  So every |y[p]| is at most
// yb[p] = |yh[p]| + g sqrt(j + 1) |yh|_2 rho[p], and every sensitivity of the column at most
// sqrt(sum_{p >= k} (T[k][p] yb[p])^2).  The bound is close to the truth when T is well conditioned or ill-conditioned
// through the sizes of its rows (the usual case here), and useless when rho is of the order of 2^40 and more; the
// caller then computes the column in double-double.  y, yb: n doubles each.
inline double screen_column(const double* Th, const double* rho, const int n, const int j, double* y, double* yb) {
  y[j] = 1.0 / Th[(size_t)j * n + j];
  for (int p = j - 1; p >= 0; --p) {
    const double* const row = Th + (size_t)p * n;
    const double s = qr_dot(row + p + 1, y + p + 1, j - p);
    y[p] = -s / row[p];
  }
  const double nrm = std::sqrt(qr_dot(y, y, j + 1));
  const double g0 = (2.0 * (double)(j + 1) + 4.0) * 0x1p-53;
  const double g1 = g0 * std::sqrt((double)(j + 1));
  const double g = g1 * nrm;
  for (int p = 0; p <= j; ++p) yb[p] = std::fma(g, rho[p], std::fabs(y[p]));
  double best = 0.0;
  for (int k = 0; k < j; ++k) {
    const double v = dotsq4(Th + (size_t)k * n + k, yb + k, j - k + 1);
    if (!(v <= best)) best = v == v ? v : std::numeric_limits<double>::infinity();
  }
  return std::sqrt(best) * (1.0 + 0x1p-30);
}

// The structure of the error of a triangular factor T (upper triangular, n x n row-major).
//
// If every entry of T had an independent relative error eps, the entry (k, j) of E = T T^^-1 - I would be of the size
//     eps * s[k][j],     s[k][j]^2 = sum_{p = k .. j} (T[k][p] Y[p][j])^2,     Y = T^-1,
// and this is how the rounding errors of a routine that works with 106 bits reach E.  The column norms of s are the
// column norms of the inverse of T with unit columns.
//
// 1. Which columns of s are examined.  QRP_JL sign vectors give all column norms within a factor of about two
//    (one triangular solve each); a column's estimate is never taken below its pivot ratio (norm over pivot), which
//    is certain.  The columns within a factor 8 of the largest estimate (at most QRP_CAND_MAX) and the QRP_PIV_CAND
//    columns with the weakest pivots (chosen without random vectors) are computed in double-double, one triangular
//    solve each.  Every other column that could hold a sensitivity above the largest found (QRP_COVER_SLACK times
//    its estimate exceeds it) gets an upper bound of its sensitivities from a solve in double precision with the
//    classical error bound of substitution (screen_column); the columns that this bound does not settle are computed in double-double
//    too (QRP_CAND_EXTRA can limit their number; then covered = false and the routine returns false when columns
//    remain).  smax is the largest sensitivity found, and not less than the bound of column_norms.
//
// 2. The score.  The comparison with the present loop is a comparison of two largest entries of two matrices of
//    rounding errors.  The present loop computes row k of the factor by products of the columns of A with column k
//    of the orthogonal factor, q_k; its rounding errors in row k are independent of those in the other rows, but the
//    entries of one row share them.  So what counts is the number of ROWS that hold an entry within a factor 4 of
//    smax, and only rows in which the present loop does make rounding errors: when the entries of q_k are plus or
//    minus its largest entry times powers of two (one row of A far above all others; equal rows; columns of signs),
//    the products with q_k can be exact and the present loop can be exact where this routine is not.  For the rows of
//    the largest entries (at most QRP_ROWS_MAX, the best first) q_k is computed in double precision from the
//    corrected rows Xb (mrows x n column-major) and their Cholesky factor Lc (lower triangular n x n row-major); a
//    row counts if at least QRP_GENERIC_MIN of q_k, relative to the square of its largest entry, lies in entries
//    that are not that entry times a power of two.  Each row that counts adds
//        3.3 + min(4, log2(P_k) / 2) - log2(smax / (its largest sensitivity))        bits,
//    P_k = (sum_i q_ik^2)^2 / sum_i q_ik^4 the number of rows of A over which q_k is spread (the errors of the
//    present loop grow with it, measured: NOTES.md).  The score is a cautious estimate of -log2 of the probability
//    that the present loop comes out 8 times below this routine by chance.
struct Sens {
  double smax = 1.0, smax_ex = 1.0, cmax = 1.0, score = 1e9, ptop_min = 0.0, wmin = 0.0;
  long ntop = 0;
  int cols_dd = 0, cols_screened = 0, rows_examined = 0, rows_generic = 0;
  bool ok = true;        // false: something is not finite
  bool covered = true;   // false: columns that could hold a larger sensitivity were not examined
};
inline Sens sensitivity(const dd* T, const int n, const double* Dp, const double sdet, const dd* Xb, const long mrows,
                        const dd* Lc, const int nth, const bool par) {
  Sens S;
  const double inf_ = std::numeric_limits<double>::infinity();
  // ---- column norms of the inverse of T with unit columns, estimated: (D T^-1)^T z = T^-T (D z) ----
  std::vector<dd> hv((size_t)QRP_JL * n);
  dd* const hvp = hv.data();
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (par)
  for (int q = 0; q < QRP_JL; ++q) {
    std::vector<double> z((size_t)n);
    sign_vector(100 + (std::uint64_t)q, n, z.data());
    dd* const x = hvp + (size_t)q * n;
    for (int j = 0; j < n; ++j) x[j] = dd(z[(size_t)j] * Dp[j]);
    forward_solve_t(T, n, x);
  }
  std::vector<double> c2((size_t)n, 0.0), cest((size_t)n, 0.0), piv((size_t)n, 0.0);
  for (int q = 0; q < QRP_JL; ++q)
    for (int j = 0; j < n; ++j) {
      const double v = hv[(size_t)q * n + j].hi;
      c2[(size_t)j] = std::fma(v, v, c2[(size_t)j]);
    }
  std::vector<int> order((size_t)n), porder((size_t)n);
  for (int j = 0; j < n; ++j) {
    order[(size_t)j] = j;
    porder[(size_t)j] = j;
    if (!(c2[(size_t)j] <= DBL_MAX)) { S.ok = false; return S; }
    piv[(size_t)j] = Dp[j] / T[(size_t)j * n + j].hi;   // the norm of column j of the inverse with unit columns is at least this
    if (!(piv[(size_t)j] <= DBL_MAX)) { S.ok = false; return S; }
    const double e = std::sqrt(c2[(size_t)j] / (double)QRP_JL);
    cest[(size_t)j] = e > piv[(size_t)j] ? e : piv[(size_t)j];   // the estimate, and never less than what is certain
  }
  std::sort(order.begin(), order.end(), [&](int a, int b) { return cest[(size_t)a] > cest[(size_t)b] || (cest[(size_t)a] == cest[(size_t)b] && a < b); });
  std::sort(porder.begin(), porder.end(), [&](int a, int b) { return piv[(size_t)a] > piv[(size_t)b] || (piv[(size_t)a] == piv[(size_t)b] && a < b); });

  // ---- columns of the inverse in double-double, and the sensitivities of their entries ----
  std::vector<int> cols;            // the columns examined, in the order of examination
  std::vector<double> sk, cex;      // sk[c*n + k] = s[k][cols[c]] (k < cols[c]); cex[c] = norm of that column of the inverse with unit columns
  std::vector<char> done((size_t)n, 0);
  double smax_ex = 1.0, cmax = 1.0;
  bool finite = true;
  auto examine = [&](const std::vector<int>& batch) {
    const size_t base = cols.size();
    cols.insert(cols.end(), batch.begin(), batch.end());
    sk.resize(cols.size() * (size_t)n, 0.0);
    cex.resize(cols.size(), 0.0);
    double* const skp = sk.data();
    double* const cexp_ = cex.data();
    const int* const cp = cols.data();
    const int nb = (int)batch.size();
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (par)
    for (int c = 0; c < nb; ++c) {
      const size_t at = base + (size_t)c;
      const int j = cp[at];
      std::vector<dd> y((size_t)j + 1, dd(0.0));
      y[(size_t)j] = dd(1.0);
      back_solve(T, n, j, y.data());
      double cs = 0.0;
      for (int p = 0; p <= j; ++p) {
        const double v = Dp[p] * y[(size_t)p].hi;
        cs = std::fma(v, v, cs);
      }
      cexp_[at] = std::sqrt(cs);
      for (int k = 0; k < j; ++k) {
        const dd* const row = T + (size_t)k * n;
        double s2 = 0.0;
        for (int p = k; p <= j; ++p) {
          const double v = row[p].hi * y[(size_t)p].hi;
          s2 = std::fma(v, v, s2);
        }
        skp[at * (size_t)n + k] = std::sqrt(s2);
      }
    }
    for (size_t at = base; at < cols.size(); ++at) {
      if (!(cex[at] <= DBL_MAX)) finite = false;
      cmax = cex[at] > cmax ? cex[at] : cmax;
      for (int k = 0; k < cols[at]; ++k) {
        const double v = sk[at * (size_t)n + k];
        if (!(v <= DBL_MAX)) finite = false;
        smax_ex = v > smax_ex ? v : smax_ex;
      }
      done[(size_t)cols[at]] = 1;
    }
  };
  {
    std::vector<int> batch;
    while ((int)batch.size() < n && (int)batch.size() < QRP_CAND_MAX && cest[(size_t)order[batch.size()]] * 8.0 >= cest[(size_t)order[0]])
      batch.push_back(order[batch.size()]);
    for (int q = 0; q < n && q < QRP_PIV_CAND; ++q) {   // the columns with the weakest pivots, whatever their estimates
      const int j = porder[(size_t)q];
      if (std::find(batch.begin(), batch.end(), j) == batch.end()) batch.push_back(j);
    }
    examine(batch);
  }
  if (!finite) { S.ok = false; return S; }
  const double slack = (double)QRP_COVER_SLACK;
  const double floor_ = (double)QRP_SENS_FLOOR;
  // the largest estimate among the columns not examined, times the slack (0: none left)
  auto open_bound = [&]() -> double {
    for (int pos = 0; pos < n; ++pos)
      if (!done[(size_t)order[(size_t)pos]]) return cest[(size_t)order[(size_t)pos]] * slack;
    return 0.0;
  };
  const bool small_all = !(smax_ex > floor_) && !(sdet > floor_) && !(open_bound() > floor_);
  if (!small_all) {
    // every column not examined that could hold an entry above the largest found
    std::vector<int> U;
    for (int j = 0; j < n; ++j)
      if (!done[(size_t)j] && cest[(size_t)j] * slack > smax_ex) U.push_back(j);
    if (!U.empty()) {
      ABuf<double> Th((size_t)n * n);
      double* const th = Th.get();
      std::vector<double> nu((size_t)n, 0.0), rho((size_t)n, 0.0);
      double* const nup = nu.data();
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
      for (int k = 0; k < n; ++k) {
        double* const row = th + (size_t)k * n;
        const dd* const src = T + (size_t)k * n;
        for (int j = 0; j < k; ++j) row[j] = 0.0;
        for (int j = k; j < n; ++j) row[j] = src[j].hi;
        nup[k] = std::sqrt(qr_dot(row + k, row + k, n - k));
      }
      // the row norms of the inverse of T with unit rows, estimated: T^-1 (nu z)
      std::vector<dd> bv((size_t)QRP_JL * n);
      dd* const bvp = bv.data();
#pragma omp parallel for schedule(dynamic, 1) num_threads(nth) if (par)
      for (int q = 0; q < QRP_JL; ++q) {
        std::vector<double> z((size_t)n);
        sign_vector(300 + (std::uint64_t)q, n, z.data());
        dd* const x = bvp + (size_t)q * n;
        for (int j = 0; j < n; ++j) x[j] = dd(z[(size_t)j] * nup[j]);
        back_solve(T, n, n - 1, x);
      }
      for (int q = 0; q < QRP_JL; ++q)
        for (int j = 0; j < n; ++j) {
          const double v = bv[(size_t)q * n + j].hi;
          rho[(size_t)j] = std::fma(v, v, rho[(size_t)j]);
        }
      for (int j = 0; j < n; ++j) {
        if (!(rho[(size_t)j] <= DBL_MAX)) finite = false;
        rho[(size_t)j] = 4.0 * std::sqrt(rho[(size_t)j] / (double)QRP_JL);
      }
      const int nu_ = (int)U.size();
      std::vector<double> sup((size_t)n, inf_);   // per column: the bound of its sensitivities (infinity: none)
      double* const supp = sup.data();
      const int* const Up = U.data();
      const double* const rhop = rho.data();
#pragma omp parallel num_threads(nth) if (par)
      {
        std::vector<double> y((size_t)n), yb((size_t)n);
#pragma omp for schedule(dynamic, 4)
        for (int c = 0; c < nu_; ++c) supp[Up[c]] = screen_column(th, rhop, n, Up[c], y.data(), yb.data());
      }
      S.cols_screened = nu_;
      // the columns that the bound does not settle, in double-double, the largest estimates first
      for (;;) {
        std::vector<int> batch;
        for (int pos = 0; pos < n && (int)batch.size() < 16; ++pos) {
          const int j = order[(size_t)pos];
          if (done[(size_t)j]) continue;
          if (!(cest[(size_t)j] * slack > smax_ex)) break;   // this one and all after it cannot hold a larger entry
          if (sup[(size_t)j] <= smax_ex) continue;           // proven not to hold one
          batch.push_back(j);
        }
        if (batch.empty()) break;
        if ((long)cols.size() + (long)batch.size() > (long)QRP_CAND_MAX + QRP_PIV_CAND + (long)QRP_CAND_EXTRA) { S.covered = false; break; }
        examine(batch);
        if (!finite) break;
      }
    }
  }
  if (!finite) { S.ok = false; return S; }
  double smax = smax_ex;
  smax = sdet > smax ? sdet : smax;
  S.smax = smax;
  S.smax_ex = smax_ex;
  S.cmax = cmax;
  S.cols_dd = (int)cols.size();
  // ---- the entries within a factor 4 of the largest, and the best of each row ----
  std::vector<double> rowts((size_t)n, inf_);   // per row of the factor: smallest log2(smax / s) among its entries
  long ntop = 0;
  for (size_t at = 0; at < cols.size(); ++at)
    for (int k = 0; k < cols[at]; ++k) {
      const double v = sk[at * (size_t)n + k];
      if (v * 4.0 >= smax) {
        ++ntop;
        const double t = det_log2(smax / v);
        if (t < rowts[(size_t)k]) rowts[(size_t)k] = t;
      }
    }
  S.ntop = ntop;
  if (!(smax > floor_)) return S;   // score stays 1e9: nothing to examine
  std::vector<int> rows;
  for (int k = 0; k < n; ++k)
    if (rowts[(size_t)k] < inf_) rows.push_back(k);
  std::sort(rows.begin(), rows.end(), [&](int a, int b) { return rowts[(size_t)a] < rowts[(size_t)b] || (rowts[(size_t)a] == rowts[(size_t)b] && a < b); });
  if ((int)rows.size() > QRP_ROWS_MAX) rows.resize((size_t)QRP_ROWS_MAX);
  const int nk = (int)rows.size();
  S.rows_examined = nk;
  S.score = 0.0;
  if (nk == 0) return S;
  // ---- the columns k of the orthogonal factor Q = Xb Lc^-T for these rows, in double precision ----
  std::vector<double> Y((size_t)n * nk, 0.0);   // column q: Lc^-T e_k
  int kmax = 0;
  for (int q = 0; q < nk; ++q) {
    const int k = rows[(size_t)q];
    kmax = k > kmax ? k : kmax;
    double* const y = Y.data() + (size_t)q * n;
    for (int p = k; p >= 0; --p) {
      double acc = p == k ? 1.0 : 0.0;
      for (int r = p + 1; r <= k; ++r) acc = std::fma(-Lc[(size_t)r * n + p].hi, y[r], acc);
      y[p] = acc / Lc[(size_t)p * n + p].hi;
    }
  }
  const long CH = 256;
  const long nch = (mrows + CH - 1) / CH;
  std::vector<double> V((size_t)mrows * nk);               // V[q*mrows + i] = q_ik, k = rows[q]
  std::vector<double> part((size_t)nch * nk * 3, 0.0);     // per chunk of rows and column: sum q^2, sum q^4, largest |q|
  double* const Vp = V.data();
  double* const partp = part.data();
  const double* const Yp = Y.data();
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
  for (long c = 0; c < nch; ++c) {
    const long i0 = c * CH, i1 = std::min(mrows, i0 + CH);
    const long len = i1 - i0;
    for (int q = 0; q < nk; ++q) {
      double* const dst = Vp + (size_t)q * mrows + i0;
      for (long i = 0; i < len; ++i) dst[i] = 0.0;
    }
    for (int p = 0; p <= kmax; ++p) {
      const dd* const col = Xb + (size_t)p * mrows + i0;
      for (int q = 0; q < nk; ++q) {
        const double yp = Yp[(size_t)q * n + p];
        if (yp == 0.0) continue;
        double* const dst = Vp + (size_t)q * mrows + i0;
        for (long i = 0; i < len; ++i) dst[i] = std::fma(col[i].hi, yp, dst[i]);
      }
    }
    for (int q = 0; q < nk; ++q) {
      const double* const v = Vp + (size_t)q * mrows + i0;
      double s2 = 0.0, s4 = 0.0, vm = 0.0;
      for (long i = 0; i < len; ++i) {
        const double a = std::fabs(v[i]);
        const double v2 = a * a;
        s2 = s2 + v2;
        s4 = std::fma(v2, v2, s4);
        if (!(a <= vm)) vm = a == a ? a : inf_;
      }
      partp[((size_t)c * nk + q) * 3] = s2;
      partp[((size_t)c * nk + q) * 3 + 1] = s4;
      partp[((size_t)c * nk + q) * 3 + 2] = vm;
    }
  }
  std::vector<double> s2v((size_t)nk, 0.0), s4v((size_t)nk, 0.0), vmax((size_t)nk, 0.0);
  for (int q = 0; q < nk; ++q)
    for (long c = 0; c < nch; ++c) {
      s2v[(size_t)q] = s2v[(size_t)q] + part[((size_t)c * nk + q) * 3];
      s4v[(size_t)q] = s4v[(size_t)q] + part[((size_t)c * nk + q) * 3 + 1];
      const double vm = part[((size_t)c * nk + q) * 3 + 2];
      if (!(vm <= vmax[(size_t)q])) vmax[(size_t)q] = vm;
    }
  // the part of each column that is NOT its largest entry times a power of two
  std::vector<double> wpart((size_t)nch * nk, 0.0);
  double* const wpp = wpart.data();
  const double* const vmp = vmax.data();
  const double tol = (double)QRP_POW2_TOL;
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
  for (long c = 0; c < nch; ++c) {
    const long i0 = c * CH, i1 = std::min(mrows, i0 + CH);
    const long len = i1 - i0;
    for (int q = 0; q < nk; ++q) {
      const double vm = vmp[q];
      if (!(vm > 0.0) || !(vm <= DBL_MAX)) continue;
      int ev = 0;
      const double fv = std::frexp(vm, &ev);   // 1/2 <= fv < 1
      const double* const v = Vp + (size_t)q * mrows + i0;
      double w = 0.0;
      for (long i = 0; i < len; ++i) {
        const double a = std::fabs(v[i]);
        if (a == 0.0) continue;
        int ea = 0;
        const double fa = std::frexp(a, &ea);
        const double fr = fa / fv;               // in (1/2, 2); 1/2, 1 or 2 when a is vm times a power of two
        const double d1 = std::fabs(fr - 1.0);
        const double d2 = std::fabs(fr - 2.0) * 0.5;
        const double d3 = std::fabs(fr - 0.5) * 2.0;
        const double d12 = d1 < d2 ? d1 : d2;
        const double d = d12 < d3 ? d12 : d3;
        if (d > tol) w = std::fma(a, a, w);
      }
      wpp[(size_t)c * nk + q] = w;
    }
  }
  double score = 0.0, pmin = inf_, wmin = inf_;
  int ngen = 0;
  for (int q = 0; q < nk; ++q) {
    double w = 0.0;
    for (long c = 0; c < nch; ++c) w = w + wpart[(size_t)c * nk + q];
    const double vm = vmax[(size_t)q];
    const double s2 = s2v[(size_t)q], s4 = s4v[(size_t)q];
    const bool fin = vm > 0.0 && vm <= DBL_MAX && s2 <= DBL_MAX && s4 <= DBL_MAX && s4 > 0.0;
    const double wrel = fin ? w / (vm * vm) : 0.0;
    wmin = wrel < wmin ? wrel : wmin;
    double P = fin ? s2 * s2 / s4 : 1.0;
    if (!(P >= 1.0)) P = 1.0;
    pmin = P < pmin ? P : pmin;
    if (!fin || !(wrel >= (double)QRP_GENERIC_MIN)) continue;   // the present loop may make no rounding error in this row
    ++ngen;
    const double half = std::min(4.0, 0.5 * det_log2(P));
    score += 3.3 + half - rowts[(size_t)rows[(size_t)q]];
  }
  S.ptop_min = pmin;
  S.wmin = wmin < inf_ ? wmin : 0.0;
  S.rows_generic = ngen;
  S.score = score;
  return S;
}

// The probe of the finished factor against the matrix: T (upper triangular, n x n row-major) is the factor of
// A diag(sc) (A: m x n column-major, sc: powers of two).  For QRP_PROBES sign vectors z,
//     t = T^-1 z,   y = A (sc t),   g = sc (A^T y),   w = T^-T g
// in double-double, and the largest |w_j - z_j| is returned (infinity if anything is not finite).  With T = (I + E) T^
// this is |(E + E^T) z| plus what the four operations leave themselves, which is of the size of 2^-106 times the
// sensitivity of T: the probe cannot tell an error of that size from a correct factor, but it does not depend
// on anything the routine estimated.
inline double probe(const dd* A, const long m, const int n, const double* sc, const dd* T, const int nth, const bool par) {
  std::vector<double> z((size_t)n);
  std::vector<dd> t((size_t)n), g((size_t)n), y((size_t)m);
  double worst = 0.0;
  for (int q = 0; q < QRP_PROBES; ++q) {
    sign_vector(200 + (std::uint64_t)q, n, z.data());
    for (int j = 0; j < n; ++j) t[(size_t)j] = dd(z[(size_t)j]);
    back_solve(T, n, n - 1, t.data());
    for (int j = 0; j < n; ++j) t[(size_t)j] = dd(t[(size_t)j].hi * sc[j], t[(size_t)j].lo * sc[j]);
    mat_vec(A, m, n, t.data(), y.data(), nth, par);
    mat_tvec(A, m, n, y.data(), g.data(), nth, par);
    for (int j = 0; j < n; ++j) g[(size_t)j] = dd(g[(size_t)j].hi * sc[j], g[(size_t)j].lo * sc[j]);
    forward_solve_t(T, n, g.data());
    for (int j = 0; j < n; ++j) {
      const dd d = dd_sub(g[(size_t)j], dd(z[(size_t)j]));
      const double a = std::fabs(d.hi);
      if (!(a <= DBL_MAX)) return std::numeric_limits<double>::infinity();
      worst = a > worst ? a : worst;
    }
  }
  return worst;
}

// =====================================================================================================
// 6. The routine
// =====================================================================================================
// Memory that a caller may keep between calls: the corrected rows X (m x n double-doubles) and, with rho > 0, the
// matrix [A; sqrt(rho) I].  Without it both are allocated and freed in every call.
struct Workspace {
  ABuf<dd> X, B;
  size_t xcap = 0, bcap = 0;
  dd* x(const size_t need) {
    if (need > xcap) { X.alloc(need); xcap = need; }
    return X.get();
  }
  dd* b(const size_t need) {
    if (need > bcap) { B.alloc(need); bcap = need; }
    return B.get();
  }
};

inline bool qr_core(const dd* A, const long m, const int n, dd* L, Info& inf, const Opt& opt, Workspace& ws) {
  double tprev = omp_get_wtime();
  auto lap = [&](int slot) {
    const double t = omp_get_wtime();
    inf.t[slot] += t - tprev;
    tprev = t;
  };
  if (!fp_environment_ok()) { inf.why = "floating-point environment (contraction, fma or rounding mode)"; return false; }
  const bool par = (double)m * (double)n * (double)n >= QRP_PAR_MIN;
  const int nth = par ? std::max(1, omp_get_max_threads()) : 1;
  const int NB = (n + QRP_W - 1) / QRP_W;

  // ---- columns: finite, not zero, exponent of the largest entry ----
  std::vector<int> cexp((size_t)n, 0);
  int bad = 0;
#pragma omp parallel for schedule(static) num_threads(nth) if (par) reduction(| : bad)
  for (int k = 0; k < n; ++k) {
    const dd* const c = A + (size_t)k * m;
    // the largest |hi| and the largest |lo| as bit patterns: a number that is not finite has all exponent bits set.
    // bn: an entry that is not a double-double, i.e. whose trailing part is not small against its leading part
    // (more than 2^-50 of it, or not zero next to a leading part that is zero; leading parts below 2^-959 are not
    // examined).  The arithmetic of this routine and of the present loop assumes proper double-doubles.
    std::uint64_t bh = 0, bl = 0, bn = 0;
#pragma omp simd reduction(max : bh, bl) reduction(| : bn)
    for (long i = 0; i < m; ++i) {
      std::uint64_t uh, ul;
      std::memcpy(&uh, &c[i].hi, sizeof uh);
      std::memcpy(&ul, &c[i].lo, sizeof ul);
      uh &= 0x7fffffffffffffffULL;
      ul &= 0x7fffffffffffffffULL;
      bh = uh > bh ? uh : bh;
      bl = ul > bl ? ul : bl;
      const std::uint64_t eh = uh >> 52, el = ul >> 52;
      const std::uint64_t lo_set = ul != 0 ? 1 : 0;
      const std::uint64_t hi_zero = uh == 0 ? 1 : 0;
      const std::uint64_t too_big = (eh >= 64 && el + 50 > eh) ? 1 : 0;
      bn |= lo_set & (hi_zero | too_big);
    }
    if (bh >= 0x7ff0000000000000ULL || bl >= 0x7ff0000000000000ULL || bh == 0) { bad |= 1; continue; }
    if (bn) { bad |= 2; continue; }
    double mx;
    std::memcpy(&mx, &bh, sizeof mx);
    const int e = std::ilogb(mx) + 1;   // mx = f 2^e, 1/2 <= f < 1
    if (e < -600 || e > 600) { bad |= 1; continue; }
    cexp[(size_t)k] = -e;
  }
  if (bad & 1) { inf.why = "a column that is zero, not finite or outside 2^-600 .. 2^600"; return false; }
  if (bad) { inf.why = "an entry that is not a proper double-double (its trailing part is too large for its leading part)"; return false; }
  lap(0);

  // ---- R0 in double precision ----
  const idx ld = round_up(n, 8);
  const int nchunk = qr_chunks(m, n);
  inf.chunks = nchunk;
  std::vector<ABuf<double>> Rs((size_t)nchunk);
  for (int c = 0; c < nchunk; ++c) Rs[(size_t)c].alloc((size_t)n * ld);
  std::vector<QrWork> qw((size_t)nth);
  for (int t = 0; t < nth; ++t) qw[(size_t)t].alloc(ld);
  // the triangle of the leading parts of A with its columns scaled by 2^ce, diagonal made positive.
  // Returns false if a pivot is zero or not finite; dmin: the smallest pivot relative to the norm of its column.
  auto factor_double = [&](const int* ce, const bool drop, long& dropped, double& dmin) -> bool {
    for (int t = 0; t < nth; ++t) qw[(size_t)t].dropped = 0;
    qr_double(A, m, n, ce, nchunk, ld, Rs, qw, nth, par, drop);
    dropped = 0;
    for (int t = 0; t < nth; ++t) dropped += qw[(size_t)t].dropped;
    double* const R = Rs[0].get();
    for (int k = 0; k < n; ++k) {
      double* const row = R + (idx)k * ld;
      const double d = row[k];
      if (d == 0.0 || !(std::fabs(d) <= DBL_MAX)) return false;
      if (d < 0.0)
        for (int j = k; j < n; ++j) row[j] = -row[j];
    }
    std::vector<double> cn((size_t)n, 0.0);
    for (int k = 0; k < n; ++k) {
      const double* const row = R + (idx)k * ld;
      for (int j = k; j < n; ++j) cn[(size_t)j] = std::fma(row[j], row[j], cn[(size_t)j]);
    }
    dmin = 1.0;
    for (int k = 0; k < n; ++k) {
      const double rel = R[(idx)k * ld + k] / std::sqrt(cn[(size_t)k]);
      if (!(rel > 0.0)) return false;
      dmin = rel < dmin ? rel : dmin;
    }
    return true;
  };
  {
    long dropped = 0;
    double dmin = 0.0;
    bool ok0 = factor_double(cexp.data(), !opt.no_drop, dropped, dmin);
    // rows may be left out only while enough of them remain and the triangle keeps its rank
    if (dropped > 0 && (!ok0 || m - dropped < (long)QRP_KEEP_MIN * n || !(dmin >= (double)QRP_R0_PIVOT_MIN))) {
      ok0 = factor_double(cexp.data(), false, dropped, dmin);
      inf.redone_r0 = 1;
    }
    inf.rows_dropped = dropped;
    inf.dmin = dmin;
    if (!ok0) { inf.why = "no full column rank in double precision (a pivot of the rough factor is zero)"; return false; }
  }
  lap(1);

  const int mb = (int)std::max<long>(4, std::min<long>(QRP_MB, m / (4L * nth) + 1));
  std::vector<SubWork> sw((size_t)nth);
  for (int t = 0; t < nth; ++t) sw[(size_t)t].alloc(n, NB);
  std::vector<double> colscale0((size_t)n), lev((size_t)n * QRP_LEV_PROBES);
  std::vector<dd> G((size_t)n * n), Tb, S, T1((size_t)n * n), T2((size_t)n * n);
  std::vector<double> gd, Dn;
  std::vector<unsigned char> cheap_row((size_t)m, 0);
  {
    const int ntmax = std::max(0, n - std::min(n, QRP_CB));
    Tb.resize((size_t)std::max(1, ntmax) * QRP_CB);
    if (ntmax >= QRP_CHOL_SYRK_MIN) S.resize((size_t)ntmax * ntmax);
  }
  dd* const X = ws.x((size_t)m * n);
  dd* const Gp = G.data();
  dd* const T1p = T1.data();
  dd* const T2p = T2.data();
  const double thr = (double)QRP_LEV_C * (double)n / (double)m;   // squared norm of a small row
  const bool use_hi = !opt.no_hi && m >= (long)QRP_HI_ASPECT * n;
  UPack U0;
  Sens sens;
  bool have_sens = false;
  double rmin = 0.0, sdet = 0.0;
  ABuf<double> Rnext;                    // the rough factor of the second pass
  const double* rough = Rs[0].get();     // the rough factor of the pass: upper triangular, row-major with row length ld

  // ---- the passes: one, or two when the first is not accepted ----
  for (int pass = 0;; ++pass) {
    const bool use_cheap = pass == 0 && !opt.no_cheap;
    const bool want_lev = use_cheap || use_hi;
    if (!build_u(rough, ld, n, U0, nth, par)) { inf.why = "pivots of the rough factor out of range"; return false; }
    for (int j = 0; j < n; ++j) colscale0[(size_t)j] = std::ldexp(1.0, cexp[(size_t)j] - U0.e[(size_t)j]);
    if (want_lev) {
      // lev = diag(2^e) R^-1 Omega (R the rough factor), Omega: n x QRP_LEV_PROBES signs from a fixed generator.  A row
      // of the scaled matrix times lev is the corresponding row of A R^-1 (the rows of X up to a factor 2) times Omega.
      std::uint64_t st = 0x9E3779B97F4A7C15ULL;
      for (int j = 0; j < n; ++j)
        for (int q = 0; q < QRP_LEV_PROBES; ++q) {
          st += 0x9E3779B97F4A7C15ULL;
          std::uint64_t z = st;
          z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
          z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
          z = z ^ (z >> 31);
          lev[(size_t)j * QRP_LEV_PROBES + q] = (z >> 63) ? 1.0 : -1.0;
        }
      for (int j = n - 1; j >= 0; --j) {
        const double* const row = rough + (idx)j * ld;
        double* const yj = lev.data() + (size_t)j * QRP_LEV_PROBES;
        for (int p = j + 1; p < n; ++p) {
          const double f = -row[p];
          const double* const yp = lev.data() + (size_t)p * QRP_LEV_PROBES;
          for (int q = 0; q < QRP_LEV_PROBES; ++q) yj[q] = std::fma(f, yp[q], yj[q]);
        }
        const double d = row[j];
        for (int q = 0; q < QRP_LEV_PROBES; ++q) yj[q] = yj[q] / d;
      }
      for (int j = 0; j < n; ++j) {
        const double sc = std::ldexp(1.0, U0.e[(size_t)j]);
        for (int q = 0; q < QRP_LEV_PROBES; ++q) lev[(size_t)j * QRP_LEV_PROBES + q] *= sc;
      }
    }
    lap(2);

    // ---- X = A U^-1, G = X^T X, its Cholesky factor R1 ----
    inf.rows_cheap = 0;
    inf.rows_redone = 0;
    inf.rows_hi = 0;
    inf.cheap_true_max = 0.0;
    inf.cheap_share = 0.0;
    for (int t = 0; t < nth; ++t) {
      SubWork& w = sw[(size_t)t];
      w.nbx = w.nbs = w.nbq = w.ngx = w.nzero = w.ncheap = w.nredo = w.nhi = 0;
    }
    substitute(A, X, m, n, colscale0.data(), U0, want_lev ? lev.data() : nullptr, cheap_row.data(), sw, nth, par, mb,
               use_cheap, use_hi);
    for (int t = 0; t < nth; ++t) {
      inf.rows_cheap += sw[(size_t)t].ncheap;
      inf.rows_redone += sw[(size_t)t].nredo;
      inf.rows_hi += sw[(size_t)t].nhi;
    }
    lap(3);
    syrk_tiles::syrk(X, m, n, Gp);
    lap(4);
    inf.passes = pass + 1;
    double delta = 0.0;
    bool gok = true;
    gram_stats(Gp, n, gd, delta, gok);
    inf.delta[pass] = delta;
    {
      double g2 = 0.0;
      if (gok)
        for (int j = 0; j < n; ++j) g2 = gd[(size_t)j] > g2 ? gd[(size_t)j] : g2;
      inf.xlen[pass] = std::sqrt(g2);
    }
    if (!gok || !chol_blocked(Gp, n, Tb, S, nth, par)) {
      lap(5);
      inf.why = "the corrected rows have no Cholesky factor in double-double (the rough factor is useless, or the matrix has no rank)";
      return false;
    }
    lap(5);
    const double kappa = delta <= 0.5 ? (1.0 + delta) / (1.0 - delta) : cond_bound(Gp, n, gd, delta, nth, par);
    inf.kappa[pass] = kappa;
    inf.eg[pass] = (double)QRP_EPS_G * kappa;
    lap(6);

    // ---- the factor of this pass, R = R1 U (the factor of A diag(colscale0)), in T2 ----
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
    for (int k = 0; k < n; ++k)
      for (int j = k; j < n; ++j) T1p[(size_t)k * n + j] = Gp[(size_t)j * n + k];
    product(T1p, n, U0, T2p, sw, nth, par);
    {
      int notfinite = 0;
#pragma omp parallel for schedule(static) num_threads(nth) if (par) reduction(| : notfinite)
      for (int k = 0; k < n; ++k) {
        for (int j = k; j < n; ++j) {
          const dd& v = T2p[(size_t)k * n + j];
          if (!(std::fabs(v.hi) <= DBL_MAX) || !(std::fabs(v.lo) <= DBL_MAX)) notfinite |= 1;
        }
        if (!(T2p[(size_t)k * n + k].hi > 0.0)) notfinite |= 1;
      }
      if (notfinite || !column_norms(T2p, n, Dn, sdet)) { inf.why = "the factor is not finite or its diagonal is not positive"; return false; }
    }
    rmin = std::numeric_limits<double>::infinity();
    for (int j = 0; j < n; ++j) {
      const double rel = T2p[(size_t)j * n + j].hi / Dn[(size_t)j];
      rmin = rel < rmin ? rel : rmin;
    }
    inf.rmin = rmin;
    inf.sdet = sdet;
    // how large the terms of the solves were against the columns they add up to
    inf.gamma[pass] = opt.no_growth ? 1.0 : solve_growth(gd, U0, Dn.data(), n);
    lap(7);

    // ---- is this pass good enough? ----
    const char* why = nullptr;
    have_sens = false;
    inf.tau = (double)QRP_E_TARGET;
    if (!(inf.gamma[pass] <= (double)QRP_GROWTH_MAX)) {
      why = "the terms of the solves are larger than the columns they add up to (the rough factor does not fit the matrix)";
    } else if (!(inf.xlen[pass] <= (double)QRP_XLEN_MAX)) {
      why = "a column of the corrected rows is far longer than a sound rough factor makes it (a pivot of the rough factor is wrong)";
    } else if (opt.force_second && pass == 0) {
      why = "a second pass was asked for";
    } else if (inf.eg[pass] <= (double)QRP_E_TARGET) {
    } else if (inf.eg[pass] <= (double)QRP_TAU_CAP) {
      // The correction is not well conditioned, but the factor may be so sensitive that the error of G does not
      // matter: the sensitivity of this factor, in double-double, from the factor itself.
      sens = sensitivity(T2p, n, Dn.data(), sdet, X, m, Gp, nth, par);
      have_sens = true;
      lap(8);
      if (!sens.ok) { inf.why = "the sensitivity of the factor is not finite"; return false; }
      inf.tau = std::max((double)QRP_E_TARGET, std::min((double)QRP_TAU_CAP, (double)QRP_TAU_S * sens.smax_ex));
      if (!(inf.eg[pass] <= inf.tau)) why = "the correction is too far from the identity for the sensitivity of the factor";
    } else {
      why = "the correction is too far from the identity";
    }
    if (!why && inf.rows_cheap > 0 && delta > 0.25) {
      // The cheap kernel was used on rows that are small in X; when X is far from orthonormal a small row of X
      // may weigh more than its size says.  A row enters the error of the factor with its norm in X times its
      // norm in the orthogonal factor (its squared norm after R1^-1, estimated here with four sign vectors in
      // double precision): the share of the cheap rows in the sum of these weights must be small.
      const int np = 4;
      std::vector<double> Yv((size_t)n * np);   // R1^-1 Omega
      {
        std::uint64_t st = 0x2545F4914F6CDD1DULL;
        for (int j = 0; j < n; ++j)
          for (int q = 0; q < np; ++q) {
            st += 0x9E3779B97F4A7C15ULL;
            std::uint64_t z = st;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
            z = z ^ (z >> 31);
            Yv[(size_t)j * np + q] = (z >> 63) ? 1.0 : -1.0;
          }
        for (int j = n - 1; j >= 0; --j) {   // R1 = Lc^T: R1[j][p] = Lc[p][j]
          double* const yj = Yv.data() + (size_t)j * np;
          for (int p = j + 1; p < n; ++p) {
            const double f = -Gp[(size_t)p * n + j].hi;
            const double* const yp = Yv.data() + (size_t)p * np;
            for (int q = 0; q < np; ++q) yj[q] = std::fma(f, yp[q], yj[q]);
          }
          const double d = Gp[(size_t)j * n + j].hi;
          for (int q = 0; q < np; ++q) yj[q] = yj[q] / d;
        }
      }
      const long CH = 256;
      const long nch = (m + CH - 1) / CH;
      std::vector<double> part((size_t)nch * 3, 0.0);   // per chunk of rows: weight of the cheap rows, of all rows, largest cheap leverage
      double* const partp = part.data();
      const double* const Yp = Yv.data();
      const unsigned char* const crow = cheap_row.data();
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
      for (long c = 0; c < nch; ++c) {
        const long i0 = c * CH, i1 = std::min(m, i0 + CH);
        const long len = i1 - i0;
        double z0[256], z1[256], z2[256], z3[256], zn[256];
        for (long i = 0; i < len; ++i) { z0[i] = 0.0; z1[i] = 0.0; z2[i] = 0.0; z3[i] = 0.0; zn[i] = 0.0; }
        for (int k = 0; k < n; ++k) {
          const dd* const col = X + (size_t)k * m + i0;
          const double y0 = Yp[(size_t)k * np], y1 = Yp[(size_t)k * np + 1], y2 = Yp[(size_t)k * np + 2], y3 = Yp[(size_t)k * np + 3];
          QRP_SIMD
          for (long i = 0; i < len; ++i) {
            const double xk = col[i].hi;
            z0[i] = std::fma(xk, y0, z0[i]);
            z1[i] = std::fma(xk, y1, z1[i]);
            z2[i] = std::fma(xk, y2, z2[i]);
            z3[i] = std::fma(xk, y3, z3[i]);
            zn[i] = std::fma(xk, xk, zn[i]);
          }
        }
        double wc = 0.0, wa = 0.0, lm = 0.0;
        for (long i = 0; i < len; ++i) {
          double e2 = z0[i] * z0[i];
          e2 = std::fma(z1[i], z1[i], e2);
          e2 = std::fma(z2[i], z2[i], e2);
          e2 = std::fma(z3[i], z3[i], e2);
          const double w = e2 * zn[i];
          wa = wa + w;
          if (crow[i0 + i]) {
            wc = wc + w;
            if (!(e2 <= lm)) lm = e2 == e2 ? e2 : std::numeric_limits<double>::infinity();
          }
        }
        partp[3 * c] = wc;
        partp[3 * c + 1] = wa;
        partp[3 * c + 2] = lm;
      }
      double wc = 0.0, wa = 0.0, lm = 0.0;
      for (long c = 0; c < nch; ++c) {
        wc = wc + part[3 * (size_t)c];
        wa = wa + part[3 * (size_t)c + 1];
        lm = part[3 * (size_t)c + 2] > lm ? part[3 * (size_t)c + 2] : lm;
      }
      inf.cheap_true_max = lm / ((double)np * thr);
      inf.cheap_share = wa > 0.0 ? wc / wa : std::numeric_limits<double>::infinity();
      lap(10);
      if (!(inf.cheap_share <= (double)QRP_CHEAP_SHARE)) {
        why = "the rows solved with the cheap kernel weigh too much in the orthogonal factor";
        if (pass == 0) inf.cheap_restart = 1;
      }
    }
    if (!why) break;   // accepted

    // ---- not accepted: one second pass, with the factor of this pass, rounded to double, as the rough factor ----
    if (pass >= 1 || opt.no_refine) { inf.why = why; return false; }
    inf.why0 = why;
    // matrices that would be refused at the end anyway are refused here, before the work of a second pass
    if (!(rmin >= (double)QRP_RANK_MIN * 0x1p-8)) { inf.why = "no full column rank in double-double (a pivot far below 2^-96 of its column)"; return false; }
    if (!opt.no_cap && sdet > 4.0 * (double)QRP_SMAX_MAX) { inf.why = "the largest sensitivity of the factor is far above 2^72"; return false; }
    if (!(inf.gamma[pass] <= (double)QRP_GROWTH_GIVE_UP)) { inf.why = why; return false; }   // the rough factor is useless: a second pass would not help
    if (!Rnext.get()) Rnext.alloc((size_t)n * ld);
    {
      double* const rn = Rnext.get();
      const int* const ue = U0.e.data();
#pragma omp parallel for schedule(static) num_threads(nth) if (par)
      for (int k = 0; k < n; ++k) {
        double* const row = rn + (idx)k * ld;
        for (idx j = 0; j < ld; ++j) row[j] = 0.0;
        // the factor of the matrix with columns of unit size is T2 diag(2^e)
        for (int j = k; j < n; ++j) row[j] = std::ldexp(T2p[(size_t)k * n + j].hi, ue[j]);
      }
    }
    rough = Rnext.get();
    inf.refined = 1;
    lap(2);
  }
  for (int t = 0; t < nth; ++t) {
    inf.bx_blocks += sw[(size_t)t].nbx;
    inf.bs_blocks += sw[(size_t)t].nbs;
    inf.bq_blocks += sw[(size_t)t].nbq;
    inf.gx_blocks += sw[(size_t)t].ngx;
    inf.zero_blocks += sw[(size_t)t].nzero;
  }

  // ---- tests of the finished factor (T2, the factor of A diag(colscale0)) ----
  if (opt.fault == 1 && n >= 3) {   // tests: a wrong entry that no estimate of the routine knows about
    dd& v = T2p[(size_t)(n / 3) * n + (2 * n) / 3];
    v = dd_mul(v, dd_add(dd(1.0), dd(0x1p-40)));
  }
  if (!have_sens) {
    sens = sensitivity(T2p, n, Dn.data(), sdet, X, m, Gp, nth, par);
    lap(8);
  }
  inf.smax = sens.smax;
  inf.smax_ex = sens.smax_ex;
  inf.cmax = sens.cmax;
  inf.score = sens.score;
  inf.ntop = sens.ntop;
  inf.ptop_min = sens.ptop_min;
  inf.cols_dd = sens.cols_dd;
  inf.cols_screened = sens.cols_screened;
  inf.covered = sens.covered ? 1 : 0;
  inf.rows_examined = sens.rows_examined;
  inf.rows_generic = sens.rows_generic;
  inf.wmin = sens.wmin;
  if (!sens.ok) { inf.why = "the sensitivity of the factor is not finite"; return false; }
  if (!(rmin >= (double)QRP_RANK_MIN)) { inf.why = "no full column rank in double-double (a pivot below 2^-96 of its column)"; return false; }
  if (!opt.no_cap && !(sens.smax <= (double)QRP_SMAX_MAX)) {
    inf.why = "the largest sensitivity of the factor is above 2^72 (fewer than ten digits of it exist)";
    return false;
  }
  if (!opt.no_structure) {
    if (!sens.covered) { inf.why = "too many columns could hold the largest sensitivities to examine them"; return false; }
    if (!(sens.score >= (double)QRP_SCORE_MIN)) {
      inf.why = "the largest entries of the error would rest on too few rows in which the present loop is sure to round";
      return false;
    }
  }

  // ---- the probe against A ----
  if (!opt.no_probe) {
    inf.probe = probe(A, m, n, colscale0.data(), T2p, nth, par);
    const double pk = (double)QRP_PROBE_K * std::sqrt((double)m);
    const double pks = pk * 0x1p-106;
    inf.probe_allowed = std::max((double)QRP_PROBE_ABS, pks * sens.smax_ex);
    lap(9);
    if (!(inf.probe <= inf.probe_allowed)) { inf.why = "the finished factor fails the probe against the matrix"; return false; }
  }

  // ---- L = R^T with the column scalings put back ----
  int notfinite = 0;
#pragma omp parallel for schedule(static) num_threads(nth) if (par) reduction(| : notfinite)
  for (int j = 0; j < n; ++j) {
    const double s = std::ldexp(1.0, U0.e[(size_t)j] - cexp[(size_t)j]);
    dd* const row = L + (size_t)j * n;
    for (int k = 0; k <= j; ++k) {
      const double hi = T2p[(size_t)k * n + j].hi * s, lo = T2p[(size_t)k * n + j].lo * s;
      row[k] = dd(hi, lo);
      if (!(std::fabs(hi) <= DBL_MAX) || !(std::fabs(lo) <= DBL_MAX)) notfinite |= 1;
    }
    for (int k = j + 1; k < n; ++k) row[k] = dd(0.0);
    if (!(row[j].hi > 0.0)) notfinite |= 1;
  }
  lap(7);
  if (notfinite) { inf.why = "the factor is not finite or its diagonal is not positive"; return false; }
  return true;
}

inline bool qr(const dd* A, const long m, const int n, const double rho, dd* L, Info* info = nullptr, const Opt* optp = nullptr,
               Workspace* wsp = nullptr) {
  Info local;
  Info& inf = info ? *info : local;
  inf = Info();
  inf.smax = 1.0;
  if (n <= 0) { inf.why = "no columns"; return false; }
  if (m < 0 || !(rho >= 0.0) || !(rho <= DBL_MAX)) { inf.why = "a bad size or rho"; return false; }
  const Opt opt = optp ? *optp : Opt();
  if (!opt.no_domain && (n < QRP_N_MIN || m < (long)QRP_ASPECT_MIN * n)) {
    inf.why = "outside the domain of the routine (fewer than 32 columns, or fewer than 4 rows per column)";
    return false;
  }
  try {
    Workspace wloc;
    Workspace& ws = wsp ? *wsp : wloc;
    if (rho > 0.0) {
      // [A; sqrt(rho) I]
      const long ma = m + n;
      const dd sr = dd_sqrt(dd(rho));
      if (!(sr.hi > 0.0)) { inf.why = "a bad size or rho"; return false; }
      dd* const Bp = ws.b((size_t)ma * n);
      const bool par = (double)ma * (double)n * (double)n >= QRP_PAR_MIN;
#pragma omp parallel for schedule(static) if (par)
      for (int k = 0; k < n; ++k) {
        dd* const dst = Bp + (size_t)k * ma;
        const dd* const src = A + (size_t)k * m;
        for (long i = 0; i < m; ++i) dst[i] = src[i];
        for (int i = 0; i < n; ++i) dst[m + i] = dd(0.0);
        dst[m + k] = sr;
      }
      return qr_core(Bp, ma, n, L, inf, opt, ws);
    }
    if (m <= 0) { inf.why = "a bad size or rho"; return false; }
    return qr_core(A, m, n, L, inf, opt, ws);
  } catch (const std::bad_alloc&) {
    inf.why = "out of memory";
    return false;
  }
}

// one line of text on what a call did (for logs)
inline std::string describe(const Info& inf) {
  char buf[1536];
  auto lg = [](double x) { return x > 0.0 ? std::log2(x) : -999.0; };
  const int last = inf.passes > 1 ? 1 : 0;
  std::snprintf(buf, sizeof buf,
                "passes %d%s, chunks %d%s, R0 pivot 2^%.1f, |corr G - I| %.3g %.3g, cond bound %.3g %.3g, growth of the solves %.3g %.3g, longest column of X 2^%.1f 2^%.1f, "
                "error of G 2^%.1f against 2^%.1f, sensitivity 2^%.1f (examined 2^%.1f, certain 2^%.1f, inverse 2^%.1f), columns examined %d + %d%s, "
                "entries near it %ld, rows examined %d of which count %d (least share outside powers of two 2^%.1f, least spread %.1f), score %.1f, "
                "probe 2^%.1f against 2^%.1f, pivot 2^%.1f; "
                "rows left out %ld, cheap %ld (again %ld, weight %.2g, share 2^%.1f), exact %ld; blocks bx %ld bs %ld bm %ld gx %ld zero %ld; why '%s'%s%s%s",
                inf.passes, inf.cheap_restart ? " (the second because of the cheap rows)" : "", inf.chunks, inf.redone_r0 ? " (R0 again from all rows)" : "",
                lg(inf.dmin), inf.delta[0], inf.delta[1], inf.kappa[0], inf.kappa[1], inf.gamma[0], inf.gamma[1], lg(inf.xlen[0]), lg(inf.xlen[1]), lg(inf.eg[last]), lg(inf.tau),
                lg(inf.smax), lg(inf.smax_ex), lg(inf.sdet), lg(inf.cmax), inf.cols_dd, inf.cols_screened, inf.covered ? "" : " (NOT all that matter)",
                inf.ntop, inf.rows_examined, inf.rows_generic, lg(inf.wmin), inf.ptop_min, inf.score, lg(inf.probe), lg(inf.probe_allowed),
                lg(inf.rmin), inf.rows_dropped, inf.rows_cheap, inf.rows_redone, inf.cheap_true_max, lg(inf.cheap_share), inf.rows_hi, inf.bx_blocks,
                inf.bs_blocks, inf.bq_blocks, inf.gx_blocks, inf.zero_blocks, inf.why, inf.refined ? "; first pass not accepted: '" : "",
                inf.refined ? inf.why0 : "", inf.refined ? "'" : "");
  return std::string(buf);
}

}  // namespace qr_precond
