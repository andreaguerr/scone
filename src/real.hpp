// Uniform interface over the three scalar types the solver can iterate in:
//   double  (53 bits),  dd (double-double, ~106 bits),  Mp (MPFR, any precision)
// plus the hot vector kernels (dot / axpy), specialised per type.
#pragma once
#include <cmath>
#include <vector>
#include "dd.hpp"
#include "mp.hpp"

inline double to_double(double x) { return x; }
inline bool is_finite(double x) { return std::isfinite(x); }

// ---- epsilon, name and bits of each working type ----------------------------
template <class R> struct RealInfo;
template <> struct RealInfo<double> {
  static double eps() { return 2.220446049250313e-16; }
  static const char* name() { return "double"; }
  static int bits() { return 53; }
};
template <> struct RealInfo<dd> {
  static dd eps() { return dd(4.93038065763132e-32); }
  static const char* name() { return "double-double"; }
  static int bits() { return 106; }
};
template <> struct RealInfo<Mp> {
  static Mp eps() { Mp r; mpfr_set_ui_2exp(r.v, 1, -(long)Mp::prec + 1, MPFR_RNDN); return r; }
  static const char* name() { return "mpfr"; }
  static int bits() { return (int)Mp::prec; }
};

// ---- conversions from / to the high-precision problem data ----------------
inline void from_mp(double& r, const Mp& x) { r = mpfr_get_d(x.v, MPFR_RNDN); }
inline void from_mp(dd& r, const Mp& x) {
  double hi = mpfr_get_d(x.v, MPFR_RNDN);
  if (!std::isfinite(hi) || hi == 0.0) { r = dd(hi); return; }
  Mp t(x);
  mpfr_sub_d(t.v, t.v, hi, MPFR_RNDN);
  r = dd(hi, mpfr_get_d(t.v, MPFR_RNDN));
}
inline void from_mp(Mp& r, const Mp& x) { r = Mp::rounded(x); }

// rounded to Mp::prec: exact when the value fits in Mp::prec bits
inline Mp to_mp(double x) { return Mp(x); }
inline Mp to_mp(const dd& x) { Mp r(x.hi); mpfr_add_d(r.v, r.v, x.lo, MPFR_RNDN); return r; }
inline Mp to_mp(const Mp& x) { return Mp::rounded(x); }

inline bool is_zero(double x) { return x == 0.0; }
inline bool is_zero(const dd& x) { return x.hi == 0.0 && x.lo == 0.0; }
inline bool is_zero(const Mp& x) { return mpfr_zero_p(x.v) != 0; }

inline void set_zero(double& x) { x = 0.0; }
inline void set_zero(dd& x) { x.hi = 0.0; x.lo = 0.0; }
inline void set_zero(Mp& x) { mpfr_set_zero(x.v, 1); }

// ---- kernels ---------------------------------------------------------------
inline double dot_k(const double* a, const double* b, long m) {
  double acc = 0.0;
#pragma omp simd reduction(+ : acc)
  for (long i = 0; i < m; ++i) acc += a[i] * b[i];
  return acc;
}
inline void axpy_k(const double& al, const double* x, double* y, long m) {
#pragma omp simd
  for (long i = 0; i < m; ++i) y[i] += al * x[i];
}

inline dd dot_k(const dd* a, const dd* b, long m) {
  // four independent accumulators: the double-double add has a long latency
  dd s0, s1, s2, s3;
  long i = 0;
  for (; i + 4 <= m; i += 4) {
    s0 = s0 + a[i] * b[i];
    s1 = s1 + a[i + 1] * b[i + 1];
    s2 = s2 + a[i + 2] * b[i + 2];
    s3 = s3 + a[i + 3] * b[i + 3];
  }
  for (; i < m; ++i) s0 = s0 + a[i] * b[i];
  return (s0 + s1) + (s2 + s3);
}
inline void axpy_k(const dd& al, const dd* x, dd* y, long m) {
  for (long i = 0; i < m; ++i) y[i] = y[i] + al * x[i];
}

inline Mp dot_k(const Mp* a, const Mp* b, long m) {
  Mp acc, t;
  for (long i = 0; i < m; ++i) {
    mpfr_mul(t.v, a[i].v, b[i].v, MPFR_RNDN);
    mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
  }
  return acc;
}
inline void axpy_k(const Mp& al, const Mp* x, Mp* y, long m) {
  Mp t;
  for (long i = 0; i < m; ++i) {
    mpfr_mul(t.v, al.v, x[i].v, MPFR_RNDN);
    mpfr_add(y[i].v, y[i].v, t.v, MPFR_RNDN);
  }
}

// ---- conversions between working types (cvt(dst, src)) -----------------------
// An Mp destination keeps its own precision: the value is rounded to it.
inline void cvt(double& d, double s) { d = s; }
inline void cvt(double& d, const dd& s) { d = s.hi; }
inline void cvt(double& d, const Mp& s) { d = mpfr_get_d(s.v, MPFR_RNDN); }
inline void cvt(dd& d, double s) { d = dd(s); }
inline void cvt(dd& d, const dd& s) { d = s; }
inline void cvt(dd& d, const Mp& s) { from_mp(d, s); }
inline void cvt(Mp& d, double s) { mpfr_set_d(d.v, s, MPFR_RNDN); }
inline void cvt(Mp& d, const dd& s) { mpfr_set_d(d.v, s.hi, MPFR_RNDN); mpfr_add_d(d.v, d.v, s.lo, MPFR_RNDN); }
inline void cvt(Mp& d, const Mp& s) { mpfr_set(d.v, s.v, MPFR_RNDN); }

// absolute value that cannot bind to the C library's int abs(int)
inline double rabs(double x) { return std::fabs(x); }
inline dd rabs(const dd& x) { return x.hi < 0.0 ? -x : x; }
inline Mp rabs(const Mp& x) { Mp r; mpfr_abs(r.v, x.v, MPFR_RNDN); return r; }
