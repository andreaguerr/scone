// Double-double arithmetic (~106 bits, ~32 significant digits) built from
// error-free transformations.  Needs a correctly rounded std::fma (an instruction on ARM64 and x86-FMA, a library
// call elsewhere).  Never compile this with -ffast-math.
#pragma once
#include <cmath>

struct dd {
  double hi, lo;
  dd() : hi(0.0), lo(0.0) {}
  dd(double h) : hi(h), lo(0.0) {}
  dd(int i) : hi((double)i), lo(0.0) {}
  dd(double h, double l) : hi(h), lo(l) {}
};

namespace ddi {
inline void two_sum(double a, double b, double& s, double& e) {
  s = a + b;
  double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
}
inline void quick_two_sum(double a, double b, double& s, double& e) {
  s = a + b;
  e = b - (s - a);
}
inline void two_prod(double a, double b, double& p, double& e) {
  p = a * b;
  e = std::fma(a, b, -p);
}
}  // namespace ddi

inline dd operator+(const dd& a, const dd& b) {
  double s1, s2, t1, t2;
  ddi::two_sum(a.hi, b.hi, s1, s2);
  ddi::two_sum(a.lo, b.lo, t1, t2);
  s2 += t1;
  ddi::quick_two_sum(s1, s2, s1, s2);
  s2 += t2;
  ddi::quick_two_sum(s1, s2, s1, s2);
  return dd(s1, s2);
}
inline dd operator-(const dd& a) { return dd(-a.hi, -a.lo); }
inline dd operator-(const dd& a, const dd& b) { return a + dd(-b.hi, -b.lo); }
inline dd operator*(const dd& a, const dd& b) {
  double p1, p2;
  ddi::two_prod(a.hi, b.hi, p1, p2);
  p2 += a.hi * b.lo + a.lo * b.hi;
  ddi::quick_two_sum(p1, p2, p1, p2);
  return dd(p1, p2);
}
inline dd operator/(const dd& a, const dd& b) {
  double q1 = a.hi / b.hi;
  dd r = a - b * dd(q1);
  double q2 = r.hi / b.hi;
  r = r - b * dd(q2);
  double q3 = r.hi / b.hi;
  double s, e;
  ddi::quick_two_sum(q1, q2, s, e);
  return dd(s, e) + dd(q3);
}
inline dd& operator+=(dd& a, const dd& b) { a = a + b; return a; }
inline dd& operator-=(dd& a, const dd& b) { a = a - b; return a; }
inline dd& operator*=(dd& a, const dd& b) { a = a * b; return a; }
inline dd& operator/=(dd& a, const dd& b) { a = a / b; return a; }

inline bool operator<(const dd& a, const dd& b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
inline bool operator>(const dd& a, const dd& b) { return b < a; }
inline bool operator<=(const dd& a, const dd& b) { return !(b < a); }
inline bool operator>=(const dd& a, const dd& b) { return !(a < b); }
inline bool operator==(const dd& a, const dd& b) { return a.hi == b.hi && a.lo == b.lo; }
inline bool operator!=(const dd& a, const dd& b) { return !(a == b); }

inline dd sqrt(const dd& a) {
  if (a.hi <= 0.0) return dd(a.hi == 0.0 ? 0.0 : std::nan(""));
  double x = 1.0 / std::sqrt(a.hi);
  double ax = a.hi * x;
  dd axd(ax);
  dd diff = a - axd * axd;
  return axd + dd(diff.hi * x * 0.5);
}
inline dd abs(const dd& a) { return a.hi < 0.0 ? -a : a; }
inline double to_double(const dd& a) { return a.hi; }
inline bool is_finite(const dd& a) { return std::isfinite(a.hi) && std::isfinite(a.lo); }
