// Minimal value-semantics wrapper around mpfr_t.
//
// Precision model: every *newly created* value (default construction, results
// of operators) gets Mp::prec bits.  Copies keep the precision of their
// source.  This lets the program hold the problem data at a high precision and
// run the iterations at a lower one, just by changing Mp::prec between phases.
#pragma once
#include <mpfr.h>
#include <unistd.h>
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

// The program is ended by one thread.  A thread that comes while another is ending it waits for the end of the process.
// (For every exit() that several threads of a parallel region can reach at the same moment.  Two threads inside exit()
// are undefined behaviour in C, and the C libraries then give each function that was registered with atexit to one of
// them only, so that one thread can end the process while the other is still at work in such a function.  The thread
// that waits holds nothing that the thread that ends the program needs, and nothing waits for it: the process ends
// under it.  pause() returns when a signal was handled: hence the loop.)
// The gate is a function of its own: the first thread that comes to it passes, and every thread that comes after it
// stays in it until the process has ended.  (It has one caller besides end_now: second::refused of src/main.cpp, which
// starts the program again from a thread of a parallel region without going through exit().)
inline void end_gate() {
  static std::atomic_flag ending = ATOMIC_FLAG_INIT;
  if (ending.test_and_set()) for (;;) pause();
}
[[noreturn]] inline void end_now(int status) {
  end_gate();
  std::exit(status);
}

struct Mp {
  mpfr_t v;
  static inline mpfr_prec_t prec = 256;

  Mp() { mpfr_init2(v, prec); mpfr_set_zero(v, 1); }
  Mp(int i) { mpfr_init2(v, prec); mpfr_set_si(v, i, MPFR_RNDN); }
  Mp(long i) { mpfr_init2(v, prec); mpfr_set_si(v, i, MPFR_RNDN); }
  Mp(double d) { mpfr_init2(v, prec); mpfr_set_d(v, d, MPFR_RNDN); }
  Mp(const Mp& o) { mpfr_init2(v, mpfr_get_prec(o.v)); mpfr_set(v, o.v, MPFR_RNDN); }
  Mp(Mp&& o) noexcept { v[0] = o.v[0]; o.v[0]._mpfr_d = nullptr; }
  ~Mp() { if (v[0]._mpfr_d) mpfr_clear(v); }

  Mp& operator=(const Mp& o) {
    if (this == &o) return *this;
    if (!v[0]._mpfr_d) mpfr_init2(v, mpfr_get_prec(o.v));
    else if (mpfr_get_prec(v) != mpfr_get_prec(o.v)) mpfr_set_prec(v, mpfr_get_prec(o.v));
    mpfr_set(v, o.v, MPFR_RNDN);
    return *this;
  }
  Mp& operator=(Mp&& o) noexcept {
    if (this != &o) {
      if (v[0]._mpfr_d) mpfr_clear(v);
      v[0] = o.v[0];
      o.v[0]._mpfr_d = nullptr;
    }
    return *this;
  }

  // copy of o rounded to the current working precision
  static Mp rounded(const Mp& o) { Mp r; mpfr_set(r.v, o.v, MPFR_RNDN); return r; }
  static Mp from_string(const char* s) {
    Mp r;
    if (mpfr_set_str(r.v, s, 10, MPFR_RNDN) != 0) mpfr_set_nan(r.v);
    return r;
  }

  Mp& operator+=(const Mp& o) { mpfr_add(v, v, o.v, MPFR_RNDN); return *this; }
  Mp& operator-=(const Mp& o) { mpfr_sub(v, v, o.v, MPFR_RNDN); return *this; }
  Mp& operator*=(const Mp& o) { mpfr_mul(v, v, o.v, MPFR_RNDN); return *this; }
  Mp& operator/=(const Mp& o) { mpfr_div(v, v, o.v, MPFR_RNDN); return *this; }
};

inline Mp operator+(const Mp& a, const Mp& b) { Mp r; mpfr_add(r.v, a.v, b.v, MPFR_RNDN); return r; }
inline Mp operator-(const Mp& a, const Mp& b) { Mp r; mpfr_sub(r.v, a.v, b.v, MPFR_RNDN); return r; }
inline Mp operator*(const Mp& a, const Mp& b) { Mp r; mpfr_mul(r.v, a.v, b.v, MPFR_RNDN); return r; }
inline Mp operator/(const Mp& a, const Mp& b) { Mp r; mpfr_div(r.v, a.v, b.v, MPFR_RNDN); return r; }
inline Mp operator-(const Mp& a) { Mp r; mpfr_neg(r.v, a.v, MPFR_RNDN); return r; }
inline bool operator<(const Mp& a, const Mp& b) { return mpfr_less_p(a.v, b.v) != 0; }
inline bool operator>(const Mp& a, const Mp& b) { return mpfr_greater_p(a.v, b.v) != 0; }
inline bool operator<=(const Mp& a, const Mp& b) { return mpfr_lessequal_p(a.v, b.v) != 0; }
inline bool operator>=(const Mp& a, const Mp& b) { return mpfr_greaterequal_p(a.v, b.v) != 0; }
inline bool operator==(const Mp& a, const Mp& b) { return mpfr_equal_p(a.v, b.v) != 0; }
inline bool operator!=(const Mp& a, const Mp& b) { return mpfr_equal_p(a.v, b.v) == 0; }

inline Mp sqrt(const Mp& a) { Mp r; mpfr_sqrt(r.v, a.v, MPFR_RNDN); return r; }
inline Mp abs(const Mp& a) { Mp r; mpfr_abs(r.v, a.v, MPFR_RNDN); return r; }
inline double to_double(const Mp& a) { return mpfr_get_d(a.v, MPFR_RNDN); }
inline bool is_finite(const Mp& a) { return mpfr_number_p(a.v) != 0; }

// decimal string with `digits` significant digits, e.g. -1.2345e-10
inline std::string mp_str(const Mp& a, int digits) {
  if (mpfr_zero_p(a.v)) return "0";
  int n = mpfr_snprintf(nullptr, 0, "%.*Re", digits - 1, a.v);
  std::string s(n + 1, '\0');
  mpfr_snprintf(s.data(), n + 1, "%.*Re", digits - 1, a.v);
  s.resize(n);
  return s;
}
// The same number with its last digit rounded downwards (towards minus infinity) and upwards: a number that is
// printed as a bound from below must not be above the number it stands for, and one that is printed as a bound
// from above must not be below it.
inline std::string mp_str_towards(const Mp& a, int digits, bool up) {
  if (mpfr_zero_p(a.v)) return "0";
  const char* format = up ? "%.*RUe" : "%.*RDe";
  int n = mpfr_snprintf(nullptr, 0, format, digits - 1, a.v);
  std::string s(n + 1, '\0');
  mpfr_snprintf(s.data(), n + 1, format, digits - 1, a.v);
  s.resize(n);
  return s;
}
inline std::string mp_str_down(const Mp& a, int digits) { return mp_str_towards(a, digits, false); }
inline std::string mp_str_up(const Mp& a, int digits) { return mp_str_towards(a, digits, true); }
// plain fixed-point decimal string (the format SDPB writes)
inline std::string mp_str_fixed(const Mp& a, int digits_after_point) {
  int n = mpfr_snprintf(nullptr, 0, "%.*Rf", digits_after_point, a.v);
  std::string s(n + 1, '\0');
  mpfr_snprintf(s.data(), n + 1, "%.*Rf", digits_after_point, a.v);
  s.resize(n);
  return s;
}

// ---- a value with a bound on its error ------------------------------------------
// The final checks must not announce a sign that rounding has decided.  A Ball is a
// number v with a bound e on its error: the exact quantity lies in [v - e, v + e].
// The value is rounded to nearest and the bound upwards.  An operation that MPFR
// carries out exactly adds nothing to the bound, so exact data stay exact: a zero
// remains a zero and a constraint that holds with equality is seen to hold.
struct Ball {
  Mp v, e;
  Ball() {}
  explicit Ball(const Mp& x) : v(x) {}   // an exact number
};

// the operation that produced r.v was rounded to nearest (`inexact`: the value MPFR
// returned): the error is at most 2^-prec |r.v|
inline void ball_rounded(Ball& r, int inexact) {
  if (!inexact) return;
  Mp t;
  mpfr_abs(t.v, r.v.v, MPFR_RNDU);
  mpfr_mul_2si(t.v, t.v, -(long)mpfr_get_prec(r.v.v), MPFR_RNDU);
  mpfr_add(r.e.v, r.e.v, t.v, MPFR_RNDU);
}
inline Ball operator-(const Ball& a) {
  Ball r;
  mpfr_neg(r.v.v, a.v.v, MPFR_RNDN);
  r.e = a.e;
  return r;
}
inline Ball operator+(const Ball& a, const Ball& b) {
  Ball r;
  const int t = mpfr_add(r.v.v, a.v.v, b.v.v, MPFR_RNDN);
  mpfr_add(r.e.v, a.e.v, b.e.v, MPFR_RNDU);
  ball_rounded(r, t);
  return r;
}
inline Ball operator-(const Ball& a, const Ball& b) {
  Ball r;
  const int t = mpfr_sub(r.v.v, a.v.v, b.v.v, MPFR_RNDN);
  mpfr_add(r.e.v, a.e.v, b.e.v, MPFR_RNDU);
  ball_rounded(r, t);
  return r;
}
inline Ball operator*(const Ball& a, const Ball& b) {
  Ball r;
  const int t = mpfr_mul(r.v.v, a.v.v, b.v.v, MPFR_RNDN);
  if (!mpfr_zero_p(a.e.v) || !mpfr_zero_p(b.e.v)) {   // |a b - av bv| <= |av| be + (|bv| + be) ae
    Mp w;
    mpfr_abs(w.v, b.v.v, MPFR_RNDU);
    mpfr_add(w.v, w.v, b.e.v, MPFR_RNDU);
    mpfr_mul(w.v, w.v, a.e.v, MPFR_RNDU);
    mpfr_abs(r.e.v, a.v.v, MPFR_RNDU);
    mpfr_mul(r.e.v, r.e.v, b.e.v, MPFR_RNDU);
    mpfr_add(r.e.v, r.e.v, w.v, MPFR_RNDU);
  }
  ball_rounded(r, t);
  return r;
}
// a / b for a divisor that is certainly not zero
inline Ball operator/(const Ball& a, const Ball& b) {
  Ball r;
  const int t = mpfr_div(r.v.v, a.v.v, b.v.v, MPFR_RNDN);
  if (!mpfr_zero_p(a.e.v) || !mpfr_zero_p(b.e.v)) {   // |a/b - av/bv| <= (ae + |av/bv| be) / (|bv| - be)
    Mp q, w;
    mpfr_abs(q.v, r.v.v, MPFR_RNDU);
    if (t) mpfr_nextabove(q.v);                       // at least |av / bv|
    mpfr_mul(q.v, q.v, b.e.v, MPFR_RNDU);
    mpfr_add(q.v, q.v, a.e.v, MPFR_RNDU);
    mpfr_abs(w.v, b.v.v, MPFR_RNDD);
    mpfr_sub(w.v, w.v, b.e.v, MPFR_RNDD);
    if (mpfr_sgn(w.v) > 0) mpfr_div(r.e.v, q.v, w.v, MPFR_RNDU);
    else mpfr_set_inf(r.e.v, 1);                      // the divisor may vanish: nothing is known
  }
  ball_rounded(r, t);
  return r;
}
// What the bound allows one to say.  (A comparison with a NaN is false: a computation
// that failed is never "certainly" anything.)
inline bool certainly_pos(const Ball& b) { return b.v > b.e; }
inline bool certainly_nonneg(const Ball& b) { return b.v >= b.e; }
inline bool certainly_neg(const Ball& b) { return -b.v > b.e; }
inline bool exactly_zero(const Ball& b) { return mpfr_zero_p(b.v.v) && mpfr_zero_p(b.e.v); }
// the quantity must be >= 0:  +1 it certainly is, -1 it certainly is not, 0 undecided
inline int sign_nonneg(const Ball& b) { return certainly_nonneg(b) ? 1 : (certainly_neg(b) ? -1 : 0); }

// ---- a cheap upper bound ----------------------------------------------------------
// Where a long computation needs a bound on the error of every number (the elimination
// of the equalities, their substitution in the constraint rows), the bounds are kept as
// magnitudes m 2^e, m a double in [0.5, 1) or zero: a few nanoseconds per operation, and
// no size is out of range.  Every operation rounds upwards (by 2^-50, more than the
// rounding of the double arithmetic), so a Mag is never below what it stands for; a zero
// stays a zero.
struct Mag {
  double m = 0;
  long e = 0;
};
inline Mag mag_make(double m, long e) {
  if (m == 0) return Mag();
  int k;
  m = std::frexp(m, &k);
  return Mag{m, e + k};
}
inline Mag mag_up(const Mp& x) {   // at least |x|
  if (mpfr_zero_p(x.v)) return Mag();
  long e;
  const double d = mpfr_get_d_2exp(&e, x.v, MPFR_RNDA);
  return mag_make(std::fabs(d), e);
}
inline Mag mag_2exp(long k) { return Mag{0.5, k + 1}; }   // 2^k
// At least |x|, and less than twice it, from the exponent alone: for loops over every number of the rows, where the
// conversion of mag_up (a rounding of the whole mantissa) is what costs.  A number that is none counts as huge.
inline Mag mag_top(const Mp& x) {
  if (mpfr_zero_p(x.v)) return Mag();
  if (!mpfr_regular_p(x.v)) return Mag{0.5, LONG_MAX / 8};
  return Mag{0.5, (long)mpfr_get_exp(x.v) + 1};
}
inline Mag operator*(const Mag& a, const Mag& b) {
  if (a.m == 0 || b.m == 0) return Mag();
  return mag_make(a.m * b.m * (1.0 + 0x1p-50), a.e + b.e);
}
inline Mag operator*(const Mag& a, double f) { return mag_make(a.m * f * (1.0 + 0x1p-50), a.e); }   // f > 0, of ordinary size
inline Mag operator+(const Mag& a, const Mag& b) {
  if (a.m == 0) return b;
  if (b.m == 0) return a;
  const Mag& hi = a.e >= b.e ? a : b;
  const Mag& lo = a.e >= b.e ? b : a;
  const long gap = hi.e - lo.e;
  // (a term more than 2^60 times smaller is inside the upward rounding)
  return mag_make((gap > 60 ? hi.m : hi.m + std::ldexp(lo.m, -(int)gap)) * (1.0 + 0x1p-50), hi.e);
}
inline bool operator<(const Mag& a, const Mag& b) {
  if (b.m == 0) return false;
  if (a.m == 0) return true;
  return a.e != b.e ? a.e < b.e : a.m < b.m;
}
inline Mag mag_shift(const Mag& a, long k) { return a.m == 0 ? a : Mag{a.m, a.e + k}; }   // a 2^k
inline Mp mag_mp(const Mag& a) {   // the same number as an Mp, rounded upwards
  Mp r;
  if (a.m == 0) return r;
  mpfr_set_d(r.v, a.m, MPFR_RNDU);
  mpfr_mul_2si(r.v, r.v, a.e, MPFR_RNDU);
  return r;
}
// |x| against a: -1 below, 0 equal, +1 above.  Decided on the exponents whenever they differ.
inline int cmp_abs(const Mp& x, const Mag& a) {
  if (mpfr_zero_p(x.v)) return a.m == 0 ? 0 : -1;
  if (a.m == 0) return 1;
  const long ex = (long)mpfr_get_exp(x.v);
  if (ex != a.e) return ex > a.e ? 1 : -1;
  mpfr_t t;   // (53 bits hold the mantissa of a exactly)
  mpfr_init2(t, 53);
  mpfr_set_d(t, a.m, MPFR_RNDN);
  mpfr_mul_2si(t, t, a.e, MPFR_RNDN);
  const int c = mpfr_cmpabs(x.v, t);
  mpfr_clear(t);
  return c > 0 ? 1 : (c < 0 ? -1 : 0);
}
// for messages: a number that may be far outside the range of a double, with two digits
inline std::string mag_str(const Mag& a) {
  if (a.m == 0) return "0";
  const double lg = std::log10(a.m) + (double)a.e * 0.30102999566398120;
  double ex = std::floor(lg), mant = std::pow(10.0, lg - ex);
  if (mant >= 9.95) { mant = 1.0; ex += 1; }
  char buf[48];
  snprintf(buf, sizeof buf, "%.1fe%+.0f", mant, ex);
  return buf;
}
