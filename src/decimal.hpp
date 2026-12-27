// decimal.hpp: the text of a decimal number into an mpfr_t, rounded to nearest, as mpfr_strtofr does, and faster.
// mpfr_strtofr computes a power of ten for every number, and asks the C library for the decimal point (localeconv), which
// on macOS takes a lock: there its total speed falls beyond four threads.  Here the powers of five are kept.
//
// read() gives the value AND the answer to "was it rounded?" of mpfr_strtofr, or says that it does not decide (-1), and the
// caller then asks mpfr_strtofr.  It decides on a number [sign] digits [. digits] [e [sign] digits] only.
#pragma once
#include <gmp.h>
#include <mpfr.h>
#include <cstdint>
#include <cstring>
#include <vector>

namespace decimal {

const int DIGITS_MAX = 4096;     // longer numbers, and exponents beyond POWER_MAX, are left to mpfr_strtofr
const long POWER_MAX = 2000;

// 5^k (k > 0) or 5^k = 1 / 5^|k| (k < 0), rounded to nearest at q bits; one store per thread, filled as needed.
struct Powers {
  mpfr_prec_t q = 0;
  std::vector<__mpfr_struct> v;
  std::vector<char> known;       // 0: not yet; 1: rounded; 2: exact
  mpfr_t t;                      // the product, q bits
  Powers() {}
  Powers(const Powers&) = delete;
  Powers& operator=(const Powers&) = delete;
  ~Powers() { clear(); }
  void clear() {
    if (q == 0) return;
    for (size_t i = 0; i < v.size(); ++i)
      if (known[i]) mpfr_clear(&v[i]);
    mpfr_clear(t);
    q = 0;
  }
  void open(mpfr_prec_t bits) {
    clear();
    q = bits;
    v.resize(2 * POWER_MAX + 1);
    known.assign(2 * POWER_MAX + 1, 0);
    mpfr_init2(t, q);
  }
  const __mpfr_struct* get(long k, bool* exact) {
    const size_t i = (size_t)(k + POWER_MAX);
    if (!known[i]) {
      mpz_t z;
      mpz_init(z);
      mpz_ui_pow_ui(z, 5, (unsigned long)(k < 0 ? -k : k));
      mpfr_init2(&v[i], q);
      int inexact;
      if (k >= 0) inexact = mpfr_set_z(&v[i], z, MPFR_RNDN);
      else {
        mpfr_t w;                // (5^|k| itself, exact: the quotient is rounded once)
        mpfr_init2(w, (mpfr_prec_t)mpz_sizeinbase(z, 2) + 1);
        mpfr_set_z(w, z, MPFR_RNDN);
        inexact = mpfr_ui_div(&v[i], 1, w, MPFR_RNDN);
        mpfr_clear(w);
      }
      mpz_clear(z);
      known[i] = inexact ? 1 : 2;
    }
    *exact = known[i] == 2;
    return &v[i];
  }
};

inline bool digit(char c) { return (unsigned char)(c - '0') < 10; }

// the end of the run of digits that begins at p
inline const char* digits_end(const char* p, const char* q) {
  while (q - p >= 8) {           // eight at a time
    uint64_t w;
    memcpy(&w, p, 8);
    if (((w & 0xF0F0F0F0F0F0F0F0ull) | (((w + 0x0606060606060606ull) & 0xF0F0F0F0F0F0F0F0ull) >> 4)) != 0x3333333333333333ull) break;
    p += 8;
  }
  while (p < q && digit(*p)) ++p;
  return p;
}

// the number that `count` <= 16 digits state
inline uint64_t value_of(const char* p, int count) {
  uint64_t r = 0;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  while (count >= 8) {
    uint64_t w;
    memcpy(&w, p, 8);
    w -= 0x3030303030303030ull;
    w = w * 10 + (w >> 8);
    w = (((w & 0x000000FF000000FFull) * 0x000F424000000064ull) + (((w >> 16) & 0x000000FF000000FFull) * 0x0000271000000001ull)) >> 32;
    r = r * 100000000ull + w;
    p += 8;
    count -= 8;
  }
#endif
  for (; count > 0; --count) r = 10 * r + (uint64_t)(*p++ - '0');
  return r;
}

// The number in [p, q) into x.  0: x is that number exactly; 1: x is that number rounded to nearest; -1: not decided, x is
// anything.
inline int read(mpfr_t x, const char* p, const char* const q) {
#if GMP_NUMB_BITS != 64
  (void)x; (void)p; (void)q;
  return -1;
#else
  bool negative = false;
  if (p < q && (*p == '-' || *p == '+')) negative = *p++ == '-';
  const char* a = p;                       // digits before the point: [a, ae); after it: [b, be)
  const char* ae = digits_end(p, q);
  const char* b = ae;
  const char* be = ae;
  p = ae;
  if (p < q && *p == '.') { b = p + 1; be = digits_end(b, q); p = be; }
  if (a == ae && b == be) return -1;
  long e = 0;
  if (p < q && (*p == 'e' || *p == 'E')) {
    ++p;
    bool down = false;
    if (p < q && (*p == '-' || *p == '+')) down = *p++ == '-';
    if (p >= q || q - p > 9) return -1;
    for (; p < q && digit(*p); ++p) e = 10 * e + (*p - '0');
    if (down) e = -e;
  }
  if (p != q) return -1;
  // the integer that the digits state, without zeros at either end, times 10^e
  while (a < ae && *a == '0') ++a;
  if (a == ae) while (b < be && *b == '0') { ++b; --e; }
  if (b < be) { while (b < be && be[-1] == '0') --be; }
  e -= (long)(be - b);
  if (b == be) while (a < ae && ae[-1] == '0') { --ae; ++e; }
  const long na = (long)(ae - a), nb = (long)(be - b), nd = na + nb;
  if (nd == 0) { mpfr_set_zero(x, negative ? -1 : 1); return 0; }
  if (nd > DIGITS_MAX || e > POWER_MAX || e < -POWER_MAX) return -1;
  char joined[DIGITS_MAX];
  const char* d = nb == 0 ? a : b;
  if (na && nb) { memcpy(joined, a, (size_t)na); memcpy(joined + na, b, (size_t)nb); d = joined; }
  mp_limb_t limb[DIGITS_MAX / 16 + 2];     // (16 digits are less than 54 bits)
  mp_size_t size = 0;
  long done = nd % 16;
  if (done) limb[size++] = value_of(d, (int)done);
  for (; done < nd; done += 16) {
    const mp_limb_t low = value_of(d + done, 16);
    if (size == 0) { limb[size++] = low; continue; }
    mp_limb_t high = mpn_mul_1(limb, limb, size, 10000000000000000ull);
    high += mpn_add_1(limb, limb, size, low);
    if (high) limb[size++] = high;
  }
  // as an mpfr number that uses these limbs, exact (the first digit is not zero, so neither is the first limb)
  const int up = __builtin_clzll(limb[size - 1]);
  if (up) mpn_lshift(limb, limb, size, (unsigned)up);
  mpfr_t whole;
  mpfr_custom_init_set(whole, negative ? -MPFR_REGULAR_KIND : MPFR_REGULAR_KIND, (mpfr_exp_t)(64 * size - up), (mpfr_prec_t)(64 * size), limb);
  if (e == 0) return mpfr_set(x, whole, MPFR_RNDN) != 0;
  const mpfr_prec_t prec = mpfr_get_prec(x), wide = (prec + 64 + 63) / 64 * 64;
  static thread_local Powers powers;
  if (powers.q != wide) powers.open(wide);
  bool exact;
  const __mpfr_struct* five = powers.get(e, &exact);
  const int inexact = mpfr_mul(powers.t, whole, five, MPFR_RNDN);
  int rounded;
  if (exact && !inexact) rounded = mpfr_set(x, powers.t, MPFR_RNDN) != 0;
  else {
    // Two roundings to nearest at `wide` bits: the product is off by less than 2^(its exponent - wide + 2).  If that leaves
    // no doubt on the first prec + 1 bits, the exact number rounds as the product does, and is no number of prec bits.
    if (!mpfr_can_round(powers.t, wide - 2, MPFR_RNDN, MPFR_RNDZ, prec + 1)) return -1;
    mpfr_set(x, powers.t, MPFR_RNDN);
    rounded = 1;
  }
  mpfr_mul_2si(x, x, e, MPFR_RNDN);        // (exact: far inside the range of MPFR)
  return rounded;
#endif
}

}  // namespace decimal
