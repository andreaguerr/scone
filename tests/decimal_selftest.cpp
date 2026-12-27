// Self-test of src/decimal.hpp: on every text decimal::read either gives the value of mpfr_strtofr, bit for bit and with its
// sign, and the same answer to "was it rounded?", or says that it does not decide.  What it must decide is counted too.
// The texts: written by hand; random digits with and without point and exponent; numbers that lie on a number of the
// precision asked, or half way between two of them, and their neighbours in the last digit; long ones; damaged ones.
#include "../src/decimal.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>

static long wrong = 0, decided = 0, left_over = 0;

static void one(const std::string& s, mpfr_prec_t prec) {
  mpfr_t x, y;
  mpfr_init2(x, prec);
  mpfr_init2(y, prec);
  const std::string followed = s + "7e9";    // what stands behind the text must not be read
  const int got = decimal::read(x, followed.data(), followed.data() + s.size());
  char* end;
  const int inexact = mpfr_strtofr(y, s.c_str(), &end, 10, MPFR_RNDN);
  bool ok = true;
  if (got < 0) ++left_over;
  else {
    ++decided;
    ok = !s.empty() && *end == '\0' && mpfr_number_p(y) && mpfr_equal_p(x, y) && mpfr_signbit(x) == mpfr_signbit(y) && (got != 0) == (inexact != 0);
  }
  if (!ok && wrong++ < 20) printf("WRONG at %ld bits: '%.80s' (%zu characters): %d, mpfr_strtofr %d\n", (long)prec, s.c_str(), s.size(), got, inexact);
  mpfr_clear(x);
  mpfr_clear(y);
}

int main(int argc, char** argv) {
  const long count = argc > 1 ? atol(argv[1]) : 200000;
  std::mt19937_64 gen(argc > 2 ? (unsigned long)atol(argv[2]) : 1);
  auto pick = [&](int a, int b) { return a + (int)(gen() % (unsigned)(b - a + 1)); };
  const mpfr_prec_t precs[] = {2, 24, 53, 64, 65, 107, 127, 128, 192, 256, 512, 767, 768, 769, 1024, 3000};
  const char* const by_hand[] = {
      "", "0", "-0", "+0", "00", "0.0", "-0.000e5", "0e-50", "0e99999", "1", "-1", "+1", ".5", "5.", "-.5e1", ".", "-", "+", "e5", "1e", "1e+", "1e-",
      "1.5.2", "1 ", "\t1", " 1", "0x10", "nan", "inf", "-inf", "1@5", "1e5x", "1E5", "1e+5", "1e-5", "100000", "1e2000", "1e-2000", "1e2001", "1e-2001",
      "0.1", "0.5", "0.25", "0.125", "2.5e-1", "1e1234567890", "1e-1234567890", "1e400000000", "9999999999999999", "99999999999999999999999999999999",
      "10000000000000000", "00000000000000000000000000000001", "0.00000000000000000000000000000001", "1,5", "--1", "+-1", "1e--5",
      "18446744073709551615", "18446744073709551616", "1_0", "1f"};
  for (const char* h : by_hand)
    for (const mpfr_prec_t p : precs) one(h, p);
  // numbers with as many digits as a matrix file has: all of them must be decided here, or the reader gains nothing
  const long before = left_over;
  for (int i = 0; i < 20000; ++i) {
    std::string s = pick(0, 1) ? "-" : "";
    s += (char)('1' + pick(0, 8));
    s += '.';
    for (int k = pick(20, 400); k > 0; --k) s += (char)('0' + pick(0, 9));
    s += "7e" + std::to_string(pick(-300, 300));
    one(s, 768);
  }
  const long missed = left_over - before;
  for (long i = 0; i < count; ++i) {
    mpfr_prec_t p = pick(0, 2) ? 768 : precs[pick(0, 15)];
    std::string s;
    const int kind = pick(0, 9);
    if (kind <= 4) {
      const int digits = pick(1, kind < 3 ? 260 : 20), point = pick(-1, digits);
      if (pick(0, 2) == 0) s += pick(0, 1) ? "-" : "+";
      for (int k = 0; k < digits; ++k) {
        if (k == point) s += '.';
        s += (char)('0' + (pick(0, 5) ? pick(0, 9) : 0));
      }
      if (pick(0, 1)) s += std::string(pick(0, 1) ? "e" : "E") + (pick(0, 1) ? "-" : pick(0, 1) ? "+" : "") + std::to_string(pick(0, pick(0, 3) ? 60 : 2100));
    } else if (kind <= 7) {
      if (p > 800) p = 768;
      mpz_t z;
      mpz_init_set_ui(z, 1);                 // p + 1 bits, the last one set: half way; not set: a number of p bits
      for (long k = 0; k <= (long)p; k += 32) { mpz_mul_2exp(z, z, 32); mpz_add_ui(z, z, (unsigned long)(gen() & 0xffffffffu)); }
      mpz_fdiv_q_2exp(z, z, (mp_bitcnt_t)(mpz_sizeinbase(z, 2) - (size_t)(p + 1)));
      if (kind == 5) mpz_clrbit(z, 0); else mpz_setbit(z, 0);
      mpfr_t m;
      mpfr_init2(m, p + 1);
      mpfr_set_z(m, z, MPFR_RNDN);
      mpfr_mul_2si(m, m, -(long)pick(0, (int)p + 40), MPFR_RNDN);
      if (pick(0, 1)) mpfr_neg(m, m, MPFR_RNDN);
      char* text;
      mpfr_asprintf(&text, "%.*Re", (int)p + 60, m);
      s = text;
      mpfr_free_str(text);
      if (kind == 7 || pick(0, 1)) { char& c = s[s.find('e') - 1]; c = (char)('0' + (c - '0' + 1) % 10); }
      mpfr_clear(m);
      mpz_clear(z);
    } else if (kind == 8) {
      s = "1" + std::string((size_t)pick(0, 60), '0');
      if (pick(0, 1)) s += "." + std::string((size_t)pick(0, 60), '0');
      if (pick(0, 1)) s += "e-" + std::to_string(pick(0, 80));
    } else {
      for (int k = i % 50 ? pick(15, 49) : pick(3990, 4200); k > 0; --k) s += (char)('0' + pick(0, 9));
    }
    if (!s.empty() && pick(0, 40) == 0) s[(size_t)pick(0, (int)s.size() - 1)] = "+-.eE x\"0"[pick(0, 8)];
    one(s, p);
  }
  printf("decimal text: %ld texts, %ld decided and compared with mpfr_strtofr, %ld wrong; %ld left to it, %ld of them among the 20000 numbers of a usual file\n",
         decided + left_over, decided, wrong, left_over, missed);
  const bool pass = wrong == 0 && (GMP_NUMB_BITS != 64 || missed == 0);
  printf("SELFTEST %s\n", pass ? "PASS" : "FAIL");
  return pass ? 0 : 1;
}
