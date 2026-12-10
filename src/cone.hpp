// Native cone problems.
//
// The problem is stated as it is in the S-matrix bootstrap, with no rescaling:
//
//   maximize  b.y + const   subject to a list of constraints, each of one of these kinds
//   (y real, n components; every coefficient may be given with any number of digits):
//
//   U  unitarity, elastic form      |1 + i g.y| <= 1             g a complex row
//   D  disc                         |s_0 + s.y| <= eta           s complex, eta > 0
//   L  linear inequality            c_0 + p.y >= 0
//   E  linear equality              c_0 + p.y  = 0               (eliminated when the file is read)
//   Q  second-order cone            t_0 + t.y >= |z_0 + z.y|     t real, z complex
//   P  real symmetric d x d matrix with affine entries, positive semidefinite
//   H  complex Hermitian d x d matrix with affine entries, positive semidefinite
//   C  coupled channels: a complex SYMMETRIC k x k matrix S(y) with affine entries
//      whose largest singular value is <= 1   (unitarity of k coupled channels)
//
// U is  2 Im(g.y) >= |g.y|^2 : a three-dimensional (rotated) second-order cone,
//     (2 - u) u >= w^2,      u = Im(g.y),  w = Re(g.y),
// carried in the coordinates (2 - u, w, u), the form in which a small slack is a
// small number.  Every kind is, for the solver, a small symmetric matrix that
// depends on a few rows a_q.y and must be positive semidefinite:
//     U, D   [[eta + Re S, Im S], [Im S, eta - Re S]]                     2 x 2
//     Q      [[t + Re z, Im z], [Im z, t - Re z]]                         2 x 2
//     H      [[Re M, -Im M], [Im M, Re M]]                               2d x 2d
//     C      1 + [[Re S, Im S], [Im S, -Re S]]                           2k x 2k
// (the last has eigenvalues 1 +- the singular values of S when S is symmetric).
//
// File format (text):
//     scone-cone-problem 2                      line 1  ("1" is accepted: U and L only)
//     n <number of variables>                   line 2
//     objective <v_1> ... <v_n> <constant>      line 3
//   then the records, in any order:
//     U <Re g_1> <Im g_1> ... <Re g_n> <Im g_n>
//     D <eta> <Re s_0> <Im s_0> <Re s_1> <Im s_1> ... <Re s_n> <Im s_n>
//     L <c_0> <p_1> ... <p_n>
//     E <c_0> <p_1> ... <p_n>
//     Q <t_0> <t_1> ... <t_n> <Re z_0> <Im z_0> <Re z_1> <Im z_1> ... <Re z_n> <Im z_n>
//     P <d>      then d(d+1)/2 lines "<c_0> <p_1> ... <p_n>",
//                one per entry, in the order (0,0), (1,0), (1,1), (2,0), (2,1), ...
//     H <d>      then d(d+1)/2 lines "<Re c_0> <Im c_0> <Re p_1> <Im p_1> ... <Re p_n> <Im p_n>",
//                the entries M_ij, i >= j, same order (M_ji is the conjugate; M_ii real)
//     C <k>      then k(k+1)/2 lines in the layout of H, the entries S_ij, i >= j (S_ji = S_ij)
//
// What the reader requires (anything else is an error that names the line):
//   - A line ends with a line feed, or with carriage return + line feed; the last line
//     of the file is complete (the file ends with a line feed).
//   - The three header lines are lines 1, 2 and 3: nothing before or between them.
//   - After line 3, empty lines, lines that hold only blanks and lines whose first
//     character is # are skipped BETWEEN records.  Inside a P, H or C record, from its
//     header line to its last entry line, such a line is an error.
//   - A keyword (scone-cone-problem, n, objective) or the letter of a record starts its
//     line and is followed by one space.  Numbers are separated by spaces or tabs.
//   - The version, n and the sizes d, k are plain integers (digits only) with nothing
//     else on the line; d and k lie between 1 and 64.
//   - A number is a decimal string: an optional sign, digits with an optional point
//     (at least one digit), an optional exponent e or E with an optional sign and
//     digits.  A number that is not zero, written as d.ddd x 10^E with d not 0, needs
//     -100000000 <= E <= 100000000.  (MPFR holds more, about 1e-323228496 to
//     1e+323228496, but the solver squares what it reads, and the squares must fit.)
//     "inf", "nan", MPFR's "@" exponent and stray bytes are errors.
//   - eta > 0 in D; the imaginary parts on the diagonal of H are zero.
//
// Before the solve the reader eliminates the equalities, drops the records that do not
// depend on y and hold, and removes from a block the directions on which it vanishes for
// every y; equalities that contradict each other and a record without y that fails make
// the problem infeasible (exit status 3).  These decisions are taken on the decimal
// numbers of the file, in exact rational arithmetic ("exact numbers" below).  The rounded
// numbers, each with a bound on its error, are a first look that settles the ordinary
// case and costs nothing.  How, and what is done when the exact arithmetic would take
// too long, is described where the decisions are made: "numbers with a bound on their
// error", the two routines that solve the equalities, "blocks that are singular for
// every y".
//
// An equality may also come as two opposite inequalities, c + a.y >= 0 and
// -(c + a.y) >= 0: that is how the input of SDPB, which has no equality, states one.  The
// reader finds such pairs, exactly, and reads each as the equality: see "two opposite
// records: an equality" (and, for matrix files, "matrix files: two opposite 1 x 1 blocks"
// at the end of this file).
//
// Sizes near threshold.  In D, Q and C the constants eta -+ Re s_0, t_0 -+ Re z_0 and
// delta_ij -+ Re c_0 are formed first, here and in the final check, by one routine
// (constant_sum): the two decimal numbers are added exactly and the sum is rounded once,
// so the reader and the final check hold the same constants.  The part that depends on y
// is added to them.  A slack far below the size of these numbers is therefore kept: an
// amplitude of size 1e-170 written as S = 1 + i T, or a fixed part S_0 = 1 - 1e-340
// next to eta = 1.
#pragma once
#include <fcntl.h>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include "pmp.hpp"

namespace cone {

struct Line { const char* p; const char* e; };

[[noreturn]] inline void fail(const std::string& path, long line, const char* msg) {
  fprintf(stderr, "%s, line %ld: %s\n", path.c_str(), line + 1, msg);
  exit(1);
}

inline bool digit(char c) { return c >= '0' && c <= '9'; }
inline bool blank(char c) { return c == ' ' || c == '\t'; }

// Is [p, q) a decimal number: an optional sign, digits with an optional point (at
// least one digit), an optional exponent?  MPFR would take more than that ("1@3" is
// 1000 for it, and it stops reading at a NUL byte), so a token is checked before
// MPFR sees it.  *nonzero: the mantissa has a digit other than 0.
inline bool decimal_p(const char* p, const char* q, bool* nonzero) {
  long digits = 0;
  *nonzero = false;
  if (p < q && (*p == '+' || *p == '-')) ++p;
  for (; p < q && digit(*p); ++p) { ++digits; if (*p != '0') *nonzero = true; }
  if (p < q && *p == '.')
    for (++p; p < q && digit(*p); ++p) { ++digits; if (*p != '0') *nonzero = true; }
  if (digits == 0) return false;
  if (p < q && (*p == 'e' || *p == 'E')) {
    ++p;
    if (p < q && (*p == '+' || *p == '-')) ++p;
    if (p == q) return false;
    while (p < q && digit(*p)) ++p;
  }
  return p == q;
}

// The range of the numbers of a file.  A number that is not zero is d.ddd x 10^E with d
// not 0, and E must lie between -DECIMAL_RANGE and DECIMAL_RANGE.  MPFR itself holds
// about 1e-323228496 to 1e+323228496, but the solver squares what it reads (the norms of
// the rows, eta^2 of a disc), and a square must be a number too: a file written at
// 1e-300000000 has squares of 1e-600000000, which MPFR does not hold.  With
// this range a square is inside 1e+-200000002, and a file written throughout at either
// end of it is solved like the same file at scale one.
const long DECIMAL_RANGE = 100000000;
// 2^-BINARY_INSIDE and 2^BINARY_INSIDE are within that range (10^100000000 = 2^332192809.49):
// a number between them needs no second look.
const long BINARY_INSIDE = 332192808;
const char* const MALFORMED = "wrong number of entries, or a malformed number";
const char* const OUT_OF_RANGE = "a number outside the range of this program: a number that is not zero must lie between 1e-100000000 and 1e+100000000 in size";

// E of the decimal number [p, q), which is not zero, written as d.ddd x 10^E with d not 0.
// (An exponent field of more than 18 digits is beyond every range: LONG_MAX or LONG_MIN.)
inline long decimal_exponent(const char* p, const char* q) {
  if (*p == '+' || *p == '-') ++p;
  long place = 0, lead = 0;   // the place of the digit being read, 0 for the units; that of the first digit that is not 0
  bool found = false, point = false;
  for (; p < q && *p != 'e' && *p != 'E'; ++p) {
    if (*p == '.') { point = true; continue; }
    if (point) --place;
    else if (found) ++lead;   // (a digit before the point moves the first one a place up)
    if (!found && *p != '0') { found = true; lead = point ? place : 0; }
  }
  if (p == q) return lead;
  ++p;
  const bool neg = *p == '-';
  if (*p == '+' || *p == '-') ++p;
  while (p < q && *p == '0') ++p;
  if (q - p > 18) return neg ? LONG_MIN : LONG_MAX;
  long field = 0;
  for (; p < q; ++p) field = 10 * field + (*p - '0');
  return lead + (neg ? -field : field);
}

// The token [p, q) into x; false if it is not a decimal number, or if it is outside the
// range above.  The token is copied into a NUL-terminated buffer first: the MPFR parser
// must not be handed the (unterminated, possibly gigabyte-long) file mapping.
// *rounded (if asked for): the binary number is not exactly the decimal one.
// *range (if asked for) is set when the token is a number and is refused for its size.
inline bool set_number(Mp& x, const char* p, const char* q, char* rounded = nullptr, bool* range = nullptr) {
  bool nonzero;
  if (!decimal_p(p, q, &nonzero)) return false;
  char small[512];
  std::string big;
  const size_t len = (size_t)(q - p);
  const char* tok;
  if (len < sizeof small) { memcpy(small, p, len); small[len] = '\0'; tok = small; }
  else { big.assign(p, len); tok = big.c_str(); }
  char* end;
  const int inexact = mpfr_strtofr(x.v, tok, &end, 10, MPFR_RNDN);
  if (*end != '\0') return false;
  if (rounded) *rounded = inexact != 0;
  if (!nonzero) return true;
  // A number beyond the range of MPFR comes back as infinity, as zero or as MPFR's
  // smallest number.  (Read off the value, not off MPFR's flags, which the threads of the
  // reader may share.)  Near the ends of the range the decimal number itself decides.
  bool inside = mpfr_number_p(x.v) && !mpfr_zero_p(x.v);
  if (inside) {
    const long e2 = (long)mpfr_get_exp(x.v);
    if (e2 < -BINARY_INSIDE || e2 > BINARY_INSIDE) inside = labs(decimal_exponent(p, q)) <= DECIMAL_RANGE;
  }
  if (!inside && range) *range = true;
  return inside;
}

// parse `count` numbers, separated by spaces or tabs, from [p, e) into out[0..count);
// nothing else may be on the line.  For the final check: rounded[k] says whether number
// k was rounded on conversion, token[k] is where it stands in the file.  *range: see
// set_number.
inline bool parse_numbers(const char* p, const char* e, long count, Mp* out, char* rounded = nullptr, Line* token = nullptr, bool* range = nullptr) {
  for (long k = 0; k < count; ++k) {
    while (p < e && blank(*p)) ++p;
    if (p >= e) return false;
    const char* q = p;
    while (q < e && !blank(*q)) ++q;
    if (!set_number(out[k], p, q, rounded ? rounded + k : nullptr, range)) return false;
    if (token) token[k] = Line{p, q};
    p = q;
  }
  while (p < e && blank(*p)) ++p;
  return p == e;
}

// A line whose numbers parse_numbers has refused, and not for the size of one of them: where its numbers stand, and
// how many of them it must hold.  (p == nullptr: no such line.)
struct BadNumbers { const char* p = nullptr; const char* e = nullptr; long count = 0; };

// What is wrong with such a line, for the message: the first word that is no number, quoted as it stands in the
// file, and the number of words of the line where that is not the count it needs ("expected 7 numbers, found 6").
// A byte that cannot be printed is shown as \x and its code (a minus sign or a blank that is not ASCII, a NUL, a
// carriage return in the middle of a line); a long word is cut.
inline std::string malformed_text(const BadNumbers& where) {
  long found = 0;
  bool have_word = false, cut = false;
  std::string word;
  for (const char* p = where.p; p < where.e;) {
    while (p < where.e && blank(*p)) ++p;
    if (p >= where.e) break;
    const char* q = p;
    while (q < where.e && !blank(*q)) ++q;
    ++found;
    bool nonzero;
    if (!have_word && !decimal_p(p, q, &nonzero)) {
      have_word = true;
      for (const char* c = p; c < q; ++c) {
        if (word.size() >= 40) { cut = true; break; }
        const unsigned char ch = (unsigned char)*c;
        char code[8];
        if (ch >= 0x20 && ch < 0x7f) word += (char)ch;
        else { snprintf(code, sizeof code, "\\x%02x", (unsigned)ch); word += code; }
      }
    }
    p = q;
  }
  const std::string needs = std::to_string(where.count) + (where.count == 1 ? " number" : " numbers");
  if (have_word)
    return "'" + word + (cut ? "..." : "") + "' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)" +
           (found != where.count ? "; and the line holds " + std::to_string(found) + (found == 1 ? " entry" : " entries") + " where " + needs +
                                   (where.count == 1 ? " is expected" : " are expected") : "");
  if (found != where.count) return "expected " + needs + ", found " + std::to_string(found);
  return MALFORMED;
}

// ---- exact numbers ---------------------------------------------------------------------
// A number of the file is a decimal string, that is a fraction with a power of ten below,
// and so is everything that sums, products and the elimination of the equalities make of
// such numbers.  The solver computes with the numbers rounded to --prec bits; but whether
// a number is zero, and which sign it has, cannot always be read off a rounded number:
// 1 - 0.99...9 with 240 nines is 1e-240 in the file and rounding noise at 768 bits.
// Where a decision of the reader or of the final check hangs on such a number, it is
// computed from the decimal strings in rational arithmetic (GMP), in which nothing is
// rounded: the constants eta -+ Re s_0 and their like, a record that does not depend on
// y, the solved form of the equalities and what it makes of a row, the directions on
// which a block vanishes.  None of this is done for the numbers of a U or L record that
// is simply read: a single number is rounded once by MPFR, and that is exact enough.
//
// What it costs is digits: 1e-20000 as a fraction has a denominator of 20000 digits.
// Numbers whose decimal exponent is beyond EXACT_REACH (and beyond their own length) are
// therefore not turned into fractions.  A decision that would need one is taken on the
// rounded numbers and their error bounds, and only if those decide it for certain;
// otherwise the run stops and names the line.
const long EXACT_REACH = 20000;

// A decimal token (already checked by decimal_p, and by set_number for its range) as
// m 10^e with m an integer.
inline void decimal_split(const Line& t, mpz_t m, long* e) {
  std::string digits;
  const char* p = t.p;
  const bool neg = *p == '-';
  if (*p == '+' || *p == '-') ++p;
  long frac = 0;
  bool point = false;
  for (; p < t.e && *p != 'e' && *p != 'E'; ++p) {
    if (*p == '.') { point = true; continue; }
    digits += *p;
    if (point) ++frac;
  }
  const long ex = p < t.e ? strtol(std::string(p + 1, t.e).c_str(), nullptr, 10) : 0;
  mpz_set_str(m, digits.c_str(), 10);
  if (neg) mpz_neg(m, m);
  *e = mpz_sgn(m) == 0 ? 0 : ex - frac;   // (a zero has no exponent of its own)
}

// a fraction, with the semantics of a value
struct Rat {
  mpq_t q;
  Rat() { mpq_init(q); }
  Rat(const Rat& o) { mpq_init(q); mpq_set(q, o.q); }
  Rat(Rat&& o) noexcept { mpq_init(q); mpq_swap(q, o.q); }
  Rat& operator=(const Rat& o) { if (this != &o) mpq_set(q, o.q); return *this; }
  Rat& operator=(Rat&& o) noexcept { mpq_swap(q, o.q); return *this; }
  ~Rat() { mpq_clear(q); }
};
inline bool zero(const Rat& a) { return mpq_sgn(a.q) == 0; }
inline int sgn(const Rat& a) { return mpq_sgn(a.q); }
inline void add_mul(Rat& a, const Rat& f, const Rat& b, Rat& t) { mpq_mul(t.q, f.q, b.q); mpq_add(a.q, a.q, t.q); }   // a += f b  (t: scratch)
inline void sub_mul(Rat& a, const Rat& f, const Rat& b, Rat& t) { mpq_mul(t.q, f.q, b.q); mpq_sub(a.q, a.q, t.q); }   // a -= f b
// a += k b for a small integer k
inline void add_times(Rat& a, long k, const Rat& b, Rat& t) {
  if (k == 0) return;
  mpq_set_si(t.q, k, 1);
  mpq_mul(t.q, t.q, b.q);
  mpq_add(a.q, a.q, t.q);
}
// the fraction rounded once to the working precision; the value MPFR returns (zero: nothing was rounded)
inline int round_to(Mp& x, const Rat& a) { return mpfr_set_q(x.v, a.q, MPFR_RNDN); }
inline Mp mp_of(const Rat& a) { Mp x; round_to(x, a); return x; }
// |a| to the digits of a double, never below it: for the sizes by which pivots are chosen and bounds are kept
inline Mag mag_up(const Rat& a) {
  if (zero(a)) return Mag();
  long en, ed;
  const double n = mpz_get_d_2exp(&en, mpq_numref(a.q)), d = mpz_get_d_2exp(&ed, mpq_denref(a.q));   // (both truncated)
  return mag_make(std::fabs(n) / d * (1.0 + 0x1p-50), en - ed);
}
// the number of bits that numerator and denominator of a take together: what an operation on it costs
inline double bits_of(const Rat& a) { return (double)(mpz_sizeinbase(mpq_numref(a.q), 2) + mpz_sizeinbase(mpq_denref(a.q), 2)); }

// The token as a fraction; false if its decimal exponent is beyond EXACT_REACH and beyond
// the length of the token itself (0.00...01 written out is as long as its fraction).
inline bool rat_of(const Line& t, Rat& out) {
  mpz_t m, pw;
  mpz_inits(m, pw, (mpz_ptr) nullptr);
  long e = 0;
  decimal_split(t, m, &e);
  const bool ok = labs(e) <= EXACT_REACH + (long)(t.e - t.p);
  if (ok) {
    mpz_ui_pow_ui(pw, 10, (unsigned long)labs(e));
    if (e >= 0) {
      mpz_mul(mpq_numref(out.q), m, pw);
      mpz_set_ui(mpq_denref(out.q), 1);
    } else {
      mpz_set(mpq_numref(out.q), m);
      mpz_set(mpq_denref(out.q), pw);
      mpq_canonicalize(out.q);
    }
  }
  mpz_clears(m, pw, (mpz_ptr) nullptr);
  return ok;
}

// the numbers of a line that was read before (they are well formed), as tokens
inline void split(const char* p, const char* e, std::vector<Line>& tok) {
  tok.clear();
  for (;;) {
    while (p < e && blank(*p)) ++p;
    if (p >= e) return;
    const char* q = p;
    while (q < e && !blank(*q)) ++q;
    tok.push_back(Line{p, q});
    p = q;
  }
}

// a + sign * b for two numbers of the file, EXACTLY, then rounded once into `out`.
// *inexact (if asked for): the value MPFR returned for that one rounding.
// The decimal tokens are added as integers on their common power of ten, whatever that
// power is, and MPFR rounds the decimal number that results, as it does a number of the
// file.  Adding the two rounded numbers is not the same thing: that sum is known only to
// the rounding of each of them, 1e-231 of their size at 768 bits, and what 0.1 - 0.1 or
// 1 - 0.99...9 leaves for a slack of 1e-340 is lost in it.
// false (and `out` untouched) if the two numbers lie more than EXACT_REACH decimal places
// apart, and further than they are long: their sum written out would have that many
// digits.  Two numbers that cancel are never that far apart.
inline bool exact_sum(const Line& a, const Line& b, int sign, Mp& out, int* inexact = nullptr) {
  mpz_t ma, mb, pw;
  mpz_inits(ma, mb, pw, (mpz_ptr) nullptr);
  long ea = 0, eb = 0;
  decimal_split(a, ma, &ea);
  decimal_split(b, mb, &eb);
  if (mpz_sgn(ma) == 0) ea = eb;
  if (mpz_sgn(mb) == 0) eb = ea;
  const long e = std::min(ea, eb);
  const bool ok = std::max(ea, eb) - e <= EXACT_REACH + (long)(a.e - a.p) + (long)(b.e - b.p);
  if (ok) {
    mpz_ui_pow_ui(pw, 10, (unsigned long)(ea - e));
    mpz_mul(ma, ma, pw);
    mpz_ui_pow_ui(pw, 10, (unsigned long)(eb - e));
    mpz_mul(mb, mb, pw);
    if (sign > 0) mpz_add(ma, ma, mb); else mpz_sub(ma, ma, mb);
    std::string text(mpz_sizeinbase(ma, 10) + 2, '\0');
    mpz_get_str(&text[0], 10, ma);
    text.resize(strlen(text.c_str()));
    text += "e" + std::to_string(e);
    const int r = mpfr_strtofr(out.v, text.c_str(), nullptr, 10, MPFR_RNDN);
    if (inexact) *inexact = r;
  }
  mpz_clears(ma, mb, pw, (mpz_ptr) nullptr);
  return ok;
}

// The constants of D, Q and C: eta -+ Re s_0, t_0 -+ Re z_0, delta_ij -+ Re c_0.  The
// reader and the final check both take them from here, so that they hold the same number:
// the exact sum rounded once, with what that one rounding can have done as its bound.
// av, bv: the two numbers as they were read.  They serve only when the two are too far
// apart for the exact sum; then nothing cancels, and the sum of the rounded numbers, each
// with its rounding, is as good.
inline Ball constant_sum(const Line& a, const Mp& av, const Line& b, const Mp& bv, int sign) {
  Ball out;
  int inexact = 0;
  if (exact_sum(a, b, sign, out.v, &inexact)) {
    ball_rounded(out, inexact);
    return out;
  }
  Ball x(av), y(bv);
  ball_rounded(x, 1);
  ball_rounded(y, 1);
  return sign > 0 ? x + y : x - y;
}
// the token "1", for delta_ii
inline Line token_one() {
  static const char one[] = "1";
  return Line{one, one + 1};
}

// A plain integer between lo and hi that stands alone in [p, e): the version, n, a
// matrix size.  Digits only, and the whole rest of the line is looked at: "2.9",
// "2 junk", "2x" and 4294967298 are errors, they are not 2.
inline bool parse_count(const char* p, const char* e, long lo, long hi, long* out) {
  while (p < e && blank(*p)) ++p;
  while (e > p && blank(e[-1])) --e;
  if (p == e || e - p > 18) return false;   // 18 digits fit in a long
  for (const char* q = p; q < e; ++q)
    if (!digit(*q)) return false;
  const long v = strtol(std::string(p, e).c_str(), nullptr, 10);
  if (v < lo || v > hi) return false;
  *out = v;
  return true;
}

// ---- records ---------------------------------------------------------------------
struct Rec {
  char kind;   // U D L E Q P H C
  long line;   // index of the record's first line
  int sz;      // d of P and H, k of C; 0 otherwise
};
inline bool bounding(char kind) { return kind == 'U' || kind == 'D' || kind == 'C'; }
inline int block_d(const Rec& r) { return r.kind == 'L' ? 1 : (r.kind == 'P' ? r.sz : (r.kind == 'H' || r.kind == 'C') ? 2 * r.sz : 2); }
inline int block_r(const Rec& r) {
  switch (r.kind) {
    case 'L': return 1;
    case 'U': case 'D': return 2;
    case 'Q': return 3;
    case 'P': return pdim(r.sz);
    case 'H': return r.sz * r.sz;
    default: return r.sz * (r.sz + 1);   // C
  }
}
inline long entry_lines(const Rec& r) { return (r.kind == 'P' || r.kind == 'H' || r.kind == 'C') ? pdim(r.sz) : 0; }

struct File {
  int fd = -1;
  const char* data = nullptr;
  size_t size = 0;
  std::vector<Line> lines;   // without the line feed, and without the carriage return of a CR LF ending
  int n = 0, version = 0;
  std::vector<Rec> recs;
  // A line that does not fit the format ends the list of records.  It is kept here
  // and not reported at once: a malformed number on an earlier line comes first.
  long bad_line = -1;
  const char* bad_msg = nullptr;
  void close_() { if (data) munmap((void*)data, size); if (fd >= 0) close(fd); data = nullptr; fd = -1; }
};

// a line that is skipped between records: empty, only blanks, or a comment
inline bool skipped(const Line& l) {
  if (l.p < l.e && *l.p == '#') return true;
  for (const char* p = l.p; p < l.e; ++p)
    if (!blank(*p)) return false;
  return true;
}

// map the file, split it in lines, read the header and list the records
inline void scan(const std::string& path, File& F) {
  F.fd = open(path.c_str(), O_RDONLY);
  if (F.fd < 0) { perror(path.c_str()); exit(1); }
  struct stat st;
  if (fstat(F.fd, &st) != 0) { perror(path.c_str()); exit(1); }
  if (!S_ISREG(st.st_mode)) { fprintf(stderr, "%s: not a regular file\n", path.c_str()); exit(1); }
  F.size = (size_t)st.st_size;
  if (F.size == 0) { fprintf(stderr, "%s: the file is empty\n", path.c_str()); exit(1); }   // (mmap refuses a length of zero)
  F.data = (const char*)mmap(nullptr, F.size, PROT_READ, MAP_PRIVATE, F.fd, 0);
  if (F.data == MAP_FAILED) { perror((path + ": mmap").c_str()); exit(1); }
  if (F.data[F.size - 1] != '\n') { fprintf(stderr, "%s: the file must end with a newline\n", path.c_str()); exit(1); }
  for (const char* p = F.data; p < F.data + F.size;) {
    const char* e = (const char*)memchr(p, '\n', (size_t)(F.data + F.size - p));
    F.lines.push_back(Line{p, e > p && e[-1] == '\r' ? e - 1 : e});   // a carriage return counts only here: anywhere else it is a stray byte
    p = e + 1;
  }
  const std::vector<Line>& lines = F.lines;
  auto starts = [&](const Line& l, const char* w) { size_t k = strlen(w); return (size_t)(l.e - l.p) >= k && memcmp(l.p, w, k) == 0; };
  long v = 0;
  if (!starts(lines[0], "scone-cone-problem "))
    fail(path, 0, "not a scone cone problem: line 1 must be \"scone-cone-problem 2\"; comments, lines that begin with #, can stand after the "
                  "three header lines");
  if (!parse_count(lines[0].p + 19, lines[0].e, 1, 2, &v)) fail(path, 0, "unknown version of the cone format (this program reads versions 1 and 2)");
  F.version = (int)v;
  if (lines.size() < 2 || !starts(lines[1], "n ")) fail(path, 1, "expected: n <number of variables>");
  if (!parse_count(lines[1].p + 2, lines[1].e, 1, INT_MAX - 2, &v)) fail(path, 1, "bad number of variables");
  F.n = (int)v;
  if (lines.size() < 3 || !starts(lines[2], "objective ")) fail(path, 2, "expected: objective v_1 ... v_n constant");
  // n + 1 numbers take 2 n + 1 characters at least: tested before anything of size n is allocated
  if (lines[2].e - (lines[2].p + 10) < 2L * F.n + 1)
    fail(path, 2, ("the objective needs n + 1 numbers: " + malformed_text(BadNumbers{lines[2].p + 10, lines[2].e, (long)F.n + 1})).c_str());
  for (long i = 3; i < (long)lines.size();) {
    const Line& l = lines[i];
    if (skipped(l)) { ++i; continue; }
    const char k = *l.p;
    Rec r{k, i, 0};
    long at = i;
    const char* msg = nullptr;
    if (l.e - l.p < 2 || l.p[1] != ' ' || !memchr("UDLEQPHC", k, 8)) msg = "a record starts with one of U D L E Q P H C followed by a space";
    else if (k != 'U' && k != 'L' && F.version < 2) msg = "this record needs 'scone-cone-problem 2' on the first line";
    else if (k == 'P' || k == 'H' || k == 'C') {
      long sz = 0;
      if (!parse_count(l.p + 2, l.e, 1, 64, &sz)) msg = "matrix size must be between 1 and 64";
      else if (i + pdim((int)sz) >= (long)lines.size()) msg = "the file ends inside this matrix record";
      else {
        r.sz = (int)sz;
        for (long q = 1; q <= pdim(r.sz) && !msg; ++q)
          if (skipped(lines[i + q])) { at = i + q; msg = "blank or comment line inside a matrix record"; }
      }
    }
    if (msg) { F.bad_line = at; F.bad_msg = msg; break; }
    F.recs.push_back(r);
    i += 1 + entry_lines(r);
  }
}

// ---- numbers with a bound on their error ---------------------------------------------
// The elimination of the equalities and what follows from it (their substitution in the
// constraint rows, the search for directions on which a block vanishes) must decide
// whether a number is zero.  No threshold fixed in advance can: a coefficient 1e-250
// may be data, and 1e-40 the rounding residue of a cancellation among numbers of size
// 1e190.  Every rounded number is therefore carried with a bound on its error, a value
// (Mp) and a Mag: the rounding of the file's decimal numbers and of every operation
// since.  Then
//     |v| >= 2^known_bits * bound   known well enough to divide by, or to stand as a coefficient
//     |v| <= bound                  zero, as far as this precision can tell
//     in between                    certainly not zero, but too few of its digits are left
// The bounds serve in two ways.
//   - As a first look.  A number that stands derived_bits above its bound is not zero,
//     and it is kept as it was computed.  Any other number is computed again from the
//     decimal strings, in fractions (see "exact numbers"): then it is known whether it is
//     zero, and if it is not, its bound says how many of its bits the rounded numbers of
//     the solve and of the final check can show.  With fewer than derived_bits the run
//     stops, names the line and gives the --prec at which there would be enough.
//   - In place of exact arithmetic, where that is not to be had: when the equalities are
//     too many or too long to be solved in fractions (see exact_allowance), or when a
//     number is beyond EXACT_REACH.  There a number that is not above its bound is set
//     to zero as before, but nothing is concluded from such a zero: a row that vanishes,
//     a direction on which a block is singular, a record that holds with equality, each
//     stops the run when it rests on one.
// known_bits is 100, thirty digits: the margin above rounding that the change of
// variables asks of a column (pmp::precondition).  At a --prec below 200 it is half of
// --prec, the accuracy to which the final check asks an equality to hold.  That is what
// is asked of a pivot of the equalities.  What is computed FROM the solved form (the
// rows and the objective after the substitution, the constant that an unused equality
// is left with) inherits its bounds, a few bits wider, and is asked for derived_bits,
// 32 bits fewer: a pivot that is only just known must not make every row unknown.
inline long known_bits() { return std::min<long>(100, (long)Mp::prec / 2); }
inline long derived_bits() { return known_bits() - std::min<long>(32, known_bits() / 2); }
// the precision at which a number that has `bits` bits left at this one would have `need` (100, or 68 for a derived one)
// (bits is negative for a number that lies below its bound, which exact arithmetic can tell)
inline long enough_prec(long bits, long need) {
  const long lost = (long)Mp::prec - bits;   // what the cancellation takes, whatever the precision
  return lost + need + 16;
}
// An entry of a constraint row, as the reader stores it, is within this many roundings of
// what the file says: one for a number of the file, up to nine for the sum of two of them
// that do not cancel (the rows of Q; a sum that cancels is formed exactly, see read()).
const int FILE_ROUNDINGS = 9;
inline Mag rounding_unit() { return mag_2exp(-(long)Mp::prec); }   // relative error of one rounding to nearest
inline bool exact_zero(const Mp& v, const Mag& e) { return mpfr_zero_p(v.v) && e.m == 0; }
inline bool is_zero(const Mp& v, const Mag& e) { return cmp_abs(v, e) <= 0; }
inline bool stands_above(const Mp& v, const Mag& e, long bits) { return !mpfr_zero_p(v.v) && cmp_abs(v, mag_shift(e, bits)) >= 0; }
inline bool is_known(const Mp& v, const Mag& e) { return stands_above(v, e, known_bits()); }
inline bool is_derived(const Mp& v, const Mag& e) { return stands_above(v, e, derived_bits()); }
// the bits of v that stand above its error bound, to within one (v not zero)
inline long bits_known(const Mp& v, const Mag& e) { return e.m == 0 ? LONG_MAX : (long)mpfr_get_exp(v.v) - e.e; }

// a <- a - f b.  ae, fe, be: the bounds; fa, ba: |f| and |b|; t: scratch.
inline void submul(Mp& a, Mag& ae, const Mp& f, const Mag& fe, const Mag& fa, const Mp& b, const Mag& be, const Mag& ba, Mp& t) {
  const int r1 = mpfr_mul(t.v, f.v, b.v, MPFR_RNDN);
  const int r2 = mpfr_sub(a.v, a.v, t.v, MPFR_RNDN);
  // |f b - f* b*| <= |f| be + fe (|b| + be); a rounded result is off by at most 2^-prec of itself.
  // (An operation that is exact adds nothing: exact data stay exact.)
  ae = ae + fa * be + fe * (ba + be);
  if (r1) ae = ae + mag_up(t) * rounding_unit();
  if (r2) ae = ae + mag_up(a) * rounding_unit();
}
// an upper bound of 1 / (|p| - pe), for a p that is known (|p| > pe)
inline Mag inverse_bound(const Mp& p, const Mag& pe) {
  Mp lo, r;
  const Mp e = mag_mp(pe);
  mpfr_abs(lo.v, p.v, MPFR_RNDD);
  mpfr_sub(lo.v, lo.v, e.v, MPFR_RNDD);
  mpfr_ui_div(r.v, 1, lo.v, MPFR_RNDU);
  return mag_up(r);
}
// a <- a / p; inv = inverse_bound(p, pe)
inline void divide(Mp& a, Mag& ae, const Mp& p, const Mag& pe, const Mag& inv) {
  const int r = mpfr_div(a.v, a.v, p.v, MPFR_RNDN);
  const Mag q = mag_up(a);
  ae = (ae + q * pe * 1.01) * inv;   // |a/p - a*/p*| <= (ae + |a/p| pe) / (|p| - pe)
  if (r) ae = ae + q * rounding_unit();
}

[[noreturn]] inline void stop(const std::string& path, long line, const std::string& msg, int status) {
  fprintf(stderr, "%s, line %ld: %s\n", path.c_str(), line + 1, msg.c_str());
  exit(status);
}
// the same for a place that is given in words ("line 12", "block 7 (counting from 0)")
[[noreturn]] inline void stop_at(const std::string& path, const std::string& where, const std::string& msg, int status) {
  fprintf(stderr, "%s, %s: %s\n", path.c_str(), where.c_str(), msg.c_str());
  exit(status);
}

// Where an equality comes from: what the messages call it, and where the reader takes its numbers.
struct EqSource {
  long at = 0;          // native file: the index of the first line of its record; matrix file: the number of its block
  char kind = 'E';      // 'E' an E record of the file
                        // 'O' two opposite inequalities, which state it together (see "two opposite records: an equality")
                        // 'M' an entry of two opposite matrix records, which vanishes
                        // 'F' an entry of one record that must vanish: an equality in disguise (see read())
  long partner = -1;    // 'O', 'M': where the second of the two records stands
  // Native file, kinds E, O and M: the equality is c + p.y = 0 with numbers that stand on ONE line of the file, and it is
  // read from that line as an E record is, each number with the rounding of its own conversion (none, if it is a binary
  // number): the line of an E or L record, the entry line of a P 1 or H 1 record, the line of an entry of a matrix.
  long line = -1;       // the index of that line; -1 for kind F
  int skip = 0;         // the characters before its first number (the letter of an E or L record and the space after it)
  int step = 1;         // its numbers are the tokens first, first + step, ... of the line: c, p_1, ..., p_n.  An entry line of an
  int first = 0;        //   H record holds real and imaginary parts in turn: step 2, and first 0 (the real parts) or 1
  // Kind F: the numbers are those of entry `entry` of the packed matrix of block `block` of the reader.
  long block = -1;
  int entry = 0;
  long pair = -1;       // 'O', 'M' of a native file: the block of the first record of the pair that states it
  bool matrix_file = false;   // the places are blocks of a matrix file, counted from 0
  std::string where() const { return matrix_file ? "block " + std::to_string(at) + " (counting from 0)" : "line " + std::to_string(at + 1); }
  std::string partner_text() const { return matrix_file ? "block " + std::to_string(partner) : "line " + std::to_string(partner + 1); }
  // the equality in words, as the subject of a sentence that is printed with the place `at`
  std::string name() const {
    switch (kind) {
      case 'O': return std::string(matrix_file ? "the equality that this block and the opposite " : "the equality that this inequality and the opposite one of ") +
                       partner_text() + " state together";
      case 'M': return "the equality of line " + std::to_string(line + 1) + " (" +
                       (step == 1 ? "an entry" : first == 0 ? "the real part of an entry" : "the imaginary part of an entry") +
                       " of the matrix of this record, which must be zero because the record of " + partner_text() + " is the opposite matrix)";
      case 'F': return "the equality that an entry of this record vanishes (it holds only there)";
      default: return "this equality";
    }
  }
  // one that is written as such, or stated by a pair: when it follows from the others the report says so
  bool reported() const { return kind == 'E' || kind == 'O'; }
  // What to do with one of which rounded numbers cannot say whether it follows from the others, for the message
  // (solve_equalities).  An entry of two opposite matrices cannot be taken out of the file on its own.
  const char* if_it_follows() const {
    return kind == 'M' ? "If it follows from the others, write the equalities that the two opposite records state as E records in their place, without this one."
                       : "If it follows from the others, take it out of the file.";
  }
};

// ---- equalities ------------------------------------------------------------------
// e0 + E y = 0, q equalities, brought to reduced row echelon form.  On return
//     y[epiv[p]] = eh0[p] + sum_f eH[p*nf + f] y[efree[f]],   p < rank,
// in P, with what the substitution needs to bound its own rounding (P.eHw, P.eh0w).
// Two routines do it.  solve_equalities_exact computes in fractions and is the one that
// runs unless the work would pass exact_allowance(); solve_equalities, further down,
// computes in rounded numbers with a bound on every error.  Both make the same choices:
//
//   pivot          Sizes are those of TERMS: a coefficient times the natural size of its
//                  variable, size[j], which the inequality rows give (see read()).  The
//                  next equality to be used is the one of which the largest fraction is
//                  left, its largest term now against its largest term in the file; the
//                  first such equality in the file.  In it the pivot is the largest term.
//                  (The largest coefficient is not the largest term: solving
//                  1e-20 y1 + y2 = 1 for y1 leaves a feasible set 1e20 away from the origin
//                  and 1e-20 thin.  And the order of the file is not the right order when
//                  some equalities follow from others: of two large equalities and their
//                  small difference, the small one and one large one determine y to the
//                  last digit of each of the three; the two large ones do not.)
//   dependent      an equality of which the others leave nothing.  It is not used;
//                  P.notes names the line.
//   contradictory  an equality of which the others leave a constant alone: the problem is
//                  infeasible (exit status 3).
// src says where each equality comes from (EqSource): an E line, two opposite records that
// state it together, or an entry of the matrix of a record that vanishes (an equality in
// disguise, see read()); the messages name it accordingly, with its place.
// fate (if asked for) says of each equality what became of it when the routine returns:
//     1  it was used: a variable was eliminated with it;
//     2  it follows from the others, exactly: nothing at all is left of it;
//     0  neither is known.  That is only ever said in rounded numbers, and only of an
//        equality in disguise (kind F), whose record is examined again afterwards.
// The reader takes the two records of a pair for zero where the equalities hold only when
// every equality that the pair states has fate 1 or 2 (read_once).

// How much exact arithmetic the elimination of the equalities may spend, in the units in
// which solve_equalities_exact counts its work (see there).  For orientation: 7 dense
// equalities in 131 variables with numbers of 135 digits are 2e7 units, 20 equalities in
// 800 variables are 3e9 units, and 40 in 400 variables are 1.1e10 units.  The default
// allowance is 1e10 units, so the first two of these are solved in fractions and the
// third is not.  Beyond the allowance the equalities are eliminated in rounded
// arithmetic.  The environment variable SCONE_EXACT_WORK sets another allowance (0:
// never in fractions; for tests, and for a file that is worth a longer wait).
inline double exact_allowance() {
  const char* s = getenv("SCONE_EXACT_WORK");
  return s ? atof(s) : 1e10;
}

// the solved form of the equalities in fractions: y[epiv[p]] = h0[p] + sum_f H[p*nf + f] y[efree[f]]
struct ExactForm {
  std::vector<Rat> h0, H;
};
// What a reader leaves for the objectives that are read after it (--objectives): the solved form in fractions, if the
// equalities were solved that way.  With it a line of that file is reduced as the objective of the problem file is.
struct KeptForm {
  bool have = false;
  ExactForm X;
};

// In fractions.  Nothing is rounded, so no bound is needed and no number is in doubt: every
// coefficient that is not zero can serve as a pivot, an equality of which nothing is left
// follows from the others exactly, and one that is left with a constant contradicts them.
// The pivots are still chosen by the rule above, because the choice also decides how well
// the problem that remains is posed.
// E, e0: q x n and q fractions (destroyed).  X receives the solved form, and P the same
// numbers rounded once each, with the bound of that one rounding.
// false, and P and X untouched: the work would pass `allowance`.  Work is counted before
// each step, as (equalities to change) x (entries of the pivot row) x (bits of the longest
// fraction among them): a count of the data alone, the same at every run and on any
// number of threads.
inline bool solve_equalities_exact(const std::string& path, std::vector<Rat>& E, std::vector<Rat>& e0, const std::vector<EqSource>& src,
                                   int n, const std::vector<Mag>& size, double allowance, HiProblem& P, ExactForm& X,
                                   std::vector<char>* fate = nullptr) {
  const int q = (int)e0.size();
  // of each line as it is in the file: its largest coefficient and its largest term
  std::vector<Mag> unit(q), term0(q);
  for (int i = 0; i < q; ++i)
    for (int j = 0; j < n; ++j) {
      const Mag a = mag_up(E[(size_t)i * n + j]), t = a * size[j];
      if (unit[i] < a) unit[i] = a;
      if (term0[i] < t) term0[i] = t;
    }
  std::vector<char> used_row(q, 0), used_col(n, 0);
  std::vector<int> prow, pcol;
  double work = 0;
  for (;;) {
    int bi = -1, bj = -1;
    Mag bt;   // the largest term of the equality bi
    for (int i = 0; i < q; ++i) {
      if (used_row[i]) continue;
      int jj = -1;
      Mag t;
      for (int j = 0; j < n; ++j) {
        if (used_col[j] || zero(E[(size_t)i * n + j])) continue;
        const Mag a = mag_up(E[(size_t)i * n + j]) * size[j];
        if (jj < 0 || t < a) { jj = j; t = a; }
      }
      // t / term0[i] against bt / term0[bi]
      if (jj >= 0 && (bi < 0 || bt * term0[i] < t * term0[bi])) { bi = i; bj = jj; bt = t; }
    }
    if (bi < 0) break;
    Rat* rp = &E[(size_t)bi * n];
    {
      double rows = 1, entries = 1, longest = bits_of(e0[bi]);
      for (int j = 0; j < n; ++j)
        if (!zero(rp[j])) { entries += 1; longest = std::max(longest, bits_of(rp[j])); }
      for (int k = 0; k < q; ++k) {
        if (k == bi || zero(E[(size_t)k * n + bj])) continue;
        rows += 1;
        longest = std::max(longest, bits_of(e0[k]));
        for (int j = 0; j < n; ++j) longest = std::max(longest, bits_of(E[(size_t)k * n + j]));
      }
      work += rows * entries * longest;
      if (work > allowance) {
        if (getenv("SCONE_DEBUG")) fprintf(stderr, "  [debug] equalities in fractions: given up after %zu pivots, work %.3g above the allowance %.3g\n", prow.size(), work, allowance);
        return false;
      }
    }
    used_row[bi] = 1; used_col[bj] = 1;
    prow.push_back(bi); pcol.push_back(bj);
    {
      const Rat piv = rp[bj];
      for (int j = 0; j < n; ++j)
        if (j != bj && !zero(rp[j])) mpq_div(rp[j].q, rp[j].q, piv.q);
      if (!zero(e0[bi])) mpq_div(e0[bi].q, e0[bi].q, piv.q);
      mpq_set_ui(rp[bj].q, 1, 1);
    }
#pragma omp parallel
    {
      Rat t, f;
#pragma omp for schedule(dynamic, 1)
      for (int k = 0; k < q; ++k) {
        Rat* rk = &E[(size_t)k * n];
        if (k == bi || zero(rk[bj])) continue;   // the variable is not in this equality
        f = rk[bj];
        for (int j = 0; j < n; ++j)
          if (j != bj && !zero(rp[j])) sub_mul(rk[j], f, rp[j], t);
        if (!zero(e0[bi])) sub_mul(e0[k], f, e0[bi], t);
        mpq_set_ui(rk[bj].q, 0, 1);
      }
    }
  }
  // ---- the equalities that gave no pivot: every coefficient of such a one is zero ----
  long dependent = 0;
  int contra = -1;
  std::string contra_msg;
  std::vector<std::string> notes;
  for (int i = 0; i < q; ++i) {
    if (used_row[i]) continue;
    if (zero(e0[i])) {
      if (!src[i].reported()) continue;   // (it vanishes already where the equalities hold: nothing to report)
      ++dependent;
      notes.push_back(src[i].where() + ": " + src[i].name() +
                      (unit[i].m == 0 ? " has no variable and a zero constant: it is not used" : " follows from the others, exactly: it is not used"));
      continue;
    }
    if (contra < 0) {
      contra = i;
      contra_msg = src[i].name() + (unit[i].m == 0 ? " has no variable and a non-zero constant: the problem is infeasible"
                                                     : " contradicts the others (they leave of it: 0 = " + mp_str(mp_of(e0[i]), 6) + "): the problem is infeasible");
    }
  }
  if (contra >= 0) stop_at(path, src[contra].where(), contra_msg, 3);
  // (in fractions every equality is used, or nothing is left of it)
  if (fate) {
    fate->assign(q, 2);
    for (int i : prow) (*fate)[i] = 1;
  }
  // ---- the solved form ----
  const int rank = (int)prow.size();
  P.epiv = pcol;
  for (int j = 0; j < n; ++j) if (!used_col[j]) P.efree.push_back(j);
  const int nf = (int)P.efree.size();
  X.h0.assign(rank, Rat());
  X.H.assign((size_t)rank * nf, Rat());
  P.eh0.assign(rank, Mp());
  P.eH.assign((size_t)rank * nf, Mp());
  P.eh0w.assign(rank, Mag());
  P.eHw.assign((size_t)rank * nf, Mag());
  // (the weights are what HiProblem says of them: the one rounding of the number itself, and the roundings of what it is multiplied with)
  const Mag w = rounding_unit() * (2.0 * (rank + 1 + FILE_ROUNDINGS));
  auto put = [&](const Rat& v, Rat& exact, Mp& out, Mag& weight) {
    mpq_neg(exact.q, v.q);
    const int was_rounded = round_to(out, exact);
    const Mag a = mag_up(out);
    weight = (w * a + (was_rounded ? a * rounding_unit() : Mag())) * 1.05;
  };
  for (int p = 0; p < rank; ++p) {
    const int i = prow[p];
    put(e0[i], X.h0[p], P.eh0[p], P.eh0w[p]);
    for (int f = 0; f < nf; ++f) put(E[(size_t)i * n + P.efree[f]], X.H[(size_t)p * nf + f], P.eH[(size_t)p * nf + f], P.eHw[(size_t)p * nf + f]);
  }
  P.n_eq_dependent = dependent;
  P.notes.insert(P.notes.end(), notes.begin(), notes.end());
  if (getenv("SCONE_DEBUG")) fprintf(stderr, "  [debug] equalities in fractions: %d pivots, work %.3g of the allowance %.3g\n", rank, work, allowance);
  return true;
}

// In rounded numbers, each with a bound on its error (see "numbers with a bound on their
// error"), for equalities that are too many or too long for the fractions.
// Er, e0r: the bounds on E and e0 as they come from the file.
//   pivot          a coefficient that is known: it stands known_bits above its bound.
//   dependent      an equality of which the others leave exactly nothing (every number
//                  of it is zero, with a bound of zero).
//   contradictory  coefficients that are exactly zero, and a constant that is certainly
//                  not zero.
// Anything else that is left of an equality without a pivot cannot be decided at this
// precision, and the run stops with its line: a coefficient or a constant that is
// certainly not zero, of which too little is known; and an equality of which nothing
// stands above the bounds without being exactly zero.  Such a one may follow from the
// others, or differ from them in digits that the precision does not hold: two equalities
// that differ in their 240th digit must not be merged at 768 bits, which gives a wrong
// optimum, and one that contradicts the others by 1e-250 must not be dropped.
// That is so whatever states the equality: an E record, two opposite inequalities, an
// entry of two opposite matrices.  (Such an entry is not passed over here: the two
// matrices would then be taken for zero where the other equalities hold, and two
// entries that differ in their 250th digit, y1 = y2 and y1 = (1 + 1e-250) y2, would give
// exit status 0 with the optimum of y1 = y2 alone.)  The one exception is an equality in
// disguise (kind F): nothing is concluded from it here, because its record is examined
// again afterwards on its own rounded numbers and is refused there (examine).
// The solved form.  Every number of it, constants included, must be one of three things:
// exactly zero; known, that is derived_bits above its bound; or not above its bound while
// that bound is negligible, a part 2^-derived_bits or less of the natural size of the
// variable that the equality is solved for (then it is zero, or as good as).  Anything in
// between stops the run with the line of the equality and the --prec that would decide.
// (This is what catches a pivot that is known but smaller than the rounding of the rest of
// its line: after the division by it the bounds of the line are huge, and under them the
// constants of every record that holds the variable could be taken for zero.)
// loose[j]: variable j is in no inequality, so it has no natural size of its own.  For an
// equality that is solved for such a variable the yardstick is the largest term of the
// solved line that is known: the size that the equality itself gives the variable.
// why_rounded: why the fractions were not used, for the messages.
inline void solve_equalities(const std::string& path, std::vector<Mp>& E, std::vector<Mag>& Er, std::vector<Mp>& e0, std::vector<Mag>& e0r,
                             const std::vector<EqSource>& src, int n, const std::vector<Mag>& size, const std::vector<char>& loose,
                             const std::string& why_rounded, HiProblem& P, std::vector<char>* fate = nullptr) {
  const int q = (int)e0.size();
  if (fate) fate->assign(q, 0);
  std::vector<std::string> names(q);   // (kept: the messages below take them as C strings)
  std::vector<long> eline(q);
  for (int i = 0; i < q; ++i) { names[i] = src[i].name(); eline[i] = src[i].at; }
  auto name = [&](int i) { return names[i].c_str(); };
  const long prec = (long)Mp::prec;
  // of each line as it is in the file: its largest coefficient (the unit in which a dropped line is described) and its largest term
  std::vector<Mag> unit(q), term0(q);
  for (int i = 0; i < q; ++i)
    for (int j = 0; j < n; ++j) {
      const Mag a = mag_up(E[(size_t)i * n + j]), t = a * size[j];
      if (unit[i] < a) unit[i] = a;
      if (term0[i] < t) term0[i] = t;
    }
  std::vector<char> used_row(q, 0), used_col(n, 0);
  std::vector<int> prow;
  std::vector<Mag> pm(n);   // |entries| of the pivot row
  // What its bound does not tell from zero is set to zero in the solved form: a variable
  // that the equalities fix at zero must come out as zero, not as rounding noise (an
  // equality between two such variables would hold to no digit).  But only where that is
  // harmless.  The solved form as it is computed satisfies the equalities as they are
  // stored to their last bits, whatever was lost on the way, and the final check asks for
  // 2^-(prec/2) of their terms; a zero in place of a number that came through a pivot known
  // to k bits moves them by 2^-k.  So the zeros are set only where k is prec/2 and 32 bits
  // more.  pivot_bits[i]: the fewest bits known of a pivot that equality i was divided or
  // reduced by.
  std::vector<long> pivot_bits(q, LONG_MAX);
  auto to_zero = [&](int row, Mp& v, Mag& e) {
    if (pivot_bits[row] < prec / 2 + 32 || mpfr_zero_p(v.v) || !is_zero(v, e)) return;
    e = e + mag_up(v);
    mpfr_set_zero(v.v, 1);
  };
  for (;;) {
    int bi = -1, bj = -1;
    Mag bt;   // the largest term of the equality bi
    for (int i = 0; i < q; ++i) {
      if (used_row[i]) continue;
      int jj = -1;
      Mag t;
      for (int j = 0; j < n; ++j) {
        if (used_col[j] || !is_known(E[(size_t)i * n + j], Er[(size_t)i * n + j])) continue;
        const Mag a = mag_up(E[(size_t)i * n + j]) * size[j];
        if (jj < 0 || t < a) { jj = j; t = a; }
      }
      // t / term0[i] against bt / term0[bi]
      if (jj >= 0 && (bi < 0 || bt * term0[i] < t * term0[bi])) { bi = i; bj = jj; bt = t; }
    }
    if (bi < 0) break;
    used_row[bi] = 1; used_col[bj] = 1;
    P.epiv.push_back(bj); prow.push_back(bi);
    Mp* rp = &E[(size_t)bi * n];
    Mag* rpe = &Er[(size_t)bi * n];
    {   // The pivot row divided by its pivot.  The zeros are set here, before the row is used:
        // the other rows are then reduced by a row that says what the solved form will say.
      const Mp piv = rp[bj];
      const Mag pe = rpe[bj], inv = inverse_bound(piv, pe);
      pivot_bits[bi] = std::min(pivot_bits[bi], bits_known(piv, pe));
      auto scale = [&](Mp& v, Mag& e) {
        if (exact_zero(v, e)) return;
        divide(v, e, piv, pe, inv);
        to_zero(bi, v, e);
      };
      for (int j = 0; j < n; ++j)
        if (j != bj) scale(rp[j], rpe[j]);
      scale(e0[bi], e0r[bi]);
      rp[bj] = Mp(1); rpe[bj] = Mag();
    }
    for (int j = 0; j < n; ++j) pm[j] = mag_up(rp[j]);
    const Mag pm0 = mag_up(e0[bi]);
#pragma omp parallel
    {
      Mp t;
#pragma omp for schedule(static)
      for (int k = 0; k < q; ++k) {
        if (k == bi) continue;
        Mp* rk = &E[(size_t)k * n];
        Mag* rke = &Er[(size_t)k * n];
        if (exact_zero(rk[bj], rke[bj])) continue;   // the variable is not in this equality
        pivot_bits[k] = std::min(pivot_bits[k], pivot_bits[bi]);
        const Mp f = rk[bj];
        const Mag fe = rke[bj], fa = mag_up(f);
        for (int j = 0; j < n; ++j)
          if (j != bj && !exact_zero(rp[j], rpe[j])) submul(rk[j], rke[j], f, fe, fa, rp[j], rpe[j], pm[j], t);
        if (!exact_zero(e0[bi], e0r[bi])) submul(e0[k], e0r[k], f, fe, fa, e0[bi], e0r[bi], pm0, t);
        // exactly zero: the row minus its own coefficient times a row that holds a 1 there
        rk[bj] = Mp(0); rke[bj] = Mag();
      }
    }
  }
  // ---- the equalities that gave no pivot ----
  // a in units of b, for the messages
  auto in_units = [](const Mag& a, const Mag& b) { return b.m == 0 ? a : mag_make(a.m / b.m, a.e - b.e); };
  long refused = -1, contra = -1;
  std::string refused_msg, contra_msg;
  char buf[2048];   // (the longest message, with the name of an entry of two opposite matrices and the reason for the rounded numbers, is about 900 characters)
  P.n_eq_dependent = 0;
  for (int i = 0; i < q; ++i) {
    if (used_row[i]) continue;
    bool exact = true;   // every coefficient is exactly zero
    int jb = -1;         // the coefficient that is certainly not zero and is best known
    long bb = 0;
    Mag left;            // the largest that a neglected coefficient can be
    for (int j = 0; j < n; ++j) {
      const Mp& v = E[(size_t)i * n + j];
      const Mag& r = Er[(size_t)i * n + j];
      if (exact_zero(v, r)) continue;
      exact = false;
      if (!is_zero(v, r)) { const long b = bits_known(v, r); if (jb < 0 || b > bb) { jb = j; bb = b; } }
      const Mag a = mag_up(v) + r;
      if (left < a) left = a;
    }
    if (jb >= 0) {
      if (refused < 0) {
        snprintf(buf, sizeof buf, "%s does not follow from the others, but once they are used only %ld bits are left of its "
                 "coefficients at --prec %ld (the best known is that of variable %d: %s, with an error of up to %s); %ld are needed to "
                 "eliminate with it. Raise --prec, to %ld or more.", name(i), std::max(bb, 0L), prec, jb + 1,
                 mp_str(E[(size_t)i * n + jb], 3).c_str(), mag_str(Er[(size_t)i * n + jb]).c_str(), known_bits(), enough_prec(bb, 100));
        refused = eline[i]; refused_msg = buf;
      }
      continue;
    }
    if (is_zero(e0[i], e0r[i])) {
      if (unit[i].m == 0 || (exact && exact_zero(e0[i], e0r[i]))) {
        // Nothing is left of it, exactly: it follows from the others.  (An entry of a matrix that vanishes already
        // where the equalities hold is nothing to report.)
        if (fate) (*fate)[i] = 2;
        if (!src[i].reported()) continue;
        ++P.n_eq_dependent;
        P.notes.push_back(src[i].where() + ": " + names[i] +
                          (unit[i].m == 0 ? " has no variable and a zero constant: it is not used" : " follows from the others, exactly: it is not used"));
      } else if (src[i].kind == 'F') {
        // (an equality in disguise: nothing is concluded here, its record is examined again on its rounded numbers)
      } else if (refused < 0) {
        // Nothing of it is left above the rounding.  It may follow from the others; it may also differ from what
        // follows from them in a digit that this precision does not hold, and then it says something more, or
        // contradicts them.  (Examples: two equalities that differ in their 240th digit; an entry of two
        // opposite matrices that differs from another in its 250th digit.)
        snprintf(buf, sizeof buf, "once the other equalities are used, nothing of %s stands above the rounding of %ld bits (what they leave of "
                 "it is at most %s in its coefficients and %s in its constant, in units of its largest coefficient). It may follow from the "
                 "others, and it may say something more in digits that %ld bits do not hold: rounded numbers cannot tell. %s %s",
                 name(i), prec, mag_str(in_units(left, unit[i])).c_str(),
                 mag_str(in_units(mag_up(e0[i]) + e0r[i], unit[i])).c_str(), prec, why_rounded.c_str(), src[i].if_it_follows());
        refused = eline[i]; refused_msg = buf;
      }
      continue;
    }
    if (exact) {
      if (contra < 0) {
        if (unit[i].m == 0) snprintf(buf, sizeof buf, "%s has no variable and a non-zero constant: the problem is infeasible", name(i));
        else snprintf(buf, sizeof buf, "%s contradicts the others (they leave of it: 0 = %s): the problem is infeasible", name(i), mp_str(e0[i], 6).c_str());
        contra = eline[i]; contra_msg = buf;
      }
      continue;
    }
    if (refused < 0) {
      // (a constant that is known next to coefficients that vanish to rounding contradicts the others, unless a coefficient
      // below the rounding is there, which would make the equality one more of them)
      snprintf(buf, sizeof buf, "once the other equalities are used, the coefficients of %s vanish to the rounding of %ld bits and its constant "
               "is %s with an error of up to %s: it contradicts the others, unless one of its coefficients is not zero below that rounding. "
               "Raise --prec%s. %s", name(i), prec, mp_str(e0[i], 3).c_str(), mag_str(e0r[i]).c_str(),
               is_derived(e0[i], e0r[i]) ? "" : (", to " + std::to_string(enough_prec(bits_known(e0[i], e0r[i]), 68)) + " or more").c_str(),
               why_rounded.c_str());
      refused = eline[i]; refused_msg = buf;
    }
  }
  if (contra >= 0) stop(path, contra, contra_msg, 3);
  if (refused >= 0) stop(path, refused, refused_msg, 1);
  if (fate)
    for (int i : prow) (*fate)[i] = 1;
  // ---- the solved form ----
  const int rank = (int)P.epiv.size();
  for (int j = 0; j < n; ++j) if (!used_col[j]) P.efree.push_back(j);
  const int nf = (int)P.efree.size();
  P.eh0.assign(rank, Mp());
  P.eH.assign((size_t)rank * nf, Mp());
  P.eh0w.assign(rank, Mag());
  P.eHw.assign((size_t)rank * nf, Mag());
  const Mag w = rounding_unit() * (2.0 * (rank + 1 + FILE_ROUNDINGS));
  long in_between = -1;   // the smallest line of an equality with a number of its solved form that is neither known nor negligible
  std::string between_msg;
  std::vector<Mag> yardstick(rank);   // per solved line: the size of its variable, against which a bound is negligible
  // (the zeros once more: later steps have reduced some coefficients to nothing)
  auto put = [&](int p, int f, Mp& v, Mag& r, Mp& out, Mag& weight) {   // f < 0: the constant
    const int row = prow[p], jp = P.epiv[p];
    to_zero(row, v, r);
    if (!exact_zero(v, r) && !is_derived(v, r) && (in_between < 0 || eline[row] < in_between)) {
      // the bound as a part of y[jp], against 2^-derived_bits of the size of y[jp]
      const Mag part = f < 0 ? r : r * size[P.efree[f]];
      const Mag room = mag_shift(yardstick[p], -derived_bits());
      const bool certain = !is_zero(v, r);
      if (certain || room < part) {
        const std::string what = f < 0 ? "its constant" : "the coefficient of variable " + std::to_string(P.efree[f] + 1);
        if (certain)
          snprintf(buf, sizeof buf, "solved for variable %d with the other equalities, %s gives %s as %s with an error of up to %s: %ld bits of it "
                   "are known at --prec %ld, and %ld are needed. Raise --prec, to %ld or more. %s", jp + 1, name(row), what.c_str(),
                   mp_str(-v, 3).c_str(), mag_str(r).c_str(), std::max(bits_known(v, r), 0L), prec, derived_bits(),
                   enough_prec(bits_known(v, r), 68), why_rounded.c_str());
        else if (room.m != 0)
          snprintf(buf, sizeof buf, "solved for variable %d with the other equalities, %s gives %s as zero to within %s, which is not negligible: "
                   "the coefficient that the line was divided by is small against the rounding of its other numbers. Raise --prec, to %ld or "
                   "more. %s", jp + 1, name(row), what.c_str(), mag_str(r).c_str(), prec + std::max(part.e - room.e + 1, 1L) + 16, why_rounded.c_str());
        else
          snprintf(buf, sizeof buf, "solved for variable %d with the other equalities, %s gives %s as zero to within %s, and nothing says that "
                   "this is negligible: the variable is in no inequality, and no other number of the solved line is known, so there is no "
                   "size to compare the error with. %s", jp + 1, name(row), what.c_str(), mag_str(r).c_str(), why_rounded.c_str());
        in_between = eline[row]; between_msg = buf;
      }
    }
    out = -v;
    weight = (w * mag_up(v) + r) * 1.05;
  };
  for (int p = 0; p < rank; ++p) {
    const int i = prow[p];
    if (loose[P.epiv[p]]) {   // the size that the line gives its variable: its largest known term (of a variable that has a size)
      yardstick[p] = is_derived(e0[i], e0r[i]) ? mag_up(e0[i]) : Mag();
      for (int f = 0; f < nf; ++f) {
        const Mp& v = E[(size_t)i * n + P.efree[f]];
        const Mag term = mag_up(v) * size[P.efree[f]];
        if (!loose[P.efree[f]] && is_derived(v, Er[(size_t)i * n + P.efree[f]]) && yardstick[p] < term) yardstick[p] = term;
      }
    } else yardstick[p] = size[P.epiv[p]];
    put(p, -1, e0[i], e0r[i], P.eh0[p], P.eh0w[p]);
    for (int f = 0; f < nf; ++f) put(p, f, E[(size_t)i * n + P.efree[f]], Er[(size_t)i * n + P.efree[f]], P.eH[(size_t)p * nf + f], P.eHw[(size_t)p * nf + f]);
  }
  if (in_between >= 0) stop(path, in_between, between_msg, 1);
}

// objective over the variables of the file -> objective over the free variables, each number with a bound on what
// it can differ by from what the file says (berr: one per free variable; cerr: the constant).
// On entry b and cst are numbers of the file as they were read, and berr, cerr their bounds.  If nothing was
// eliminated (P.n_full == 0) all four are left as they are.  Otherwise:
//   - With the solved form in fractions (X) and the objective as it stands in the file (bx: its n coefficients, then
//     its constant), a coefficient that the rounded numbers do not hold to within 64 bits of the precision is computed
//     exactly and rounded once; so is the constant.  The others are kept as the rounded numbers give them, with the
//     bound of that computation.
//   - Without them (equalities that were eliminated in rounded arithmetic, a number beyond the reach of the
//     fractions) every coefficient is kept as it was computed, with its bound, WHATEVER is left of it.  Nothing is
//     set to zero, and nothing is believed: the bound goes to the certificate, which counts it in what the multipliers
//     miss of their equation.  (Were a coefficient that is not above its bound set to zero here, or one that
//     is known to less than one bit kept without a word, then with the line 1e300 y1 + (1e300 + 1e60) y2 + y3 next to
//     the equality y1 + y2 = 0 a run would end "certified" at 1.00000000000002 for an optimum of 1e60 + 1.)  If no
//     coefficient at all is left above its bound, the run stops: nothing is known of such an objective.
// at: where the objective stands, for the message.
inline void reduce_objective(const HiProblem& P, std::vector<Mp>& b, Mp& cst, std::vector<Mag>& berr, Mag& cerr, const ExactForm* X = nullptr,
                             const std::vector<Rat>* bx = nullptr, const std::string* at = nullptr) {
  if (P.n_full == 0) return;
  const int nf = P.n, rank = (int)P.epiv.size();
  const long prec = (long)Mp::prec;
  const Mag u = rounding_unit();
  std::vector<Mp> out(nf);
  std::vector<Mag> oerr(nf);
  std::vector<Mag> bp(rank);
  for (int p = 0; p < rank; ++p) bp[p] = mag_up(b[P.epiv[p]]);
  const Mag w = u * (1.05 * (rank + 1 + FILE_ROUNDINGS));
  // with the fractions at hand a coefficient is kept as computed only if it has lost fewer than 64 bits
  const long keep_bits = std::max(derived_bits(), prec - 64);
  bool known = false, doubt = false;   // a coefficient that is well known (or exact and not zero); one that is not
  long best = LONG_MIN;
  Rat x, t;
  for (int f = 0; f < nf; ++f) {
    out[f] = b[P.efree[f]];
    Mag bound;
    for (int p = 0; p < rank; ++p) {
      if (bp[p].m == 0) continue;
      out[f] += b[P.epiv[p]] * P.eH[(size_t)p * nf + f];
      bound = bound + bp[p] * P.eHw[(size_t)p * nf + f];
    }
    if (bound.m == 0) {   // the substitution did not touch it: the number of the file, with the bound it came with
      oerr[f] = (size_t)P.efree[f] < berr.size() ? berr[P.efree[f]] : mag_up(out[f]) * u;
      known = known || !mpfr_zero_p(out[f].v);
      continue;
    }
    bound = bound + w * mag_up(out[f]);
    if (X && !stands_above(out[f], bound, keep_bits)) {
      x = (*bx)[P.efree[f]];
      for (int p = 0; p < rank; ++p)
        if (!zero((*bx)[P.epiv[p]])) add_mul(x, (*bx)[P.epiv[p]], X->H[(size_t)p * nf + f], t);
      const int rounded = round_to(out[f], x);
      oerr[f] = rounded ? mag_up(out[f]) * u : Mag();
      known = known || !mpfr_zero_p(out[f].v);
      continue;
    }
    oerr[f] = bound;
    if (stands_above(out[f], bound, derived_bits())) known = true;
    else {
      doubt = true;
      if (!mpfr_zero_p(out[f].v)) best = std::max(best, bits_known(out[f], bound));
    }
  }
  if (doubt && !known) {
    if (best == LONG_MIN) best = 0;
    fprintf(stderr, "%s%sonce the equalities are substituted, the coefficients of the objective cancel to within %ld bits of their rounding "
            "at --prec %ld: too little is left of them (%ld bits are needed). Raise --prec, to %ld or more.\n", at ? at->c_str() : "",
            at ? ": " : "", std::max(best, 0L), prec, derived_bits(), enough_prec(best, 68));
    exit(1);
  }
  if (X) {
    x = (*bx)[P.n_full];
    for (int p = 0; p < rank; ++p)
      if (!zero((*bx)[P.epiv[p]])) add_mul(x, (*bx)[P.epiv[p]], X->h0[p], t);
    const int rounded = round_to(cst, x);
    cerr = rounded ? mag_up(cst) * u : Mag();
  } else {
    // (the sum of the products with the constants of the solved form is within sum_p |b_p| eh0w[p] of what the file
    // gives: HiProblem; then the constant of the file itself, and the last sum)
    Mag bound = cerr;
    bool moved = false;
    for (int p = 0; p < rank; ++p) {
      if (bp[p].m == 0) continue;
      cst += b[P.epiv[p]] * P.eh0[p];
      bound = bound + bp[p] * P.eh0w[p];
      moved = true;
    }
    if (moved) bound = bound + mag_up(cst) * u * (double)(rank + 2);
    cerr = bound;
  }
  b.swap(out);
  berr.swap(oerr);
}

// y over the free variables -> y over the variables of the file
inline std::vector<Mp> expand(const HiProblem& P, const std::vector<Mp>& y) {
  if (P.n_full == 0) return y;
  const int nf = P.n, rank = (int)P.epiv.size();
  std::vector<Mp> out(P.n_full);
  for (int f = 0; f < nf; ++f) out[P.efree[f]] = y[f];
  for (int p = 0; p < rank; ++p) {
    Mp acc = P.eh0[p];
    for (int f = 0; f < nf; ++f) acc += P.eH[(size_t)p * nf + f] * y[f];
    out[P.epiv[p]] = acc;
  }
  return out;
}

// ---- blocks that are singular for every y ------------------------------------------
// The iteration needs an interior.  A block has none when its matrix
//     S(y) = C + sum_k y_k M_k
// vanishes on some direction for every y, S(y) v = 0: a closed channel of a C record
// (S_jj = 1 and no coupling), a P or H record padded with zeros, an all-zero row, a
// record that the equalities reduce to nothing.  Such a direction says 0 >= 0.  It is
// removed when the file is read, after the equalities are substituted:
//   - The common null space N of C and of all the M_k is found by elimination on the
//     stacked rows of these matrices.  First on the rounded numbers with their bounds
//     (struct Echelon): an ordinary block shows full rank after one or two rows, and
//     that is certain.  When the rounded numbers leave a direction in doubt, the
//     elimination is done again on the fractions (struct RatEchelon).  The direction is
//     then there exactly, or it is not.  If it is not, but what the matrices leave on it
//     is too small for the rounded numbers of the solve to show (fewer than derived_bits
//     above its bound), the run stops with the line and the --prec that would do.
//   - The pivot columns I of that elimination and N together span the space, so S(y)
//     is positive semidefinite exactly when its principal submatrix on I is.  The block
//     is kept on the indices I, with the rows that still enter it; none of its numbers
//     is changed.
//   - A block of which nothing depends on y any more is decided once, on the fractions
//     (exact_psd).  It holds strictly: it is dropped.  It holds with equality, its matrix
//     being singular in the file to the last digit: it is dropped too, and the final check
//     is told (OnBoundary).  It fails, by any amount: the problem is infeasible.
//   - Where the fractions of a block are not to be had (see "numbers with a bound on
//     their error"), the rounded numbers decide what their bounds decide for certain and
//     nothing else: a direction that vanishes only to rounding, or a record without y that
//     holds only to rounding, stops the run with the line.
// What this does NOT remove is a block that is singular on the feasible set without
// vanishing on a fixed direction.  One case is recognised: a diagonal entry that is zero
// for every y next to an entry that is not, as in [[1, y1], [y1, 0]], which holds only
// where y1 = 0.  That is an equality in disguise.  The entries of that row are imposed
// as equalities: the file is read once more with them added to its E records (read()),
// after which the row vanishes for every y and is removed as above.  A block made
// singular by OTHER constraints cannot be seen here at all.

// the rows of the blocks once the equalities are substituted, each entry with the bound on its error
struct Rows {
  const HiProblem& P;
  const std::vector<Mag>& cerr;     // bounds on the block constants P.c
  const std::vector<Mag>& pivmag;   // m x rank: |entry| of each row in the columns of the eliminated variables
  int rank;
  const Mp& at(long row, int f) const { return P.Q[(size_t)f * P.m + row]; }
  Mag bound(long row, int f) const {
    Mag t;
    for (int p = 0; p < rank; ++p) t = t + pivmag[(size_t)row * rank + p] * P.eHw[(size_t)p * P.n + f];
    const Mp& v = at(row, f);
    // (no eliminated variable in the row: what a number of the file is off by; an entry that was set to zero: twice what it was compared with)
    return mpfr_zero_p(v.v) ? t * 2.1 : t + rounding_unit() * (1.05 * (rank + 1 + FILE_ROUNDINGS)) * mag_up(v);
  }
};

// Row space of the rows it is given, in reduced echelon form: each vector has a 1 in
// its pivot column and zeros in the pivot columns of the others.
struct Echelon {
  int d, rank = 0;
  std::vector<Mp> bv;
  std::vector<Mag> be;
  std::vector<int> pcol;
  bool unsure = false;             // a row was left that is certainly not zero and has no entry with derived_bits above its bound
  long unsure_bits = LONG_MAX;     // the fewest bits that the best known entry of such a row had
  bool vague = false;              // a number that is not exactly zero was taken for zero on its bound
  Mp t;
  explicit Echelon(int d_) : d(d_), bv((size_t)d_ * d_), be((size_t)d_ * d_) {}
  // x: values and bounds of a row of length d; destroyed
  void add(Mp* xv, Mag* xe) {
    for (int s = 0; s < rank; ++s) {
      const int pc = pcol[s];
      if (exact_zero(xv[pc], xe[pc])) continue;
      const Mp f = xv[pc];
      const Mag fe = xe[pc], fa = mag_up(f);
      const Mp* b = &bv[(size_t)s * d];
      const Mag* e = &be[(size_t)s * d];
      for (int k = 0; k < d; ++k)
        if (k != pc && !exact_zero(b[k], e[k])) submul(xv[k], xe[k], f, fe, fa, b[k], e[k], mag_up(b[k]), t);
      xv[pc] = Mp(0); xe[pc] = Mag();
    }
    int best = -1;   // the pivot: the entry of which most bits are left
    long bb = 0, most = LONG_MIN;
    bool certain = false, noise = false;
    for (int k = 0; k < d; ++k) {
      if (is_zero(xv[k], xe[k])) { noise = noise || !exact_zero(xv[k], xe[k]); continue; }
      certain = true;
      const long kb = bits_known(xv[k], xe[k]);
      most = std::max(most, kb);
      if (!is_derived(xv[k], xe[k])) continue;
      if (best < 0 || kb > bb) { best = k; bb = kb; }
    }
    if (best < 0) {
      if (certain) { unsure = true; unsure_bits = std::min(unsure_bits, most); }
      else vague = vague || noise;
      return;
    }
    {   // (as in solve_equalities: what the bound does not tell from zero is set to zero before the row is used)
      const Mp piv = xv[best];
      const Mag pe = xe[best], inv = inverse_bound(piv, pe);
      for (int k = 0; k < d; ++k) {
        if (k == best || exact_zero(xv[k], xe[k])) continue;
        divide(xv[k], xe[k], piv, pe, inv);
        if (is_zero(xv[k], xe[k])) { xe[k] = xe[k] + mag_up(xv[k]); mpfr_set_zero(xv[k].v, 1); vague = true; }
      }
      xv[best] = Mp(1); xe[best] = Mag();
    }
    for (int s = 0; s < rank; ++s) {
      Mp* b = &bv[(size_t)s * d];
      Mag* e = &be[(size_t)s * d];
      if (exact_zero(b[best], e[best])) continue;
      const Mp f = b[best];
      const Mag fe = e[best], fa = mag_up(f);
      for (int k = 0; k < d; ++k)
        if (k != best && !exact_zero(xv[k], xe[k])) submul(b[k], e[k], f, fe, fa, xv[k], xe[k], mag_up(xv[k]), t);
      b[best] = Mp(0); e[best] = Mag();
    }
    for (int k = 0; k < d; ++k) { bv[(size_t)rank * d + k] = xv[k]; be[(size_t)rank * d + k] = xe[k]; }
    pcol.push_back(best);
    ++rank;
  }
};

inline Mag mag_div(const Mag& a, const Mag& b) { return mag_make(a.m / b.m * (1.0 + 0x1p-50), a.e - b.e); }   // a / b, b not zero
// the bits of the fraction v that stand above the bound e, to within one (v not zero)
inline long bits_known(const Rat& v, const Mag& e) { return e.m == 0 ? LONG_MAX : mag_up(v).e - e.e; }

// The same elimination on fractions.  Whether a number is zero is known here.  The bounds
// are carried all the same, by the rules of the rounded arithmetic, as a yardstick: they
// say how much of a number that is not zero the rounded numbers of the solve and of the
// final check can show.  A row of which something is left, but less than derived_bits
// above its bound, is "thin".  It is not used as a pivot: it is set aside, and if the
// rows that follow do not account for it either, thin_bits() reports it.  (With
// take_thin it is a pivot like any other, and no bounds are kept: that is for a block
// without y, which is decided on its fractions alone.)
struct RatEchelon {
  int d, rank = 0;
  bool take_thin;
  std::vector<Rat> bv;
  std::vector<Mag> be;
  std::vector<int> pcol;
  std::vector<std::vector<Rat>> thin_v;
  std::vector<std::vector<Mag>> thin_e;
  Rat t;
  RatEchelon(int d_, bool take_thin_) : d(d_), take_thin(take_thin_), bv((size_t)d_ * d_), be((size_t)d_ * d_) {}
  // a <- a - f b with the bound that the rounded operation would have (see submul)
  void submul(Rat& a, Mag& ae, const Rat& f, const Mag& fe, const Rat& b, const Mag& be_) {
    const Mag fa = mag_up(f), ba = mag_up(b);
    if (!zero(f) && !zero(b)) sub_mul(a, f, b, t);
    if (!take_thin) ae = ae + fa * be_ + fe * (ba + be_) + (fa * ba + mag_up(a)) * rounding_unit();
  }
  // x minus its components along the vectors there are
  void reduce(Rat* xv, Mag* xe) {
    for (int s = 0; s < rank; ++s) {
      const int pc = pcol[s];
      if (zero(xv[pc]) && xe[pc].m == 0) continue;
      const Rat f = xv[pc];
      const Mag fe = xe[pc];
      const Rat* b = &bv[(size_t)s * d];
      const Mag* e = &be[(size_t)s * d];
      for (int k = 0; k < d; ++k)
        if (k != pc && !(zero(b[k]) && e[k].m == 0)) submul(xv[k], xe[k], f, fe, b[k], e[k]);
      mpq_set_ui(xv[pc].q, 0, 1);
      xe[pc] = Mag();
    }
  }
  // x: values and bounds of a row of length d; destroyed
  void add(Rat* xv, Mag* xe) {
    reduce(xv, xe);
    int best = -1;   // the pivot: the entry of which most bits are left
    long bb = 0;
    for (int k = 0; k < d; ++k) {
      if (zero(xv[k])) continue;
      const long kb = take_thin ? (long)mag_up(xv[k]).e : bits_known(xv[k], xe[k]);
      if (best < 0 || kb > bb) { best = k; bb = kb; }
    }
    if (best < 0) return;   // nothing is left of it: it follows from the vectors there are
    if (!take_thin && bb < derived_bits()) {
      thin_v.emplace_back(xv, xv + d);
      thin_e.emplace_back(xe, xe + d);
      return;
    }
    {
      const Rat piv = xv[best];
      const Mag pe = xe[best], inv = mag_div(mag_2exp(0), mag_up(piv)) * 1.01;   // at least 1 / (|p| - pe): p stands far above pe
      for (int k = 0; k < d; ++k) {
        if (k == best || (zero(xv[k]) && xe[k].m == 0)) continue;
        mpq_div(xv[k].q, xv[k].q, piv.q);
        if (!take_thin) { const Mag qa = mag_up(xv[k]); xe[k] = (xe[k] + qa * pe * 1.01) * inv + qa * rounding_unit(); }   // (see divide)
      }
      mpq_set_ui(xv[best].q, 1, 1);
      xe[best] = Mag();
    }
    for (int s = 0; s < rank; ++s) {
      Rat* b = &bv[(size_t)s * d];
      Mag* e = &be[(size_t)s * d];
      if (zero(b[best]) && e[best].m == 0) continue;
      const Rat f = b[best];
      const Mag fe = e[best];
      for (int k = 0; k < d; ++k)
        if (k != best && !(zero(xv[k]) && xe[k].m == 0)) submul(b[k], e[k], f, fe, xv[k], xe[k]);
      mpq_set_ui(b[best].q, 0, 1);
      e[best] = Mag();
    }
    for (int k = 0; k < d; ++k) { bv[(size_t)rank * d + k] = xv[k]; be[(size_t)rank * d + k] = xe[k]; }
    pcol.push_back(best);
    ++rank;
  }
  // Once every row is in: of the rows that were set aside, those that the vectors do not
  // account for.  LONG_MAX if there is none; otherwise the fewest bits by which the best
  // known entry of such a row stands above its bound (negative: it lies below it).
  long thin_bits() {
    long fewest = LONG_MAX;
    for (size_t i = 0; i < thin_v.size(); ++i) {
      reduce(thin_v[i].data(), thin_e[i].data());
      long most = LONG_MIN;
      for (int k = 0; k < d; ++k)
        if (!zero(thin_v[i][k])) most = std::max(most, bits_known(thin_v[i][k], thin_e[i][k]));
      if (most != LONG_MIN) fewest = std::min(fewest, most);
    }
    return fewest;
  }
};

// Is the symmetric matrix M (d x d, packed, in fractions; destroyed) positive semidefinite?
//     +1 positive definite     0 positive semidefinite and singular     -1 neither
// Elimination with pivots on the diagonal.  In fractions every diagonal entry that is
// positive can be the pivot; a negative one decides; and when none is positive, what is
// left is positive semidefinite only if it is zero.
// *margin (if asked for; set when the answer is +1): the smallest ratio of a pivot to
// size[k], the size of the terms that its diagonal entry k was made of (without `size`:
// to that entry as it was given).  It says by how much the matrix is positive definite.
inline int exact_psd(int d, Rat* M, const Mag* size = nullptr, Mag* margin = nullptr) {
  std::vector<char> gone(d, 0);
  std::vector<Mag> first(d);
  for (int i = 0; i < d; ++i) first[i] = size ? size[i] : mag_up(M[pk(i, i)]);
  Rat f, t;
  bool have = false;
  for (int left = d; left > 0; --left) {
    int k = -1;
    for (int i = 0; i < d; ++i) {
      if (gone[i]) continue;
      const int s = sgn(M[pk(i, i)]);
      if (s < 0) return -1;
      if (s > 0 && k < 0) k = i;
    }
    if (k < 0) {
      for (int i = 0; i < d; ++i)
        for (int j = 0; j < i; ++j)
          if (!gone[i] && !gone[j] && !zero(M[pk(i, j)])) return -1;   // a zero on the diagonal next to an entry that is not
      return 0;
    }
    if (margin) {
      const Mag ratio = mag_div(mag_up(M[pk(k, k)]), first[k]);
      if (!have || ratio < *margin) { *margin = ratio; have = true; }
    }
    gone[k] = 1;
    for (int i = 0; i < d; ++i) {
      if (gone[i]) continue;
      const Rat& aik = M[i > k ? pk(i, k) : pk(k, i)];
      if (zero(aik)) continue;
      mpq_div(f.q, aik.q, M[pk(k, k)].q);
      for (int j = 0; j <= i; ++j) {
        if (gone[j]) continue;
        const Rat& ajk = M[j > k ? pk(j, k) : pk(k, j)];
        if (!zero(ajk)) sub_mul(M[pk(i, j)], f, ajk, t);
      }
    }
  }
  return 1;
}

// The numbers of a record once more, in fractions, laid out as read_once() lays out the
// rounded ones: the constants of its matrix (packed) and, if asked for, its rows (r x n,
// row by row).  The record was read before, so its lines are well formed.
// false if one of its numbers is beyond the reach of the fractions (rat_of).
struct ExactBlock {
  std::vector<Rat> c, rows;
};
inline bool exact_block(const File& F, const Rec& rec, int n, bool with_rows, ExactBlock& X) {
  const int d = block_d(rec), r = block_r(rec), s = rec.sz;
  X.c.assign(pdim(d), Rat());
  X.rows.assign(with_rows ? (size_t)r * n : 0, Rat());
  std::vector<Line> tok;
  Rat u, v;
  auto row = [&](int q, int k) -> Rat& { return X.rows[(size_t)q * n + k]; };
  const Line& l = F.lines[rec.line];
  switch (rec.kind) {
    case 'U': {   // block (2 - u, w, u); rows u = Im g.y, w = Re g.y
      mpq_set_ui(X.c[0].q, 2, 1);
      if (!with_rows) return true;
      split(l.p + 2, l.e, tok);
      for (int k = 0; k < n; ++k)
        if (!rat_of(tok[2 * k + 1], row(0, k)) || !rat_of(tok[2 * k], row(1, k))) return false;
      return true;
    }
    case 'D': {   // block (eta + Re S, Im S, eta - Re S); rows Re s.y, Im s.y
      split(l.p + 2, l.e, tok);
      if (!rat_of(tok[0], u) || !rat_of(tok[1], v) || !rat_of(tok[2], X.c[1])) return false;
      mpq_add(X.c[0].q, u.q, v.q);
      mpq_sub(X.c[2].q, u.q, v.q);
      for (int k = 0; with_rows && k < n; ++k)
        if (!rat_of(tok[3 + 2 * k], row(0, k)) || !rat_of(tok[4 + 2 * k], row(1, k))) return false;
      return true;
    }
    case 'L': {
      split(l.p + 2, l.e, tok);
      if (!rat_of(tok[0], X.c[0])) return false;
      for (int k = 0; with_rows && k < n; ++k)
        if (!rat_of(tok[k + 1], row(0, k))) return false;
      return true;
    }
    case 'Q': {   // block (t + Re z, Im z, t - Re z), one row per entry; token k is t_k, tokens n + 1 + 2 k and n + 2 + 2 k are Re z_k and Im z_k
      split(l.p + 2, l.e, tok);
      for (int k = 0; k <= (with_rows ? n : 0); ++k) {
        Rat* into = k == 0 ? &X.c[0] : &row(0, k - 1);
        if (!rat_of(tok[k], u) || !rat_of(tok[n + 1 + 2 * k], v) || !rat_of(tok[n + 2 + 2 * k], k == 0 ? X.c[1] : row(1, k - 1))) return false;
        mpq_add(into->q, u.q, v.q);
        mpq_sub((k == 0 ? X.c[2] : row(2, k - 1)).q, u.q, v.q);
      }
      return true;
    }
    case 'P': {   // one row per entry
      for (int a = 0; a < pdim(s); ++a) {
        const Line& le = F.lines[rec.line + 1 + a];
        split(le.p, le.e, tok);
        if (!rat_of(tok[0], X.c[a])) return false;
        for (int k = 0; with_rows && k < n; ++k)
          if (!rat_of(tok[k + 1], row(a, k))) return false;
      }
      return true;
    }
    default: {    // H: [[A, -Bm], [Bm, A]] for M = A + i Bm.  C: 1 + [[X, Y], [Y, -X]] for S = X + i Y.  Rows as in read_once().
      const bool herm = rec.kind == 'H';
      for (int i = 0; i < s; ++i)
        for (int jj = 0; jj <= i; ++jj) {
          const Line& le = F.lines[rec.line + 1 + pk(i, jj)];
          split(le.p, le.e, tok);
          if (!rat_of(tok[0], u) || !rat_of(tok[1], v)) return false;   // Re c_0, Im c_0
          if (herm) {
            X.c[pk(i, jj)] = u;
            X.c[pk(s + i, s + jj)] = u;
            if (i != jj) {
              X.c[pk(s + i, jj)] = v;
              mpq_neg(X.c[pk(s + jj, i)].q, v.q);
            }
          } else {
            if (i == jj) {
              mpq_set_ui(X.c[pk(i, i)].q, 1, 1);
              mpq_set_ui(X.c[pk(s + i, s + i)].q, 1, 1);
            }
            mpq_add(X.c[pk(i, jj)].q, X.c[pk(i, jj)].q, u.q);
            mpq_sub(X.c[pk(s + i, s + jj)].q, X.c[pk(s + i, s + jj)].q, u.q);
            X.c[pk(s + i, jj)] = v;
            if (i != jj) X.c[pk(s + jj, i)] = v;
          }
          if (!with_rows) continue;
          // the rows of Re and of Im of this entry
          const int qa = herm ? pk(i, jj) : 2 * pk(i, jj);
          const int qb = herm ? (i != jj ? pdim(s) + i * (i - 1) / 2 + jj : -1) : qa + 1;
          for (int k = 0; k < n; ++k) {
            if (!rat_of(tok[2 * (k + 1)], row(qa, k))) return false;
            if (qb >= 0 && !rat_of(tok[2 * (k + 1) + 1], row(qb, k))) return false;
          }
        }
      return true;
    }
  }
}

// What examine() needs to go back from a block to the decimal numbers of its record.
struct Exact {
  const File& F;
  const std::vector<long>& order;    // the record of each block
  int n;                             // variables of the file
  const std::vector<char>& rough;    // per block: a number of it was set to zero on its bound, the fractions not being to be had
  bool by_fractions;                 // the equalities, if there are any, were solved in fractions: `form` is their solved form
  const ExactForm& form;
  const std::string& why_rounded;    // if they were not: why
  // The constants (packed) and the rows (r x P.n, over the free variables) of block j as they are once
  // the equalities are substituted, in fractions.  false if they are not to be had.
  bool block(const HiProblem& P, long j, bool by_eq, std::vector<Rat>& c, std::vector<Rat>& rows) const {
    if (rough[j] || (by_eq && !by_fractions)) return false;
    ExactBlock xb;
    if (!exact_block(F, F.recs[order[j]], n, true, xb)) return false;
    const int r = P.r[j], nf = P.n, p = pdim(P.d[j]), rank = (int)P.epiv.size();
    c.swap(xb.c);
    rows.assign((size_t)r * nf, Rat());
    Rat t, shift;
    for (int q = 0; q < r; ++q) {
      const Rat* a = &xb.rows[(size_t)q * n];
      Rat* out = rows.data() + (size_t)q * nf;
      for (int f = 0; f < nf; ++f) out[f] = a[P.n_full ? P.efree[f] : f];
      if (!by_eq) continue;
      mpq_set_ui(shift.q, 0, 1);
      for (int pp = 0; pp < rank; ++pp) {
        const Rat& ap = a[P.epiv[pp]];
        if (zero(ap)) continue;
        add_mul(shift, ap, form.h0[pp], t);
        for (int f = 0; f < nf; ++f)
          if (!zero(form.H[(size_t)pp * nf + f])) add_mul(out[f], ap, form.H[(size_t)pp * nf + f], t);
      }
      if (zero(shift)) continue;
      for (int e = 0; e < p; ++e) add_times(c[e], mpfr_get_si(P.B[P.offB[j] + (long)e * r + q].v, MPFR_RNDN), shift, t);
    }
    return true;
  }
  std::string why_not(bool by_eq) const {
    return by_eq && !by_fractions ? why_rounded
                                  : "a number of this record has a decimal exponent beyond " + std::to_string(EXACT_REACH) + " in size, where the reader does not compute in fractions";
  }
};

// what becomes of a block
struct Fate {
  char what = 0;              // 0 kept as it is; 1 kept on the indices `keep` with the rows `rows`; 2 dropped: it holds for every y
  std::vector<int> keep, rows;
  bool on_boundary = false;   // its matrix vanishes on some direction for every y: keep and null describe it (see OnBoundary)
  std::vector<Mp> null;
  int status = 0;             // not zero: the file cannot be solved, and this is the exit status (3 infeasible, 1 anything else)
  std::string msg;
  std::vector<int> must_vanish;   // entries of the packed matrix that are zero wherever the block holds: equalities in disguise
};

inline void examine_block(const Rows& V, const Exact& X, long j, bool by_eq, Fate& F) {
  const HiProblem& P = V.P;
  const int d = P.d[j], r = P.r[j], nf = P.n;
  const long row0 = P.offR[j], prec = (long)Mp::prec;
  const Mp* B = &P.B[P.offB[j]];
  const Mp* c = &P.c[P.offS[j]];
  const Mag* ce = &V.cerr[P.offS[j]];
  const char* where = by_eq ? " once the equalities are imposed" : "";
  char buf[1024];
  auto refuse = [&](int status) { F.status = status; F.msg = buf; };
  auto pkk = [](int i, int k) { return i >= k ? pk(i, k) : pk(k, i); };
  std::vector<char> dead(r, 1);   // rows in which no variable is left
  bool constant = true;           // nothing of the block depends on y
  for (int q = 0; q < r; ++q)
    for (int f = 0; f < nf; ++f)
      if (!mpfr_zero_p(V.at(row0 + q, f).v)) { dead[q] = 0; constant = false; break; }
  std::vector<std::vector<int>> through(pdim(d));   // per entry of the packed matrix: the rows through which it depends on y
  for (int a = 0; a < pdim(d); ++a)
    for (int q = 0; q < r; ++q)
      if (!dead[q] && !mpfr_zero_p(B[(size_t)a * r + q].v)) through[a].push_back(q);
  // Indices whose row of the matrix is zero entry by entry: no arithmetic is needed to see those.
  // (A number that is stored as zero is zero in the file, unless the block is marked X.rough.)
  std::vector<int> idx;
  for (int i = 0; i < d; ++i) {
    bool none = true;
    for (int k = 0; k < d && none; ++k) none = mpfr_zero_p(c[pkk(i, k)].v) && through[pkk(i, k)].empty();
    if (!none) idx.push_back(i);
  }
  const int left = (int)idx.size();
  std::vector<int> pos(d, -1);   // per index of the block: its place in idx
  for (int a = 0; a < left; ++a) pos[idx[a]] = a;
  // the fractions of the block, fetched when they are first needed
  std::vector<Rat> xc, xrows;
  int have = -1;
  auto fractions = [&]() {
    if (have < 0) have = X.block(P, j, by_eq, xc, xrows) ? 1 : 0;
    return have == 1;
  };

  // ---- the others: elimination on the rows of C, then of M_1, M_2, ... until the rank is full (at once, for an ordinary block) ----
  int rank = 0;
  std::vector<int> pivots;   // the places in idx of the indices that are kept
  std::vector<Mp> vectors;   // rank x left: the echelon vectors, when the rank is not full
  {
    Echelon ech(left);
    std::vector<Mp> xv(left), mv(pdim(left));
    std::vector<Mag> xe(left), me(pdim(left));
    auto feed = [&]() {   // the rows of the symmetric matrix mv
      for (int a = 0; a < left && ech.rank < left; ++a) {
        bool any = false;
        for (int k = 0; k < left; ++k) { xv[k] = mv[pkk(a, k)]; xe[k] = me[pkk(a, k)]; any = any || !exact_zero(xv[k], xe[k]); }
        if (any) ech.add(xv.data(), xe.data());
      }
    };
    for (int a = 0; a < left; ++a)
      for (int k = 0; k <= a; ++k) { mv[pk(a, k)] = c[pk(idx[a], idx[k])]; me[pk(a, k)] = ce[pk(idx[a], idx[k])]; }
    feed();
    Mp t;
    for (int f = 0; f < nf && ech.rank < left; ++f) {
      bool any = false;
      for (int a = 0; a < left; ++a)
        for (int k = 0; k <= a; ++k) {
          Mp& acc = mv[pk(a, k)];
          Mag& e = me[pk(a, k)];
          mpfr_set_zero(acc.v, 1);
          e = Mag();
          const Mp* Ba = &B[(size_t)pk(idx[a], idx[k]) * r];
          for (int q : through[pk(idx[a], idx[k])]) {
            const Mp& x = V.at(row0 + q, f);
            const Mag xb = V.bound(row0 + q, f);
            if (exact_zero(x, xb)) continue;
            const int r1 = mpfr_mul(t.v, Ba[q].v, x.v, MPFR_RNDN);
            const int r2 = mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
            e = e + mag_up(Ba[q]) * xb;
            if (r1) e = e + mag_up(t) * rounding_unit();
            if (r2) e = e + mag_up(acc) * rounding_unit();
            any = true;
          }
        }
      if (any) feed();
    }
    if (ech.rank == left) {
      rank = left;
      for (int a = 0; a < left; ++a) pivots.push_back(a);
    } else if (fractions()) {
      // The rounded numbers leave a direction in doubt: the same on the fractions.  (For a block
      // without y every remainder is a pivot: the test below is on its fractions alone.)
      RatEchelon xech(left, constant);
      std::vector<Rat> rv(left);
      std::vector<Mag> re(left);
      Rat acc, tt;
      for (int a = 0; a < left && xech.rank < left; ++a) {
        for (int k = 0; k < left; ++k) { rv[k] = xc[pkk(idx[a], idx[k])]; re[k] = ce[pkk(idx[a], idx[k])]; }
        xech.add(rv.data(), re.data());
      }
      for (int f = 0; f < nf && xech.rank < left && !constant; ++f)
        for (int a = 0; a < left && xech.rank < left; ++a) {
          for (int k = 0; k < left; ++k) {
            const int at = pkk(idx[a], idx[k]);
            mpq_set_ui(acc.q, 0, 1);
            Mag e;
            for (int q : through[at]) {
              add_times(acc, mpfr_get_si(B[(size_t)at * r + q].v, MPFR_RNDN), xrows[(size_t)q * nf + f], tt);
              e = e + mag_up(B[(size_t)at * r + q]) * V.bound(row0 + q, f);
            }
            rv[k] = acc;
            re[k] = e + mag_up(acc) * rounding_unit() * 2.0;
          }
          xech.add(rv.data(), re.data());
        }
      if (xech.rank < left) {
        const long bits = xech.thin_bits();
        if (bits < derived_bits()) {
          snprintf(buf, sizeof buf, "for every y%s the matrix of this record vanishes on a direction to within the rounding of %ld bits, but "
                   "not exactly: of what is left of it there, %ld bits stand above the rounding at --prec %ld, and %ld are needed for the "
                   "solve and for the final check. Raise --prec, to %ld or more.", by_eq ? " that satisfies the equalities" : "", prec,
                   std::max(bits, 0L), prec, derived_bits(), enough_prec(bits, 68));
          return refuse(1);
        }
      }
      rank = xech.rank;
      pivots = xech.pcol;
      vectors.resize((size_t)rank * left);
      for (size_t i = 0; i < vectors.size(); ++i) round_to(vectors[i], xech.bv[i]);
    } else {
      if (ech.unsure) {
        snprintf(buf, sizeof buf, "%ld bits do not decide whether the matrix of this record vanishes on a direction for every y%s: a combination "
                 "of its entries is certainly not zero, and less than %ld bits of it are left. Raise --prec, to %ld or more.", prec, where,
                 derived_bits(), enough_prec(ech.unsure_bits, 68));
        return refuse(1);
      }
      if (ech.vague) {
        snprintf(buf, sizeof buf, "%ld bits do not decide whether the matrix of this record vanishes on a direction for every y%s, or only "
                 "nearly; fractions would, and they are not to be had here: %s.", prec, where, X.why_not(by_eq).c_str());
        return refuse(1);
      }
      rank = ech.rank;   // (every number that was dropped was exactly zero: the directions are those of the file)
      pivots = ech.pcol;
      vectors.assign(ech.bv.begin(), ech.bv.begin() + (size_t)rank * left);
    }
  }
  std::vector<int> keep, vector_of(d, -1);   // per index of the block: its echelon vector
  for (int s = 0; s < rank; ++s) { keep.push_back(idx[pivots[s]]); vector_of[idx[pivots[s]]] = s; }
  std::sort(keep.begin(), keep.end());
  const int nk = (int)keep.size();
  if (nk < d) {
    F.on_boundary = true;
    for (int i = 0; i < d; ++i) {
      if (vector_of[i] >= 0) continue;
      for (int k : keep) F.null.push_back(pos[i] < 0 ? Mp(0) : vectors[(size_t)vector_of[k] * left + pos[i]]);
    }
  }
  F.keep = keep;
  {   // the rows that still enter the matrix
    std::vector<char> enters(r, 0);
    for (int a = 0; a < nk; ++a)
      for (int k = 0; k <= a; ++k)
        for (int q : through[pk(keep[a], keep[k])]) enters[q] = 1;
    for (int q = 0; q < r; ++q)
      if (enters[q]) F.rows.push_back(q);
  }
  if (F.rows.empty()) {   // nothing of it depends on y
    int holds = 1;        // +1 it holds, -1 it does not, 0 the rounded numbers do not decide
    if (nk > 0 && fractions()) {
      // On the fractions.  (The indices that are kept carry a matrix that is not singular, so "holds" is "positive definite" here.)
      std::vector<Rat> M(pdim(nk));
      std::vector<Mag> size(nk);
      for (int a = 0; a < nk; ++a) {
        for (int k = 0; k <= a; ++k) M[pk(a, k)] = xc[pk(keep[a], keep[k])];
        // what the diagonal entry was made of: its bound says it (a number as read is one rounding from the file)
        const Mag terms = mag_shift(ce[pk(keep[a], keep[a])], prec), own = mag_up(M[pk(a, a)]);
        size[a] = terms < own ? own : terms;
      }
      Mag margin;
      holds = exact_psd(nk, M.data(), size.data(), &margin) >= 0 ? 1 : -1;
      // Through the equalities it holds at the y that is written only as well as that y satisfies them:
      // a margin below the rounding is one that the final check cannot confirm.
      if (holds > 0 && by_eq && prec + margin.e < derived_bits()) {
        snprintf(buf, sizeof buf, "this constraint does not depend on y once the equalities are imposed, and it holds, but by so little that "
                 "the final check cannot confirm it at --prec %ld: %ld bits of the margin stand above the rounding, and %ld are needed. "
                 "Raise --prec, to %ld or more.", prec, std::max(prec + margin.e, 0L), derived_bits(), enough_prec(prec + margin.e, 68));
        return refuse(1);
      }
    } else if (nk > 0) {
      std::vector<Ball> M(pdim(nk));
      for (int a = 0; a < nk; ++a)
        for (int k = 0; k <= a; ++k) {
          M[pk(a, k)].v = c[pk(keep[a], keep[k])];
          M[pk(a, k)].e = mag_mp(ce[pk(keep[a], keep[k])]);
        }
      Mp piv;
      holds = sm::psd_sign(nk, M.data(), &piv);
    }
    if (holds < 0) {
      snprintf(buf, sizeof buf, "this constraint does not depend on y%s, and it does not hold: the problem is infeasible", where);
      return refuse(3);
    }
    if (holds == 0) {
      snprintf(buf, sizeof buf, "this constraint does not depend on y%s, and %ld bits do not decide whether it holds; fractions would, and "
               "they are not to be had here: %s. If it does not hold with equality, a higher --prec decides.", where, prec, X.why_not(by_eq).c_str());
      return refuse(1);
    }
    F.what = 2;
    return;
  }
  for (int i : keep) {   // a diagonal entry that does not depend on y
    const int a = pk(i, i);
    if (!through[a].empty()) continue;
    if (mpfr_zero_p(c[a].v)) {
      // The rest of its row must vanish with it.  An entry there that is a constant other than zero never does.
      for (int k : keep) {
        const int e = pkk(i, k);
        if (!through[e].empty() || mpfr_zero_p(c[e].v)) continue;
        snprintf(buf, sizeof buf, "a diagonal entry of the matrix of this record is zero for every y%s, and an entry of its row is a constant "
                 "that is not zero: the record holds for no y, and the problem is infeasible", where);
        return refuse(3);
      }
      for (int k : keep)
        if (!through[pkk(i, k)].empty()) F.must_vanish.push_back(pkk(i, k));
      continue;
    }
    if (mpfr_sgn(c[a].v) < 0) {
      snprintf(buf, sizeof buf, "a diagonal entry of the matrix of this record is negative for every y%s: the problem is infeasible", where);
      return refuse(3);
    }
  }
  if (nk < d) F.what = 1;
}

// examine_block, and then the rule for a block of which a number was set to zero on its
// bound because its fractions were not to be had: such a block must come out as an
// ordinary one.  If it comes out as anything else (without y, singular on a direction, an
// equality in disguise, infeasible), that rests on a zero that may not be one.
inline void examine(const Rows& V, const Exact& X, long j, bool by_eq, Fate& F) {
  examine_block(V, X, j, by_eq, F);
  if (!X.rough[j] || F.status == 1) return;
  if (F.status == 0 && F.what == 0 && !F.on_boundary && F.must_vanish.empty()) return;
  F = Fate();
  F.status = 1;
  F.msg = "once the equalities are substituted, some numbers of this record are not told from zero at --prec " + std::to_string((long)Mp::prec) +
          ", and what the record then says (that it does not depend on y, that its matrix vanishes on a direction, or that it holds for no y) "
          "rests on them; fractions would decide, and they are not to be had here: " + X.why_not(by_eq) + ". If these numbers are not zero in "
          "the file, a higher --prec shows it.";
}

// A test of the reader on itself (the environment variable SCONE_CHECK_FRACTIONS asks for
// it, and tests/run.py does, on a file of every kind of record): the numbers of every
// block as the fractions give them, against the rounded numbers that are stored.  The
// two are computed by different code from the same lines of the file, and each stored
// number must lie within its bound of the exact one; one that is stored as zero must be
// zero.  Returns how many do not; *seen: the blocks whose fractions were to be had.
inline long fractions_off(const Rows& V, const Exact& X, const std::vector<char>& by_eq, long* seen) {
  const HiProblem& P = V.P;
  long off = 0;
  *seen = 0;
  Mp room;
  for (long j = 0; j < P.nblk; ++j) {
    std::vector<Rat> xc, xrows;
    if (!X.block(P, j, by_eq[j] != 0, xc, xrows)) continue;
    ++*seen;
    auto differs = [&](const Rat& exact, const Mp& stored, const Mag& bound) {
      if (mpfr_zero_p(stored.v)) return !zero(exact);
      // (twice the bound: the exact number is rounded once more for the comparison)
      mpfr_abs(room.v, stored.v, MPFR_RNDU);
      mpfr_mul_2si(room.v, room.v, 1 - (long)Mp::prec, MPFR_RNDU);
      return abs(mp_of(exact) - stored) > mag_mp(bound * 2.0) + room;
    };
    for (int a = 0; a < pdim(P.d[j]); ++a) off += differs(xc[a], P.c[P.offS[j] + a], V.cerr[P.offS[j] + a]);
    for (int q = 0; q < P.r[j]; ++q)
      for (int f = 0; f < P.n; ++f) off += differs(xrows[(size_t)q * P.n + f], V.at(P.offR[j] + q, f), V.bound(P.offR[j] + q, f));
  }
  return off;
}

// ---- two opposite records: an equality -------------------------------------------------
// SDPB has no equality.  Its input states c + a.y = 0 as two inequalities,
//     c + a.y >= 0      and      -(c + a.y) >= 0,
// and a native file that is made from such an input has the two as L records.  Between them
// the feasible set has no interior, the centring cannot converge, and a run would end
// "NOT converged" although the optimum is reached.  The reader therefore looks for such
// pairs and reads each as the equality it states.
//
// What is a pair.  Two inequalities c + a.y >= 0 and c' + a'.y >= 0 with a not zero,
//     a' = -lambda a,   lambda > 0,
// so that for every y   c' + a'.y = -lambda (c + a.y) - delta   with   delta = -(c' + lambda c):
//     delta = 0   the two say c + a.y = 0: the pair is read as that equality;
//     delta > 0   they contradict each other: the file is infeasible (exit status 3, both lines);
//     delta < 0   a strip of positive width between two parallel planes: an ordinary problem,
//                 which is left as it is.
// An inequality is an L record, or a matrix record of size one (P 1; H 1, whose one entry is
// real): the same statement in another notation.  Two matrix records of the same kind and
// size, P d or H d, of which one is -lambda times the other entry by entry, constants
// included, say M >= 0 and -M >= 0, that is M = 0: every entry is read as an equality.
// (C 1 is a disc and Q a cone: neither is half of such a pair.)
//
// The decision is exact.  "a' = -lambda a" is a statement about the decimal numbers of the
// file, and it is tested on them as integers times powers of ten (Dec): never on rounded
// numbers.  Two rows that are opposite only to the digits that were printed, because each
// was divided by its own factor before it was written with 45 digits, are NOT a pair: the
// file says that they differ, and what it says is taken as it is.
//
// The search is cheap, and no pair escapes it.  Three steps, each on fewer records:
//   1. the signature of a record: the signs and the zeros of its numbers, in their order,
//      relative to the sign of the first that is not zero (its "side").  The halves of a pair
//      have the same signature and opposite sides, exactly: a number of the file is stored as
//      zero only if it is zero.  It is read off the numbers as they are parsed and costs
//      nothing; on an ordinary file no two records of opposite sides share one, and the
//      search ends here.
//   2. for the records that are left, a key made of the residues of their numbers modulo the
//      prime 2^61 - 1, each divided by the residue of the first number that is not zero.  Two
//      rows that are proportional have the same key, whatever their rounded values are, and
//      rows that are equal to every digit that rounding keeps but differ in the file have
//      different keys: one pass over their text, however many such rows there are.
//   3. the records with the same signature and the same key, and of both sides, are compared
//      exactly with the first of them, and the constants of those that are proportional to it
//      are compared exactly: the tightest bound from below against the tightest from above.
// What it costs.  Steps 1 and 2 are one pass over the numbers.  In step 3 the records of one
// signature and one key are proportional to each other, unless the file was built against the
// key: each is then compared once with the first, and the work is linear in the size of the
// records, also when 20,000 rows share a signature or a key.  The key can fail in two ways.  A
// row whose first number has the residue zero (a number of 19 digits or more that the prime
// divides) has no key, and all the records of its signature are then taken together; and rows
// that are not proportional can have the same key, if their numbers are congruent modulo the
// prime.  Neither happens by chance (once in 2e18), but a file can be written that way.  The
// records that the first comparison leaves over are therefore not compared two by two, which
// took 200 million comparisons and half a minute for 20,000 such rows: they are sorted by an
// exact order (the ratios of their numbers to their first number, one after the other, each
// comparison on integers), and proportional rows end up next to each other.  That is about
// R log2 R exact comparisons for R records, whatever the file: see proportional_classes.
//
// What becomes of a pair.  Its equality joins the equalities of the file, at the place of the
// first of the two records, and is eliminated with them.  The two records then vanish for
// every y that satisfies the equalities, like any inequality that repeats an equality: they
// are dropped, the final check is told (OnBoundary) and judges them as an equality does, to
// 2^-(prec/2) of their terms, and the report names their lines for tools/check_cone.py.  The
// problem that the solver gets is the one of the same file with the equality written as an E
// record in place of the pair.  A third record that repeats one of the two, or states a weaker
// bound on the same a.y, is known to do so from the file, exactly, and is treated accordingly:
// in fractions that is what happens to it next to the E record; when the equalities are
// eliminated in rounded numbers it is still dropped, where next to an E record it would be
// refused (rounded numbers do not show that it repeats the equality; the file does).
//
// Two opposite matrices.  M >= 0 and -lambda M >= 0 say M = 0, one equality per entry (two for
// an entry of a Hermitian matrix that is not on the diagonal).  Many of them repeat each
// other, as a rule: the entries of t (y) A, with A a matrix of numbers, are all multiples of
// t.  Which do is decided on the file, exactly, by the same three steps (the entries of ONE
// record among themselves: first_of_each_class): of the entries that are multiples of each
// other, constants included, the first is handed to the elimination, and an entry that reads
// 0 = 0 is not.  Each of those is then an equality like any other.  In fractions it is used,
// or follows from the others, or contradicts them.  In rounded numbers there is a fourth
// case, as for an E record: nothing of it stands above the rounding, and then the run stops
// with its line (solve_equalities) instead of dropping it.  The two records are taken for
// zero where the equalities hold only when each of their equalities was used or follows from
// the others exactly; that is known when the elimination returns (its `fate`).
//
// What is not recognised: three or more inequalities of which a positive combination
// vanishes; a pair that is opposite only after other equalities are used; opposite records of
// other kinds or of different kinds (P next to H), or with their entries in another order.

// A number of the file as an integer times a power of ten, m 10^e: no power of ten is ever
// written out, so no exponent is too large for it.
struct Dec {
  mpz_t m;
  long e = 0;
  Dec() { mpz_init(m); }
  Dec(const Dec& o) : e(o.e) { mpz_init_set(m, o.m); }
  Dec& operator=(const Dec& o) { if (this != &o) { mpz_set(m, o.m); e = o.e; } return *this; }
  ~Dec() { mpz_clear(m); }
};
inline void dec_of(const Line& t, Dec& out) { decimal_split(t, out.m, &out.e); }
inline int dec_sgn(const Dec& a) { return mpz_sgn(a.m); }
inline void dec_mul(Dec& out, const Dec& a, const Dec& b) {
  mpz_mul(out.m, a.m, b.m);
  out.e = mpz_sgn(out.m) == 0 ? 0 : a.e + b.e;
}
// the sign of a - b, exactly
inline int dec_cmp(const Dec& a, const Dec& b) {
  const int sa = mpz_sgn(a.m), sb = mpz_sgn(b.m);
  if (sa != sb) return sa > sb ? 1 : -1;
  if (sa == 0) return 0;
  // The same sign: |a| against |b|.  With D digits, 10^(e + D - 1) <= |m 10^e| < 10^(e + D), and
  // mpz_sizeinbase gives D or D + 1: when the two tops are three places or more apart they decide.
  const long ta = a.e + (long)mpz_sizeinbase(a.m, 10), tb = b.e + (long)mpz_sizeinbase(b.m, 10);
  int c;
  if (ta >= tb + 3) c = 1;
  else if (tb >= ta + 3) c = -1;
  else {   // (close: the exponents differ by little more than the numbers are long, and the power of ten is small)
    mpz_t t;
    mpz_init(t);
    if (a.e >= b.e) {
      mpz_ui_pow_ui(t, 10, (unsigned long)(a.e - b.e));
      mpz_mul(t, t, a.m);
      c = mpz_cmpabs(t, b.m);
    } else {
      mpz_ui_pow_ui(t, 10, (unsigned long)(b.e - a.e));
      mpz_mul(t, t, b.m);
      c = mpz_cmpabs(a.m, t);
    }
    mpz_clear(t);
    c = c > 0 ? 1 : (c < 0 ? -1 : 0);
  }
  return sa > 0 ? c : -c;
}

// Arithmetic modulo the prime 2^61 - 1, for the keys of step 2.
const unsigned long long KEY_PRIME = (1ULL << 61) - 1;
inline unsigned long long key_mul(unsigned long long a, unsigned long long b) {
  const unsigned __int128 t = (unsigned __int128)a * b;
  unsigned long long r = (unsigned long long)(t & KEY_PRIME) + (unsigned long long)(t >> 61);
  r = (r & KEY_PRIME) + (r >> 61);
  return r >= KEY_PRIME ? r - KEY_PRIME : r;
}
inline unsigned long long key_pow(unsigned long long a, unsigned long long k) {
  unsigned long long r = 1;
  for (; k; k >>= 1, a = key_mul(a, a))
    if (k & 1) r = key_mul(r, a);
  return r;
}
// the residue of the decimal number [p, q) (well formed, and within the range of the reader)
inline unsigned long long key_of(const char* p, const char* q) {
  static const unsigned long long tenth = key_pow(10, KEY_PRIME - 2);   // 1 / 10
  static const unsigned long long ten[19] = {1ULL, 10ULL, 100ULL, 1000ULL, 10000ULL, 100000ULL, 1000000ULL, 10000000ULL, 100000000ULL, 1000000000ULL,
                                             10000000000ULL, 100000000000ULL, 1000000000000ULL, 10000000000000ULL, 100000000000000ULL,
                                             1000000000000000ULL, 10000000000000000ULL, 100000000000000000ULL, 1000000000000000000ULL};
  const bool neg = p < q && *p == '-';
  if (p < q && (*p == '+' || *p == '-')) ++p;
  unsigned long long r = 0, chunk = 0;
  int held = 0;
  long frac = 0;
  bool point = false;
  for (; p < q && *p != 'e' && *p != 'E'; ++p) {
    if (*p == '.') { point = true; continue; }
    chunk = 10 * chunk + (unsigned long long)(*p - '0');
    if (point) ++frac;
    if (++held == 18) { r = key_mul(r, ten[18] % KEY_PRIME) + chunk % KEY_PRIME; if (r >= KEY_PRIME) r -= KEY_PRIME; chunk = 0; held = 0; }
  }
  if (held) { r = key_mul(r, ten[held]) + chunk; if (r >= KEY_PRIME) r -= KEY_PRIME; }
  if (r == 0) return 0;
  const long e = (p < q ? strtol(std::string(p + 1, q).c_str(), nullptr, 10) : 0) - frac;
  if (e > 0) r = key_mul(r, key_pow(10, (unsigned long long)e));
  else if (e < 0) r = key_mul(r, key_pow(tenth, (unsigned long long)(-e)));
  return neg ? KEY_PRIME - r : r;
}

// (Step 1, the signature of a record, is taken from its numbers as they are read: struct Signature, in src/pmp.hpp.)

// A record that can be half of a pair.
struct Half {
  long id = 0;                  // the caller's name for it
  long place = 0;               // where it stands: the index of its line, or the number of its block.  The order of the file.
  unsigned long long sig = 0;   // its signature (step 1) ...
  int side = 0;                 // ... and its side, +1 or -1
  bool matrix = false;          // a matrix record of size 2 or more: all its numbers are compared, constants included
  unsigned long long key = 0;   // step 2
  bool keyless = false;         // the residue of its first number is zero: it has no key
};
// What the search found.
struct Opposites {
  struct Pair { long first, second; bool matrix; long first_place, second_place; };   // the ids of the two records, and their places; `first` stands first in the file
  std::vector<Pair> pairs;                                                            // in the order of the file
  // A record that is tied to a pair, `first` being the first record of that pair.
  // how 2: it is a multiple of the equality of the pair, constant included: it vanishes where the equality holds.
  // how 1: its row is, its constant is not: a weaker bound on the same a.y.  The two records of a pair are among the first.
  struct Tie { long id; char how; long first; };
  std::vector<Tie> tied;
  bool infeasible = false;        // two opposite inequalities that contradict each other: their ids, and for the message
  long bad_first = -1, bad_second = -1;
  std::string factor, gap;        // lambda and delta of the header comment, with a few digits (empty: not to be had as fractions)
  long shared = 0, compared = 0;  // records that reached step 2, and exact comparisons of two records in step 3
};

// Step 2.  The key of every record of `cand`, which is sorted by signature.  tokens(id, row, constant): the numbers of
// record `id` as they stand in the file, the constant apart (for a matrix record every number is in `row`); false if
// they are not plain decimal numbers.  Such a record is taken out of `cand`, and so is one whose row is all zeros.
template <class Tokens> inline void pair_keys(std::vector<Half>& cand, Tokens&& tokens) {
  std::vector<char> gone(cand.size(), 0);
#pragma omp parallel
  {
    std::vector<Line> row;
    Line constant{nullptr, nullptr};
#pragma omp for schedule(dynamic, 16)
    for (long i = 0; i < (long)cand.size(); ++i) {
      Half& h = cand[i];
      if (!tokens(h.id, row, constant)) { gone[i] = 1; continue; }
      unsigned long long lead = 0, acc = 0x243F6A8885A308D3ULL;
      size_t k = 0;
      bool nonzero = false;
      for (; k < row.size() && !nonzero; ++k) decimal_p(row[k].p, row[k].e, &nonzero);   // the first number that is not zero ...
      if (!nonzero) { gone[i] = 1; continue; }
      lead = key_of(row[k - 1].p, row[k - 1].e);                                          // ... and its residue
      if (lead == 0) { h.keyless = true; continue; }
      const unsigned long long inv = key_pow(lead, KEY_PRIME - 2);
      for (size_t t = k; t < row.size(); ++t) {
        acc = (acc + key_mul(key_of(row[t].p, row[t].e), inv)) * 0x9E3779B97F4A7C15ULL;
        acc ^= acc >> 31;
      }
      h.key = acc;
    }
  }
  {
    size_t w = 0;
    for (size_t i = 0; i < cand.size(); ++i)
      if (!gone[i]) cand[w++] = cand[i];
    cand.resize(w);
  }
  // one key for all the records of a signature in which one has none
  for (size_t i = 0; i < cand.size();) {
    size_t j = i;
    bool keyless = false;
    for (; j < cand.size() && cand[j].sig == cand[i].sig; ++j) keyless = keyless || cand[j].keyless;
    for (size_t t = i; keyless && t < j; ++t) cand[t].key = 0;
    i = j;
  }
}

// One record of a class of proportional ones: the first number of its row that is not zero, whose sign is its side,
// and its constant (of an inequality; a matrix record has all its numbers in the row).
struct Member { long id, place; int side; Dec lead, constant; };

// Step 3.  The records of `group` (one signature and one key, in the order of the file, none with a row of zeros)
// sorted into classes of proportional rows, exactly; visit(cls, matrix, k0) is called once per class, with its members
// in the order of the file, whether they are matrix records, and the index of the first number of their rows that is
// not zero.  compared: counts the exact comparisons of two records.
//   (a) Every record is compared with the first: x_t r_k0 = r_t x_k0 for every number t, on integers.  With a key that
//       has done its work all of them are proportional to it, and that is all: one comparison per record.
//   (b) Those that are not are sorted, by the exact order of the tuples (x_t / x_k0) taken number by number, so that
//       proportional rows stand next to each other: about R log2 R comparisons for R records, each of which ends at
//       the first number in which the two rows differ.  (Comparing each with all the others, class after class, is
//       R^2 / 2 comparisons when no two are proportional: the keys can be made to coincide, see above.)
template <class Tokens, class Visit>
inline void proportional_classes(const std::vector<Half>& group, Tokens&& tokens, long& compared, Visit&& visit) {
  if (group.empty()) return;
  std::vector<Line> row, row2;
  Line constant{nullptr, nullptr}, constant2{nullptr, nullptr};
  Dec x, y, lhs, rhs;
  std::vector<Half> rest;
  {   // (a)
    const Half& head = group[0];
    const bool matrix = head.matrix;
    std::vector<Member> cls;
    std::vector<Dec> rep;
    tokens(head.id, row, constant);
    rep.resize(row.size());
    size_t k0 = row.size();
    for (size_t t = 0; t < row.size(); ++t) {
      dec_of(row[t], rep[t]);
      if (k0 == row.size() && dec_sgn(rep[t]) != 0) k0 = t;
    }
    if (k0 == row.size()) {   // (a row of zeros is proportional to nothing; pair_keys lets none through)
      rest.assign(group.begin() + 1, group.end());
    } else {
      cls.push_back(Member{head.id, head.place, dec_sgn(rep[k0]), rep[k0], Dec()});
      if (!matrix) dec_of(constant, cls.back().constant);
      for (size_t m = 1; m < group.size(); ++m) {
        const Half& h = group[m];
        ++compared;
        tokens(h.id, row, constant);
        bool same = row.size() == rep.size() && h.matrix == matrix;
        Dec lead;
        if (same) {
          dec_of(row[k0], lead);
          same = dec_sgn(lead) != 0;
        }
        for (size_t t = 0; same && t < row.size(); ++t) {   // x_t rep_k0 = rep_t x_k0
          if (t == k0) continue;
          dec_of(row[t], x);
          const bool zx = dec_sgn(x) == 0, zr = dec_sgn(rep[t]) == 0;
          if (zx || zr) { same = zx && zr; continue; }
          dec_mul(lhs, x, rep[k0]);
          dec_mul(rhs, rep[t], lead);
          same = dec_cmp(lhs, rhs) == 0;
        }
        if (!same) { rest.push_back(h); continue; }
        cls.push_back(Member{h.id, h.place, dec_sgn(lead), lead, Dec()});
        if (!matrix) dec_of(constant, cls.back().constant);
      }
      visit(cls, matrix, k0);
    }
  }
  if (rest.empty()) return;
  // (b) Of each record that is left: where its first number that is not zero stands, that number and the one after
  // it.  Two rows that are not proportional differ in the ratio of these two as a rule, and then two products of
  // integers compare them; only when they agree there are the two rows read again where they stand in the file.
  struct Item { size_t k0 = 0, len = 0; Dec lead, next; };
  std::vector<Item> item(rest.size());
  for (size_t i = 0; i < rest.size(); ++i) {
    Item& it = item[i];
    tokens(rest[i].id, row, constant);
    it.len = row.size();
    bool nonzero = false;
    for (it.k0 = 0; it.k0 < row.size(); ++it.k0) {
      decimal_p(row[it.k0].p, row[it.k0].e, &nonzero);
      if (nonzero) break;
    }
    if (it.k0 < it.len) dec_of(row[it.k0], it.lead);
    if (it.k0 + 1 < it.len) dec_of(row[it.k0 + 1], it.next);
  }
  // the sign of a / al - b / bl, for al and bl that are not zero
  auto ratio = [&](const Dec& a, const Dec& al, const Dec& b, const Dec& bl) {
    dec_mul(lhs, a, bl);
    dec_mul(rhs, b, al);
    return dec_cmp(lhs, rhs) * dec_sgn(al) * dec_sgn(bl);
  };
  // -1, 0, +1: the order of two of them.  0 if and only if they are proportional (and of one kind and length).
  auto order = [&](size_t a, size_t b) {
    ++compared;
    const Item& p = item[a];
    const Item& q = item[b];
    if (rest[a].matrix != rest[b].matrix) return rest[a].matrix ? 1 : -1;
    if (p.len != q.len) return p.len < q.len ? -1 : 1;
    if (p.k0 != q.k0) return p.k0 < q.k0 ? -1 : 1;
    if (p.k0 + 1 >= p.len) return 0;
    int c = ratio(p.next, p.lead, q.next, q.lead);
    if (c != 0 || p.k0 + 2 >= p.len) return c;
    tokens(rest[a].id, row, constant);
    tokens(rest[b].id, row2, constant2);
    for (size_t t = p.k0 + 2; t < p.len && c == 0; ++t) {
      dec_of(row[t], x);
      dec_of(row2[t], y);
      c = ratio(x, p.lead, y, q.lead);
    }
    return c;
  };
  std::vector<size_t> at(rest.size());
  for (size_t i = 0; i < at.size(); ++i) at[i] = i;
  std::sort(at.begin(), at.end(), [&](size_t a, size_t b) {
    if (a == b) return false;
    const int c = order(a, b);
    return c != 0 ? c < 0 : rest[a].place < rest[b].place;
  });
  for (size_t i = 0; i < at.size();) {
    size_t j = i + 1;
    while (j < at.size() && order(at[i], at[j]) == 0) ++j;
    const Item& first = item[at[i]];
    if (first.k0 < first.len) {
      std::vector<Member> cls;
      for (size_t t = i; t < j; ++t) {
        const Half& h = rest[at[t]];
        cls.push_back(Member{h.id, h.place, dec_sgn(item[at[t]].lead), item[at[t]].lead, Dec()});
        if (!h.matrix) {
          tokens(h.id, row, constant);
          dec_of(constant, cls.back().constant);
        }
      }
      visit(cls, rest[at[i]].matrix, first.k0);
    }
    i = j;
  }
}

// Of rows that are given by their numbers, the first of every class of proportional ones: their ids, increasing.  A
// row of zeros is in no class.  For the entries of two opposite matrices (see the header comment): rows[i].id and
// rows[i].place are both the place of entry i in the record, rows[i].matrix is set (every number counts), and the
// signature and the side are not used.  compared: counts the exact comparisons of two rows.
template <class Tokens> inline void first_of_each_class(std::vector<Half>& rows, Tokens&& tokens, std::vector<long>& firsts, long& compared) {
  pair_keys(rows, tokens);
  std::sort(rows.begin(), rows.end(), [](const Half& a, const Half& b) { return a.key != b.key ? a.key < b.key : a.place < b.place; });
  for (size_t i = 0; i < rows.size();) {
    size_t j = i;
    while (j < rows.size() && rows[j].key == rows[i].key) ++j;
    const std::vector<Half> group(rows.begin() + i, rows.begin() + j);
    proportional_classes(group, tokens, compared, [&](std::vector<Member>& cls, bool, size_t) { firsts.push_back(cls[0].id); });
    i = j;
  }
  std::sort(firsts.begin(), firsts.end());
}

// The search.  halves: the records that can be half of a pair, with their signatures and sides.
template <class Tokens> inline void find_opposites(std::vector<Half>& halves, Tokens&& tokens, Opposites& out) {
  std::sort(halves.begin(), halves.end(), [](const Half& a, const Half& b) { return a.sig != b.sig ? a.sig < b.sig : a.place < b.place; });
  std::vector<Half> cand;   // step 1: the same signature, on both sides
  for (size_t i = 0; i < halves.size();) {
    size_t j = i;
    bool up = false, down = false;
    for (; j < halves.size() && halves[j].sig == halves[i].sig; ++j) (halves[j].side > 0 ? up : down) = true;
    if (up && down) cand.insert(cand.end(), halves.begin() + i, halves.begin() + j);
    i = j;
  }
  out.shared = (long)cand.size();
  if (cand.empty()) return;
  // step 2: the keys
  pair_keys(cand, tokens);
  std::sort(cand.begin(), cand.end(), [](const Half& a, const Half& b) {
    return a.sig != b.sig ? a.sig < b.sig : a.key != b.key ? a.key < b.key : a.place < b.place;
  });
  // step 3: the records of one signature and one key, exactly
  long bad_place = -1;
  Dec lhs, rhs;
  // one class of proportional records: is there a pair in it?
  auto settle = [&](std::vector<Member>& cls, bool matrix, size_t k0) {
    // c / a of two members: the sign of the difference.  (c + a.y >= 0 with a > 0 says a.y >= -c/a; with a < 0, a.y <= -c/a.)
    auto cmp_ratio = [&](const Member& u, const Member& v) {
      dec_mul(lhs, u.constant, v.lead);
      dec_mul(rhs, v.constant, u.lead);
      return dec_cmp(lhs, rhs) * u.side * v.side;
    };
    const Member* lo = nullptr;   // the tightest bound from below: the smallest c / a on the side +1; the first such record
    const Member* hi = nullptr;   // the tightest bound from above: the largest c / a on the side -1
    for (const Member& u : cls) {
      if (u.side > 0) { if (!lo || (!matrix && cmp_ratio(u, *lo) < 0)) lo = &u; }
      else { if (!hi || (!matrix && cmp_ratio(u, *hi) > 0)) hi = &u; }
    }
    if (!lo || !hi) return;
    const int gap = matrix ? 0 : cmp_ratio(*lo, *hi);   // > 0: a strip (the lower bound is below the upper one); < 0: no y
    if (gap > 0) return;
    const Member& first = lo->place < hi->place ? *lo : *hi;
    const Member& second = lo->place < hi->place ? *hi : *lo;
    if (gap < 0) {
      if (bad_place < 0 || first.place < bad_place) {
        out.infeasible = true;
        bad_place = first.place;
        out.bad_first = first.id;
        out.bad_second = second.id;
        // second = -lambda first - delta: lambda = -a''/a', delta = -(c'' + lambda c'), if the numbers can be had as fractions
        out.factor.clear();
        out.gap.clear();
        Rat a1, a2, c1, c2, lam, del;
        Line k1{nullptr, nullptr}, k2{nullptr, nullptr};
        std::vector<Line> r1, r2;
        tokens(first.id, r1, k1);
        tokens(second.id, r2, k2);
        if (rat_of(r1[k0], a1) && rat_of(r2[k0], a2) && rat_of(k1, c1) && rat_of(k2, c2)) {
          mpq_div(lam.q, a2.q, a1.q);
          mpq_neg(lam.q, lam.q);
          mpq_mul(del.q, lam.q, c1.q);
          mpq_add(del.q, del.q, c2.q);
          mpq_neg(del.q, del.q);
          out.factor = mp_str(mp_of(lam), 6);
          out.gap = mp_str(mp_of(del), 6);
        }
      }
      return;
    }
    out.pairs.push_back(Opposites::Pair{first.id, second.id, matrix, first.place, second.place});
    for (const Member& u : cls) {
      const bool whole = matrix || cmp_ratio(u, *lo) == 0;
      out.tied.push_back(Opposites::Tie{u.id, (char)(whole ? 2 : 1), first.id});
    }
  };
  for (size_t i = 0; i < cand.size();) {
    size_t j = i;
    bool up = false, down = false;
    for (; j < cand.size() && cand[j].sig == cand[i].sig && cand[j].key == cand[i].key; ++j) (cand[j].side > 0 ? up : down) = true;
    const std::vector<Half> group(cand.begin() + i, cand.begin() + j);   // in the order of the file
    i = j;
    if (up && down) proportional_classes(group, tokens, out.compared, settle);
  }
  std::sort(out.pairs.begin(), out.pairs.end(), [](const Opposites::Pair& a, const Opposites::Pair& b) { return a.first_place < b.first_place; });
}

// ---- reader ----------------------------------------------------------------------
// metric_all: every constraint row enters the metric of the change of variables
// (in the units of the file); otherwise only the rows of the norm-bounded blocks
// (U, D, C) do.
// forced: entries of the matrices of some records, as (block in the order of the reader,
// packed entry), that must vanish and are imposed as equalities (see "blocks that are
// singular for every y").  One reading of the file; true if it found more such entries,
// which are then added to `forced` and call for another reading.
inline bool read_once(const std::string& path, HiProblem& P, bool metric_all, bool verbose, std::vector<std::pair<long, int>>& forced,
                      KeptForm* keep = nullptr) {
  if (keep) *keep = KeptForm();
  File F;
  scan(path, F);
  const int n = F.n;
  const std::vector<Line>& lines = F.lines;
  std::vector<Mp> obj(n + 1);
  {
    bool range = false;
    if (!parse_numbers(lines[2].p + 10, lines[2].e, n + 1, obj.data(), nullptr, nullptr, &range))
      fail(path, 2, range ? OUT_OF_RANGE : ("the objective needs n + 1 numbers: " + malformed_text(BadNumbers{lines[2].p + 10, lines[2].e, (long)n + 1})).c_str());
  }

  // blocks: the norm-bounded ones first (they can define the metric), each group in file order
  std::vector<long> order, eqs;
  for (int pass = 0; pass < 2; ++pass)
    for (long i = 0; i < (long)F.recs.size(); ++i) {
      const char k = F.recs[i].kind;
      if (k == 'E') { if (pass == 0) eqs.push_back(i); continue; }
      if (bounding(k) == (pass == 0)) order.push_back(i);
    }
  const long nblk = (long)order.size();
  P.n = n; P.nz = n + 1; P.inorm = n; P.unit_norm = true;
  P.nblk = nblk;
  P.d.resize(nblk); P.r.resize(nblk); P.offR.resize(nblk); P.offS.resize(nblk); P.offB.resize(nblk); P.orig.resize(nblk);
  long m = 0, ptot = 0, btot = 0, nbound = 0, mbound = 0;
  long cnt[128] = {0};
  // Per norm-bounded block, the square of the largest distance between two feasible values of
  // its rows AS THEY ENTER THE METRIC of these blocks (see the end of this function):
  // U: (u, w) lies in a disc of radius 1; D: s.y / eta as well; C k: |S1 - S2|_F <= 2 sqrt(k).
  std::vector<double> diam2(nblk, 0.0);
  std::vector<char> bounded(nblk, 0);
  std::vector<Mp> eta(nblk, Mp(1));   // the radius of a D record
  for (long j = 0; j < nblk; ++j) {
    const Rec& r = F.recs[order[j]];
    P.d[j] = block_d(r); P.r[j] = block_r(r);
    P.offR[j] = m; P.offS[j] = ptot; P.offB[j] = btot; P.orig[j] = r.line - 3;
    m += P.r[j]; ptot += pdim(P.d[j]); btot += (long)pdim(P.d[j]) * P.r[j];
    // (D: a margin for the rounding of the division by eta)
    if (bounding(r.kind)) { ++nbound; mbound = m; bounded[j] = 1; diam2[j] = r.kind == 'C' ? 4.0 * r.sz : r.kind == 'D' ? 4.0 * 1.0000001 : 4.0; }
    ++cnt[(int)r.kind];
  }
  P.m = m; P.ptot = ptot;
  P.B.assign((size_t)btot, Mp());
  P.c.assign((size_t)ptot, Mp());
  P.Q.resize((size_t)m * n);
  P.b.assign(obj.begin(), obj.begin() + n);
  P.obj_const = obj[n];
  // (numbers of the file: each within one rounding of what the file says; see HiProblem::b_err)
  P.b_err.assign(n, Mag());
  for (int k = 0; k < n; ++k) P.b_err[k] = mag_up(P.b[k]) * rounding_unit();
  P.obj_const_err = mag_up(P.obj_const) * rounding_unit();

  // Every record is read before an error is reported, and the error that is reported
  // is the one on the smallest line (with its own message): the same at every run,
  // whatever the order in which the threads meet the bad lines.
  long bad = F.bad_line;
  const char* bad_msg = F.bad_msg;
  BadNumbers bad_numbers;   // of that line, if its numbers are what is wrong: for the message (malformed_text)
  auto err = [&](long line, const char* msg, const BadNumbers& numbers = BadNumbers()) {
#pragma omp critical(cone_read_error)
    { if (bad < 0 || line < bad) { bad = line; bad_msg = msg; bad_numbers = numbers; } }
  };
  // What is known of the numbers that are stored, for the decisions that follow the
  // equalities (see "numbers with a bound on their error"):
  //   - an entry of a row is within FILE_ROUNDINGS roundings of what the file says: one
  //     for a number of the file, more for a sum of two of them (the rows of Q);
  //   - a block constant is within cerr of it, and that is one rounding of itself: it is
  //     a number of the file, or the exact sum of two of them rounded once (constant_sum).
  //     A constant is therefore stored as zero only if it is zero in the file.
  std::vector<Mag> cerr((size_t)ptot);
  // For the search of pairs of opposite records (see "two opposite records: an equality"): of every L, P and H
  // record the signature of its numbers and its side (0: none of its numbers that count is other than zero).
  std::vector<unsigned long long> psig(nblk, 0);
  std::vector<signed char> pside(nblk, 0);
#pragma omp parallel
  {
    std::vector<Mp> buf((size_t)3 * n + 3);
    std::vector<Line> tok((size_t)3 * n + 3);   // where each number of a line stands
#pragma omp for schedule(dynamic, 16)
    for (long j = 0; j < nblk; ++j) {
      const Rec& rec = F.recs[order[j]];
      const Line& l = lines[rec.line];
      const long row0 = P.offR[j];
      const int r = P.r[j];
      Mp* B = &P.B[P.offB[j]];
      Mp* c = &P.c[P.offS[j]];
      Mag* ce = &cerr[P.offS[j]];
      auto put = [&](long row, int k, const Mp& v) { P.Q[(size_t)k * m + row] = v; };
      // `count` numbers of the line [p, e) into buf (where: also their places); false, with the error noted, if the line does not hold them
      auto numbers = [&](long line, const char* p, const char* e, long count, Line* where) {
        bool range = false;
        if (parse_numbers(p, e, count, buf.data(), nullptr, where, &range)) return true;
        err(line, range ? OUT_OF_RANGE : MALFORMED, range ? BadNumbers() : BadNumbers{p, e, count});
        return false;
      };
      auto single = [&](int a, const Mp& x) { c[a] = x; ce[a] = mag_up(x) * rounding_unit(); };   // constant a is the number x of the file
      auto summed = [&](int a, const Ball& x) { c[a] = x.v; ce[a] = mag_up(x.e); };               // or the sum of two of them
      switch (rec.kind) {
        case 'U': {   // block (2 - u, w, u); rows u = Im g.y, w = Re g.y
          if (!numbers(rec.line, l.p + 2, l.e, 2L * n, nullptr)) break;
          for (int k = 0; k < n; ++k) { put(row0, k, buf[2 * k + 1]); put(row0 + 1, k, buf[2 * k]); }
          B[0 * r + 0] = Mp(-1); B[1 * r + 1] = Mp(1); B[2 * r + 0] = Mp(1);
          c[0] = Mp(2);
          break;
        }
        case 'D': {   // block (eta + Re S, Im S, eta - Re S); rows Re s.y, Im s.y
          if (!numbers(rec.line, l.p + 2, l.e, 2L * n + 3, tok.data())) break;
          if (!(buf[0] > Mp(0))) { err(rec.line, "the radius of a disc must be positive"); break; }
          eta[j] = buf[0];
          for (int k = 0; k < n; ++k) { put(row0, k, buf[3 + 2 * k]); put(row0 + 1, k, buf[4 + 2 * k]); }
          B[0 * r + 0] = Mp(1); B[1 * r + 1] = Mp(1); B[2 * r + 0] = Mp(-1);
          summed(0, constant_sum(tok[0], buf[0], tok[1], buf[1], +1));
          single(1, buf[2]);
          summed(2, constant_sum(tok[0], buf[0], tok[1], buf[1], -1));
          break;
        }
        case 'L': {
          if (!numbers(rec.line, l.p + 2, l.e, (long)n + 1, nullptr)) break;
          Signature sg(1);
          for (int k = 0; k < n; ++k) { put(row0, k, buf[k + 1]); sg.add(buf[k + 1]); }
          B[0] = Mp(1);
          single(0, buf[0]);
          psig[j] = sg.value(); pside[j] = (signed char)sg.side;
          break;
        }
        case 'Q': {   // block (t + Re z, Im z, t - Re z), one row per entry
          if (!numbers(rec.line, l.p + 2, l.e, 3L * n + 3, tok.data())) break;
          const Mp* t = buf.data();
          const Mp* z = buf.data() + n + 1;
          // t_k + sign Re z_k.  When the two cancel, the sum of the rounded numbers is not
          // within a few roundings of the true one (it can be all noise): the decimal
          // numbers are then added exactly.
          auto side = [&](int k, int sign) {
            const Mp& a = t[k];
            const Mp& b = z[2 * k];
            Mp v = sign > 0 ? a + b : a - b;
            if (!mpfr_zero_p(a.v) && !mpfr_zero_p(b.v) &&
                (mpfr_zero_p(v.v) || mpfr_get_exp(v.v) < std::max(mpfr_get_exp(a.v), mpfr_get_exp(b.v)) - 1))
              exact_sum(tok[k], tok[n + 1 + 2 * k], sign, v);
            return v;
          };
          for (int k = 0; k < n; ++k) {
            put(row0, k, side(k + 1, +1));
            put(row0 + 1, k, z[2 * (k + 1) + 1]);
            put(row0 + 2, k, side(k + 1, -1));
          }
          B[0 * r + 0] = Mp(1); B[1 * r + 1] = Mp(1); B[2 * r + 2] = Mp(1);
          summed(0, constant_sum(tok[0], t[0], tok[n + 1], z[0], +1));
          single(1, z[1]);
          summed(2, constant_sum(tok[0], t[0], tok[n + 1], z[0], -1));
          break;
        }
        case 'P': {   // one row per entry
          const int s = rec.sz;
          // (size one: an inequality, the signature of its row as for L; otherwise that of all its numbers)
          Signature sg(s == 1 ? 1ULL : (unsigned long long)'P' * 1000003ULL + (unsigned long long)s);
          for (int a = 0; a < pdim(s); ++a) {
            const Line& le = lines[rec.line + 1 + a];
            if (!numbers(rec.line + 1 + a, le.p, le.e, (long)n + 1, nullptr)) break;
            for (int k = 0; k < n; ++k) put(row0 + a, k, buf[k + 1]);
            B[a * r + a] = Mp(1);
            single(a, buf[0]);
            for (int k = s == 1 ? 1 : 0; k <= n; ++k) sg.add(buf[k]);
          }
          psig[j] = sg.value(); pside[j] = (signed char)sg.side;
          break;
        }
        case 'H': {   // [[A, -Bm], [Bm, A]] for M = A + i Bm; rows Re M_ij (i >= j), then Im M_ij (i > j)
          const int s = rec.sz;
          bool ok = true;
          Signature sg(s == 1 ? 1ULL : (unsigned long long)'H' * 1000003ULL + (unsigned long long)s);
          for (int i = 0; i < s && ok; ++i)
            for (int jj = 0; jj <= i && ok; ++jj) {
              const long ln = rec.line + 1 + pk(i, jj);
              const Line& le = lines[ln];
              if (!numbers(ln, le.p, le.e, 2L * n + 2, nullptr)) { ok = false; break; }
              if (s == 1) for (int k = 1; k <= n; ++k) sg.add(buf[2 * k]);   // (size one: the real row, as for L)
              else for (int k = 0; k < 2 * n + 2; ++k) sg.add(buf[k]);
              const int qa = pk(i, jj);
              for (int k = 0; k < n; ++k) put(row0 + qa, k, buf[2 * (k + 1)]);
              B[pk(i, jj) * r + qa] = Mp(1);
              B[pk(s + i, s + jj) * r + qa] = Mp(1);
              single(pk(i, jj), buf[0]);
              single(pk(s + i, s + jj), buf[0]);
              if (i == jj) {
                for (int k = 0; k <= n; ++k)
                  if (!mpfr_zero_p(buf[2 * k + 1].v)) { err(ln, "a diagonal entry of a Hermitian matrix must be real"); ok = false; break; }
              } else {
                const int qb = pdim(s) + i * (i - 1) / 2 + jj;
                for (int k = 0; k < n; ++k) put(row0 + qb, k, buf[2 * (k + 1) + 1]);
                B[pk(s + i, jj) * r + qb] = Mp(1);
                B[pk(s + jj, i) * r + qb] = Mp(-1);
                single(pk(s + i, jj), buf[1]);
                single(pk(s + jj, i), -buf[1]);
              }
            }
          psig[j] = sg.value(); pside[j] = (signed char)sg.side;
          break;
        }
        case 'C': {   // 1 + [[X, Y], [Y, -X]] for S = X + i Y symmetric; rows Re S_ij, Im S_ij (i >= j)
          const int s = rec.sz;
          bool ok = true;
          for (int i = 0; i < s && ok; ++i)
            for (int jj = 0; jj <= i && ok; ++jj) {
              const long ln = rec.line + 1 + pk(i, jj);
              const Line& le = lines[ln];
              if (!numbers(ln, le.p, le.e, 2L * n + 2, tok.data())) { ok = false; break; }
              const int qx = 2 * pk(i, jj), qy = qx + 1;
              for (int k = 0; k < n; ++k) { put(row0 + qx, k, buf[2 * (k + 1)]); put(row0 + qy, k, buf[2 * (k + 1) + 1]); }
              B[pk(i, jj) * r + qx] = Mp(1);
              B[pk(s + i, s + jj) * r + qx] = Mp(-1);
              if (i == jj) {   // 1 + Re c_0 and 1 - Re c_0
                summed(pk(i, i), constant_sum(token_one(), Mp(1), tok[0], buf[0], +1));
                summed(pk(s + i, s + i), constant_sum(token_one(), Mp(1), tok[0], buf[0], -1));
              } else {
                single(pk(i, jj), buf[0]);
                single(pk(s + i, s + jj), -buf[0]);
              }
              B[pk(s + i, jj) * r + qy] = Mp(1);
              single(pk(s + i, jj), buf[1]);
              if (i != jj) {
                B[pk(s + jj, i) * r + qy] = Mp(1);
                single(pk(s + jj, i), buf[1]);
              }
            }
          break;
        }
        default: break;
      }
    }
  }
  // ---- pairs of opposite records (see "two opposite records: an equality") ----
  // paired[j]: block j is one of the two records of a pair.  tied[j]: it is a multiple of the equality of a pair, its
  // constant included (2: the two records of the pair, and any record that repeats one of them), or in its row alone
  // (1: a weaker bound on the same a.y).  tie_pair[j]: the pair that it is tied to, by the block of its first record.
  std::vector<char> paired(nblk, 0), tied(nblk, 0);
  std::vector<long> tie_pair(nblk, -1);
  Opposites opposite;
  const double t_pairs = omp_get_wtime();
  if (bad < 0) {   // (every line of every block is well formed)
    std::vector<Half> halves;
    for (long j = 0; j < nblk; ++j) {
      const Rec& rec = F.recs[order[j]];
      if (pside[j]) halves.push_back(Half{j, rec.line, psig[j], pside[j], rec.sz > 1});
    }
    // the numbers of a record where they stand in the file: the constant and the row of an inequality (L; P 1; H 1,
    // whose one entry is real), every number of a matrix record
    auto tokens = [&](long j, std::vector<Line>& row, Line& constant) {
      const Rec& rec = F.recs[order[j]];
      if (rec.kind == 'L') {
        split(lines[rec.line].p + 2, lines[rec.line].e, row);
        constant = row[0];
        row.erase(row.begin());
      } else if (rec.sz == 1) {
        split(lines[rec.line + 1].p, lines[rec.line + 1].e, row);
        constant = row[0];
        if (rec.kind == 'P') row.erase(row.begin());
        else {   // Re c_0, Im c_0, Re p_1, Im p_1, ...
          for (int k = 0; k < n; ++k) row[k] = row[2 * (k + 1)];
          row.resize(n);
        }
      } else {
        std::vector<Line> part;
        row.clear();
        for (long a = 1; a <= entry_lines(rec); ++a) {
          split(lines[rec.line + a].p, lines[rec.line + a].e, part);
          row.insert(row.end(), part.begin(), part.end());
        }
      }
      return true;
    };
    if (halves.size() > 1) find_opposites(halves, tokens, opposite);
    for (const Opposites::Tie& t : opposite.tied) { tied[t.id] = t.how; tie_pair[t.id] = t.first; }
    for (const Opposites::Pair& pr : opposite.pairs) paired[pr.first] = paired[pr.second] = 1;
  }

  // the equalities: the E lines of the file and those of the pairs, in the order of the file; then the entries that must vanish
  std::vector<EqSource> src;
  for (long i : eqs) {
    EqSource e;
    e.at = e.line = F.recs[i].line;
    e.skip = 2;
    src.push_back(e);
  }
  long entries_seen = 0, entries_compared = 0;   // of the matrices of pairs: their entries, and the exact comparisons of two of them
  for (const Opposites::Pair& pr : opposite.pairs) {
    const Rec& rec = F.recs[order[pr.first]];
    EqSource e;
    e.at = rec.line;
    e.partner = F.recs[order[pr.second]].line;
    e.pair = pr.first;
    if (!pr.matrix) {
      // An inequality.  An L line has the layout of an E line and is read as one; the one entry line of a P 1 or H 1
      // record holds the same numbers without the letter (H 1: the real parts, the imaginary ones being zero).
      e.kind = 'O';
      e.line = rec.kind == 'L' ? rec.line : rec.line + 1;
      e.skip = rec.kind == 'L' ? 2 : 0;
      e.step = rec.kind == 'H' ? 2 : 1;
      src.push_back(e);
      continue;
    }
    // Two opposite matrices: one equality per entry of the first of them (P), or per real and per imaginary part of
    // an entry (H, whose diagonal is real).  Of the entries that are multiples of each other, constants included,
    // the first is an equality of the problem and the others say nothing more; an entry that reads 0 = 0 says
    // nothing.  Which do is decided on the numbers of the file, exactly (first_of_each_class): the elimination, which
    // may have to work in rounded numbers, is not asked whether 0.3 t and 0.7 t are the same equality.
    e.kind = 'M';
    e.step = rec.kind == 'H' ? 2 : 1;
    struct Entry { long line; int first; };
    std::vector<Entry> entries;
    for (int a = 0; a < pdim(rec.sz); ++a) entries.push_back(Entry{rec.line + 1 + a, 0});
    if (rec.kind == 'H')
      for (int i = 1; i < rec.sz; ++i)
        for (int jj = 0; jj < i; ++jj) entries.push_back(Entry{rec.line + 1 + pk(i, jj), 1});
    const int step = e.step;
    auto numbers = [&](long id, std::vector<Line>& row, Line& constant) {   // c, p_1, ..., p_n of entry `id`
      split(lines[entries[id].line].p, lines[entries[id].line].e, row);
      if (step == 2) {
        for (int k = 0; k <= n; ++k) row[k] = row[2 * k + entries[id].first];
        row.resize((size_t)n + 1);
      }
      constant = row[0];
      return true;
    };
    std::vector<Half> rows;
    for (size_t t = 0; t < entries.size(); ++t) rows.push_back(Half{(long)t, (long)t, 0, 1, true});
    std::vector<long> firsts;
    first_of_each_class(rows, numbers, firsts, entries_compared);
    entries_seen += (long)entries.size();
    for (long t : firsts) {
      e.line = entries[t].line;
      e.first = entries[t].first;
      src.push_back(e);
    }
  }
  if (getenv("SCONE_DEBUG")) {
    fprintf(stderr, "  [debug] search for pairs of opposite records: %.4f s; %ld records share a signature with one of the other side, %ld were compared "
            "exactly, %zu pairs\n", omp_get_wtime() - t_pairs, opposite.shared, opposite.compared, opposite.pairs.size());
    if (entries_seen)
      fprintf(stderr, "  [debug] entries of opposite matrices: %ld, of which %zu are equalities of their own (the others repeat one of these, or read "
              "0 = 0); %ld exact comparisons of two entries\n", entries_seen,
              (size_t)std::count_if(src.begin(), src.end(), [](const EqSource& s) { return s.kind == 'M'; }), entries_compared);
  }
  std::stable_sort(src.begin(), src.end(), [](const EqSource& a, const EqSource& b) { return a.at < b.at; });
  for (const auto& f : forced) {
    EqSource e;
    e.kind = 'F';
    e.at = P.orig[f.first] + 3;
    e.block = f.first;
    e.entry = f.second;
    src.push_back(e);
  }
  const int q = (int)src.size();
  std::vector<Mp> E((size_t)q * n), e0(q);
  std::vector<Mag> Er((size_t)q * n), e0r(q);   // the rounding of each number of an equality when it was read
  {
    // An equality whose numbers stand on one line of the file (an E record; a pair of inequalities; an entry of two
    // opposite matrices): read from that line, each number with the rounding of its own conversion.
    std::vector<Mp> row((size_t)2 * n + 2);
    std::vector<char> rounded((size_t)2 * n + 2);
    auto bound = [&](int k) { return rounded[k] ? mag_up(row[k]) * rounding_unit() : Mag(); };
    for (int i = 0; i < q; ++i) {
      const EqSource& s = src[i];
      if (s.line < 0) continue;   // (an entry that must vanish: from its block, below)
      const Line& l = lines[s.line];
      bool range = false;
      if (!parse_numbers(l.p + s.skip, l.e, (long)s.step * (n + 1), row.data(), rounded.data(), nullptr, &range)) {
        err(s.line, range ? OUT_OF_RANGE : MALFORMED, range ? BadNumbers() : BadNumbers{l.p + s.skip, l.e, (long)s.step * (n + 1)});
        continue;
      }
      e0[i] = row[s.first]; e0r[i] = bound(s.first);
      for (int k = 0; k < n; ++k) { E[(size_t)i * n + k] = row[s.first + s.step * (k + 1)]; Er[(size_t)i * n + k] = bound(s.first + s.step * (k + 1)); }
    }
  }
  if (bad >= 0) fail(path, bad, bad_numbers.p ? malformed_text(bad_numbers).c_str() : bad_msg);
  if (opposite.infeasible) {
    const long first = F.recs[order[opposite.bad_first]].line, second = F.recs[order[opposite.bad_second]].line;
    std::string msg = "this inequality and the one of line " + std::to_string(second + 1) + " cannot both hold: for every y the left-hand side of line " +
                      std::to_string(second + 1) + " is that of this line times a negative number, less a positive constant";
    if (!opposite.factor.empty()) msg += " (times -" + opposite.factor + ", less " + opposite.gap + ")";
    msg += ". With zero for that constant the two would state an equality; as it is, no y satisfies both: the problem is infeasible";
    stop(path, first, msg, 3);
  }
  if (!opposite.pairs.empty()) {   // one line of the report for the inequalities, one for the matrix records
    for (int matrix = 0; matrix < 2; ++matrix) {
      long count = 0;
      std::string where;
      for (const Opposites::Pair& pr : opposite.pairs) {
        if (pr.matrix != (matrix == 1)) continue;
        if (++count <= 6) where += (count > 1 ? ", " : "") + std::to_string(pr.first_place + 1) + " and " + std::to_string(pr.second_place + 1);
      }
      if (!count) continue;
      if (count > 6) where += ", and " + std::to_string(count - 6) + " more";
      P.notes.push_back(std::to_string(count) + (count == 1 ? " pair of opposite " : " pairs of opposite ") + (matrix ? "matrix records" : "inequalities") +
                        (count == 1 ? " is read as " : " are read as ") + (count == 1 && !matrix ? "an equality, " : "equalities, ") +
                        (matrix ? "M >= 0 and -M >= 0 as M = 0 entry by entry" : "c + a.y >= 0 and -(c + a.y) >= 0 as c + a.y = 0") + ": lines " + where);
    }
  }
  const long prec = (long)Mp::prec;
  char note[640];
  for (int i = 0; i < q; ++i) {   // an entry that must vanish (kind F): entry a of block j, from the rows and the constant as they were read
    if (src[i].block < 0) continue;
    const long j = src[i].block;
    const int a = src[i].entry, r = P.r[j];
    const Mag slack = rounding_unit() * (double)(FILE_ROUNDINGS + r);
    e0[i] = P.c[P.offS[j] + a];
    e0r[i] = cerr[P.offS[j] + a];
    for (int k = 0; k < n; ++k) {
      Mp& v = E[(size_t)i * n + k];
      Mag size;
      for (int qq = 0; qq < r; ++qq) {
        const Mp& bb = P.B[P.offB[j] + (long)a * r + qq];
        if (mpfr_zero_p(bb.v)) continue;
        const Mp t = bb * P.Q[(size_t)k * m + P.offR[j] + qq];
        v += t;
        size = size + mag_up(t);
      }
      Er[(size_t)i * n + k] = size * slack;
    }
  }
  {
    std::vector<long> at;   // the records that hold an equality in disguise, for the report
    for (const EqSource& e : src)
      if (e.kind == 'F') at.push_back(e.at);
    std::sort(at.begin(), at.end());
    at.erase(std::unique(at.begin(), at.end()), at.end());
    for (long ln : at) {
      snprintf(note, sizeof note, "line %ld: a diagonal entry of the matrix of this record is zero for every y, so the record holds only "
               "where the rest of that row vanishes: those entries are imposed as equalities", ln + 1);
      P.notes.push_back(note);
    }
  }

  // ---- equalities: eliminate as many variables as there are independent equalities ----
  P.n_full = 0;
  int rank = 0;
  std::vector<Mag> pivmag;             // m x rank: |entry| of each row in the columns of the eliminated variables
  std::vector<char> by_eq(nblk, 0);    // the block holds an eliminated variable
  // A number of the block was set to zero because it is not above the bound on its error, without
  // the fractions to say that it is zero (see "numbers with a bound on their error").
  std::vector<char> rough(nblk, 0);
  ExactForm form;                      // the solved form in fractions, if the equalities were solved that way
  // For the certificate (HiProblem::err_row): of every entry of a row that the substitution of the equalities hands on,
  // the bound on what it can differ by from what the file gives, as an exponent (m x nf, column by column; empty if
  // there are no equalities: every entry is then a number of the file).
  std::vector<int32_t> eb;
  bool by_fractions = true;
  std::string why_rounded;             // if they were not: why, for the messages
  std::vector<char> eq_fate;           // per equality: what the elimination made of it (see "equalities")
  // per block that is the first record of a pair: every equality that the pair states was used, or follows from the others exactly
  std::vector<char> pair_settled(nblk, 1);
  if (q > 0) {
    // The natural size of each variable, for the choice of the pivots: the inverse of the norm
    // of its column over the inequality rows, a change of the variable by which moves those
    // rows by about one.  Each row counts in units of the largest constant of its record: in
    // 1e21 - y3 >= 0 the variable has the size 1e21, whatever its coefficient is, and an
    // equality that defines y3 = 1e20 - y1 - y2 is to be solved for y3, not for a variable of
    // size one that it would send 1e20 away from the origin.  (A record without constants has
    // no unit of its own; its rows count as they are written.)  A variable that is in no
    // inequality can be of any size: it gets one far above all the others, and is eliminated
    // first.
    // The two records of a pair are an equality, not inequality rows: they do not count here, as they would not if
    // the file had the E record in their place.
    std::vector<Mag> unit(m);
    std::vector<char> not_a_row(m, 0);
    for (long j = 0; j < nblk; ++j) {
      Mag top;
      for (int a = 0; a < pdim(P.d[j]); ++a) {
        const Mag c = mag_up(P.c[P.offS[j] + a]);
        if (top < c) top = c;
      }
      for (long i = P.offR[j]; i < P.offR[j] + P.r[j]; ++i) { unit[i] = top; not_a_row[i] = paired[j]; }
    }
    std::vector<Mag> size(n);
    std::vector<char> loose(n, 0);
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n; ++k) {
      const Mp* col = P.Q.data() + (size_t)k * m;
      Mag sq;
      for (long i = 0; i < m; ++i)
        if (!not_a_row[i] && !mpfr_zero_p(col[i].v)) {
          Mag a = mag_up(col[i]);
          if (unit[i].m != 0) a = mag_div(a, unit[i]);
          sq = sq + a * a;
        }
      if (sq.m != 0) size[k] = mag_make(1.0 / std::sqrt(sq.e % 2 ? 2.0 * sq.m : sq.m), -((sq.e - (sq.e % 2 ? 1 : 0)) / 2));
    }
    {
      Mag top = mag_2exp(0);
      for (int k = 0; k < n; ++k)
        if (top < size[k]) top = size[k];
      for (int k = 0; k < n; ++k)
        if (size[k].m == 0) { size[k] = mag_shift(top, 4 * prec); loose[k] = 1; }
    }
    // In fractions, if every number of the equalities is within their reach and the work within its allowance ...
    {
      std::vector<Rat> XE((size_t)q * n), xe0(q);
      std::vector<Line> tok;
      Rat t;
      long far = -1;   // the line of a number beyond the reach of the fractions
      for (int i = 0; i < q && far < 0; ++i) {   // the numbers of one line of the file
        const EqSource& s = src[i];
        if (s.line < 0) continue;
        const Line& l = lines[s.line];
        split(l.p + s.skip, l.e, tok);
        bool ok = rat_of(tok[s.first], xe0[i]);
        for (int k = 0; k < n && ok; ++k) ok = rat_of(tok[s.first + s.step * (k + 1)], XE[(size_t)i * n + k]);
        if (!ok) far = s.line;
      }
      for (int i = 0; i < q && far < 0; ++i) {   // an entry that must vanish: entry a of block j
        if (src[i].block < 0) continue;
        const long j = src[i].block;
        const int a = src[i].entry, r = P.r[j];
        ExactBlock xb;
        if (!exact_block(F, F.recs[order[j]], n, true, xb)) { far = src[i].at; break; }
        xe0[i] = xb.c[a];
        for (int qq = 0; qq < r; ++qq) {
          const long bb = mpfr_get_si(P.B[P.offB[j] + (long)a * r + qq].v, MPFR_RNDN);
          for (int k = 0; k < n && bb != 0; ++k) add_times(XE[(size_t)i * n + k], bb, xb.rows[(size_t)qq * n + k], t);
        }
      }
      const double allowance = exact_allowance();
      if (far >= 0)
        why_rounded = "a number of line " + std::to_string(far + 1) + " has a decimal exponent beyond " + std::to_string(EXACT_REACH) +
                      " in size, where the reader does not compute in fractions";
      else if (!solve_equalities_exact(path, XE, xe0, src, n, size, allowance, P, form, &eq_fate)) {
        snprintf(note, sizeof note, "the %d equalities of this file are too many, or their numbers too long, to be solved in fractions within the "
                 "allowance of %.3g units of work (the environment variable SCONE_EXACT_WORK sets another)", q, allowance);
        why_rounded = note;
      }
      by_fractions = why_rounded.empty();
    }
    // ... otherwise in rounded numbers with their bounds, and the report says so
    if (!by_fractions) {
      solve_equalities(path, E, Er, e0, e0r, src, n, size, loose, "(The equalities are eliminated in rounded numbers: " + why_rounded + ".)", P, &eq_fate);
      P.notes.push_back("the equalities are eliminated in rounded numbers, each with a bound on its error, not in fractions: " + why_rounded);
    }
    // Has every equality that a pair states been used, or does it follow from the others exactly?  Only then do the
    // two records of the pair, and the records that repeat them, vanish where the equalities that were eliminated
    // hold, and only then are they taken for zero below.  (As things are both routines stop the run when an equality
    // of a pair is neither; this is the condition all the same, written where it is relied upon.)
    for (int i = 0; i < q; ++i)
      if (src[i].pair >= 0 && !eq_fate[i]) pair_settled[src[i].pair] = 0;
    rank = (int)P.epiv.size();
    const int nf = (int)P.efree.size();
    pivmag.assign((size_t)m * rank, Mag());
#pragma omp parallel for schedule(static)
    for (int p = 0; p < rank; ++p) {
      const Mp* col = P.Q.data() + (size_t)P.epiv[p] * m;
      for (long i = 0; i < m; ++i) pivmag[(size_t)i * rank + p] = mag_up(col[i]);
    }
    for (long j = 0; j < nblk; ++j)
      for (long i = P.offR[j] * rank; i < (P.offR[j] + P.r[j]) * rank && !by_eq[j]; ++i) by_eq[j] = pivmag[i].m != 0;
    // The substitution, in rounded numbers.  Each new number is compared with the bound on its
    // error (P.eHw, P.eh0w, see HiProblem).  One that stands derived_bits above it is kept.  Any
    // other is in doubt: it may be the rounding noise of a row that the equalities reduce to
    // nothing, and left in place that noise is later rescaled to unit size and becomes a
    // constraint of its own.  With the solved form in fractions such a number is computed again
    // exactly, below; without it, it is set to zero if it is not above its bound, and the block is
    // marked `rough`.
    // First the shift of every row from the constant parts of the eliminated variables...
    std::vector<Mp> sh(m);
    std::vector<Mag> she(m);
#pragma omp parallel for schedule(static)
    for (long i0 = 0; i0 < m; i0 += 256) {
      const long len = std::min<long>(256, m - i0);
      for (int p = 0; p < rank; ++p)
        if (!mpfr_zero_p(P.eh0[p].v)) axpy_k(P.eh0[p], &P.Q[(size_t)P.epiv[p] * m + i0], &sh[i0], len);
      for (long i = i0; i < i0 + len; ++i)
        for (int p = 0; p < rank; ++p) she[i] = she[i] + pivmag[(size_t)i * rank + p] * P.eh0w[p];
    }
    // ... then the new columns.  known[i]: the bits that are left of the best known entry of
    // row i, among the entries that the substitution changed (LONG_MAX: it left one as it was).
    struct Doubt { long row; int f; Mag bound; };
    std::vector<Doubt> doubts;           // with the fractions: the entries that are in doubt
    std::vector<char> rough_row(m, 0);   // without: the rows with an entry that was set to zero on its bound
    std::vector<long> known(m, LONG_MIN);
    const Mag w = rounding_unit() * (1.05 * (rank + 1 + FILE_ROUNDINGS));
    // The bound of every entry is kept (eb): of one that the substitution left as it was, the roundings of a number
    // of the file; of one that it changed, the bound of that computation, g + w |entry|, however far the entry stands
    // above it.  68 bits above is enough for the entry to be kept as computed, and it is not enough for the
    // certificate to take it for the number of the file: an example is a coefficient 1 + 5e-23 that is what two terms
    // of 1e209 leave.
    eb.assign((size_t)m * nf, HiProblem::ERR_EXACT);
    const Mag file_unit = rounding_unit() * (double)FILE_ROUNDINGS;
#pragma omp parallel
    {
      std::vector<Mag> g(m);
      std::vector<long> kn(m, LONG_MIN);
      std::vector<char> rr(by_fractions ? 0 : m, 0);
      std::vector<Doubt> mine;
#pragma omp for schedule(dynamic, 1)
      for (int f = 0; f < nf; ++f) {
        Mp* cf = P.Q.data() + (size_t)P.efree[f] * m;
        for (long i = 0; i < m; ++i) {
          const Mag* pm = pivmag.data() + (size_t)i * rank;
          Mag acc;
          for (int p = 0; p < rank; ++p)
            if (pm[p].m != 0) acc = acc + pm[p] * P.eHw[(size_t)p * nf + f];
          g[i] = acc;
        }
        for (int p = 0; p < rank; ++p) {
          const Mp& h = P.eH[(size_t)p * nf + f];
          if (!mpfr_zero_p(h.v)) axpy_k(h, P.Q.data() + (size_t)P.epiv[p] * m, cf, m);
        }
        int32_t* ebf = eb.data() + (size_t)f * m;
        for (long i = 0; i < m; ++i) {
          if (g[i].m == 0) {   // the substitution left it as it was
            if (!mpfr_zero_p(cf[i].v)) { kn[i] = LONG_MAX; ebf[i] = err_exp(mag_top(cf[i]) * file_unit); }
            continue;
          }
          const Mag bound = g[i] + w * mag_up(cf[i]);
          ebf[i] = err_exp(bound);
          if (stands_above(cf[i], bound, derived_bits())) kn[i] = std::max(kn[i], bits_known(cf[i], bound));
          else if (by_fractions) mine.push_back(Doubt{i, f, bound});
          else if (is_zero(cf[i], bound)) {   // (taken for zero: what the file gives is within the bound of what was computed)
            ebf[i] = err_exp(bound + mag_up(cf[i]));
            mpfr_set_zero(cf[i].v, 1);
            rr[i] = 1;
          }
          else kn[i] = std::max(kn[i], bits_known(cf[i], bound));
        }
      }
#pragma omp critical(cone_read_known)
      {
        for (long i = 0; i < m; ++i) known[i] = std::max(known[i], kn[i]);
        for (size_t i = 0; i < rr.size(); ++i) rough_row[i] = rough_row[i] || rr[i];
        doubts.insert(doubts.end(), mine.begin(), mine.end());
      }
    }
    for (long j = 0; j < nblk; ++j)
      for (long i = P.offR[j]; i < P.offR[j] + P.r[j]; ++i) rough[j] = rough[j] || rough_row[i];
    if (!doubts.empty()) {
      // The entries in doubt, from the decimal numbers of their record and the solved form: zero, or
      // the exact number rounded once, and then its bound says how much of it the rounded rows show.
      std::sort(doubts.begin(), doubts.end(), [](const Doubt& a, const Doubt& b) { return a.row != b.row ? a.row < b.row : a.f < b.f; });
      std::vector<std::pair<long, size_t>> first;   // per block that has some: the block, and its first doubt
      for (size_t i = 0; i < doubts.size(); ++i) {
        const long j = (long)(std::upper_bound(P.offR.begin(), P.offR.end(), doubts[i].row) - P.offR.begin()) - 1;
        if (first.empty() || first.back().first != j) first.push_back({j, i});
      }
#pragma omp parallel for schedule(dynamic, 1)
      for (long b = 0; b < (long)first.size(); ++b) {
        const long j = first[b].first;
        const size_t end = b + 1 < (long)first.size() ? first[b + 1].second : doubts.size();
        ExactBlock xb;
        const bool have = exact_block(F, F.recs[order[j]], n, true, xb);
        if (!have) rough[j] = 1;   // (a number beyond the reach of the fractions: this block goes by the bounds)
        Rat x, t;
        for (size_t i = first[b].second; i < end; ++i) {
          const Doubt& dt = doubts[i];
          Mp& v = P.Q[(size_t)P.efree[dt.f] * m + dt.row];
          int32_t& ebv = eb[(size_t)dt.f * m + dt.row];
          if (have) {
            const Rat* a = &xb.rows[(size_t)(dt.row - P.offR[j]) * n];
            x = a[P.efree[dt.f]];
            for (int p = 0; p < rank; ++p)
              if (!zero(a[P.epiv[p]]) && !zero(form.H[(size_t)p * nf + dt.f])) add_mul(x, a[P.epiv[p]], form.H[(size_t)p * nf + dt.f], t);
            const int rounded = round_to(v, x);   // (the number of the file, rounded once)
            ebv = rounded ? err_exp(mag_up(v) * rounding_unit()) : HiProblem::ERR_EXACT;
          } else if (is_zero(v, dt.bound)) {
            ebv = err_exp(dt.bound + mag_up(v));
            mpfr_set_zero(v.v, 1);
          }
          if (!mpfr_zero_p(v.v)) known[dt.row] = std::max(known[dt.row], bits_known(v, dt.bound));
        }
      }
    }
    // A record that is a multiple of the equality of a pair: its rows vanish where the equalities hold.  That is what
    // the file says, exactly (find_opposites), whatever the rounding of the substitution has left of them.  It rests on
    // the equalities of the pair having been eliminated, each of them: used, or a consequence of the others exactly
    // (pair_settled).  A record of a pair of which that is not known goes the way of any other record, guards included.
    for (long j = 0; j < nblk; ++j) {
      if (!tied[j] || !pair_settled[tie_pair[j]]) continue;
      for (long i = P.offR[j]; i < P.offR[j] + P.r[j]; ++i) {
        for (int f = 0; f < nf; ++f) {
          mpfr_set_zero(P.Q[(size_t)P.efree[f] * m + i].v, 1);
          eb[(size_t)f * m + i] = HiProblem::ERR_EXACT;   // (zero by what the file says)
        }
        known[i] = LONG_MIN;
      }
      rough[j] = 0;
    }
    // A row of which something is left, but too little: its coefficients cancel almost completely.
    long thin = -1;
    long thin_bits = 0;
    for (long j = 0; j < nblk; ++j)
      for (long i = P.offR[j]; i < P.offR[j] + P.r[j]; ++i)
        if (known[i] != LONG_MIN && known[i] < derived_bits() && (thin < 0 || P.orig[j] + 3 < thin)) { thin = P.orig[j] + 3; thin_bits = known[i]; }
    if (thin >= 0) {
      snprintf(note, sizeof note, "once the equalities are substituted, the coefficients of this record cancel to within %ld bits of their "
               "rounding at --prec %ld: too little is left of them (%ld bits are needed). Raise --prec, to %ld or more.", std::max(thin_bits, 0L),
               prec, derived_bits(), enough_prec(thin_bits, 68));
      stop(path, thin, note, 1);
    }
    // the block constants, in the same way
#pragma omp parallel for schedule(dynamic, 16)
    for (long j = 0; j < nblk; ++j) {
      if (!by_eq[j]) continue;
      const int p = pdim(P.d[j]), r = P.r[j];
      const Mag ku = rounding_unit() * (2.1 * (r + 1));
      std::vector<int> doubt;   // the constants in doubt
      for (int a = 0; a < p; ++a) {
        Mp& c = P.c[P.offS[j] + a];
        Mag& ce = cerr[P.offS[j] + a];
        bool moved = false;
        for (int qq = 0; qq < r; ++qq) {
          const Mp& bb = P.B[P.offB[j] + (long)a * r + qq];
          const long row = P.offR[j] + qq;
          if (mpfr_zero_p(bb.v) || exact_zero(sh[row], she[row])) continue;
          c += bb * sh[row];
          ce = ce + mag_up(bb) * (she[row] + ku * mag_up(sh[row]));
          moved = true;
        }
        if (!moved) continue;
        ce = ce + rounding_unit() * (1.05 * (r + 1)) * mag_up(c);
        if (!stands_above(c, ce, derived_bits())) doubt.push_back(a);
      }
      if (doubt.empty()) continue;
      ExactBlock xb;
      if (by_fractions && !rough[j] && exact_block(F, F.recs[order[j]], n, true, xb)) {
        // c + sum_q B[a][q] (the row q at the constant parts of the eliminated variables), exactly.  The bound
        // stays as it is: it measures what the rounded numbers show of the constant.
        std::vector<Rat> shift(r);
        Rat x, t;
        for (int qq = 0; qq < r; ++qq)
          for (int pp = 0; pp < rank; ++pp)
            if (!zero(xb.rows[(size_t)qq * n + P.epiv[pp]])) add_mul(shift[qq], xb.rows[(size_t)qq * n + P.epiv[pp]], form.h0[pp], t);
        for (int a : doubt) {
          x = xb.c[a];
          for (int qq = 0; qq < r; ++qq) add_times(x, mpfr_get_si(P.B[P.offB[j] + (long)a * r + qq].v, MPFR_RNDN), shift[qq], t);
          round_to(P.c[P.offS[j] + a], x);
        }
      } else {
        for (int a : doubt) {
          Mp& c = P.c[P.offS[j] + a];
          Mag& ce = cerr[P.offS[j] + a];
          if (is_zero(c, ce)) { ce = ce + mag_up(c); mpfr_set_zero(c.v, 1); rough[j] = 1; }
        }
      }
    }
    // (the two records of a pair, and a record that repeats one of them: their constants vanish there as well)
    for (long j = 0; j < nblk; ++j) {
      if (tied[j] != 2 || !pair_settled[tie_pair[j]]) continue;
      for (int a = 0; a < pdim(P.d[j]); ++a) {
        mpfr_set_zero(P.c[P.offS[j] + a].v, 1);
        cerr[P.offS[j] + a] = Mag();
      }
      rough[j] = 0;
    }
    std::vector<Mp> Qn((size_t)m * nf);
#pragma omp parallel for schedule(static)
    for (int f = 0; f < nf; ++f) {
      Mp* from = P.Q.data() + (size_t)P.efree[f] * m;
      Mp* dst = Qn.data() + (size_t)f * m;
      for (long i = 0; i < m; ++i) dst[i] = std::move(from[i]);
    }
    P.Q.swap(Qn);
    P.n_full = n;          // from here on reduce_objective() and expand() are active
    P.n = nf;
    {
      const std::string at = path + ", line 3";
      if (by_fractions) {
        std::vector<Rat> bx(n + 1);
        std::vector<Line> tok;
        split(lines[2].p + 10, lines[2].e, tok);
        bool ok = true;
        for (int k = 0; k <= n && ok; ++k) ok = rat_of(tok[k], bx[k]);
        reduce_objective(P, P.b, P.obj_const, P.b_err, P.obj_const_err, ok ? &form : nullptr, ok ? &bx : nullptr, &at);
      } else reduce_objective(P, P.b, P.obj_const, P.b_err, P.obj_const_err, nullptr, nullptr, &at);
    }
    if (keep && by_fractions) { keep->have = true; keep->X = form; }
    P.n_eq = q;
    if (verbose) fprintf(stderr, "  %d equalities: %d variables eliminated, %ld equalities not used\n", q, rank, P.n_eq_dependent);
  }
  P.nz = (P.n_full ? P.n_full : P.n) + 1;   // an objective is n numbers in the variables of the file, plus a constant
  P.inorm = P.nz - 1;

  // ---- blocks that are singular for every y, or do not depend on y (see above) ----
  std::vector<Fate> fate(nblk);
  {
    const Rows V{P, cerr, pivmag, rank};
    const Exact X{F, order, n, rough, by_fractions, form, why_rounded};
#pragma omp parallel for schedule(dynamic, 64)
    for (long j = 0; j < nblk; ++j) examine(V, X, j, by_eq[j] != 0, fate[j]);
    if (getenv("SCONE_CHECK_FRACTIONS")) {
      long seen = 0;
      const long off = fractions_off(V, X, by_eq, &seen);
      fprintf(stderr, "  [check] the fractions of %ld of %ld blocks against the rounded numbers: %ld numbers differ by more than their bound\n", seen, nblk, off);
      if (off) exit(1);
    }
  }
  F.close_();
  {
    long worst = -1;   // the first line that stops the run
    for (long j = 0; j < nblk; ++j)
      if (fate[j].status && (worst < 0 || P.orig[j] < P.orig[worst])) worst = j;
    if (worst >= 0) {
      // (when the equalities fix every variable, "does not depend on y" is said in other words)
      if (P.n == 0 && fate[worst].status == 3)
        stop(path, P.orig[worst] + 3, "the equalities fix every variable, and at that point this constraint does not hold: the problem is infeasible", 3);
      stop(path, P.orig[worst] + 3, fate[worst].msg, fate[worst].status);
    }
  }
  {   // equalities in disguise: the file is to be read again with them
    const size_t before = forced.size();
    for (long j = 0; j < nblk; ++j)
      for (int a : fate[j].must_vanish) forced.push_back({j, a});
    if (forced.size() > before) {
      std::sort(forced.begin(), forced.end());
      forced.erase(std::unique(forced.begin(), forced.end()), forced.end());
      // (an entry that was imposed vanishes for every y at the next reading: each one removes a row of a block, or stops)
      if (forced.size() == before) {
        fprintf(stderr, "%s: internal error: an entry that was imposed as an equality is still not zero\n", path.c_str());
        exit(1);
      }
      return true;
    }
  }
  long kept = 0, n_dropped = 0, n_thinned = 0;
  {
    std::vector<long> dropped, thinned;   // lines, for the notes
    for (long j = 0; j < nblk; ++j) {
      const Fate& f = fate[j];
      if (f.what == 2) { ++n_dropped; if (!paired[j]) dropped.push_back(P.orig[j] + 4); }   // (the note of a pair has named its two records)
      else { ++kept; if (f.what == 1) thinned.push_back(P.orig[j] + 4); }
      if (f.on_boundary) {
        OnBoundary h;
        h.line = P.orig[j] + 3;
        h.by_equalities = by_eq[j] != 0;
        h.keep = f.keep;
        h.null = f.null;
        P.boundary.push_back(std::move(h));
      }
    }
    std::sort(P.boundary.begin(), P.boundary.end(), [](const OnBoundary& a, const OnBoundary& b) { return a.line < b.line; });
    n_thinned = (long)thinned.size();
    auto listed = [&](std::vector<long>& v) {   // "line 5" or "lines 5, 9, 12, ..."
      std::sort(v.begin(), v.end());
      std::string out = v.size() == 1 ? "line " : "lines ";
      for (size_t i = 0; i < v.size() && i < 8; ++i) out += (i ? ", " : "") + std::to_string(v[i]);
      return v.size() > 8 ? out + ", ..." : out;
    };
    if (const long nd = (long)dropped.size()) {
      snprintf(note, sizeof note, "%ld record%s not depend on y%s: %s and %s dropped (%s)", nd, nd == 1 ? " does" : "s do",
               P.n_full ? " once the equalities are imposed" : "", nd == 1 ? "it holds" : "they hold", nd == 1 ? "is" : "are",
               listed(dropped).c_str());
      P.notes.push_back(note);
    }
    if (n_thinned) {
      snprintf(note, sizeof note, "%ld record%s on some direction for every y%s: the direction is removed (%s)", n_thinned,
               n_thinned == 1 ? " vanishes" : "s vanish", P.n_full ? " that satisfies the equalities" : "", listed(thinned).c_str());
      P.notes.push_back(note);
    }
  }
  if (n_dropped || n_thinned) {
    // the blocks that are kept, on the indices and with the rows that are kept
    std::vector<int> nd, nr;
    std::vector<long> noffR, noffS, noffB, norig, from;   // from: the old place of each new row
    std::vector<double> ndiam2;
    std::vector<Mp> nB, nc, neta;
    std::vector<Mag> ncerr;
    long nm = 0, nptot = 0, nb = 0, nmb = 0;
    for (long j = 0; j < nblk; ++j) {
      const Fate& f = fate[j];
      if (f.what == 2) continue;
      const int r = P.r[j];
      const Mp* B = &P.B[P.offB[j]];
      const Mp* c = &P.c[P.offS[j]];
      std::vector<int> keep = f.keep, rows = f.rows;
      if (f.what == 0) {
        rows.resize(r);
        for (int t = 0; t < r; ++t) rows[t] = t;
      }
      const int d2 = (int)keep.size(), r2 = (int)rows.size();
      nd.push_back(d2); nr.push_back(r2);
      noffR.push_back(nm); noffS.push_back(nptot); noffB.push_back((long)nB.size());
      norig.push_back(P.orig[j]);
      ndiam2.push_back(diam2[j]);
      neta.push_back(eta[j]);
      for (int a = 0; a < d2; ++a)
        for (int k = 0; k <= a; ++k) {
          const int e = pk(keep[a], keep[k]);
          nc.push_back(c[e]);
          ncerr.push_back(cerr[P.offS[j] + e]);
          for (int t = 0; t < r2; ++t) nB.push_back(B[(size_t)e * r + rows[t]]);
        }
      for (int t = 0; t < r2; ++t) from.push_back(P.offR[j] + rows[t]);
      nm += r2; nptot += pdim(d2);
      if (bounded[j]) { ++nb; nmb = nm; }
    }
    std::vector<Mp> Qn((size_t)nm * P.n);
#pragma omp parallel for schedule(static)
    for (int f = 0; f < P.n; ++f)
      for (long i = 0; i < nm; ++i) Qn[(size_t)f * nm + i] = std::move(P.Q[(size_t)f * m + from[i]]);
    P.Q.swap(Qn);
    if (!eb.empty()) {   // (the bounds of the rows that are kept, in their new places)
      std::vector<int32_t> ebn((size_t)nm * P.n);
#pragma omp parallel for schedule(static)
      for (int f = 0; f < P.n; ++f)
        for (long i = 0; i < nm; ++i) ebn[(size_t)f * nm + i] = eb[(size_t)f * m + from[i]];
      eb.swap(ebn);
    }
    cerr.swap(ncerr);
    P.B.swap(nB); P.c.swap(nc);
    P.d.swap(nd); P.r.swap(nr); P.offR.swap(noffR); P.offS.swap(noffS); P.offB.swap(noffB); P.orig.swap(norig);
    diam2.swap(ndiam2);
    eta.swap(neta);
    P.nblk = kept; P.m = nm; P.ptot = nptot;
    nbound = nb; mbound = nmb;
  }
  if (P.nblk == 0 && P.n > 0) {
    fprintf(stderr, "%s: no inequality constraint depends on y%s: nothing bounds the objective\n", path.c_str(),
            P.n_full ? " once the equalities are imposed" : "");
    exit(1);
  }

  // rows that define the metric come first: those of the norm-bounded blocks, or all rows
  P.nblk_metric = metric_all ? P.nblk : nbound;
  P.m_metric = metric_all ? P.m : mbound;
  // The metric of the norm-bounded blocks.  It is there to bound the feasible set: in the new
  // variables two feasible points are at most native_diam apart, which turns the residual of
  // the multiplier equation into a rigorous term of the gap.  A disc enters it by s.y / eta,
  // the amplitude in units of its own radius, as U does by construction (eta = 1) and as the
  // reader of matrix files does (constant trace in the metric frame).  With the rows as
  // written, s.y, the bound would be 2 eta per disc: one loose disc, or one disc written in
  // large units, made the diameter useless, however tight the others.  The block itself keeps
  // its rows: P.Ginv maps the metric rows back to them (pmp::precondition).
  // (With the metric of all rows nothing is divided: there the units of the file are the metric.)
  P.native_diam = 0;
  // What the certificate is told of the numbers that are handed on (HiProblem::err_row, c_err): the bounds of the
  // substitution of the equalities where there was one, and otherwise the roundings of a number of the file.
  const double t_err0 = omp_get_wtime();
  P.err_ent.clear();
  P.err_row.assign((size_t)P.m * P.n, HiProblem::ERR_EXACT);
  if (eb.size() == P.err_row.size() && !eb.empty()) P.err_row.swap(eb);
  else {
    const Mag file_unit = rounding_unit() * (double)FILE_ROUNDINGS;
    const size_t tot = P.err_row.size();
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < tot; ++i)
      if (!mpfr_zero_p(P.Q[i].v)) P.err_row[i] = err_exp(mag_top(P.Q[i]) * file_unit);
  }
  P.c_err = cerr;
  P.c_err.resize((size_t)P.ptot);
  if (getenv("SCONE_DEBUG")) fprintf(stderr, "  [debug] reader: the bounds of the rows for the certificate: %.3f s\n", omp_get_wtime() - t_err0);
  if (!metric_all) {
    double d2 = 0;
    for (long j = 0; j < nbound; ++j) d2 += diam2[j];
    P.native_diam = std::sqrt(d2);
#pragma omp parallel for schedule(static)
    for (int k = 0; k < P.n; ++k)
      for (long j = 0; j < nbound; ++j) {
        if (mpfr_cmp_ui(eta[j].v, 1) == 0) continue;
        Mp* row = &P.Q[(size_t)k * P.m + P.offR[j]];
        int32_t* erow = &P.err_row[(size_t)k * P.m + P.offR[j]];
        // (the metric row is the row over the radius as it is held, and G gives the row back as that radius times it:
        // against the row of the file that product is off by the bound of the row and one rounding)
        const Mag inv = inverse_bound(eta[j], Mag());
        for (int q = 0; q < P.r[j]; ++q) {
          const Mag before = err_mag(erow[q]) + mag_up(row[q]) * rounding_unit();
          row[q] /= eta[j];
          erow[q] = err_exp(before * inv);
        }
      }
  }
  P.offG.resize(P.nblk_metric);
  P.Ginv.clear();
  for (long j = 0; j < P.nblk_metric; ++j) {
    P.offG[j] = (long)P.Ginv.size();
    const int r = P.r[j];
    for (int a = 0; a < r; ++a)
      for (int b2 = 0; b2 < r; ++b2) P.Ginv.push_back(a != b2 ? Mp(0) : metric_all ? Mp(1) : eta[j]);
  }
  if (verbose) {
    fprintf(stderr, "  read %ld blocks:", nblk);
    const char* names[] = {"U unitarity", "D discs", "L linear", "Q cones", "P symmetric", "H Hermitian", "C coupled"};
    const char keys[] = "UDLQPHC";
    for (int t = 0; t < 7; ++t)
      if (cnt[(int)keys[t]]) fprintf(stderr, " %ld %s;", cnt[(int)keys[t]], names[t] + 2);
    fprintf(stderr, " %ld rows, %d variables\n", P.m, P.n);
  }
  return false;
}

// keep (if asked for): the solved form of the equalities in fractions, for the objectives of --objectives
inline void read(const std::string& path, HiProblem& P, bool metric_all, bool verbose, KeptForm* keep = nullptr) {
  std::vector<std::pair<long, int>> forced;
  while (read_once(path, P, metric_all, verbose, forced, keep)) P = HiProblem();
}

// ---- independent check of a solution ------------------------------------------------
// The file is read again and every constraint is evaluated from its own numbers at
// the current precision, with y in the variables of the file.  Nothing the solver
// derived (elimination, change of variables, scaling) is used.
//
// Every value carries a bound on its error (Ball): the rounding of the arithmetic, and
// the rounding of each number of the file when it was read.  A verdict is a statement
// about the file as it is written, and it is given only when the bound allows it:
//     satisfied   the constraint certainly holds (equality with zero included)
//     violated    it certainly does not
//     undecided   the slack is smaller than what this precision resolves.  A higher
//                 --prec decides, unless the slack is zero whatever the precision.
// D, Q and C are evaluated with their constants grouped as the reader groups them
// (eta -+ Re s_0 and so on, see the top of this file), and those sums come from the
// routine the reader takes them from (constant_sum): exact, rounded once.  Formed the
// other way round, "1 + tiny" rounds to 1, the slack of an amplitude near threshold is
// lost, and the check fails, or passes, on rounding alone.  Matrix blocks are decided on
// their own scale by sm::psd_sign.  An equality holds when its residual is below
// 2^-(prec/2) of the size of its terms: y is a rounded number and cannot do better than
// that.
//
// A record that says nothing about y (every coefficient of a variable is zero) is a
// statement about decimal numbers alone.  If the bounds leave it undecided, it is decided
// in fractions (exact_psd), as the reader decides it: it holds, with equality or by
// however little, or it fails by however little.
//
// Records on the boundary for every y.  A record whose matrix vanishes on some direction
// for every y that satisfies the equalities (an inequality that repeats an equality, a
// disc that the equalities pin to its edge) is an equality in disguise: at a rounded y
// its value there is rounding, of either sign, and the test above can only call it
// undecided or violated.  The reader, which removed those directions, hands over what
// it found (OnBoundary), and this is verified at y instead of being taken on trust:
//   - on each direction that was removed, the matrix of the record at y must vanish to
//     the tolerance of the equalities, 2^-(prec/2) of the size of the terms;
//   - on the indices that were kept, it must be positive semidefinite, with no tolerance.
// Together the two say that the record holds as well as an equality can.  They decide
// only a record that the plain test does not find satisfied, and they overrule
// "violated" only when the directions come from the equalities: a record that is on the
// boundary through its own numbers alone (a singular block of decimal fractions) is
// evaluated from the file, and a violation there is one of the file.  (The reader hands
// over a direction only when the fractions show it, or the rounded numbers show it with
// bounds that are zero: the tolerance above is for the rounding of y, not of the file.)
//
// The report names the records that hold in this way (Verdict::on_boundary), for whoever
// checks the written y independently: tools/check_cone.py takes the list after
// --boundary.  The y that is written is a decimal rounding of the y that is tested here,
// so the list also holds every record that the plain test DOES find satisfied only
// because its terms cancel exactly at this y: y1 - y2 >= 0 next to the equality
// y1 = y2 is an exact zero when the two components are the same binary number, and
// rounding of either sign once they are read back as decimals.  A direction on which the
// matrix has no terms at all (a block padded with zeros, a closed channel) vanishes at
// every y, rounded or not, and is not listed; nor is a record that says nothing about y,
// which is decided on the file alone.
//
// A file that cannot be read is reported as the reader reports it: the same message, the
// same line, the same exit status, whichever of the two meets the file first (with
// --eval-y it is this routine).
struct Verdict {
  long n_disc = 0, n_lin = 0, n_soc = 0, n_mat = 0, n_eq = 0;   // U and D; L; Q; P, H, C; E
  long n_violated = 0, n_undecided = 0, n_saturated = 0, n_eq_violated = 0;
  std::vector<long> violated, undecided;   // the lines of these records, in increasing order
  std::vector<long> on_boundary;           // the lines of the records on the boundary that a check of the written y must be told of (see above)
  // Smallest slack relative to the size of its constraint, and the line where it is:
  //   U  (2 Im f - |f|^2) / |Im f|      D  1 - |S|^2 / eta^2      L  value / size of its terms
  //   Q  (t - |z|) / (|t| + |z|)        P, H, C  smallest pivot / largest diagonal entry
  // Near threshold it is far below the range of a double (1e-340 is common): worst_rel is
  // then 0, and worst_text has the number with its true exponent, for the report.
  double worst_rel = 1e300;
  std::string worst_text = "none";
  long worst_line = -1;
  // Largest residual of an equality relative to its terms.  Above --prec 2046 the tolerance
  // 2^-(prec/2) is below the range of a double, and so is the residual of an equality that
  // misses it: worst_eq is then 0, and worst_eq_text has the number, for the report.
  double worst_eq = 0;
  std::string worst_eq_text = "0.0e+00";
  // The objective of the file at y, and a bound on what the rounding of this evaluation can have changed in it: n
  // products and n sums at the bits of --prec, on terms that can cancel.
  Mp objective, objective_err;
};

// A list of records for the report: the numbers of their first lines, counted from 1, in the
// form that tools/check_cone.py takes after --boundary.  Numbers are separated by commas, and
// a run of consecutive lines is written first-last.  The list is given whole, however long it
// is: a checker that is not told of one of these records calls it undecided.
// lines: indices of lines, increasing.
inline std::string lines_text(const std::vector<long>& lines) {
  std::string out;
  for (size_t i = 0; i < lines.size();) {
    size_t j = i;
    while (j + 1 < lines.size() && lines[j + 1] == lines[j] + 1) ++j;
    if (i) out += ",";
    out += std::to_string(lines[i] + 1);
    if (j > i) out += "-" + std::to_string(lines[j] + 1);
    i = j + 1;
  }
  return out;
}

// Does the record say nothing about y: is every coefficient of a variable zero in the
// file?  (The record was read before, so its lines are well formed.)
inline bool without_y(const File& F, const Rec& rec, int n) {
  std::vector<Line> tok;
  // the numbers of the line from number `from` on, without number `skip` and the one after it, are zeros
  auto zeros = [&](const Line& l, size_t from, size_t skip) {
    split(l.p, l.e, tok);
    for (size_t k = from; k < tok.size(); ++k) {
      bool nonzero;
      if (k == skip || k == skip + 1) continue;
      decimal_p(tok[k].p, tok[k].e, &nonzero);
      if (nonzero) return false;
    }
    return true;
  };
  const Line& l = F.lines[rec.line];
  const Line body{l.p + 2, l.e};
  const size_t never = ~(size_t)0 - 1;
  switch (rec.kind) {
    case 'U': return zeros(body, 0, never);
    case 'D': return zeros(body, 3, never);                // after eta, Re s_0, Im s_0
    case 'L': case 'E': return zeros(body, 1, never);
    case 'Q': return zeros(body, 1, (size_t)n + 1);        // t_1 ... t_n, and what follows Re z_0, Im z_0
    default:
      for (long a = 1; a <= entry_lines(rec); ++a)
        if (!zeros(F.lines[rec.line + a], rec.kind == 'P' ? 1 : 2, never)) return false;
      return true;
  }
}

// y_rounded (for a y that was read from a text file): the components that were rounded
// on conversion; their rounding then enters the bounds like that of the file's numbers.
// boundary: what the reader found of the records on the boundary for every y, by line.
inline Verdict verify(const std::string& path, const std::vector<Mp>& y_given, const std::vector<char>* y_rounded = nullptr,
                      const std::vector<OnBoundary>* boundary = nullptr) {
  Verdict V;
  File F;
  scan(path, F);
  const int n = F.n;
  const std::vector<Line>& lines = F.lines;
  std::vector<Mp> obj(n + 1);
  {
    bool range = false;
    if (!parse_numbers(lines[2].p + 10, lines[2].e, n + 1, obj.data(), nullptr, nullptr, &range))
      fail(path, 2, range ? OUT_OF_RANGE : ("the objective needs n + 1 numbers: " + malformed_text(BadNumbers{lines[2].p + 10, lines[2].e, (long)n + 1})).c_str());
  }
  // A y of another length cannot be evaluated.  The records are read all the same, at a y of
  // zeros: an error of the file comes before this one, as it would for the reader.
  const bool fits = (int)y_given.size() == n;
  const std::vector<Mp> zeros(fits ? 0 : n);
  const std::vector<Mp>& y = fits ? y_given : zeros;
  if (!fits) y_rounded = nullptr;
  V.objective = obj[n];
  {
    Mp terms = abs(obj[n]), t;
    for (int k = 0; k < n; ++k) {
      t = obj[k] * y[k];
      V.objective += t;
      mpfr_abs(t.v, t.v, MPFR_RNDU);
      mpfr_add(terms.v, terms.v, t.v, MPFR_RNDU);
    }
    // (each number of the objective and of y rounded once, each product once, and n sums: n + 6 roundings of the terms)
    mpfr_mul_ui(V.objective_err.v, terms.v, (unsigned long)n + 6, MPFR_RNDU);
    mpfr_mul_2si(V.objective_err.v, V.objective_err.v, 1 - (long)Mp::prec, MPFR_RNDU);
  }
  const long nrec = (long)F.recs.size();
  // The error that is reported is the one on the smallest line, once every record was read: the
  // same at every run, whatever the order in which the threads meet the bad lines (see read_once).
  long bad_line = F.bad_line;
  const char* bad_msg = F.bad_msg;
  BadNumbers bad_numbers;   // (as in read_once)
  auto err = [&](long line, const char* msg, const BadNumbers& numbers = BadNumbers()) {
#pragma omp critical(cone_read_error)
    { if (bad_line < 0 || line < bad_line) { bad_line = line; bad_msg = msg; bad_numbers = numbers; } }
  };
  Mp eq_tol, worst_all, worst_eq_all;
  mpfr_set_ui_2exp(eq_tol.v, 1, -(long)(Mp::prec / 2), MPFR_RNDN);
  const Mp saturated(1e-6);
#pragma omp parallel
  {
    const size_t width = (size_t)3 * n + 3;   // the longest line (Q) has this many numbers
    std::vector<Mp> buf(width), coef;
    std::vector<char> was_rounded(width);     // number k of the line was rounded when it was read
    std::vector<Line> token(width);           // where number k stands in the file
    std::vector<Ball> mat;
    Mp t, mag, worst, weq_mp;
    const Ball zero;
    static const char digits01[] = "01";
    const Line delta[2] = {{digits01, digits01 + 1}, {digits01 + 1, digits01 + 2}};   // the tokens "0" and "1"
    std::vector<long> bad, unsure, edge;   // lines of the violated, of the undecided and of the on-the-boundary records
    long nd = 0, nl = 0, nq = 0, nm = 0, ne = 0, ns = 0, nev = 0, wl = -1;
    double weq = 0;
    // For a record that the reader found on the boundary: its matrix as the reader builds
    // it (packed), and the size of the terms of each entry.
    std::vector<Ball> blk;
    std::vector<Mp> blkmag;
    auto found_by_reader = [&](long line) -> const OnBoundary* {
      if (!boundary) return nullptr;
      const auto it = std::lower_bound(boundary->begin(), boundary->end(), line, [](const OnBoundary& b, long ln) { return b.line < ln; });
      return it != boundary->end() && it->line == line ? &*it : nullptr;
    };
    // The two tests of the header comment, for a d x d matrix M with terms of size mg.
    // *cancels: on a direction that was removed the matrix has terms at this y (they cancel
    // there); without any, it vanishes there whatever y is.
    auto holds_on_boundary = [&](const OnBoundary& b, int d, const Ball* M, const Mp* mg, bool* cancels) {
      *cancels = false;
      const int nk = (int)b.keep.size();
      std::vector<char> kept(d, 0);
      for (int i : b.keep) {
        if (i < 0 || i >= d) return false;
        kept[i] = 1;
      }
      if (b.null.size() != (size_t)(d - nk) * nk) return false;
      auto at = [](int i, int k) { return i >= k ? pk(i, k) : pk(k, i); };
      Mp top, room;
      size_t row = 0;
      for (int j = 0; j < d; ++j) {
        if (kept[j]) continue;
        const Mp* coef = b.null.data() + row * nk;
        ++row;
        for (int a = 0; a < d; ++a) {   // component a of M (e_j - sum_i coef_i e_i)
          Ball w = M[at(a, j)];
          Mp size = mg[at(a, j)];
          for (int i = 0; i < nk; ++i) {
            if (mpfr_zero_p(coef[i].v)) continue;
            w = w - Ball(coef[i]) * M[at(a, b.keep[i])];
            size += abs(coef[i]) * mg[at(a, b.keep[i])];
          }
          mpfr_abs(top.v, w.v.v, MPFR_RNDU);
          mpfr_add(top.v, top.v, w.e.v, MPFR_RNDU);
          mpfr_mul(room.v, eq_tol.v, size.v, MPFR_RNDD);
          if (!(top <= room)) return false;
          if (!mpfr_zero_p(size.v)) *cancels = true;
        }
      }
      if (nk == 0) return true;
      std::vector<Ball> sub(pdim(nk));
      for (int a = 0; a < nk; ++a)
        for (int k = 0; k <= a; ++k) sub[pk(a, k)] = M[pk(b.keep[a], b.keep[k])];
      Mp piv;
      return sm::psd_sign(nk, sub.data(), &piv) == 1;
    };
    // `count` numbers of a line of the file; false, with the error noted, if the line does not hold them
    auto parse = [&](long line, const Line& ln, long count) {
      bool range = false;
      if (parse_numbers(ln.p, ln.e, count, buf.data(), was_rounded.data(), token.data(), &range)) return true;
      err(line, range ? OUT_OF_RANGE : MALFORMED, range ? BadNumbers() : BadNumbers{ln.p, ln.e, count});
      return false;
    };
    // number k of the line, with the error of its conversion
    auto num = [&](long k) { Ball b(buf[k]); ball_rounded(b, was_rounded[k]); return b; };
    // token a (the number av) + sign * number k of the line, as the reader has it
    auto sum = [&](const Line& a, const Mp& av, long k, int sign) { return constant_sum(a, av, token[k], buf[k], sign); };
    // c0 + p.y for real coefficients stored with a stride (px: which of them were rounded
    // when read), with the bound on its error; mag receives the size of its terms.
    auto affine = [&](const Ball& c0, const Mp* p, const char* px, int stride, int rounded) {
      Ball out;
      out.v = c0.v;
      mpfr_abs(mag.v, c0.v.v, MPFR_RNDU);
      for (int k = 0; k < n; ++k) {
        rounded |= mpfr_mul(t.v, p[(size_t)k * stride].v, y[k].v, MPFR_RNDN);
        rounded |= mpfr_add(out.v.v, out.v.v, t.v, MPFR_RNDN);
        if (!mpfr_zero_p(t.v) && ((px && px[(size_t)k * stride]) || (y_rounded && (*y_rounded)[k]))) rounded = 1;
        mpfr_abs(t.v, t.v, MPFR_RNDU);
        mpfr_add(mag.v, mag.v, t.v, MPFR_RNDU);
      }
      // A term is rounded at most once in its coefficient, once in its component of y, once
      // as a product and n times in the running sum: the result is off by less than
      // (n + 4) 2^-prec times the terms.
      if (rounded) {
        mpfr_mul_ui(out.e.v, mag.v, (unsigned long)n + 4, MPFR_RNDU);
        mpfr_mul_2si(out.e.v, out.e.v, -(long)mpfr_get_prec(out.v.v), MPFR_RNDU);
      }
      mpfr_add(out.e.v, out.e.v, c0.e.v, MPFR_RNDU);
      return out;
    };
#pragma omp for schedule(dynamic, 16) nowait
    for (long ir = 0; ir < nrec; ++ir) {
      const Rec& rec = F.recs[ir];
      const Line& l = lines[rec.line];
      Mp rel;          // the relative slack; ratios are formed in MPFR, where no size is out of range
      int state = 1;   // +1 satisfied, -1 violated, 0 undecided
      const OnBoundary* const edge_of = rec.kind == 'E' ? nullptr : found_by_reader(rec.line);
      switch (rec.kind) {
        case 'U': {
          if (!parse(rec.line, Line{l.p + 2, l.e}, 2L * n)) continue;
          const Ball fr = affine(zero, &buf[0], &was_rounded[0], 2, 0);
          const Mp mr = mag;
          const Ball fi = affine(zero, &buf[1], &was_rounded[1], 2, 0);
          const Ball q = fi + fi - (fr * fr + fi * fi);   // 2 Im f - |f|^2 = 1 - |1 + i f|^2
          state = sign_nonneg(q);
          if (!mpfr_zero_p(fi.v.v)) rel = q.v / abs(fi.v);
          if (edge_of) { blk = {Ball(Mp(2)) - fi, fr, fi}; blkmag = {Mp(2) + mag, mr, mag}; }   // the block (2 - u, w, u)
          ++nd;
          break;
        }
        case 'D': {
          if (!parse(rec.line, Line{l.p + 2, l.e}, 2L * n + 3)) continue;
          if (!(buf[0] > Mp(0))) { err(rec.line, "the radius of a disc must be positive"); continue; }
          const Ball re = affine(zero, &buf[3], &was_rounded[3], 2, 0);     // Re s.y
          const Mp mre = mag;
          const Ball im = affine(num(2), &buf[4], &was_rounded[4], 2, 0);   // Im s_0 + Im s.y
          const Ball ka = sum(token[0], buf[0], 1, +1), kc = sum(token[0], buf[0], 1, -1);
          const Ball a = ka + re;                                           // (eta + Re s_0) + Re s.y
          const Ball c = kc - re;                                           // (eta - Re s_0) - Re s.y
          const Ball q = a * c - im * im;                                   // eta^2 - |S|^2; a + c = 2 eta > 0, so its sign decides
          state = sign_nonneg(q);
          rel = q.v / (buf[0] * buf[0]);
          if (edge_of) { blk = {a, im, c}; blkmag = {abs(ka.v) + mre, mag, abs(kc.v) + mre}; }
          ++nd;
          break;
        }
        case 'L': case 'E': {
          if (!parse(rec.line, Line{l.p + 2, l.e}, (long)n + 1)) continue;
          const Ball v = affine(num(0), &buf[1], &was_rounded[1], 1, 0);
          if (!mpfr_zero_p(mag.v)) rel = v.v / mag;
          if (edge_of) { blk = {v}; blkmag = {mag}; }
          if (rec.kind == 'L') { state = sign_nonneg(v); ++nl; break; }
          // An equality is judged in MPFR as well: as doubles, the terms of a row written in
          // small units are all zero and the row would always pass.  (The rounding error of the
          // residual, at most (n + 4) 2^-prec of the terms, is far inside the tolerance.)
          ++ne;
          if (abs(v.v) > eq_tol * mag) ++nev;
          weq = std::max(weq, std::fabs(to_double(rel)));
          if (abs(rel) > weq_mp) weq_mp = abs(rel);
          continue;
        }
        case 'Q': {
          if (!parse(rec.line, Line{l.p + 2, l.e}, 3L * n + 3)) continue;
          // number k is t_k (k <= n); numbers n + 1 + 2 k and n + 2 + 2 k are Re z_k and Im z_k.
          // a = t + Re z and c = t - Re z, from the exact sums and differences of the coefficients
          coef.resize((size_t)2 * n);
          Ball a, c;
          Mp ma, mc;   // the size of the terms of a and of c
          bool exact = true;
          int rounded = 0;
          for (int k = 1; k <= n && exact; ++k)
            for (int sign = 1; sign >= -1 && exact; sign -= 2) {
              int inexact = 0;
              exact = exact_sum(token[k], token[n + 1 + 2 * k], sign, coef[(sign > 0 ? 0 : n) + k - 1], &inexact);
              rounded |= inexact;
            }
          if (exact) {
            a = affine(sum(token[0], buf[0], n + 1, +1), coef.data(), nullptr, 1, rounded);
            ma = mag;
            c = affine(sum(token[0], buf[0], n + 1, -1), coef.data() + n, nullptr, 1, rounded);
            mc = mag;
          } else {   // two coefficients too far apart for the exact sums: t and Re z apart, each with its error
            const Ball tv = affine(num(0), &buf[1], &was_rounded[1], 1, 0);
            ma = mag;
            const Ball zr = affine(num(n + 1), &buf[n + 3], &was_rounded[n + 3], 2, 0);
            ma += mag;
            mc = ma;
            a = tv + zr;
            c = tv - zr;
          }
          const Ball im = affine(num(n + 2), &buf[n + 4], &was_rounded[n + 4], 2, 0);
          if (edge_of) { blk = {a, im, c}; blkmag = {ma, mag, mc}; }
          const Ball q = a * c - im * im, tt = a + c;   // t^2 - |z|^2 and 2 t
          // t >= |z|  <=>  t >= 0 and t^2 >= |z|^2.  (The difference t - |z| of the two rounded
          // numbers is exactly zero when the slack is below their rounding, and zero would pass.)
          state = (certainly_neg(q) || certainly_neg(tt)) ? -1 : (certainly_nonneg(q) && certainly_nonneg(tt)) ? 1 : 0;
          // reported: (t - |z|) / (|t| + |z|), which is (t^2 - |z|^2) / (t + |z|)^2 for t >= 0 and -1 for t < 0
          if (tt.v < Mp(0)) rel = Mp(-1);
          else {
            const Mp rz = (a.v - c.v) / Mp(2);
            const Mp den = tt.v / Mp(2) + sqrt(rz * rz + im.v * im.v);
            if (!mpfr_zero_p(den.v)) rel = q.v / (den * den);
          }
          ++nq;
          break;
        }
        default: {   // P, H, C: the real symmetric matrix the reader builds, entry by entry
          const int s = rec.sz, d = block_d(rec);
          mat.assign(pdim(d), Ball());
          blkmag.assign(pdim(d), Mp());
          bool ok = true;
          for (int i = 0; i < s && ok; ++i)
            for (int jj = 0; jj <= i && ok; ++jj) {
              const long ln = rec.line + 1 + pk(i, jj);
              const Line& le = lines[ln];
              if (rec.kind == 'P') {
                if (!parse(ln, le, (long)n + 1)) { ok = false; break; }
                mat[pk(i, jj)] = affine(num(0), &buf[1], &was_rounded[1], 1, 0);
                blkmag[pk(i, jj)] = mag;
                continue;
              }
              if (!parse(ln, le, 2L * n + 2)) { ok = false; break; }
              const Ball im = affine(num(1), &buf[3], &was_rounded[3], 2, 0);
              const Mp mim = mag;
              if (rec.kind == 'H') {   // [[A, -Bm], [Bm, A]] for M = A + i Bm
                const Ball re = affine(num(0), &buf[2], &was_rounded[2], 2, 0);
                mat[pk(i, jj)] = re;
                mat[pk(s + i, s + jj)] = re;
                blkmag[pk(i, jj)] = blkmag[pk(s + i, s + jj)] = mag;
                if (i != jj) {
                  mat[pk(s + i, jj)] = im;
                  mat[pk(s + jj, i)] = -im;
                  blkmag[pk(s + i, jj)] = blkmag[pk(s + jj, i)] = mim;
                } else
                  for (int k = 0; k <= n && ok; ++k)
                    if (!mpfr_zero_p(buf[2 * k + 1].v)) { err(ln, "a diagonal entry of a Hermitian matrix must be real"); ok = false; }
              } else {                 // 1 + [[X, Y], [Y, -X]] for S = X + i Y, with delta_ij -+ Re c_0 first
                const Ball re = affine(zero, &buf[2], &was_rounded[2], 2, 0);
                const Mp dl(i == jj ? 1 : 0);
                const Ball kp = sum(delta[i == jj], dl, 0, +1), km = sum(delta[i == jj], dl, 0, -1);
                mat[pk(i, jj)] = kp + re;
                mat[pk(s + i, s + jj)] = km - re;
                mat[pk(s + i, jj)] = im;
                blkmag[pk(i, jj)] = abs(kp.v) + mag;
                blkmag[pk(s + i, s + jj)] = abs(km.v) + mag;
                blkmag[pk(s + i, jj)] = mim;
                if (i != jj) { mat[pk(s + jj, i)] = im; blkmag[pk(s + jj, i)] = mim; }
              }
            }
          if (!ok) continue;
          if (edge_of) blk = mat;   // (the test below destroys its matrix)
          Mp dmax(0), piv;
          for (int i = 0; i < d; ++i) { const Mp a = abs(mat[pk(i, i)].v); if (a > dmax) dmax = a; }
          state = sm::psd_sign(d, mat.data(), &piv);
          if (!mpfr_zero_p(dmax.v)) rel = piv / dmax;
          ++nm;
          break;
        }
      }
      if (state == 0 && without_y(F, rec, n)) {
        // a statement about the numbers of the file alone: in fractions (see the header comment)
        ExactBlock xb;
        if (exact_block(F, rec, n, false, xb)) {
          state = exact_psd(block_d(rec), xb.c.data()) >= 0 ? 1 : -1;
          if (state > 0 && rel < Mp(0)) rel = Mp(0);   // (the rounded slack of a record that holds may have come out below zero)
        }
      }
      // A record that the reader found on the boundary.  The rule decides it when the plain test
      // leaves it open, or calls it violated and the directions come from the equalities.  One that
      // the plain test finds satisfied is only looked at for the list of the report (header comment).
      if (edge_of && (state == 0 || (state < 0 && edge_of->by_equalities) || (state > 0 && !without_y(F, rec, n)))) {
        bool cancels = false;
        if (holds_on_boundary(*edge_of, block_d(rec), blk.data(), blkmag.data(), &cancels) && (state != 1 || cancels)) {
          if (state != 1) { state = 1; rel = Mp(0); }
          edge.push_back(rec.line);
        }
      }
      if (state < 0 && !(rel < Mp(0))) rel = Mp(-1);   // violated, with nothing to compare the violation with
      if (state < 0) bad.push_back(rec.line);
      else if (state == 0) unsure.push_back(rec.line);
      if (rec.kind != 'L' && abs(rel) < saturated) ++ns;
      // (ties go to the smaller line, here and below: the report must not depend on the threads)
      if (wl < 0 || rel < worst || (rel == worst && rec.line < wl)) { worst = rel; wl = rec.line; }
    }
#pragma omp critical
    {
      V.n_disc += nd; V.n_lin += nl; V.n_soc += nq; V.n_mat += nm; V.n_eq += ne;
      V.n_saturated += ns; V.n_eq_violated += nev;
      V.violated.insert(V.violated.end(), bad.begin(), bad.end());
      V.undecided.insert(V.undecided.end(), unsure.begin(), unsure.end());
      V.on_boundary.insert(V.on_boundary.end(), edge.begin(), edge.end());
      if (wl >= 0 && (V.worst_line < 0 || worst < worst_all || (worst == worst_all && wl < V.worst_line))) { worst_all = worst; V.worst_line = wl; }
      if (weq > V.worst_eq) V.worst_eq = weq;
      if (weq_mp > worst_eq_all) worst_eq_all = weq_mp;
    }
  }
  if (bad_line >= 0) fail(path, bad_line, bad_numbers.p ? malformed_text(bad_numbers).c_str() : bad_msg);
  if (!fits) { fprintf(stderr, "%s: the solution has %zu entries, the file %d variables\n", path.c_str(), y_given.size(), n); exit(1); }
  if (V.worst_line >= 0) { V.worst_rel = to_double(worst_all); V.worst_text = mp_str(worst_all, 3); }
  if (!mpfr_zero_p(worst_eq_all.v)) V.worst_eq_text = mp_str(worst_eq_all, 2);
  std::sort(V.violated.begin(), V.violated.end());
  std::sort(V.undecided.begin(), V.undecided.end());
  std::sort(V.on_boundary.begin(), V.on_boundary.end());
  V.n_violated = (long)V.violated.size();
  V.n_undecided = (long)V.undecided.size();
  F.close_();
  return V;
}

}  // namespace cone

// ---- matrix files: two opposite 1 x 1 blocks ---------------------------------------------
// A matrix file (--pmp) states an equality v.z = 0 in the only way SDPB has: two 1 x 1 blocks
// with opposite entries, v.z >= 0 and -v.z >= 0.  A physicist who tries the solver on an SDPB
// input meets that first; the feasible set has no interior, and the run ended "NOT converged".
// The reader of matrix files therefore does what the native reader does with two opposite
// inequalities ("two opposite records: an equality"), with the same code where the code can
// be the same:
//   - the search: cone::find_opposites on the 1 x 1 blocks, with their signatures taken when
//     the blocks are first read (pmp::reduce_block) and the exact comparisons on the decimal
//     strings of the file.  With a normalisation that is a unit vector, as every file of this
//     project has, the number of the variable it fixes is the constant of the inequality and
//     the other numbers are its row: an equality, a contradiction (exit status 3) or a strip
//     are told apart as in a native file.
//   - the equalities: solved in fractions by cone::solve_equalities_exact, with the rule for
//     the pivots that the native reader has.
//   - the substitution: the file is read a second time, and in every block the equalities are
//     substituted in the entries as functions of the variables, before the block is reduced
//     (PairEqualities::substitute).  A number that the substitution leaves in doubt is formed
//     again from the decimal strings, in fractions: an entry that the equalities reduce to
//     nothing is zero, not rounding noise.  A block of which nothing depends on the variables
//     any more is decided on its fractions.
//   - y is written, and checked, in the variables of the file (cone::expand in the driver),
//     and the final check judges the 1 x 1 blocks that vanish where the equalities hold as an
//     equality: zero to 2^-(prec/2) of their terms (pmp::verify).
// What is not done for matrix files.  Pairs are read as equalities only when the
// normalisation is a unit vector; with another one they are recognised when every number of
// one block is minus a positive multiple of the same number of the other, and the report says
// which blocks they are and that they are left as they stand.  The same holds when a number of
// a pair is beyond the reach of the fractions, or the equalities are too many for the
// allowance of exact work (SCONE_EXACT_WORK): there is no elimination in rounded numbers
// here.  Opposite blocks of size 2 or more are not looked for.  And a block that the
// equalities leave singular on a direction, without making it constant, is left to the
// iteration, as every such block of a matrix file is.
namespace pmp {

struct PairEqualities : BlockHook {
  int nf = 0, rank = 0;
  std::vector<int> epiv, efree;       // among the free variables of the file (those but the one that the normalisation fixes)
  cone::ExactForm X;                  // y[epiv[q]] = h0[q] + sum_f H[q*nf + f] y[efree[f]], in fractions ...
  std::vector<Mp> eh0, eH;            // ... and rounded once, with the weights of HiProblem
  std::vector<Mag> eh0w, eHw;
  std::vector<long> halves;           // the blocks that are one of the two of a pair, increasing
  int columns() const override { return nf; }
  void substitute(long number, const RawBlock& rb, int nz, int inorm, std::vector<Mp>& c, std::vector<Mp>& A, int& n, RedBlock& out,
                  std::vector<Mag>& cerr, std::vector<Mag>& Aerr) const override {
    if (std::binary_search(halves.begin(), halves.end(), number)) { out.settled = 3; return; }
    const int d = rb.d, p = pdim(d);
    // number k of entry a, among the free variables of the file (k = -1: its constant), as a fraction
    auto fraction = [&](int a, int k, cone::Rat& x) {
      const Span& sp = rb.ent[(size_t)a * nz + (k < 0 ? inorm : (k < inorm ? k : k + 1))];
      const cone::Line t{sp.p, sp.p + sp.len};
      bool nonzero;
      return cone::decimal_p(t.p, t.e, &nonzero) && cone::rat_of(t, x);
    };
    const char* no_fraction = "the equalities that pairs of opposite blocks of this file state reach this block, and one of its numbers cannot be "
                              "computed with in fractions: it is not written as a plain decimal number, or its decimal exponent is beyond 20000 "
                              "in size. Write the equalities of this problem as E records of the native format (README, \"Input format\")";
    std::vector<Mp> An((size_t)p * nf), cn(p);
    std::vector<Mag> Aen((size_t)p * nf), cen(p);   // the bounds of the new numbers against the file (HiProblem::err_ent)
    const Mag unit = cone::rounding_unit();
    std::vector<cone::Rat> xc(p);      // the constants in fractions, where they were formed
    std::vector<char> have(p, 0);
    const Mag w = cone::rounding_unit() * (1.05 * (rank + 1 + cone::FILE_ROUNDINGS));
    bool reached = false, depends = false;
    long thin = LONG_MAX;              // the fewest bits that are left of an entry that the substitution has changed
    cone::Rat x, coef, t;
    std::vector<Mag> pm(rank);
    for (int a = 0; a < p; ++a) {
      const Mp* row = &A[(size_t)a * n];
      bool in = false;
      for (int q = 0; q < rank; ++q) {
        pm[q] = mag_up(row[epiv[q]]);
        in = in || pm[q].m != 0;
      }
      if (!in) {   // none of the eliminated variables is in this entry
        cn[a] = c[a];
        cen[a] = cerr[a];
        for (int f = 0; f < nf; ++f) {
          An[(size_t)a * nf + f] = row[efree[f]];
          Aen[(size_t)a * nf + f] = Aerr[(size_t)a * n + efree[f]];
          depends = depends || !mpfr_zero_p(row[efree[f]].v);
        }
        continue;
      }
      reached = true;
      // the constant, in fractions, rounded once
      if (!fraction(a, -1, x)) { out.refused = no_fraction; return; }
      for (int q = 0; q < rank; ++q) {
        if (pm[q].m == 0) continue;
        if (!fraction(a, epiv[q], coef)) { out.refused = no_fraction; return; }
        cone::add_mul(x, coef, X.h0[q], t);
      }
      cen[a] = cone::round_to(cn[a], x) ? mag_up(cn[a]) * unit : Mag();
      xc[a] = x;
      have[a] = 1;
      // the coefficients: rounded, and in fractions where the rounded number is in doubt (see cone::read_once)
      long known = LONG_MIN;
      for (int f = 0; f < nf; ++f) {
        Mp& v = An[(size_t)a * nf + f];
        v = row[efree[f]];
        Mag g;
        for (int q = 0; q < rank; ++q) {
          if (pm[q].m == 0) continue;
          v += row[epiv[q]] * eH[(size_t)q * nf + f];
          g = g + pm[q] * eHw[(size_t)q * nf + f];
        }
        if (g.m == 0) {   // the substitution left it as it was
          Aen[(size_t)a * nf + f] = Aerr[(size_t)a * n + efree[f]];
          if (!mpfr_zero_p(v.v)) known = LONG_MAX;
          continue;
        }
        const Mag bound = g + w * mag_up(v);
        Aen[(size_t)a * nf + f] = bound;
        if (!cone::stands_above(v, bound, cone::derived_bits())) {
          if (!fraction(a, efree[f], x)) { out.refused = no_fraction; return; }
          for (int q = 0; q < rank; ++q) {
            if (pm[q].m == 0 || cone::zero(X.H[(size_t)q * nf + f])) continue;
            if (!fraction(a, epiv[q], coef)) { out.refused = no_fraction; return; }
            cone::add_mul(x, coef, X.H[(size_t)q * nf + f], t);
          }
          Aen[(size_t)a * nf + f] = cone::round_to(v, x) ? mag_up(v) * unit : Mag();   // (the number of the file, rounded once)
        }
        if (!mpfr_zero_p(v.v)) known = std::max(known, cone::bits_known(v, bound));
      }
      if (known != LONG_MIN) {
        depends = true;
        thin = std::min(thin, known);
      }
    }
    if (thin < cone::derived_bits()) {
      // (the solve and the final check work with rounded numbers: of a coefficient that cancels this far they would show too little)
      char buf[400];
      snprintf(buf, sizeof buf, "once the equalities that pairs of opposite blocks state are substituted, the coefficients of an entry of this block "
               "cancel to within %ld bits of their rounding at --prec %ld: too little is left of them (%ld bits are needed). Raise --prec, to %ld or more.",
               std::max(thin, 0L), (long)Mp::prec, cone::derived_bits(), cone::enough_prec(thin, 68));
      out.refused = buf;
      return;
    }
    if (reached && !depends) {
      // Nothing of the block depends on the variables any more: it holds or it does not, by what the file says.
      for (int a = 0; a < p; ++a)
        if (!have[a] && !fraction(a, -1, xc[a])) { out.refused = no_fraction; return; }
      const int sign = cone::exact_psd(d, xc.data());
      out.settled = sign < 0 ? -1 : (sign == 0 && d == 1 ? 2 : 1);
      return;
    }
    A.swap(An);
    c.swap(cn);
    Aerr.swap(Aen);
    cerr.swap(cen);
    n = nf;
  }
};

// The reader of matrix files, as the driver calls it: one pass (read_blocks), the search for pairs of opposite 1 x 1
// blocks, and a second pass with their equalities substituted, if there are any.  See the comment above.
// keep (if asked for): the solved form of the equalities of such pairs in fractions, for the objectives of --objectives
// may_bound: false if no block may be taken for bounding (pmp::reduce_block), in either pass: the file is then read as a
// matrix file without bounding blocks is.  (Only the second attempt of the driver reads that way: src/main.cpp.)
inline void read(const std::string& path, HiProblem& P, long tolbits, bool verbose, std::vector<Mp>* nrm_out = nullptr, bool again = false,
                 cone::KeptForm* keep = nullptr, bool may_bound = true) {
  if (keep) *keep = cone::KeptForm();
  std::vector<Single> singles;
  std::vector<Mp> nrm;
  read_blocks(path, P, tolbits, verbose, &nrm, again, nullptr, &singles, may_bound);
  if (nrm_out) *nrm_out = nrm;
  if (singles.size() < 2) return;
  const int nz = P.nz, inorm = P.inorm, n_full = P.n;
  const bool unit = P.unit_norm;
  std::vector<cone::Half> halves;
  for (const Single& s : singles) halves.push_back(cone::Half{(long)halves.size(), s.number, s.sig, s.side, false});
  // the file once more, for the decimal strings of the blocks that the search compares exactly
  const int fd = open(path.c_str(), O_RDONLY);
  struct stat st;
  if (fd < 0 || fstat(fd, &st) != 0) { perror(path.c_str()); exit(1); }
  const size_t size = (size_t)st.st_size;
  const char* data = (const char*)mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
  if (data == MAP_FAILED) { perror("mmap"); exit(1); }
  // The numbers of a 1 x 1 block: with a unit normalisation the constant (the number of the variable that it fixes) and
  // the row; otherwise all of them as the row, without a constant.  false if one is not a plain decimal number.
  static const char zero_text[] = "0";
  auto tokens = [&](long id, std::vector<cone::Line>& row, cone::Line& constant) {
    RawBlock rb;
    Cur c{data + singles[id].offset, data + size, data};
    parse_block(c, rb, nz);
    row.clear();
    constant = cone::Line{zero_text, zero_text + 1};
    for (int k = 0; k < nz; ++k) {
      const cone::Line t{rb.ent[k].p, rb.ent[k].p + rb.ent[k].len};
      bool nonzero;
      if (!cone::decimal_p(t.p, t.e, &nonzero)) return false;
      if (unit && k == inorm) constant = t;
      else row.push_back(t);
    }
    return true;
  };
  cone::Opposites opposite;
  const double t0 = omp_get_wtime();
  cone::find_opposites(halves, tokens, opposite);
  if (getenv("SCONE_DEBUG") && !again)
    fprintf(stderr, "  [debug] search for pairs of opposite 1 x 1 blocks: %.4f s; %ld blocks share a signature with one of the other side, %ld were "
            "compared exactly, %zu pairs\n", omp_get_wtime() - t0, opposite.shared, opposite.compared, opposite.pairs.size());
  auto done = [&]() { munmap((void*)data, size); close(fd); };
  if (opposite.infeasible) {
    const long first = singles[opposite.bad_first].number, second = singles[opposite.bad_second].number;
    std::string msg = "this block and block " + std::to_string(second) + " cannot both hold: they are two inequalities, and for every value of the "
                      "variables the left-hand side of block " + std::to_string(second) + " is that of this block times a negative number, less a positive constant";
    if (!opposite.factor.empty()) msg += " (times -" + opposite.factor + ", less " + opposite.gap + ")";
    msg += ". With zero for that constant the two would state an equality; as it is, nothing satisfies both: the problem is infeasible";
    cone::stop_at(path, "block " + std::to_string(first) + " (counting from 0)", msg, 3);
  }
  if (opposite.pairs.empty()) { done(); return; }
  // which blocks, for the report
  std::string where;
  const long count = (long)opposite.pairs.size();
  for (long i = 0; i < count && i < 6; ++i)
    where += (i ? ", " : "") + std::to_string(opposite.pairs[i].first_place) + " and " + std::to_string(opposite.pairs[i].second_place);
  if (count > 6) where += ", and " + std::to_string(count - 6) + " more";
  const std::string found = std::to_string(count) + (count == 1 ? " pair of opposite 1 x 1 blocks, which states an equality" : " pairs of opposite 1 x 1 blocks, which state equalities") +
                            " (v.z >= 0 and -v.z >= 0 leave v.z = 0): blocks " + where + ", counting from 0";
  const char* advice = "The feasible set then has no interior, and the solver may not converge: write these equalities as E records of the native format (README, \"Input format\")";
  auto left_alone = [&](const std::string& why) {
    P.notes.insert(P.notes.begin(), found + ". They are left as they stand, because " + why + ". " + advice);
    done();
  };
  if (!unit) return left_alone("the normalisation of this file is not a unit vector, and pairs are read as equalities only when it is");
  // the equalities, in fractions: of each pair the block that comes first
  const int q = (int)count;
  std::vector<cone::Rat> XE((size_t)q * n_full), xe0(q);
  std::vector<cone::EqSource> src(q);
  std::vector<long> in_pair;
  {
    std::vector<cone::Line> row;
    cone::Line constant{nullptr, nullptr};
    for (int i = 0; i < q; ++i) {
      const cone::Opposites::Pair& pr = opposite.pairs[i];
      src[i].kind = 'O';
      src[i].at = pr.first_place;
      src[i].partner = pr.second_place;
      src[i].matrix_file = true;
      in_pair.push_back(pr.first_place);
      in_pair.push_back(pr.second_place);
      tokens(pr.first, row, constant);
      bool ok = cone::rat_of(constant, xe0[i]);
      for (int k = 0; k < n_full && ok; ++k) ok = cone::rat_of(row[k], XE[(size_t)i * n_full + k]);
      if (!ok)
        return left_alone("a number of block " + std::to_string(pr.first_place) + " has a decimal exponent beyond " + std::to_string(cone::EXACT_REACH) +
                          " in size, where the reader does not compute in fractions");
    }
  }
  std::sort(in_pair.begin(), in_pair.end());
  // The natural size of each variable, for the choice of the pivots, from the rows of the blocks as they were read: see
  // cone::read_once.  The two blocks of a pair are an equality and do not count.
  std::vector<Mag> size_of(n_full);
  {
    const long m = P.m;
    std::vector<Mag> unit_of(m);
    std::vector<char> skip(m, 0);
    for (long j = 0; j < P.nblk; ++j) {
      Mag top;
      for (int a = 0; a < pdim(P.d[j]); ++a) {
        const Mag cm = mag_up(P.c[P.offS[j] + a]);
        if (top < cm) top = cm;
      }
      const bool half = std::binary_search(in_pair.begin(), in_pair.end(), P.orig[j]);
      for (long i = P.offR[j]; i < P.offR[j] + P.r[j]; ++i) { unit_of[i] = top; skip[i] = half; }
    }
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n_full; ++k) {
      const Mp* col = P.Q.data() + (size_t)k * m;
      Mag sq;
      for (long i = 0; i < m; ++i)
        if (!skip[i] && !mpfr_zero_p(col[i].v)) {
          Mag a = mag_up(col[i]);
          if (unit_of[i].m != 0) a = cone::mag_div(a, unit_of[i]);
          sq = sq + a * a;
        }
      if (sq.m != 0) size_of[k] = mag_make(1.0 / std::sqrt(sq.e % 2 ? 2.0 * sq.m : sq.m), -((sq.e - (sq.e % 2 ? 1 : 0)) / 2));
    }
    Mag top = mag_2exp(0);
    for (int k = 0; k < n_full; ++k)
      if (top < size_of[k]) top = size_of[k];
    for (int k = 0; k < n_full; ++k)
      if (size_of[k].m == 0) size_of[k] = mag_shift(top, 4 * (long)Mp::prec);   // (in no inequality: eliminated first)
  }
  HiProblem S;   // receives the solved form
  PairEqualities hook;
  const double allowance = cone::exact_allowance();
  if (!cone::solve_equalities_exact(path, XE, xe0, src, n_full, size_of, allowance, S, hook.X)) {
    char buf[200];
    snprintf(buf, sizeof buf, "they are too many, or their numbers too long, to be solved in fractions within the allowance of %.3g units of work (the "
             "environment variable SCONE_EXACT_WORK sets another)", allowance);
    return left_alone(buf);
  }
  // (the driver has the case "the equalities fix every variable" for native files only)
  if (S.efree.empty()) return left_alone("their equalities fix every variable of the file, a case that the reader of matrix files does not take");
  hook.epiv = S.epiv;
  hook.efree = S.efree;
  hook.rank = (int)S.epiv.size();
  hook.nf = (int)S.efree.size();
  hook.eh0 = S.eh0;
  hook.eH = S.eH;
  hook.eh0w = S.eh0w;
  hook.eHw = S.eHw;
  hook.halves = in_pair;
  // the objective of the file in fractions, for cone::reduce_objective: its coefficients, then its constant
  std::vector<cone::Rat> bx(n_full + 1);
  bool objective_exact = true;
  {
    std::vector<Span> objS;
    Cur c{data, data + size, data};
    expect(c, '{');
    while (true) {
      const Span k = str(c);
      expect(c, ':');
      if (key_is(k, "objective")) parse_num_array(c, objS);
      else skip(c);
      if (peek(c, ',')) { ++c.p; continue; }
      break;
    }
    for (int k = 0; k < nz && objective_exact; ++k) {
      const cone::Line t{objS[k].p, objS[k].p + objS[k].len};
      bool nonzero;
      objective_exact = cone::decimal_p(t.p, t.e, &nonzero) && cone::rat_of(t, bx[k == inorm ? n_full : (k < inorm ? k : k - 1)]);
    }
  }
  done();
  // the second pass
  HiProblem R;
  read_blocks(path, R, tolbits, false, nullptr, true, &hook, nullptr, may_bound);
  R.n_full = n_full;
  R.epiv = S.epiv;
  R.efree = S.efree;
  R.eh0 = S.eh0;
  R.eH = S.eH;
  R.eh0w = S.eh0w;
  R.eHw = S.eHw;
  R.n_eq = q;
  R.n_eq_dependent = S.n_eq_dependent;
  // [sdpb-out] (the two blocks of each pair, for the multipliers that the output folder in SDPB's layout gives them)
  for (const cone::Opposites::Pair& pr : opposite.pairs) R.eq_pairs.push_back({pr.first_place, pr.second_place});
  // [sdpb-out]
  std::sort(R.boundary.begin(), R.boundary.end(), [](const OnBoundary& a, const OnBoundary& b) { return a.line < b.line; });
  R.notes.push_back(std::to_string(count) + (count == 1 ? " pair of opposite 1 x 1 blocks is read as an equality" : " pairs of opposite 1 x 1 blocks are read as equalities") +
                    ", v.z >= 0 and -v.z >= 0 as v.z = 0: blocks " + where + ", counting from 0");
  R.notes.insert(R.notes.end(), S.notes.begin(), S.notes.end());
  const std::string at = path + ", the objective";
  cone::reduce_objective(R, R.b, R.obj_const, R.b_err, R.obj_const_err, objective_exact ? &hook.X : nullptr, objective_exact ? &bx : nullptr, &at);
  if (keep) { keep->have = true; keep->X = hook.X; }
  P = std::move(R);
}

}  // namespace pmp
