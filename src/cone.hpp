// The native cone format (--cone): the reader (equalities, pairs of opposite records, blocks singular for every y) and
// the final check, cone::verify; at the end pmp::read, the reader of matrix files that the driver calls, which also reads
// two opposite 1 x 1 blocks as an equality.  The format: docs/FORMAT.md; the records as matrices: docs/HOW_IT_WORKS.md.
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

// [p, q) is a decimal number: optional sign, digits with an optional point (at least one digit), optional exponent.
// Checked before MPFR sees a token: MPFR takes more ("1@3") and stops at a NUL.  *nonzero: a digit other than 0.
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

// The largest |E| of a non-zero number of the file, written d.ddd x 10^E with d not 0.  MPFR holds about 1e+-323228496,
// but the solver squares what it reads (the norms of the rows, eta^2 of a disc), and the squares must fit.
const long DECIMAL_RANGE = 100000000;
// 2^-BINARY_INSIDE and 2^BINARY_INSIDE are within that range (10^100000000 = 2^332192809.49): between them, no second look.
const long BINARY_INSIDE = 332192808;
const char* const MALFORMED = "wrong number of entries, or a malformed number";
const char* const OUT_OF_RANGE = "a number outside the range of this program: a number that is not zero must lie between 1e-100000000 and 1e+100000000 in size";

// E of the non-zero decimal number [p, q) as d.ddd x 10^E, d not 0; LONG_MAX or LONG_MIN past 18 exponent digits.
inline long decimal_exponent(const char* p, const char* q) {
  if (*p == '+' || *p == '-') ++p;
  long place = 0, lead = 0;   // place: of the digit being read (0: units); lead: of the first digit that is not 0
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

// The token into x; false if it is no decimal number, or outside DECIMAL_RANGE (then *range is set).  *rounded: x is
// not exactly the decimal number.  Copied into a NUL-terminated buffer: MPFR must not see the unterminated file mapping.
inline bool set_number(Mp& x, const char* p, const char* q, char* rounded = nullptr, bool* range = nullptr) {
  bool nonzero;
  if (!decimal_p(p, q, &nonzero)) return false;
  const int quick = decimal::read(x.v, p, q);   // (it decides on exponents up to 2000 only: far inside DECIMAL_RANGE)
  if (quick >= 0) {
    if (rounded) *rounded = quick != 0;
    return true;
  }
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
  // Out of MPFR's range a number comes back as infinity, zero or MPFR's smallest number: read off the value, not off
  // MPFR's flags, which the threads of the reader may share.  Near the ends of the range the decimal exponent decides.
  bool inside = mpfr_number_p(x.v) && !mpfr_zero_p(x.v);
  if (inside) {
    const long e2 = (long)mpfr_get_exp(x.v);
    if (e2 < -BINARY_INSIDE || e2 > BINARY_INSIDE) inside = labs(decimal_exponent(p, q)) <= DECIMAL_RANGE;
  }
  if (!inside && range) *range = true;
  return inside;
}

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

// a line whose numbers parse_numbers refused, not for their size, for malformed_text (p == nullptr: none)
struct BadNumbers { const char* p = nullptr; const char* e = nullptr; long count = 0; };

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
// Whether a number is zero, and its sign, are decided where it matters on the decimal strings, in fractions (GMP): at 768
// bits 1 - 0.99...9 (240 nines) is noise.  No fraction is made beyond EXACT_REACH decimal places: 1e-20000 has 20000 digits.
const long EXACT_REACH = 20000;

// a token checked by decimal_p and set_number, as m 10^e with m an integer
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
  *e = mpz_sgn(m) == 0 ? 0 : ex - frac;   // a zero gets e = 0, whatever its exponent field
}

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
inline void add_mul(Rat& a, const Rat& f, const Rat& b, Rat& t) { mpq_mul(t.q, f.q, b.q); mpq_add(a.q, a.q, t.q); }
inline void sub_mul(Rat& a, const Rat& f, const Rat& b, Rat& t) { mpq_mul(t.q, f.q, b.q); mpq_sub(a.q, a.q, t.q); }
inline void add_times(Rat& a, long k, const Rat& b, Rat& t) {
  if (k == 0) return;
  mpq_set_si(t.q, k, 1);
  mpq_mul(t.q, t.q, b.q);
  mpq_add(a.q, a.q, t.q);
}
// rounded once; returns MPFR's ternary value (0: nothing was rounded)
inline int round_to(Mp& x, const Rat& a) { return mpfr_set_q(x.v, a.q, MPFR_RNDN); }
inline Mp mp_of(const Rat& a) { Mp x; round_to(x, a); return x; }
// |a| to the digits of a double, never below it
inline Mag mag_up(const Rat& a) {
  if (zero(a)) return Mag();
  long en, ed;
  const double n = mpz_get_d_2exp(&en, mpq_numref(a.q)), d = mpz_get_d_2exp(&ed, mpq_denref(a.q));   // (both truncated)
  return mag_make(std::fabs(n) / d * (1.0 + 0x1p-50), en - ed);
}
inline double bits_of(const Rat& a) { return (double)(mpz_sizeinbase(mpq_numref(a.q), 2) + mpz_sizeinbase(mpq_denref(a.q), 2)); }

// false if |e| > EXACT_REACH + the length of the token (0.00...01 written out is as long as its fraction)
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

// the tokens of a line that was read before (well formed)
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

// a + sign * b exactly, rounded once into `out`: the sum of the rounded numbers would lose what 1 - 0.99...9 leaves of a
// slack of 1e-340.  false, `out` untouched, if the two lie more than EXACT_REACH places (and their lengths) apart.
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

// The constants of D, Q and C (eta -+ Re s_0, t_0 -+ Re z_0, delta_ij -+ Re c_0), for the reader and the final check alike
// (in Q when its coefficient sums are exact too), so that both hold the same number.  av, bv: when too far apart to cancel.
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
inline Line token_one() {
  static const char one[] = "1";
  return Line{one, one + 1};
}

// a plain integer in [lo, hi] alone on [p, e): digits only, so "2.9", "2 junk", "2x" and 4294967298 are errors, not 2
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
  char kind;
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
  std::vector<Line> lines;   // without the line feed, and without the CR of a CR LF ending
  int n = 0, version = 0;
  std::vector<Rec> recs;
  // the first line that breaks the format; reported later, as a malformed number on an earlier line comes first
  long bad_line = -1;
  const char* bad_msg = nullptr;
  void close_() { if (data) munmap((void*)data, size); if (fd >= 0) close(fd); data = nullptr; fd = -1; }
};

inline bool skipped(const Line& l) {
  if (l.p < l.e && *l.p == '#') return true;
  for (const char* p = l.p; p < l.e; ++p)
    if (!blank(*p)) return false;
  return true;
}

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
  // Version 3 alone is read: its objective line has the constant first, as every record has.  Versions 1 and 2 have it
  // last, and read as version 3 such a file states another problem: it is refused here, with both edits that update it
  // (line 1 changed alone would make it a file of version 3 that states another problem).
  if (!starts(lines[0], "scone-cone-problem "))
    fail(path, 0, "not a scone cone problem: line 1 must be \"scone-cone-problem 3\" (the objective line is then objective <constant> <v_1> ... "
                  "<v_n>); comments, lines that begin with #, can stand after the three header lines");
  if (parse_count(lines[0].p + 19, lines[0].e, 1, 2, &v))
    fail(path, 0, ("this file is in version " + std::to_string(v) + " of the cone format, whose objective line ends with its constant; this program "
                   "reads version 3, where the constant comes first: objective <constant> <v_1> ... <v_n>. To update the file, write 3 on line 1 "
                   "and move the last number of line 3 to its front: both, or the file states another problem.").c_str());
  if (!parse_count(lines[0].p + 19, lines[0].e, 3, 3, &v)) fail(path, 0, "unknown version of the cone format (this program reads version 3)");
  F.version = (int)v;
  if (lines.size() < 2 || !starts(lines[1], "n ")) fail(path, 1, "expected: n <number of variables>");
  if (!parse_count(lines[1].p + 2, lines[1].e, 1, INT_MAX - 2, &v)) fail(path, 1, "bad number of variables");
  F.n = (int)v;
  if (lines.size() < 3 || !starts(lines[2], "objective ")) fail(path, 2, "expected: objective <constant> <v_1> ... <v_n>");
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
// known_bits, asked of a pivot: the 100 bits that pmp::precondition asks of a column (RANK_GUARD), at most --prec/2 (the
// final check's tolerance for an equality).  derived_bits, asked of what is computed from the solved form, is up to 32 bits
// fewer, so that a pivot only just known does not make every row unknown.
inline long known_bits() { return std::min<long>(100, (long)Mp::prec / 2); }
inline long derived_bits() { return known_bits() - std::min<long>(32, known_bits() / 2); }
// the --prec at which a number with `bits` bits left at this one (negative: below its bound) would have `need`
inline long enough_prec(long bits, long need) {
  const long lost = (long)Mp::prec - bits;   // what the cancellation takes, the same at any precision
  return lost + need + 16;
}
// A stored row entry is within this many roundings of the file: one for a number of the file, up to nine for a sum of
// two in Q that do not cancel (a sum that cancels is formed exactly).
const int FILE_ROUNDINGS = 9;
inline Mag rounding_unit() { return mag_2exp(-(long)Mp::prec); }
inline bool exact_zero(const Mp& v, const Mag& e) { return mpfr_zero_p(v.v) && e.m == 0; }
inline bool is_zero(const Mp& v, const Mag& e) { return cmp_abs(v, e) <= 0; }
inline bool stands_above(const Mp& v, const Mag& e, long bits) { return !mpfr_zero_p(v.v) && cmp_abs(v, mag_shift(e, bits)) >= 0; }
inline bool is_known(const Mp& v, const Mag& e) { return stands_above(v, e, known_bits()); }
inline bool is_derived(const Mp& v, const Mag& e) { return stands_above(v, e, derived_bits()); }
// the bits of v above its error bound, to within one (v not zero)
inline long bits_known(const Mp& v, const Mag& e) { return e.m == 0 ? LONG_MAX : (long)mpfr_get_exp(v.v) - e.e; }

// a <- a - f b.  ae, fe, be: the bounds; fa, ba: |f| and |b|; t: scratch.
inline void submul(Mp& a, Mag& ae, const Mp& f, const Mag& fe, const Mag& fa, const Mp& b, const Mag& be, const Mag& ba, Mp& t) {
  const int r1 = mpfr_mul(t.v, f.v, b.v, MPFR_RNDN);
  const int r2 = mpfr_sub(a.v, a.v, t.v, MPFR_RNDN);
  // |f b - f* b*| <= |f| be + fe (|b| + be); a rounded result adds 2^-prec of itself, an exact one nothing.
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
// a <- a / p, with inv = inverse_bound(p, pe)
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
[[noreturn]] inline void stop_at(const std::string& path, const std::string& where, const std::string& msg, int status) {
  fprintf(stderr, "%s, %s: %s\n", path.c_str(), where.c_str(), msg.c_str());
  exit(status);
}

// Where an equality comes from: what the messages call it, and where the reader takes its numbers.
struct EqSource {
  long at = 0;          // native file: index of the first line of its record; matrix file: number of its block
  char kind = 'E';      // 'E' an E record; 'O' two opposite inequalities; 'M' an entry of two opposite matrices;
                        // 'F' an entry of one record that must vanish (an equality in disguise)
  long partner = -1;    // 'O', 'M': where the second record stands
  // Kinds E, O, M of a native file: c, p_1, ..., p_n are the tokens first, first + step, ... of line `line` after `skip`
  // characters (an entry line of an H record holds real and imaginary parts in turn: step 2, first 0 or 1).
  long line = -1;       // -1 for kind F
  int skip = 0;
  int step = 1;
  int first = 0;
  // Kind F: entry `entry` of the packed matrix of block `block` of the reader.
  long block = -1;
  int entry = 0;
  long pair = -1;       // 'O', 'M' of a native file: the block of the first record of the pair
  bool matrix_file = false;   // the places are blocks of a matrix file, counted from 0
  std::string where() const { return matrix_file ? "block " + std::to_string(at) + " (counting from 0)" : "line " + std::to_string(at + 1); }
  std::string partner_text() const { return matrix_file ? "block " + std::to_string(partner) : "line " + std::to_string(partner + 1); }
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
  // E and O: when it follows from the others the report says so
  bool reported() const { return kind == 'E' || kind == 'O'; }
  // An entry of two opposite matrices cannot be taken out of the file on its own.
  const char* if_it_follows() const {
    return kind == 'M' ? "If it follows from the others, write the equalities that the two opposite records state as E records in their place, without this one."
                       : "If it follows from the others, take it out of the file.";
  }
};

// ---- equalities ------------------------------------------------------------------
// e0 + E y = 0 solved as y[epiv[p]] = eh0[p] + sum_f eH[p*nf + f] y[efree[f]].  The pivot: in the equality whose largest
// term kept most of its size in the file, its largest TERM (coefficient x size[j]), not its largest coefficient: 1e-20 y1 +
// y2 = 1 solved for y1 leaves a set 1e20 away and 1e-20 thin.  fate: 1 used, 2 follows exactly, 0 unknown (rounded, kind F).

inline double exact_allowance() {
  const char* s = getenv("SCONE_EXACT_WORK");
  return s ? atof(s) : 1e10;
}

// the solved form of the equalities in fractions: y[epiv[p]] = h0[p] + sum_f H[p*nf + f] y[efree[f]]
struct ExactForm {
  std::vector<Rat> h0, H;
};
// the solved form in fractions, if the equalities were solved that way, kept for the objectives of --objectives
struct KeptForm {
  bool have = false;
  ExactForm X;
};

// In fractions, with the same pivots; E and e0 are destroyed.  false, P and X untouched, if the work would pass `allowance`:
// each step is counted before it is made, as (equalities to change) x (entries of the pivot row) x (bits of the longest
// fraction), from the data alone, so the same on any number of threads.
inline bool solve_equalities_exact(const std::string& path, std::vector<Rat>& E, std::vector<Rat>& e0, const std::vector<EqSource>& src,
                                   int n, const std::vector<Mag>& size, double allowance, HiProblem& P, ExactForm& X,
                                   std::vector<char>* fate = nullptr) {
  const int q = (int)e0.size();
  // per equality as in the file: its largest coefficient and its largest term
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
    Mag bt;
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
        if (k == bi || zero(rk[bj])) continue;
        f = rk[bj];
        for (int j = 0; j < n; ++j)
          if (j != bj && !zero(rp[j])) sub_mul(rk[j], f, rp[j], t);
        if (!zero(e0[bi])) sub_mul(e0[k], f, e0[bi], t);
        mpq_set_ui(rk[bj].q, 0, 1);
      }
    }
  }
  // the equalities left without a pivot have only zero coefficients
  long dependent = 0;
  int contra = -1;
  std::string contra_msg;
  std::vector<std::string> notes;
  for (int i = 0; i < q; ++i) {
    if (used_row[i]) continue;
    if (zero(e0[i])) {
      if (!src[i].reported()) continue;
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
  // in fractions every equality is used, or follows from the others exactly
  if (fate) {
    fate->assign(q, 2);
    for (int i : prow) (*fate)[i] = 1;
  }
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
  // the weights of HiProblem: the rounding of the number itself, and of what it is multiplied with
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

// In rounded numbers (Er, e0r: bounds from the file).  An equality left without a pivot is dropped only if exactly zero, and
// otherwise stops the run as contradictory or undecided (two that differ in their 240th digit must not be merged at 768 bits).
// Each number of the solved form must be exactly zero, known to derived_bits, or negligible against its variable's size.
inline void solve_equalities(const std::string& path, std::vector<Mp>& E, std::vector<Mag>& Er, std::vector<Mp>& e0, std::vector<Mag>& e0r,
                             const std::vector<EqSource>& src, int n, const std::vector<Mag>& size, const std::vector<char>& loose,
                             const std::string& why_rounded, HiProblem& P, std::vector<char>* fate = nullptr) {
  const int q = (int)e0.size();
  if (fate) fate->assign(q, 0);
  std::vector<std::string> names(q);   // kept: the messages take c_str() of them
  std::vector<long> eline(q);
  for (int i = 0; i < q; ++i) { names[i] = src[i].name(); eline[i] = src[i].at; }
  auto name = [&](int i) { return names[i].c_str(); };
  const long prec = (long)Mp::prec;
  // per equality as in the file: its largest coefficient (the unit of the messages) and its largest term
  std::vector<Mag> unit(q), term0(q);
  for (int i = 0; i < q; ++i)
    for (int j = 0; j < n; ++j) {
      const Mag a = mag_up(E[(size_t)i * n + j]), t = a * size[j];
      if (unit[i] < a) unit[i] = a;
      if (term0[i] < t) term0[i] = t;
    }
  std::vector<char> used_row(q, 0), used_col(n, 0);
  std::vector<int> prow;
  std::vector<Mag> pm(n);
  // A number that its bound does not tell from zero is set to zero (a variable fixed at zero must not come out as noise), but
  // only after pivots known to prec/2 + 32 bits: the final check asks 2^-(prec/2).  pivot_bits[i]: the fewest bits known of a
  // pivot that equality i was divided or reduced by.
  std::vector<long> pivot_bits(q, LONG_MAX);
  auto to_zero = [&](int row, Mp& v, Mag& e) {
    if (pivot_bits[row] < prec / 2 + 32 || mpfr_zero_p(v.v) || !is_zero(v, e)) return;
    e = e + mag_up(v);
    mpfr_set_zero(v.v, 1);
  };
  for (;;) {
    int bi = -1, bj = -1;
    Mag bt;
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
    {   // zeros are set before the row is used: the others are reduced by what the solved form will say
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
        if (exact_zero(rk[bj], rke[bj])) continue;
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
  auto in_units = [](const Mag& a, const Mag& b) { return b.m == 0 ? a : mag_make(a.m / b.m, a.e - b.e); };
  long refused = -1, contra = -1;
  std::string refused_msg, contra_msg;
  char buf[2048];   // the longest message is about 900 characters
  P.n_eq_dependent = 0;
  for (int i = 0; i < q; ++i) {
    if (used_row[i]) continue;
    bool exact = true;
    int jb = -1;
    long bb = 0;
    Mag left;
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
        if (fate) (*fate)[i] = 2;
        if (!src[i].reported()) continue;
        ++P.n_eq_dependent;
        P.notes.push_back(src[i].where() + ": " + names[i] +
                          (unit[i].m == 0 ? " has no variable and a zero constant: it is not used" : " follows from the others, exactly: it is not used"));
      } else if (src[i].kind == 'F') {
        // kind F: nothing is concluded here; examine() looks at its record again
      } else if (refused < 0) {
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
  const int rank = (int)P.epiv.size();
  for (int j = 0; j < n; ++j) if (!used_col[j]) P.efree.push_back(j);
  const int nf = (int)P.efree.size();
  P.eh0.assign(rank, Mp());
  P.eH.assign((size_t)rank * nf, Mp());
  P.eh0w.assign(rank, Mag());
  P.eHw.assign((size_t)rank * nf, Mag());
  const Mag w = rounding_unit() * (2.0 * (rank + 1 + FILE_ROUNDINGS));
  long in_between = -1;
  std::string between_msg;
  std::vector<Mag> yardstick(rank);
  // to_zero again: later steps have reduced some coefficients to nothing
  auto put = [&](int p, int f, Mp& v, Mag& r, Mp& out, Mag& weight) {   // f < 0: the constant
    const int row = prow[p], jp = P.epiv[p];
    to_zero(row, v, r);
    if (!exact_zero(v, r) && !is_derived(v, r) && (in_between < 0 || eline[row] < in_between)) {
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
    if (loose[P.epiv[p]]) {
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

// The objective over the free variables, with bounds against the file (berr, cerr).  With the fractions (X; bx: n
// coefficients, then the constant) a coefficient that lost 64 bits, and the constant, are computed exactly; without them each
// keeps its value and its bound, never set to zero (that could certify 1.00000000000002 for an optimum of 1e60 + 1).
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
  const long keep_bits = std::max(derived_bits(), prec - 64);
  bool known = false, doubt = false;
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
    if (bound.m == 0) {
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
    // the bound: sum_p |b_p| eh0w[p] (HiProblem), that of the constant of the file, and the rounding of the last sum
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
// A block whose matrix S(y) = C + sum_k y_k M_k vanishes on a direction for every y has no interior.  It is kept on the
// pivot indices I of an elimination on C and the M_k (Echelon; RatEchelon where in doubt): I and the common null space span
// the space, so S(y) >= 0 exactly when its submatrix on I is.

// the rows of the blocks after the substitution, each entry with the bound on its error
struct Rows {
  const HiProblem& P;
  const std::vector<Mag>& cerr;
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

// The row space of the rows it is given, in reduced echelon form (each vector: 1 in its pivot column, 0 in the others').
struct Echelon {
  int d, rank = 0;
  std::vector<Mp> bv;
  std::vector<Mag> be;
  std::vector<int> pcol;
  bool unsure = false;             // a row certainly not zero, with no entry derived_bits above its bound
  long unsure_bits = LONG_MAX;     // the fewest bits of the best known entry of such a row
  bool vague = false;              // a number not exactly zero was taken for zero on its bound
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
    {   // as in solve_equalities: zeros are set before the row is used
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

inline Mag mag_div(const Mag& a, const Mag& b) { return mag_make(a.m / b.m * (1.0 + 0x1p-50), a.e - b.e); }   // b not zero
// the bits of the fraction v above the bound e, to within one (v not zero)
inline long bits_known(const Rat& v, const Mag& e) { return e.m == 0 ? LONG_MAX : mag_up(v).e - e.e; }

// The same in fractions; the bounds measure what the rounded numbers will show.  A row left fewer than derived_bits above
// its bound is set aside, for thin_bits().  take_thin: every remainder pivots and no bounds are kept (a block without y).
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
  // a <- a - f b with the bound that the rounded operation would have (as submul)
  void submul(Rat& a, Mag& ae, const Rat& f, const Mag& fe, const Rat& b, const Mag& be_) {
    const Mag fa = mag_up(f), ba = mag_up(b);
    if (!zero(f) && !zero(b)) sub_mul(a, f, b, t);
    if (!take_thin) ae = ae + fa * be_ + fe * (ba + be_) + (fa * ba + mag_up(a)) * rounding_unit();
  }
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
    if (best < 0) return;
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
  // After the last row: the fewest bits by which the best known entry of a set-aside row that the vectors do not account
  // for stands above its bound (negative: below it); LONG_MAX if there is none.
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

// Is M (d x d, packed, in fractions; destroyed) positive semidefinite: +1 definite, 0 semidefinite and singular, -1 neither.
// *margin (if +1): the smallest pivot / size[k], the size of the terms of diagonal entry k (without `size`, the entry).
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
          if (!gone[i] && !gone[j] && !zero(M[pk(i, j)])) return -1;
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

// A record's numbers in fractions, laid out as read_once lays out the rounded ones (fractions_off compares the two): the
// constants (packed) and, with_rows, the rows r x n.  The record was read before.  false: a number that rat_of refuses.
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
  int n;
  const std::vector<char>& rough;    // per block: a number set to zero on its bound, without the fractions
  bool by_fractions;                 // the equalities were solved in fractions: `form` is their solved form
  const ExactForm& form;
  const std::string& why_rounded;
  // Block j once the equalities are substituted, in fractions: its constants (packed) and rows (r x P.n, over the free
  // variables).  false if they are not to be had.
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

// what becomes of a block (examine)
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
  std::vector<char> dead(r, 1);
  bool constant = true;
  for (int q = 0; q < r; ++q)
    for (int f = 0; f < nf; ++f)
      if (!mpfr_zero_p(V.at(row0 + q, f).v)) { dead[q] = 0; constant = false; break; }
  std::vector<std::vector<int>> through(pdim(d));   // per entry of the packed matrix: the rows through which it depends on y
  for (int a = 0; a < pdim(d); ++a)
    for (int q = 0; q < r; ++q)
      if (!dead[q] && !mpfr_zero_p(B[(size_t)a * r + q].v)) through[a].push_back(q);
  // indices whose row is zero entry by entry need no arithmetic (a stored zero is zero in the file, unless X.rough[j])
  std::vector<int> idx;
  for (int i = 0; i < d; ++i) {
    bool none = true;
    for (int k = 0; k < d && none; ++k) none = mpfr_zero_p(c[pkk(i, k)].v) && through[pkk(i, k)].empty();
    if (!none) idx.push_back(i);
  }
  const int left = (int)idx.size();
  std::vector<int> pos(d, -1);
  for (int a = 0; a < left; ++a) pos[idx[a]] = a;
  std::vector<Rat> xc, xrows;
  int have = -1;
  auto fractions = [&]() {
    if (have < 0) have = X.block(P, j, by_eq, xc, xrows) ? 1 : 0;
    return have == 1;
  };

  // elimination on the rows of C, then of M_1, M_2, ..., until the rank is full (at once, for an ordinary block)
  int rank = 0;
  std::vector<int> pivots;
  std::vector<Mp> vectors;   // rank x left: the echelon vectors, when the rank is not full
  {
    Echelon ech(left);
    std::vector<Mp> xv(left), mv(pdim(left));
    std::vector<Mag> xe(left), me(pdim(left));
    auto feed = [&]() {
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
      // in doubt: the same in fractions (a block without y takes every remainder as a pivot, and is decided on them alone)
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
  std::vector<int> keep, vector_of(d, -1);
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
  {
    std::vector<char> enters(r, 0);
    for (int a = 0; a < nk; ++a)
      for (int k = 0; k <= a; ++k)
        for (int q : through[pk(keep[a], keep[k])]) enters[q] = 1;
    for (int q = 0; q < r; ++q)
      if (enters[q]) F.rows.push_back(q);
  }
  if (F.rows.empty()) {
    int holds = 1;        // +1 it holds, -1 it does not, 0 the rounded numbers do not decide
    if (nk > 0 && fractions()) {
      // the kept indices carry a matrix that is not singular, so "holds" is "positive definite" here
      std::vector<Rat> M(pdim(nk));
      std::vector<Mag> size(nk);
      for (int a = 0; a < nk; ++a) {
        for (int k = 0; k <= a; ++k) M[pk(a, k)] = xc[pk(keep[a], keep[k])];
        // the size of the terms of the diagonal entry: its bound says it (a number as read is one rounding from the file)
        const Mag terms = mag_shift(ce[pk(keep[a], keep[a])], prec), own = mag_up(M[pk(a, a)]);
        size[a] = terms < own ? own : terms;
      }
      Mag margin;
      holds = exact_psd(nk, M.data(), size.data(), &margin) >= 0 ? 1 : -1;
      // Through the equalities it holds at the written y only as well as y satisfies them: a margin below the rounding is
      // one that the final check cannot confirm.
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
      // the rest of its row must vanish with it, and an entry there that is a constant other than zero never does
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

// examine_block, then: a block with a number set to zero on its bound, without fractions, must come out ordinary or stop
// the run: anything else (without y, singular, an equality in disguise, infeasible) rests on a zero that may not be one.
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

// The reader tested on itself (SCONE_CHECK_FRACTIONS; tests/run.py): each stored number of a block must lie within its bound
// of its fraction, computed by other code from the same lines, and a stored zero must be zero.  Returns how many do not.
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
// Two inequalities (L, P 1, H 1) c + a.y >= 0 and c' + a'.y >= 0 with a' = -lambda a, lambda > 0, delta = -(c' + lambda c):
// delta = 0 states c + a.y = 0, as SDPB writes an equality; delta > 0 is infeasible; delta < 0 a strip.  Two P d or two H d
// records likewise state M = 0.  Decided exactly, on the decimal numbers.  Search: 1. signature, 2. key, 3. exact comparison.

// A number of the file as m 10^e: no power of ten is written out, so no exponent is too large for it.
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
  // With D digits 10^(e + D - 1) <= |m 10^e| < 10^(e + D), and mpz_sizeinbase gives D or D + 1: when the two tops are
  // three places or more apart they decide.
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

// A record that can be half of a pair.
struct Half {
  long id = 0;                  // the caller's name for it
  long place = 0;               // where it stands, in file order: the index of its line, or the number of its block
  unsigned long long sig = 0;   // its signature (step 1) ...
  int side = 0;                 // ... and its side, +1 or -1
  bool matrix = false;          // a matrix record of size 2 or more: all its numbers are compared, constants included
  unsigned long long key = 0;   // step 2
  bool keyless = false;         // the residue of its first number is zero: it has no key
};
// What the search found.
struct Opposites {
  struct Pair { long first, second; bool matrix; long first_place, second_place; };   // ids and places of the two records; `first` stands first in the file
  std::vector<Pair> pairs;                                                            // in the order of the file
  // A record tied to a pair, `first` being the first record of the pair.  how 2: a multiple of the pair's equality,
  // constant included (the two records of the pair among them); how 1: in its row only, a weaker bound on the same a.y.
  struct Tie { long id; char how; long first; };
  std::vector<Tie> tied;
  bool infeasible = false;        // two opposite inequalities that contradict each other: their ids, and for the message
  long bad_first = -1, bad_second = -1;
  std::string factor, gap;        // lambda and delta (second = -lambda first - delta), a few digits; empty without fractions
  long shared = 0, compared = 0;  // records that reached step 2, and exact comparisons of two records in step 3
};

// Step 2: the key of every record of `cand` (sorted by signature).  tokens(id, row, constant): its numbers in the file, the
// constant apart (a matrix record: all in `row`); false if not plain decimals.  Such records, and rows of zeros, leave `cand`.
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
      for (; k < row.size() && !nonzero; ++k) decimal_p(row[k].p, row[k].e, &nonzero);
      if (!nonzero) { gone[i] = 1; continue; }
      lead = key_of(row[k - 1].p, row[k - 1].e);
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

// A member of a class of proportional records: the first number of its row that is not zero (its sign is the side),
// and its constant (an inequality's; a matrix record has all its numbers in the row).
struct Member { long id, place; int side; Dec lead, constant; };

// Step 3: the records of `group` (one signature and key, file order, no row of zeros) in classes of proportional rows,
// exactly; visit(cls, matrix, k0) once per class.  (a) Each against the first.  (b) The rest sorted exactly: R log2 R
// comparisons, where comparing all pairs would be R^2 / 2 when keys are made to coincide.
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
  // (b) Of each record left: where its first number that is not zero stands, that number and the next.  Most pairs are
  // ordered by these two; only a tie reads the two rows again.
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

// The first of every class of proportional rows, ids increasing (a row of zeros is in none).  For the entries of two opposite
// matrices: id = place = the place of the entry, matrix set (every number counts), signature and side unused.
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
// metric_all: every row enters the metric of the change of variables (else only those of U, D, C).  forced: entries that must
// vanish, imposed as equalities; true if more were found, which calls for another reading.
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
    // the file has the constant first; held, as everywhere after the reader, last: obj[0..n-1] the coefficients, obj[n] the constant
    std::rotate(obj.begin(), obj.begin() + 1, obj.end());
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
  // Per norm-bounded block, the square of the largest distance between two feasible values of its rows as they enter
  // the metric: U, (u, w) in a disc of radius 1; D, s.y / eta likewise; C k, |S1 - S2|_F <= 2 sqrt(k).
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
  // numbers of the file: each within one rounding of it (HiProblem::b_err)
  P.b_err.assign(n, Mag());
  for (int k = 0; k < n; ++k) P.b_err[k] = mag_up(P.b[k]) * rounding_unit();
  P.obj_const_err = mag_up(P.obj_const) * rounding_unit();

  // Every record is read before an error is reported, and the one reported is on the smallest line: the same at every
  // run, whatever the order in which the threads meet the bad lines.
  long bad = F.bad_line;
  const char* bad_msg = F.bad_msg;
  BadNumbers bad_numbers;
  auto err = [&](long line, const char* msg, const BadNumbers& numbers = BadNumbers()) {
#pragma omp critical(cone_read_error)
    { if (bad < 0 || line < bad) { bad = line; bad_msg = msg; bad_numbers = numbers; } }
  };
  // cerr: the bound of each block constant, one rounding of itself (a number of the file, or constant_sum), so a constant
  // is stored as zero only if it is zero in the file.  A row entry is within FILE_ROUNDINGS roundings of the file.
  std::vector<Mag> cerr((size_t)ptot);
  // For the search of opposite records: the signature and side of every L, P and H record (side 0: no number that counts
  // is other than zero).
  std::vector<unsigned long long> psig(nblk, 0);
  std::vector<signed char> pside(nblk, 0);
#pragma omp parallel
  {
    std::vector<Mp> buf((size_t)3 * n + 3);
    std::vector<Line> tok((size_t)3 * n + 3);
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
      auto numbers = [&](long line, const char* p, const char* e, long count, Line* where) {
        bool range = false;
        if (parse_numbers(p, e, count, buf.data(), nullptr, where, &range)) return true;
        err(line, range ? OUT_OF_RANGE : MALFORMED, range ? BadNumbers() : BadNumbers{p, e, count});
        return false;
      };
      auto single = [&](int a, const Mp& x) { c[a] = x; ce[a] = mag_up(x) * rounding_unit(); };
      auto summed = [&](int a, const Ball& x) { c[a] = x.v; ce[a] = mag_up(x.e); };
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
          // t_k + sign Re z_k: where the two cancel, the sum of the rounded numbers can be all noise, so the decimal numbers
          // are added exactly.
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
  std::vector<BlockPrint> prints;   // (keep_prints) of the text of every record, its lines from the first to the last
  if (keep_prints) {
    prints.resize((size_t)nblk);
#pragma omp parallel for schedule(dynamic, 16)
    for (long j = 0; j < nblk; ++j) {
      const Rec& rec = F.recs[order[j]];
      const char* p = lines[rec.line].p;
      prints[j] = print_of_text(p, (size_t)(lines[rec.line + entry_lines(rec)].e - p));
    }
  }
  // ---- pairs of opposite records (see "two opposite records: an equality") ----
  // paired[j]: block j is one of the two records of a pair.  tied[j]: a multiple of a pair's equality, constant included
  // (2), or in its row alone (1).  tie_pair[j]: the block of the first record of that pair.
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
    // the numbers of a record in the file: constant and row of an inequality (L; P 1; H 1, whose entry is real), every
    // number of a matrix record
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
  long entries_seen = 0, entries_compared = 0;
  for (const Opposites::Pair& pr : opposite.pairs) {
    const Rec& rec = F.recs[order[pr.first]];
    EqSource e;
    e.at = rec.line;
    e.partner = F.recs[order[pr.second]].line;
    e.pair = pr.first;
    if (!pr.matrix) {
      // An L line is read as an E line; the entry line of a P 1 or H 1 record holds the same numbers without the letter
      // (H 1: the real parts, the imaginary ones being zero).
      e.kind = 'O';
      e.line = rec.kind == 'L' ? rec.line : rec.line + 1;
      e.skip = rec.kind == 'L' ? 2 : 0;
      e.step = rec.kind == 'H' ? 2 : 1;
      src.push_back(e);
      continue;
    }
    // Two opposite matrices: one equality per entry (P), or per real and imaginary part (H).  Which entries repeat another, or
    // read 0 = 0, is decided here, exactly (first_of_each_class), not by an elimination that may work in rounded numbers.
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
  std::vector<Mag> Er((size_t)q * n), e0r(q);
  {
    // read from the one line of the file that holds the equality, each number with the rounding of its own conversion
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
  if (!opposite.pairs.empty()) {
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
  for (int i = 0; i < q; ++i) {   // kind F: entry a of block j, from the rows and the constant as read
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
    std::vector<long> at;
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
  // rough[j]: a number of the block was set to zero on its bound, without the fractions to say that it is zero
  std::vector<char> rough(nblk, 0);
  ExactForm form;                      // the solved form in fractions, if the equalities were solved that way
  // eb, for the certificate (HiProblem::err_row): per row entry handed on, a bound on its difference from the file, as
  // an exponent (m x nf, column by column; empty without equalities, when every entry is a number of the file).
  std::vector<int32_t> eb;
  bool by_fractions = true;
  std::string why_rounded;
  std::vector<char> eq_fate;           // per equality: what the elimination made of it (its fate)
  // per block that is the first record of a pair: every equality that the pair states was used, or follows from the others exactly
  std::vector<char> pair_settled(nblk, 1);
  if (q > 0) {
    // size[k], the natural size of variable k for the pivots: 1 / the norm of its column over the inequality rows, each in
    // units of the largest constant of its record (in 1e21 - y3 >= 0, y3 has size 1e21); in no inequality, far above all.
    // The two records of a pair do not count.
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
    {
      std::vector<Rat> XE((size_t)q * n), xe0(q);
      std::vector<Line> tok;
      Rat t;
      long far = -1;
      for (int i = 0; i < q && far < 0; ++i) {
        const EqSource& s = src[i];
        if (s.line < 0) continue;
        const Line& l = lines[s.line];
        split(l.p + s.skip, l.e, tok);
        bool ok = rat_of(tok[s.first], xe0[i]);
        for (int k = 0; k < n && ok; ++k) ok = rat_of(tok[s.first + s.step * (k + 1)], XE[(size_t)i * n + k]);
        if (!ok) far = s.line;
      }
      for (int i = 0; i < q && far < 0; ++i) {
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
    if (!by_fractions) {
      solve_equalities(path, E, Er, e0, e0r, src, n, size, loose, "(The equalities are eliminated in rounded numbers: " + why_rounded + ".)", P, &eq_fate);
      P.notes.push_back("the equalities are eliminated in rounded numbers, each with a bound on its error, not in fractions: " + why_rounded);
    }
    // The two records of a pair, and those tied to it, are taken for zero below only if every equality of the pair was
    // used or follows exactly.  Both routines stop the run otherwise; the condition is kept where it is relied upon.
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
    // A substituted number not derived_bits above its bound may be the noise of a row that the equalities reduce to nothing,
    // which rescaling would make a constraint: it is computed again in fractions, or, without them, zeroed within its bound
    // (the block is then `rough`).  First the shift of every row from the constant parts of the eliminated variables.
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
    // known[i]: the bits left of the best known changed entry of row i (LONG_MAX: a non-zero entry left as it was)
    struct Doubt { long row; int f; Mag bound; };
    std::vector<Doubt> doubts;           // with the fractions: the entries in doubt
    std::vector<char> rough_row(m, 0);   // without: rows with an entry set to zero on its bound
    std::vector<long> known(m, LONG_MIN);
    const Mag w = rounding_unit() * (1.05 * (rank + 1 + FILE_ROUNDINGS));
    // eb keeps the bound of every entry: the roundings of the file where the substitution left it, else g + w |entry|,
    // however far above: derived_bits above (68 from --prec 200 on) suffice to keep the entry, not for the certificate
    // to take it for the file's.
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
      // the entries in doubt, from the decimal numbers and the solved form: zero, or the exact number rounded once
      std::sort(doubts.begin(), doubts.end(), [](const Doubt& a, const Doubt& b) { return a.row != b.row ? a.row < b.row : a.f < b.f; });
      std::vector<std::pair<long, size_t>> first;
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
            const int rounded = round_to(v, x);
            ebv = rounded ? err_exp(mag_up(v) * rounding_unit()) : HiProblem::ERR_EXACT;
          } else if (is_zero(v, dt.bound)) {
            ebv = err_exp(dt.bound + mag_up(v));
            mpfr_set_zero(v.v, 1);
          }
          if (!mpfr_zero_p(v.v)) known[dt.row] = std::max(known[dt.row], bits_known(v, dt.bound));
        }
      }
    }
    // A record tied to a pair vanishes where the equalities hold, by what the file says (find_opposites), whatever the
    // rounding has left; only once the pair's equalities are settled (pair_settled), else it goes the way of any record.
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
      std::vector<int> doubt;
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
        // c + sum_q B[a][q] (row q at the constant parts of the eliminated variables), exactly.  The bound stays: it measures
        // what the rounded numbers show of the constant.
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
        split(lines[2].p + 10, lines[2].e, tok);   // (n + 1 numbers: parse_numbers above took exactly that many)
        std::rotate(tok.begin(), tok.begin() + 1, tok.end());   // the constant of the file, its first number, last as in bx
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

  // ---- blocks that are singular for every y, or do not depend on y ----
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
    long worst = -1;
    for (long j = 0; j < nblk; ++j)
      if (fate[j].status && (worst < 0 || P.orig[j] < P.orig[worst])) worst = j;
    if (worst >= 0) {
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
    std::vector<long> dropped, thinned;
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
    auto listed = [&](std::vector<long>& v) {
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
    std::vector<int> nd, nr;
    std::vector<long> noffR, noffS, noffB, norig, from;   // from: the old place of each new row
    std::vector<BlockPrint> nprints;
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
      if (keep_prints) nprints.push_back(prints[j]);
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
    if (!eb.empty()) {
      std::vector<int32_t> ebn((size_t)nm * P.n);
#pragma omp parallel for schedule(static)
      for (int f = 0; f < P.n; ++f)
        for (long i = 0; i < nm; ++i) ebn[(size_t)f * nm + i] = eb[(size_t)f * m + from[i]];
      eb.swap(ebn);
    }
    cerr.swap(ncerr);
    P.B.swap(nB); P.c.swap(nc);
    P.d.swap(nd); P.r.swap(nr); P.offR.swap(noffR); P.offS.swap(noffS); P.offB.swap(noffB); P.orig.swap(norig);
    prints.swap(nprints);
    diam2.swap(ndiam2);
    eta.swap(neta);
    P.nblk = kept; P.m = nm; P.ptot = nptot;
    nbound = nb; mbound = nmb;
  }
  P.print.swap(prints);
  if (P.nblk == 0 && P.n > 0) {
    fprintf(stderr, "%s: no inequality constraint depends on y%s: nothing bounds the objective\n", path.c_str(),
            P.n_full ? " once the equalities are imposed" : "");
    exit(1);
  }

  // rows that define the metric come first: those of the norm-bounded blocks, or all rows
  P.nblk_metric = metric_all ? P.nblk : nbound;
  P.nblk_two_sided = nbound;
  P.m_metric = metric_all ? P.m : mbound;
  // native_diam: two feasible points are at most this far apart in the metric of the norm-bounded blocks, a rigorous term
  // of the gap.  A disc enters by s.y / eta, its share 2, not 2 eta; P.Ginv maps the metric rows back.  metric_all: no division.
  P.native_diam = 0;
  // what the certificate is told (HiProblem::err_row, c_err): the bounds of the substitution, else the roundings of the file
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
        // the metric row is the row over the radius as held, and G gives it back times the radius: against the row of the
        // file that product is off by the bound of the row and one rounding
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
  if (metric_all) pmp::weigh_rows(P);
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
// The final check: the file read again, every constraint evaluated from its own numbers at y (variables of the file), each
// value a Ball, the constants of D, Q, C from constant_sum as in the reader; an equality holds to 2^-(prec/2) of its terms.
// A record that the reader found on the boundary for every y (OnBoundary) is tested at y by holds_on_boundary.
struct Verdict {
  long n_disc = 0, n_lin = 0, n_soc = 0, n_mat = 0, n_eq = 0;   // U and D; L; Q; P, H, C; E
  long n_violated = 0, n_undecided = 0, n_saturated = 0, n_eq_violated = 0;
  std::vector<long> violated, undecided;   // the lines of these records, in increasing order
  std::vector<long> on_boundary;           // lines of the records on the boundary, for a check of the written y
  // Smallest slack relative to the size of its constraint, and its line.  worst_text keeps the true exponent where
  // worst_rel, a double, underflows (1e-340 is common near threshold).
  double worst_rel = 1e300;
  std::string worst_text = "none";
  long worst_line = -1;
  // Largest residual of an equality relative to its terms; worst_eq_text keeps it where the double underflows (above
  // --prec 2046 the tolerance 2^-(prec/2) is below the range of a double).
  double worst_eq = 0;
  std::string worst_eq_text = "0.0e+00";
  // The objective of the file at y, and a bound on what the rounding of this evaluation can have changed in it.
  Mp objective, objective_err;
};

// Lines counted from 1, separated by commas, a run of consecutive lines as first-last: the form tools/check_cone.py takes
// after --boundary.  Never cut short: a checker not told of one of these records calls it undecided.  lines: increasing.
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

// Is every coefficient of a variable zero in the file?  (The record was read before: its lines are well formed.)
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

// y_rounded (a y read from a text file): the components rounded on conversion, whose rounding enters the bounds like
// that of the numbers of the file.  boundary: the reader's records on the boundary for every y, by line.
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
    std::rotate(obj.begin(), obj.begin() + 1, obj.end());   // the constant, first in the file, to obj[n] (read_once does the same)
  }
  // A y of another length is refused after the records are read at a y of zeros: an error of the file comes first.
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
  // The error reported is the one on the smallest line, once every record was read: the same whatever the threads do.
  long bad_line = F.bad_line;
  const char* bad_msg = F.bad_msg;
  BadNumbers bad_numbers;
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
    std::vector<char> was_rounded(width);
    std::vector<Line> token(width);
    std::vector<Ball> mat;
    Mp t, mag, worst, weq_mp;
    const Ball zero;
    static const char digits01[] = "01";
    const Line delta[2] = {{digits01, digits01 + 1}, {digits01 + 1, digits01 + 2}};   // the tokens "0" and "1"
    std::vector<long> bad, unsure, edge;   // lines of the violated, of the undecided and of the on-the-boundary records
    long nd = 0, nl = 0, nq = 0, nm = 0, ne = 0, ns = 0, nev = 0, wl = -1;
    double weq = 0;
    // a record that the reader found on the boundary: its matrix as the reader builds it (packed), and the size of its terms
    std::vector<Ball> blk;
    std::vector<Mp> blkmag;
    auto found_by_reader = [&](long line) -> const OnBoundary* {
      if (!boundary) return nullptr;
      const auto it = std::lower_bound(boundary->begin(), boundary->end(), line, [](const OnBoundary& b, long ln) { return b.line < ln; });
      return it != boundary->end() && it->line == line ? &*it : nullptr;
    };
    // The two tests for a record on the boundary, for a d x d matrix M with terms of size mg.  *cancels: a removed
    // direction has terms at this y, which cancel there (without any it vanishes whatever y is).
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
    auto parse = [&](long line, const Line& ln, long count) {
      bool range = false;
      if (parse_numbers(ln.p, ln.e, count, buf.data(), was_rounded.data(), token.data(), &range)) return true;
      err(line, range ? OUT_OF_RANGE : MALFORMED, range ? BadNumbers() : BadNumbers{ln.p, ln.e, count});
      return false;
    };
    auto num = [&](long k) { Ball b(buf[k]); ball_rounded(b, was_rounded[k]); return b; };
    // token a (the number av) + sign * number k of the line, as the reader has it
    auto sum = [&](const Line& a, const Mp& av, long k, int sign) { return constant_sum(a, av, token[k], buf[k], sign); };
    // c0 + p.y, coefficients at a stride (px: which were rounded when read), with its bound; mag: the size of its terms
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
      // A term is rounded at most once in its coefficient, once in y, once as a product and n times in the sum: the result
      // is off by less than (n + 4) 2^-prec times the terms.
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
          const Ball re = affine(zero, &buf[3], &was_rounded[3], 2, 0);
          const Mp mre = mag;
          const Ball im = affine(num(2), &buf[4], &was_rounded[4], 2, 0);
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
          // Judged in MPFR: as doubles the terms of a row written in small units are all zero, and the row would always pass.
          ++ne;
          if (abs(v.v) > eq_tol * mag) ++nev;
          weq = std::max(weq, std::fabs(to_double(rel)));
          if (abs(rel) > weq_mp) weq_mp = abs(rel);
          continue;
        }
        case 'Q': {
          if (!parse(rec.line, Line{l.p + 2, l.e}, 3L * n + 3)) continue;
          // number k is t_k (k <= n); n + 1 + 2 k and n + 2 + 2 k are Re z_k and Im z_k.  a = t + Re z and c = t - Re z, from
          // the exact sums and differences of the coefficients
          coef.resize((size_t)2 * n);
          Ball a, c;
          Mp ma, mc;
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
        // a statement about the numbers of the file alone: decided in fractions
        ExactBlock xb;
        if (exact_block(F, rec, n, false, xb)) {
          state = exact_psd(block_d(rec), xb.c.data()) >= 0 ? 1 : -1;
          if (state > 0 && rel < Mp(0)) rel = Mp(0);   // (the rounded slack of a record that holds may have come out below zero)
        }
      }
      // On the boundary: the two tests decide when the plain test leaves it open, or calls it violated and the directions
      // come from the equalities; one found satisfied is only listed, if its terms cancel at this y (the written y may not).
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
// A matrix file writes an equality v.z = 0 as SDPB does, as two 1 x 1 blocks v.z >= 0 and -v.z >= 0, found as in a native
// file.  With a unit normalisation they are solved, in fractions only, and substituted in every block in a second reading.
namespace pmp {

struct PairEqualities : BlockHook {
  int nf = 0, rank = 0;
  std::vector<int> epiv, efree;       // among the free variables of the file (all but the one that the normalisation fixes)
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
    std::vector<Mag> Aen((size_t)p * nf), cen(p);   // bounds of the new numbers against the file (HiProblem::err_ent)
    const Mag unit = cone::rounding_unit();
    std::vector<cone::Rat> xc(p);
    std::vector<char> have(p, 0);
    const Mag w = cone::rounding_unit() * (1.05 * (rank + 1 + cone::FILE_ROUNDINGS));
    bool reached = false, depends = false;
    long thin = LONG_MAX;
    cone::Rat x, coef, t;
    std::vector<Mag> pm(rank);
    for (int a = 0; a < p; ++a) {
      const Mp* row = &A[(size_t)a * n];
      bool in = false;
      for (int q = 0; q < rank; ++q) {
        pm[q] = mag_up(row[epiv[q]]);
        in = in || pm[q].m != 0;
      }
      if (!in) {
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
      // the coefficients: rounded, and in fractions where the rounded number is in doubt (as in cone::read_once)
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
          Aen[(size_t)a * nf + f] = cone::round_to(v, x) ? mag_up(v) * unit : Mag();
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

// The reader of matrix files as the driver calls it: read_blocks, the search for opposite 1 x 1 blocks and, if any, a second
// pass with their equalities substituted.  may_bound: false if no block may be taken for bounding (pmp::reduce_block).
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
  // The numbers of a 1 x 1 block: with a unit normalisation the constant (the number of the variable it fixes) and the
  // row; otherwise all as the row, with no constant.  false if one is not a plain decimal number.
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
  // the natural size of each variable for the pivots, as in cone::read_once; the two blocks of a pair do not count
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
  // (the two blocks of each pair, for the multipliers that the output folder in SDPB's layout gives them)
  for (const cone::Opposites::Pair& pr : opposite.pairs) R.eq_pairs.push_back({pr.first_place, pr.second_place});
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
