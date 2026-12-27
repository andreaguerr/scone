// SDPB matrix files of degree zero (every entry a constant): the reader (read_blocks) and the final check of a solution
// against the file (verify).  For both kinds of input: the problem in high precision (HiProblem), each block
// C_j + sum_k y_k M_jk >= 0 held as svec(sum_k y_k M_jk) = B_j (G_j Abar_j y), and the change of variables
// yt = Rp y with Abar = Q Rp that brings it to the solver's form (precondition).
#pragma once
#include <fcntl.h>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>
#include "decimal.hpp"
#include "mp.hpp"
#include "real.hpp"
#include "smallmat.hpp"
#include "groups.hpp"
#include "ortho_modular.hpp"
#include "syrk_tiles.hpp"

// A record, or a 1 x 1 block of a matrix file, that vanishes on some directions for every y (for every y that
// satisfies the equalities, if by_equalities).  The reader drops those directions; the final check verifies this at
// the y that it is given.
struct OnBoundary {
  long line = 0;                // index of the record's first line; for a matrix file, the number of the block
  bool by_equalities = false;
  std::vector<int> keep;        // indices of the record's matrix that the solver keeps, increasing
  // For every other index j, increasing, one coefficient per kept index i:
  // e_j - sum_i null[.] e_i is a direction on which the matrix vanishes.
  std::vector<Mp> null;
};

// The signature of a record, for the search of opposite pairs: a hash of the signs and zeros of its numbers relative
// to the first nonzero one, whose sign is its side.  A record and a negative multiple of it get one value and
// opposite sides.
struct Signature {
  unsigned long long plus, minus;
  int side = 0;
  explicit Signature(unsigned long long seed) : plus(seed), minus(seed) {}
  void add(const Mp& x) {
    const int s = mpfr_zero_p(x.v) ? 0 : (mpfr_sgn(x.v) > 0 ? 1 : -1);
    if (side == 0) side = s;
    plus = (plus + (unsigned long long)(2 + s)) * 0x9E3779B97F4A7C15ULL;
    plus ^= plus >> 29;
    minus = (minus + (unsigned long long)(2 - s)) * 0x9E3779B97F4A7C15ULL;
    minus ^= minus >> 29;
  }
  unsigned long long value() const { return side > 0 ? plus : minus; }
};

// The sizes of the numbers that precondition() hands to the iteration, as floor(log2), with their blocks.
// t = (largest constant of a block) / (largest row of the block).  The scale that a block shows is the largest
// sigma with sigma r_ii <= c_ii, sigma r_ik <= sqrt(c_ii c_kk), and sigma r_ik^2 <= c_ii r_kk where only c_ii is there
// (c: the constants; r: the sizes of the entries as functions of the new variables, where they have rows).  A scale
// common to all blocks is divided out (shift); weak, strong and loose show constraints too far apart for one common
// factor (out_of_range()).
struct Scales {
  long shift = 0;               // the new variables were divided by 2^shift, a scale that all blocks agree on
  bool have = false;            // lo and hi exist: some block has both a constant and a row
  long lo = 0, hi = 0;          // floor(log2 t) of the smallest and of the largest t (after the shift)
  long lo_block = -1, hi_block = -1;
  // the smallest scale that a block shows (floor(log2), after the shift) and its block; shown: some block shows one
  bool shown = false;
  long scale = 0, scale_block = -1;
  // weak: floor(log2) of the largest entry of the column where that is smallest; strong: of the largest entry
  long weak = 0, weak_block = -1, strong = 0, strong_block = -1;
  // loose: floor(log2) of the largest weight with which a constant bounds the column where that is smallest (weights
  // r / c on a diagonal, r / sqrt(c_ii c_kk) between two constants, r^2 / c next to one, from exponents); its block
  long loose = 0, loose_block = -1;
  static constexpr long AGREE = 64;   // the margin, in bits, by which all blocks must agree on a scale
  // how far apart, in bits, the scales of a file may lie for the exact products to be kept (far_apart)
  static constexpr long FAST = 40;
  // the squares of the sizes and their inverses must be doubles, with a margin for the sums of the iteration
  static constexpr long RANGE = 480;
  // loose: 2^-LOOSEST squared is the smallest normal double; no margin, the column has unit size through another row
  static constexpr long LOOSEST = 511;
  bool out_of_range() const { return (weak_block >= 0 && (weak < -RANGE || strong > RANGE)) || (loose_block >= 0 && loose < -LOOSEST); }
  // An estimate, from exponents, of how far the feasible set extends in the solver's variables along the direction
  // bounded least: 2^-loose, or 1.  It depends on the axes: not a bound on the feasible set.
  double reach() const { return loose_block >= 0 && loose < 0 ? std::ldexp(1.0, (int)std::min<long>(-loose, 1023)) : 1.0; }
};

// What far_apart() finds: the measure of Scales that stands too far, its block and bits; `other`: the opposite end.
struct Apart {
  enum What {
    nothing,
    constants,   // a block whose constants are 2^bits times its rows (hi)
    rows,        // a block whose rows are 2^bits times its constants (lo)
    common,      // the file as a whole is far from scale one: every block shows a scale of 2^bits or more (bits > 0),
                 // or every block has its rows 2^-bits or more above its constants (bits < 0); block: the one nearest to one
    narrow,      // a block that shows a scale of 2^-bits: its rows outgrow its constants beyond that (scale)
    row,         // a single row that is 2^bits times the constants of its block (strong)
    weak,        // a direction that no block sees above 2^-bits (weak)
    loose        // a direction that no block with constants bounds above 2^-bits (loose)
  };
  struct End {
    What what = nothing;
    long bits = 0, block = -1;
  } far, other;
};

// The fingerprint of a block: 128 bits of its text in the input file (two streams of multiplications and rotations as in
// MurmurHash3, which is in the public domain).  By it --hot-start finds the blocks of an earlier run's file in the file of
// this run: two blocks with the same text have the same print, and two texts of a real file never share one by chance.
struct BlockPrint {
  unsigned long long a = 0, b = 0;
  bool operator==(const BlockPrint& o) const { return a == o.a && b == o.b; }
  bool operator<(const BlockPrint& o) const { return a < o.a || (a == o.a && b < o.b); }
};
inline BlockPrint print_of_text(const char* p, size_t n) {
  typedef unsigned long long u64;
  const u64 c1 = 0x87c37b91114253d5ULL, c2 = 0x4cf5ad432745937fULL;
  auto rot = [](u64 v, int k) { return (v << k) | (v >> (64 - k)); };
  auto mix = [](u64 k) { k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33; return k; };
  u64 h1 = 0x9e3779b97f4a7c15ULL, h2 = 0xd1b54a32d192ed03ULL, k[2];
  for (size_t i = 0; i < n; i += 16) {
    k[0] = k[1] = 0;
    memcpy(k, p + i, std::min<size_t>(16, n - i));
    k[0] *= c1; k[0] = rot(k[0], 31); k[0] *= c2; h1 ^= k[0]; h1 = rot(h1, 27); h1 += h2; h1 = h1 * 5 + 0x52dce729;
    k[1] *= c2; k[1] = rot(k[1], 33); k[1] *= c1; h2 ^= k[1]; h2 = rot(h2, 31); h2 += h1; h2 = h2 * 5 + 0x38495ab5;
  }
  h1 ^= n; h2 ^= n; h1 += h2; h2 += h1; h1 = mix(h1); h2 = mix(h2); h1 += h2; h2 += h1;
  return BlockPrint{h1, h2};
}
inline bool keep_prints = false;   // set by the driver (--save-start, --hot-start): the readers fill HiProblem::print

struct HiProblem {
  int n = 0;        // free variables
  int nz = 0;       // variables in the PMP file (n + 1)
  int inorm = -1;   // PMP variable eliminated through the normalization
  bool unit_norm = true;
  long m = 0;       // total reduced rows
  long nblk = 0;
  long ptot = 0;
  std::vector<int> d, r;
  std::vector<long> offR, offS, offB;
  std::vector<BlockPrint> print;   // per block, the print of its text (empty without keep_prints)
  std::vector<Mp> Q;    // m x n, column-major.  Abar before precondition(), Q after
  // yt = Rp y with Abar = Q Rp.  precondition() keeps Rp (Basis::R, Gram-Schmidt) or Tp = Rp^-1 (Basis::T, the exact
  // products), never both, and never inverts one to get the other (slow at this precision, and it loses digits).
  enum class Basis { none, R, T };
  Basis basis = Basis::none;
  std::vector<Mp> Rp;   // n x n upper triangular, row-major
  std::vector<Mp> Tp;   // n x n upper triangular, row-major
  struct Ortho {
    bool fast = false;         // the exact modular products ran and certified their result
    int groups = 0;            // ... for this many groups of unknowns that no row links, one after the other (0: not looked for)
    std::vector<int> group_sizes;   // the unknowns of each, in the order of their first ones (more than one group)
    double seconds = 0;        // wall-clock, a failed attempt of the fast routine included
    double fast_seconds = 0;   // of which in the fast routine
    std::string why_gs;        // if !fast: why Gram-Schmidt ran; empty if it was asked for (--ortho gs)
    // scales too far apart for the fast route: kept under --ortho fast, otherwise precondition() returns rows_again
    Apart apart;
    std::string developer;
    // What one computation of the exact products found in a run with OrthoChoice::keep (see "the larger limit").
    struct Keep {
      bool eligible = false;      // the exact products certified their result in an eligible run: what follows is set
      int t_bits = 72;            // bits after the binary point of their triangular matrix (72; 120 in a second computation)
      long zeros_must = 0;        // Z: entries of that matrix above its diagonal that must be zero (-1: no memory for the count)
      long zeros_lost = 0;        // C: of them, those that are not zero (-1: no memory for the count)
      double zeros_seconds = 0;
      bool measured = false;      // the product of the rows with themselves in double-double gave a bound (taken only if C is 0)
      double mix_bits = 0;        // B: the columns of the rows are orthonormal to 2^-B (-log2 of RowMixing::col)
      double seconds = 0;         // the time of that measure
      long limit = 0;             // L: the whole bits of B less ORTHO_KEEP_MARGIN (set with `measured`)
      long wide_limit = 0;        // the limit that a measure which sees nothing gives for a problem of these sizes
      bool judged = false;        // the scales were compared with L: `spread` and `by_default` are set
      long spread = 0;            // S: on these rows the scales of the file lie 2^spread apart
      Apart::End above, below;    // the two measures that give S, which is the sum of their bits (scale_ends)
      Apart by_default;           // what the first limit finds on these rows (far_apart)
      std::string gave_up;        // of a second computation that could not certify its result: why (`eligible` is then false)
    };
    Keep keep;
    int beyond = 0;               // 72 or 120: these exact products are kept beyond their first limit, with that many bits
  } ortho;
  // precondition() returned out_of_reach: the block that holds a number it cannot take (-1: the
  // objective) and the exponent of that number.
  long reach_block = -1, reach_exp = 0;
  std::vector<Mp> B;    // per block p x r, row-major
  std::vector<Mp> c;    // per block p (packed constant matrix)
  std::vector<Mp> b;    // objective, original variables
  std::vector<Mp> bt;   // objective in the solver's variables, Rp^-T b
  Mp obj_const;
  // The blocks of the inner product of the change of variables come first: nblk_metric blocks, m_metric rows (0 and 0:
  // all rows).  --metric unitarity: the bounding blocks; --metric all: every block.
  long nblk_metric = 0, m_metric = 0, n_null_dirs = 0;
  // widened: metric_over_all_rows() widened the inner product of a matrix file to all rows; the blocks that its reader
  // took for bounding are the first nblk_bounding, with m_bounding rows.
  bool widened = false;
  // weighted: weigh_rows() gave the rows weights of their own in the inner product (which then has no radius), from
  // 2^-weight_lo to 2^-weight_hi.  nblk_framed: the first blocks of a matrix file, whose rows are in the frame in which
  // their block bounds the unknowns.
  bool weighted = false;
  long nblk_framed = 0;
  long nblk_two_sided = 0;    // the first blocks, which bound the size of what they hold (discs, unitarity, frames): the others are only positive
  bool unframed = false;      // no block of the file bounds the unknowns: the unit maps in Ginv are those of weigh_rows()
  long weight_lo = 0, weight_hi = 0;
  std::vector<char> raised;   // per row, 1: it entered at a size below that of the constants of its block, or its block has none
  long lone_rows = 0;         // set by precondition(): raised rows that carry more than LONE_ROW of a direction alone
  long lone_undone = 0;       // the same count where precondition() took the weights back itself (pmp::by_groups)
  std::vector<long> weight_exp;   // per row the exponent e of weigh_rows(), which divided it by 2^e
  long nblk_bounding = 0, m_bounding = 0;
  // Two feasible points are at most `radius` apart in the solver's variables: 2 sqrt(sum d^2) over the bounding blocks,
  // each PSD with trace d in its metric frame.  Only for an inner product over bounding rows alone; 0 if unknown.
  double radius = 0;
  std::vector<long> orig;      // index in the input file of each kept block
  std::vector<Mp> Ginv;        // per block of the metric r x r: block rows = Ginv * metric rows (the unit matrix where
                               // the block enters the metric with its own rows)
  std::vector<long> offG;
  Scales scales;
  // per block, the diagonal D of the congruence that precondition() applied: the solver holds D S D, S as read
  std::vector<std::vector<Mp>> dscale;
  long n_const_blocks = 0, n_const_violated = 0, n_reduced = 0, rows_saved = 0;
  // matrix files: constant blocks whose sign the precision does not decide; the first violated and the first undecided
  // constant block (numbers in the file, from 0; -1: none)
  long n_const_undecided = 0, const_violated = -1, const_undecided = -1;
  // (const_violated became constant only once the equalities of opposite pairs were substituted: for the message)
  bool const_violated_by_equalities = false;
  double cond_estimate = 0;
  // Equalities that the reader eliminated (a native file's; for a matrix file, those of opposite pairs, its variables
  // counted without the one that the normalisation fixes).  With n_full > 0 there are n_full variables, n of them free:
  //   y_file[efree[f]] = y[f],   y_file[epiv[p]] = eh0[p] + sum_f eH[p*n + f] y[f].
  int n_full = 0;
  std::vector<int> efree, epiv;
  std::vector<Mp> eh0, eH;
  // Bounds on what the rounding of the elimination does to a substitution, for numbers x of the file:
  // x_f + sum_p x_p eH[p*n + f] is off by sum_p |x_p| eHw[p*n + f] plus the rounding of that sum itself, and
  // sum_p x_p eh0[p] by sum_p |x_p| eh0w[p].
  std::vector<Mag> eHw, eh0w;
  long n_eq = 0, n_eq_dependent = 0;
  std::vector<OnBoundary> boundary;   // sorted by line
  // matrix files: the pairs of opposite 1 x 1 blocks read as equalities, by their numbers in the file (from 0)
  std::vector<std::pair<long, long>> eq_pairs;
  std::vector<std::string> notes;     // what the reader dropped, removed or neglected: for the report
  // native file read with the metric of the norm-bounded blocks: bound on the distance between two
  // feasible points in that metric (src/cone.hpp); 0 otherwise
  double native_diam = 0;
  // For the certificate: ||A u||^2 >= sig2 |u|^2 (||.||: the trace norm on the blocks), from "frame 0", the blocks
  // before they are brought to unit size, where Q^T Q = 1 to within dev and ||A0 u||^2 >= wmin (1 - dev) |u|^2.  The
  // multipliers go to frame 0 through scale_j: D_j times 2^h, the rows being 2^shift Q with shift = 2 h + odd (sig2
  // carries 4^odd).
  struct Frame {
    bool ok = false;           // frame 0 exists and sig2 is established
    // sig2 is small only because of the weights of the rows (weigh_rows): the floor under the rows as the solver holds
    // them (Ipm::rows_floor) is taken in its place where it can be established
    bool weak = false;
    Mp sig2;                   // sigma^2 >= sig2 > 0
    std::vector<Mp> scale;     // per block, its d numbers scale_j (block j at off[j])
    std::vector<long> off;
    double dev = 0, wmin = 0;
    std::string why;           // if !ok: what stood in the way
  } frame;
  // row_err[i]: a bound, in the 2-norm, on how far row i of Q as held is from the row of the file in the solver's
  // variables: the error of the change of variables (rel0 of the row) plus what the reader handed on, carried through
  // every block operation.
  std::vector<Mag> row_err;
  double rows_rel = 0;         // log2 of rel0, the relative part of row_err, for the report
  double tri_cond = 0;         // Gram-Schmidt: log2 of || |R| |R^-1| ||_F (0 with the exact products)
  // How far the numbers that a reader hands on are from the file's: err_row (m x n, column-major like Q) for Abar and
  // err_ent (ptot x n) for the entries B G Abar, as ceil(log2) of a bound (ERR_EXACT: exact); c_err, b_err and
  // obj_const_err as magnitudes.  precondition() turns err_row and err_ent into row_err, row_in (the reader's part of
  // row_err) and ent_err in the solver's variables, and frees them.  tau_k: the 2-norm of row k of Tp = Rp^-1 (an
  // error d in coefficient k is at most d tau_k there).  kappa: the rounding of y = Tp yt moves the point by at most
  // 2 (n + 2) 2^-prec kappa |yt|.
  static constexpr int32_t ERR_EXACT = INT32_MIN;
  std::vector<int32_t> err_row, err_ent;
  std::vector<Mag> c_err, b_err;
  Mag obj_const_err;
  std::vector<Mag> row_in, ent_err, tau;
  Mag kappa;
  // matrix files: the block whose reduction leaves most of an entry (red_bits: log2 of that part, relative); -1: none
  long red_block = -1, red_bits = 0;
};
// a bound as the exponent that HiProblem::err_row and err_ent keep: the smallest power of two that is not below it
inline int32_t err_exp(const Mag& a) {
  if (a.m == 0) return HiProblem::ERR_EXACT;
  if (a.e >= (long)INT32_MAX) return INT32_MAX;
  if (a.e <= (long)INT32_MIN + 1) return INT32_MIN + 1;
  return (int32_t)a.e;   // (a = m 2^e with m in [0.5, 1): at most 2^e)
}
inline Mag err_mag(int32_t e) { return e == HiProblem::ERR_EXACT ? Mag() : mag_2exp((long)e); }

namespace pmp {

struct Span { const char* p; int len; };
// quiet: an error is thrown (ParseStop) and not printed; the text is then parsed again by a cursor that prints it
struct Cur { const char* p; const char* e; const char* base; bool quiet = false; };
struct ParseStop {};

[[noreturn]] inline void fail(const Cur& c, const char* msg) {
  if (c.quiet) throw ParseStop();
  fprintf(stderr, "PMP parse error at byte %ld: %s\n", (long)(c.p - c.base), msg);
  end_now(1);
}
inline void ws(Cur& c) { while (c.p < c.e && (unsigned char)*c.p <= ' ') ++c.p; }
inline void expect(Cur& c, char ch) {
  ws(c);
  if (c.p >= c.e || *c.p != ch) {
    char msg[64];
    snprintf(msg, sizeof msg, "expected '%c'", ch);
    fail(c, msg);
  }
  ++c.p;
}
inline bool peek(Cur& c, char ch) { ws(c); return c.p < c.e && *c.p == ch; }
inline Span str(Cur& c) {
  expect(c, '"');
  const char* s = c.p;
  for (;;) {
    c.p = decimal::digits_end(c.p, c.e);
    if (c.p >= c.e || *c.p == '"') break;
    if (*c.p == '\\') ++c.p;
    ++c.p;
  }
  if (c.p >= c.e) fail(c, "unterminated string");
  Span r{s, (int)(c.p - s)};
  ++c.p;
  return r;
}
inline Span num(Cur& c) {
  ws(c);
  if (c.p < c.e && *c.p == '"') return str(c);
  const char* s = c.p;
  while (c.p < c.e && (isdigit((unsigned char)*c.p) || *c.p == '+' || *c.p == '-' || *c.p == '.' ||
                       *c.p == 'e' || *c.p == 'E'))
    ++c.p;
  if (c.p == s) fail(c, "expected a number");
  return Span{s, (int)(c.p - s)};
}
inline void skip(Cur& c) {
  ws(c);
  if (c.p >= c.e) fail(c, "unexpected end of file");
  char ch = *c.p;
  if (ch == '"') { str(c); return; }
  if (ch == '{' || ch == '[') {
    int depth = 0;
    while (c.p < c.e) {
      char x = *c.p;
      if (x == '"') { str(c); continue; }
      if (x == '{' || x == '[') ++depth;
      else if (x == '}' || x == ']') {
        if (--depth == 0) { ++c.p; return; }
      }
      ++c.p;
    }
    fail(c, "unterminated array/object");
  }
  while (c.p < c.e && *c.p != ',' && *c.p != '}' && *c.p != ']') ++c.p;
}
inline bool key_is(Span s, const char* k) { return (int)strlen(k) == s.len && memcmp(s.p, k, s.len) == 0; }
// A number of the file into x, rounded to nearest; returns whether that rounding changed it.
inline bool set_span(Mp& x, Span s, std::string& buf) {
  const int quick = decimal::read(x.v, s.p, s.p + s.len);
  if (quick >= 0) return quick != 0;
  buf.assign(s.p, s.len);
  char* end;
  const int inexact = mpfr_strtofr(x.v, buf.c_str(), &end, 10, MPFR_RNDN);
  if (buf.empty() || *end != '\0' || !mpfr_number_p(x.v)) {   // also rejects nan / inf
    fprintf(stderr, "PMP parse error: bad number '%s'\n", buf.c_str());
    end_now(1);
  }
  return inexact != 0;
}
inline Ball ball_span(Span s, std::string& buf) {
  Ball b;
  ball_rounded(b, set_span(b.v, s, buf));
  return b;
}
// Decided on the number itself, not on a double, in which 1e-400 is zero.
inline bool span_is_zero(Span s) {
  Mp x;
  std::string buf;
  const bool rounded = set_span(x, s, buf);
  return mpfr_zero_p(x.v) && !rounded;   // (a zero that was rounded is a number too small to hold: not zero)
}
// The same for a quiet cursor: a text that decimal::read does not decide, which may be no number, stops the parse.
inline bool span_is_zero(const Cur& c, Span s) {
  if (!c.quiet) return span_is_zero(s);
  Mp x;
  const int read = decimal::read(x.v, s.p, s.p + s.len);
  if (read < 0) throw ParseStop();
  return mpfr_zero_p(x.v) && read == 0;
}

// Is a symmetric d x d matrix (M, packed, destroyed) PSD?  +1 yes, -1 no, 0 the precision does not decide.  By
// sm::psd_sign, with error bounds; not sm::min_eig, whose sweeps stop relative to the largest diagonal entry (it takes
// [[1e300, 2], [2, 1e-300]] for PSD).  *rel: the pivot that decided over the largest diagonal entry, negative for -1.
inline int block_sign(int d, Ball* M, Mp* rel) {
  Mp dmax(0), piv;
  for (int i = 0; i < d; ++i) {
    const Mp v = abs(M[pk(i, i)].v);
    if (v > dmax) dmax = v;
  }
  const int sign = sm::psd_sign(d, M, &piv);
  *rel = mpfr_zero_p(dmax.v) ? Mp(0) : piv / dmax;
  if (sign < 0 && !(*rel < Mp(0))) *rel = Mp(-1);   // (not semidefinite, with nothing to compare the violation with)
  return sign;
}
// the same for entries val known to within err (nullptr: known exactly)
inline int block_sign(int d, const Mp* val, const Mp* err, Mp* rel) {
  std::vector<Ball> M(pdim(d));
  for (int a = 0; a < pdim(d); ++a) {
    M[a].v = val[a];
    if (err) M[a].e = err[a];
  }
  return block_sign(d, M.data(), rel);
}

// A floor *lo > 0 under the smallest eigenvalue of every matrix inside the balls M (packed); false if none is shown:
// tau = 1 / tr(X^-1), halved up to 8 times, until sm::psd_sign proves M - tau PSD.
inline bool eig_floor(int d, const Ball* M, Mp* lo) {
  if (d == 1) {
    Mp t;
    mpfr_sub(t.v, M[0].v.v, M[0].e.v, MPFR_RNDD);
    if (!(t > Mp(0))) return false;   // (also when it is not a number)
    *lo = t;
    return true;
  }
  std::vector<Mp> F((size_t)d * d), Li((size_t)d * d);
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) { F[(size_t)i * d + j] = M[pk(i, j)].v; F[(size_t)j * d + i] = M[pk(i, j)].v; }
  if (!sm::chol<Mp>(d, F.data())) return false;
  sm::tri_inv<Mp>(d, F.data(), Li.data());
  Mp tr(0);
  for (size_t a = 0; a < (size_t)d * d; ++a) tr += Li[a] * Li[a];
  if (!mpfr_number_p(tr.v) || !(tr > Mp(0))) return false;
  Mp tau = Mp(1) / tr;
  if (!mpfr_number_p(tau.v) || !(tau > Mp(0))) return false;
  std::vector<Ball> T(pdim(d));
  Mp piv;
  for (int k = 0; k < 8; ++k) {
    mpfr_mul_2si(tau.v, tau.v, -1, MPFR_RNDD);
    for (int a = 0; a < pdim(d); ++a) T[a] = M[a];
    const Ball shift(tau);
    for (int i = 0; i < d; ++i) T[pk(i, i)] = T[pk(i, i)] - shift;
    if (sm::psd_sign(d, T.data(), &piv) > 0) { *lo = tau; return true; }
  }
  return false;
}
// sqrt of a magnitude, rounded upwards
inline Mag mag_sqrt(const Mag& a) {
  if (a.m == 0) return Mag();
  const bool odd = (a.e % 2) != 0;
  const long e = odd ? a.e + 1 : a.e;
  return mag_make(std::sqrt(odd ? 0.5 * a.m : a.m) * (1.0 + 0x1p-50), e / 2);
}

struct RawBlock {
  int d = 0;
  const char* begin = nullptr;
  BlockPrint print;              // of the text of the block, from begin on (with keep_prints)
  std::vector<Span> ent;         // lower triangle, packed order, nz spans per entry
  // the keys of the block other than "polynomials", with the text of their values
  std::vector<std::pair<Span, Span>> keys;
};
struct RedBlock {
  int d = 0, r = 0;
  bool bounding = false;   // has a constant-trace frame (reduce_block): its rows are metric rows
  long orig = -1;          // index of the block in the input file
  BlockPrint print;        // RawBlock::print
  std::vector<Mp> Ginv;    // r x r: (block rows) = Ginv (metric rows), bounding blocks only
  std::vector<Mp> Abar;    // r x n
  std::vector<Mp> B;       // p x r
  std::vector<Mp> c;       // p
  // A 1 x 1 block, for the search of pairs of opposite blocks: the signature of its numbers and its side (0: none).
  unsigned long long sig = 0;
  int side = 0;
  // settled, set by BlockHook::substitute: +1 constant and holds; +2 a 1 x 1 block that vanishes where the
  // equalities hold; +3 one of the two blocks of a pair; -1 constant and violated.  refused, not empty: the run stops
  // with this message.
  int settled = 0;
  std::string refused;
  // For HiProblem::err_ent and c_err: per entry and variable, the bound on |B G Abar - the file's| as an exponent
  // (p x n; empty for a constant block), and one per constant.  red_bits: log2 of the largest part that the reduction
  // leaves of an entry, relative to the entry.
  std::vector<int32_t> err;
  std::vector<Mag> cerr;
  long red_bits = LONG_MIN;
};

// The substitution of the equalities that pairs of opposite 1 x 1 blocks state, before the blocks are reduced
// (implemented in src/cone.hpp, in exact arithmetic).
struct BlockHook {
  virtual ~BlockHook() {}
  // the variables that are left
  virtual int columns() const = 0;
  // Block `number` of the file: constants c (p) and coefficients A (p x n) of the free variables of the file.  On
  // return A has columns() columns and out.settled or out.refused may be set; cerr and Aerr, their bounds, are kept
  // up to date.
  virtual void substitute(long number, const RawBlock& rb, int nz, int inorm, std::vector<Mp>& c, std::vector<Mp>& A, int& n, RedBlock& out,
                          std::vector<Mag>& cerr, std::vector<Mag>& Aerr) const = 0;
};
// what read_blocks keeps of a 1 x 1 block for that search
struct Single {
  long number;
  size_t offset;        // the byte at which the block begins in the file
  unsigned long long sig;
  int side;
};

inline void parse_matrix(Cur& c, RawBlock& rb, int nz) {
  static const char zero[] = "0";
  rb.ent.clear();
  expect(c, '[');
  int row = 0, d = -1;
  while (true) {
    expect(c, '[');
    int col = 0;
    while (true) {
      expect(c, '[');
      int k = 0;
      while (true) {
        Span v{zero, 1};
        if (peek(c, '[')) {
          ++c.p;
          if (!peek(c, ']')) {
            v = num(c);
            while (peek(c, ',')) {
              ++c.p;
              Span hi = num(c);
              if (!span_is_zero(c, hi)) fail(c, "polynomial of degree > 0: only degree-0 (sampled) programs are supported");
            }
          }
          expect(c, ']');
        } else {
          v = num(c);
        }
        if (col <= row) rb.ent.push_back(v);
        ++k;
        if (peek(c, ',')) { ++c.p; continue; }
        expect(c, ']');
        break;
      }
      if (k != nz) fail(c, "matrix entry with the wrong number of variables");
      ++col;
      if (peek(c, ',')) { ++c.p; continue; }
      expect(c, ']');
      break;
    }
    if (d < 0) d = col;
    else if (col != d) fail(c, "ragged matrix");
    ++row;
    if (peek(c, ',')) { ++c.p; continue; }
    expect(c, ']');
    break;
  }
  if (row != d) fail(c, "non-square matrix");
  rb.d = d;
}

inline void parse_block(Cur& c, RawBlock& rb, int nz) {
  ws(c);
  rb.begin = c.p;
  expect(c, '{');
  bool got = false;
  rb.keys.clear();
  while (true) {
    Span k = str(c);
    expect(c, ':');
    if (key_is(k, "polynomials")) { parse_matrix(c, rb, nz); got = true; }
    else {
      ws(c);
      const char* value = c.p;
      skip(c);
      rb.keys.push_back({k, Span{value, (int)std::min<long>((long)(c.p - value), INT_MAX)}});
    }
    if (peek(c, ',')) { ++c.p; continue; }
    expect(c, '}');
    break;
  }
  if (!got) fail(c, "block without \"polynomials\"");
  if (keep_prints) rb.print = print_of_text(rb.begin, (size_t)(c.p - rb.begin));
}

// Where the blocks of the array begin, found by all threads in one pass over its text.  The text is cut in pieces; of a
// piece one learns without knowing what stands before it: the number of its quotes, and for both states in which it may begin
// (outside a string, inside one) by how much it changes the depth of the brackets, the lowest depth that a closing bracket
// leaves, and where a { stands at which depth.  Then
// the pieces are put together in order.  ok false: a backslash, or an array that does not end; skip() goes over it then.
#ifndef SCONE_PMP_PIECE
#define SCONE_PMP_PIECE (1L << 22)   // bytes; a small value is for the tests of this code
#endif
struct BlockIndex {
  bool ok = false;
  std::vector<const char*> start;   // the { of every object that stands in the array itself, in order
  const char* close = nullptr;      // the ] of the array

  // c stands at the array; if ok, on return it stands behind it, where skip(c) would leave it
  void find(Cur& c) {
    ok = false;
    start.clear();
    ws(c);
    if (c.p >= c.e || *c.p != '[') return;
    const char* const open = c.p;
    const long PIECE = SCONE_PMP_PIECE, total = (long)(c.e - open), np = (total + PIECE - 1) / PIECE;
    struct Brace { const char* at; long depth; };
    struct Piece { bool odd = false, backslash = false; long change[2] = {0, 0}, lowest[2] = {LONG_MAX / 2, LONG_MAX / 2}; std::vector<Brace> brace[2]; };
    std::vector<Piece> piece((size_t)np);
#pragma omp parallel for schedule(dynamic, 1)
    for (long i = 0; i < np; ++i) {
      Piece local;                  // (written once at the end: no two threads in one cache line)
      const char* p = open + i * PIECE;
      const char* const e = open + std::min(total, (i + 1) * PIECE);
      int in = 0;                   // which of the two states applies here, if the piece begins outside a string
      while (p < e) {
        const char ch = *p;
        if (decimal::digit(ch)) { p = decimal::digits_end(p, e); continue; }
        if (ch == '"') in ^= 1;
        else if (ch == '\\') { local.backslash = true; break; }
        else if (ch == '{' || ch == '[') {
          if (ch == '{') local.brace[in].push_back(Brace{p, local.change[in]});
          ++local.change[in];
        } else if (ch == '}' || ch == ']') local.lowest[in] = std::min(local.lowest[in], --local.change[in]);
        ++p;
      }
      local.odd = in != 0;
      piece[(size_t)i] = std::move(local);
    }
    long depth = 0;
    int state = 0;
    for (long i = 0; i < np; ++i) {
      const Piece& q = piece[(size_t)i];
      if (depth + q.lowest[state] <= 0) {   // (the lowest depth behind a closing bracket) the array ends in this piece
        const char* p = open + i * PIECE;
        const char* const e = open + std::min(total, (i + 1) * PIECE);
        for (; p < e; ++p) {
          if (*p == '\\') return;
          if (*p == '"') { state ^= 1; continue; }
          if (state) continue;
          if (*p == '{' && depth == 1) start.push_back(p);
          if (*p == '{' || *p == '[') ++depth;
          else if ((*p == '}' || *p == ']') && --depth == 0) { close = p; break; }
        }
        if (p >= e || *p != ']') return;
        c.p = close + 1;
        ok = true;
        return;
      }
      if (q.backslash) return;
      for (const Brace& b : q.brace[state])
        if (depth + b.depth == 1) start.push_back(b.at);
      depth += q.change[state];
      state ^= q.odd ? 1 : 0;
    }
  }
};

// The next blocks of the array into batch[0], batch[1], ...: at most `most`; returns their number.  With an index of the
// array they are parsed by all threads, quietly; the first block that does not parse, or behind which there is no comma and
// next block, is parsed again from its first byte in the order of the file, as every block is without an index: what is
// printed then is what is printed without the threads.
struct BlockReader {
  BlockIndex index;
  Cur c{nullptr, nullptr, nullptr};
  bool done = false;
  size_t next = 0;                  // the block to come, in index.start

  void open(const char* array, const char* end, const char* base) {
    c = Cur{array, end, base};
    expect(c, '[');
    done = peek(c, ']');
    next = 0;
    if (done || index.start.empty() || c.p != index.start[0]) index.ok = false;
  }
  int read(std::vector<RawBlock>& batch, int most, int nz) {
    int nb = 0;
    if (done) return 0;
    if (index.ok) {
      const std::vector<const char*>& start = index.start;
      const int want = (int)std::min<size_t>((size_t)most, start.size() - next);
      std::vector<char> good((size_t)want, 0);
#pragma omp parallel for schedule(dynamic, 4)
      for (int i = 0; i < want; ++i) {
        Cur q{start[next + i], c.e, c.base, true};
        try {
          parse_block(q, batch[i], nz);
          ws(q);
          if (next + i + 1 == start.size()) good[i] = q.p == index.close;
          else if (peek(q, ',')) { ++q.p; ws(q); good[i] = q.p == start[next + i + 1]; }
        } catch (const ParseStop&) {}
      }
      while (nb < want && good[nb]) ++nb;
      next += (size_t)nb;
      if (nb == want) {
        if (next == start.size()) done = true;
        return nb;
      }
      index.ok = false;             // block nb of the batch, and what follows it, in the order of the file
      c.p = start[next];
    }
    while (nb < most && !done) {
      parse_block(c, batch[nb++], nz);
      if (peek(c, ',')) ++c.p;
      else { expect(c, ']'); done = true; }
    }
    return nb;
  }
};

inline void parse_num_array(Cur& c, std::vector<Span>& out) {
  expect(c, '[');
  if (peek(c, ']')) { ++c.p; return; }
  while (true) {
    out.push_back(num(c));
    if (peek(c, ',')) { ++c.p; continue; }
    expect(c, ']');
    break;
  }
}

// With a normalisation that is not a unit vector a coefficient is e_k - n_k e_i / n_i.  Where the two terms cancel, the
// rounded result can be rounding (0 for 1e-240, 1e-231 for 0): a coefficient not DOUBT_BITS above its bound is
// computed again in fractions from the decimal text of the file (exact_reduced).

// A decimal number of the file (sign, digits, optional point and exponent) as a fraction; false for another form, or
// for a decimal exponent beyond about `reach` in size.
inline bool span_fraction(Span s, mpq_t out, long reach = 20000) {
  const char* p = s.p;
  const char* const e = s.p + s.len;
  bool negative = false;
  if (p < e && (*p == '-' || *p == '+')) { negative = *p == '-'; ++p; }
  std::string digits;
  long exp10 = 0;
  bool point = false;
  for (; p < e; ++p) {
    if (*p >= '0' && *p <= '9') { digits += *p; if (point) --exp10; }
    else if (*p == '.' && !point) point = true;
    else break;
  }
  if (digits.empty()) return false;
  if (p < e && (*p == 'e' || *p == 'E')) {
    ++p;
    bool down = false;
    if (p < e && (*p == '-' || *p == '+')) { down = *p == '-'; ++p; }
    if (p >= e) return false;
    long v = 0;
    for (; p < e; ++p) {
      if (*p < '0' || *p > '9' || v > 100000000L) return false;
      v = 10 * v + (*p - '0');
    }
    exp10 += down ? -v : v;
  }
  if (p != e || labs(exp10) > reach + (long)digits.size()) return false;
  if (mpz_set_str(mpq_numref(out), digits.c_str(), 10) != 0) return false;
  if (negative) mpz_neg(mpq_numref(out), mpq_numref(out));
  mpz_set_ui(mpq_denref(out), 1);
  mpz_t power;
  mpz_init(power);
  mpz_ui_pow_ui(power, 10, (unsigned long)labs(exp10));
  if (exp10 >= 0) mpz_mul(mpq_numref(out), mpq_numref(out), power);
  else { mpz_set(mpq_denref(out), power); mpq_canonicalize(out); }
  mpz_clear(power);
  return true;
}
// e_k - n_k e_i / n_i from the decimal numbers of the file, in fractions.  0: not to be had (see span_fraction);
// 1: it is zero exactly, and val is set to zero; 2: it is not, and val is the number rounded once.
inline int exact_reduced(Span ek, Span nk, Span ei, Span ni, Mp& val) {
  mpq_t a, b, c, d;
  mpq_inits(a, b, c, d, (mpq_ptr) nullptr);
  int found = 0;
  if (span_fraction(ek, a) && span_fraction(nk, b) && span_fraction(ei, c) && span_fraction(ni, d) && mpq_sgn(d) != 0) {
    mpq_mul(b, b, c);
    mpq_div(b, b, d);
    mpq_sub(a, a, b);
    if (mpq_sgn(a) == 0) { mpfr_set_zero(val.v, 1); found = 1; }
    else { mpfr_set_q(val.v, a, MPFR_RNDN); found = 2; }
  }
  mpq_clears(a, b, c, d, (mpq_ptr) nullptr);
  return found;
}
const long DOUBT_BITS = 64;
inline bool in_doubt(const Mp& v, const Mag& bound) {
  if (bound.m == 0) return false;
  return mpfr_zero_p(v.v) || cmp_abs(v, mag_shift(bound, DOUBT_BITS)) < 0;
}

// Reduce one block.  tolbits: a row whose residual is below 2^-tolbits of its own norm counts as dependent.
// may_bound false: the block is not tested for a metric frame and is handed on by its own rows.
inline void reduce_block(const RawBlock& rb, int nz, int inorm, const std::vector<Mp>& nrm, bool unit,
                         long tolbits, RedBlock& out, const BlockHook* hook = nullptr, long number = -1,
                         const std::vector<Span>* nrm_text = nullptr, bool may_bound = true) {
  const int d = rb.d, p = pdim(d);
  int n = nz - 1;
  std::string buf;
  std::vector<Mp> A((size_t)p * n);
  out.d = d;
  out.c.resize(p);
  Mp val, cst;
  // Bounds against the file (HiProblem::err_ent), in units u = 2^-prec: a number read is rounded once; with a
  // normalisation that is not a unit vector the constant has three roundings (3.1), and e_k - n_k (e / n) five on the
  // product (5.3).
  std::vector<Mag> Aerr((size_t)p * n), cerr(p);
  const Mag u = mag_2exp(-(long)Mp::prec);
  // The signature of a 1 x 1 block: of its free coefficients under a unit normalisation (the number of the fixed
  // variable is the constant), of all its numbers otherwise.
  Signature sg(unit ? 1 : 2);
  for (int a = 0; a < p; ++a) {
    set_span(cst, rb.ent[(size_t)a * nz + inorm], buf);
    const Mp as_written = cst;
    if (!unit) cst /= nrm[inorm];
    out.c[a] = cst;
    const Mag cmag = mag_top(cst);
    cerr[a] = cmag * u * (unit ? 1.0 : 3.1);
    int kk = 0;
    for (int k = 0; k < nz; ++k) {
      if (k == inorm) { if (p == 1 && !unit) sg.add(as_written); continue; }
      set_span(val, rb.ent[(size_t)a * nz + k], buf);
      if (p == 1) sg.add(val);
      Mag bound = mag_top(val) * u;
      if (!unit && mpfr_zero_p(nrm[k].v) == 0) {
        val -= nrm[k] * cst;
        bound = bound + mag_top(val) * u + mag_top(nrm[k]) * cmag * u * 5.3;
        if (in_doubt(val, bound)) {
          const int exact = nrm_text ? exact_reduced(rb.ent[(size_t)a * nz + k], (*nrm_text)[k], rb.ent[(size_t)a * nz + inorm], (*nrm_text)[inorm], val) : 0;
          if (exact == 1) bound = Mag();
          else if (exact == 2) bound = mag_top(val) * u;
          else if (out.refused.empty())
            out.refused = "once the normalisation is substituted, the coefficient of variable " + std::to_string(k) + " (counting from 0) in an entry of "
                          "this block is what is left of two terms that cancel, and at --prec " + std::to_string((long)Mp::prec) + " it is not told from "
                          "zero; the reader could not compute it in fractions either (a number that is not plain decimal text, or with a decimal "
                          "exponent beyond 20000 in size). Nothing is concluded from such a number: raise --prec.";
        }
      }
      A[(size_t)a * n + kk] = val;
      Aerr[(size_t)a * n + kk] = bound;
      ++kk;
    }
  }
  if (p == 1) { out.sig = sg.value(); out.side = sg.side; }
  if (!out.refused.empty()) { out.r = 0; return; }
  if (hook) {
    hook->substitute(number, rb, nz, inorm, out.c, A, n, out, cerr, Aerr);
    if (out.settled || !out.refused.empty()) { out.r = 0; return; }
  }
  // Where the numbers of an entry are, columns from[a] to to[a] - 1 (zeros before and after: an entry that depends on some of the
  // variables only); and the entries that repeat an earlier one, or its opposite, number for number (`as` and `flip`: a complex matrix
  // in real form holds most of its entries more than once).  What follows does the same operations on them, whose results are the same
  // up to that sign, to the last bit: they are done once.
  std::vector<int> from(p, n), to(p, 0), as(p);
  std::vector<char> flip(p, 0);
  for (int a = 0; a < p; ++a) {
    const Mp* const row = &A[(size_t)a * n];
    for (int k = 0; k < n; ++k) if (!mpfr_zero_p(row[k].v)) { from[a] = k; break; }
    for (int k = n; k > from[a]; --k) if (!mpfr_zero_p(row[k - 1].v)) { to[a] = k; break; }
    as[a] = a;
    for (int b = 0; b < a && from[a] < to[a]; ++b) {
      if (as[b] != b || from[b] != from[a] || to[b] != to[a]) continue;
      const Mp* const other = &A[(size_t)b * n];
      const bool turned = mpfr_signbit(row[from[a]].v) != mpfr_signbit(other[from[a]].v);
      bool equal = true;
      for (int k = from[a]; k < to[a] && equal; ++k)
        equal = mpfr_zero_p(row[k].v) ? mpfr_zero_p(other[k].v) != 0
                                      : mpfr_cmpabs(row[k].v, other[k].v) == 0 && (mpfr_signbit(row[k].v) != mpfr_signbit(other[k].v)) == turned;
      if (equal) { as[a] = b; flip[a] = turned; break; }
    }
  }
  bool nothing = true;
  for (int a = 0; a < p; ++a) if (from[a] < to[a]) nothing = false;
  if (nothing) { out.r = 0; return; }
  out.cerr = cerr;
  if (p == 1) {
    out.r = 1;
    out.err.resize(n);
    for (int k = 0; k < n; ++k) out.err[k] = err_exp(Aerr[k]);
    out.Abar = std::move(A);
    out.B.assign(1, Mp(1));
    return;
  }
  // (a copy: the reduction below works in place, and is measured against these at the end)
  std::vector<Mp> A0;
  A0.reserve((size_t)p * n);
  for (int a = 0; a < p; ++a)
    for (int k = 0; k < n; ++k) {
      if (as[a] == a && k >= from[a] && k < to[a]) A0.push_back(A[(size_t)a * n + k]);
      else A0.push_back(Mp::none());
    }
  // Rows of one block can differ in size by hundreds of orders of magnitude: dependence is judged on their directions,
  // so each row is normalised first.
  std::vector<Mp> sig(p);
  for (int a = 0; a < p; ++a) {
    if (as[a] != a) { sig[a] = sig[as[a]]; continue; }
    if (from[a] >= to[a]) continue;
    Mp* const row = &A[(size_t)a * n + from[a]];
    const int len = to[a] - from[a];
    Mp v = dot_k(row, row, len);
    if (mpfr_zero_p(v.v)) continue;
    sig[a] = sqrt(v);
    Mp inv = Mp(1) / sig[a];
    for (int k = 0; k < len; ++k) mpfr_mul(row[k].v, row[k].v, inv.v, MPFR_RNDN);
  }
  Mp thr(1);
  mpfr_mul_2si(thr.v, thr.v, -2 * tolbits, MPFR_RNDN);
  std::vector<Mp> Qr, coef((size_t)p * p), size2(p);
  Qr.reserve((size_t)std::min(p, 8) * n);
  std::vector<int> qfrom, qto;       // where the numbers of a row of Qr are
  std::vector<char> moved(p, 1);     // the row has changed since size2, its squared length, was taken
  int r = 0;
  for (int step = 0; step < p; ++step) {
    // Among the rows whose normalised residual passes, the pivot is the largest in original size: each column of coef
    // is then dominated by its pivot row and the Gram matrix below stays well conditioned.
    int best = -1;
    Mp bn(0), bsize(0);
    for (int a = 0; a < p; ++a) {
      if (as[a] != a || from[a] >= to[a]) continue;
      if (moved[a]) {
        const Mp* const row = &A[(size_t)a * n + from[a]];
        size2[a] = dot_k(row, row, to[a] - from[a]);
        moved[a] = 0;
      }
      const Mp& v = size2[a];
      if (!(v > thr)) continue;
      Mp sz = v * sig[a] * sig[a];
      if (best < 0 || sz > bsize) { bsize = sz; bn = v; best = a; }
    }
    if (best < 0) break;
    Mp inv = Mp(1) / sqrt(bn);
    qfrom.push_back(from[best]);
    qto.push_back(to[best]);
    for (int k = 0; k < n; ++k) {
      if (k >= from[best] && k < to[best]) Qr.push_back(A[(size_t)best * n + k] * inv);
      else Qr.push_back(Mp());
    }
    for (int a = 0; a < p; ++a) {
      if (as[a] != a) {
        Mp& cf = coef[(size_t)a * p + r];
        cf = coef[(size_t)as[a] * p + r];
        if (flip[a]) mpfr_neg(cf.v, cf.v, MPFR_RNDN);
        continue;
      }
      const int f = std::max(from[a], qfrom[r]), e = std::min(to[a], qto[r]);
      if (f >= e) continue;   // (no column in common: their product is zero)
      Mp cf = dot_k(&A[(size_t)a * n + f], &Qr[(size_t)r * n + f], e - f);
      coef[(size_t)a * p + r] = cf;
      if (mpfr_zero_p(cf.v)) continue;
      axpy_k(-cf, &Qr[(size_t)r * n + qfrom[r]], &A[(size_t)a * n + qfrom[r]], qto[r] - qfrom[r]);
      from[a] = std::min(from[a], qfrom[r]);
      to[a] = std::max(to[a], qto[r]);
      moved[a] = 1;
    }
    ++r;
  }
  for (int a = 0; a < p; ++a)
    for (int q = 0; q < r; ++q) coef[(size_t)a * p + q] *= sig[a];
  out.r = r;
  std::vector<int> wt(p);
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) wt[pk(i, j)] = (i == j) ? 1 : 2;
  // natural normalisation in the block's own frame:
  //   B = coef U^{-1},  block rows = U Qr,  with U^T U = coef^T W coef  (so B^T W B = I)
  auto gram_chol = [&](const std::vector<Mp>& cf, std::vector<Mp>& L) -> bool {
    L.assign((size_t)r * r, Mp());
    for (int q = 0; q < r; ++q)
      for (int q2 = 0; q2 < r; ++q2) {
        Mp acc(0);
        for (int a = 0; a < p; ++a) {
          Mp t = cf[(size_t)a * p + q] * cf[(size_t)a * p + q2];
          acc += t;
          if (wt[a] == 2) acc += t;
        }
        L[(size_t)q * r + q2] = acc;
      }
    return sm::chol<Mp>(r, L.data());   // lower L, U = L^T
  };
  std::vector<Mp> L;
  if (!gram_chol(coef, L)) {
    fprintf(stderr, "block %ld of the matrix file (counting from 0): at --prec %ld its entries are too close to dependent on one another for the "
            "reduction of the block, which lost positive definiteness; raise --prec\n", number, (long)Mp::prec);
    end_now(1);
  }
  out.B.resize((size_t)p * r);
  for (int a = 0; a < p; ++a)
    for (int q = 0; q < r; ++q) {
      Mp sacc = coef[(size_t)a * p + q];
      for (int q2 = 0; q2 < q; ++q2) sacc -= out.B[(size_t)a * r + q2] * L[(size_t)q * r + q2];
      out.B[(size_t)a * r + q] = sacc / L[(size_t)q * r + q];
    }

  // Metric frame.  A positive definite G orthogonal to every coefficient matrix makes <G, S(y)> constant: the block
  // bounds the amplitude.  With G = T T^T the rows of T^T S T are bounded on the feasible set: these metric rows build
  // the change of variables, while the block stays in its own frame, where a small slack is a small number.
  std::vector<Mp> Lm;   // Cholesky factor of the Gram matrix in the metric frame
  if (r < p && may_bound) {
    std::vector<Mp> g(p), G((size_t)d * d), T((size_t)d * d);
    for (int i = 0; i < d; ++i) g[pk(i, i)] = Mp(1);
    for (int q = 0; q < r; ++q) {   // identity minus its projection on the column space of coef (= of B)
      Mp pr(0);
      for (int i = 0; i < d; ++i) pr += out.B[(size_t)pk(i, i) * r + q];
      for (int a = 0; a < p; ++a) g[a] -= pr * out.B[(size_t)a * r + q];
    }
    sm::unpack<Mp>(d, g.data(), G.data());
    T = G;
    Mp tau = sm::ip<Mp>(d, g.data(), out.c.data());
    // G positive definite and tau positive, by a margin of 2^-(prec/2): at the level of rounding, nothing is bounded.
    Mp margin, gtr(0), cn2(0), gn2(0);
    mpfr_set_ui_2exp(margin.v, 1, -(long)Mp::prec / 2, MPFR_RNDN);
    for (int i = 0; i < d; ++i) gtr += G[(size_t)i * d + i];
    for (int a = 0; a < p; ++a) { cn2 += out.c[a] * out.c[a]; gn2 += g[a] * g[a]; }
    // (When the identity is in the span of the coefficient matrices, G is rounding noise, maybe positive definite.)
    bool pd = gtr > margin * Mp(d) && sm::chol<Mp>(d, T.data());
    for (int i = 0; pd && i < d; ++i)
      if (!(T[(size_t)i * d + i] * T[(size_t)i * d + i] > margin * gtr)) pd = false;
    if (pd && tau > margin * sqrt(cn2 * gn2)) {
      Mp sc = sqrt(Mp(d) / tau);
      for (auto& v : T) v *= sc;
      std::vector<Mp> F((size_t)d * d), T1((size_t)d * d), T2((size_t)d * d), col(p), coefm((size_t)p * p);
      for (int q = 0; q < r; ++q) {   // column q of coef in the metric frame: pack(T^T unpack(.) T)
        for (int a = 0; a < p; ++a) col[a] = coef[(size_t)a * p + q];
        sm::unpack<Mp>(d, col.data(), F.data());
        sm::tmul<Mp>(d, T.data(), F.data(), T1.data());
        sm::mul<Mp>(d, T1.data(), T.data(), T2.data());
        sm::pack<Mp>(d, T2.data(), col.data());
        for (int a = 0; a < p; ++a) coefm[(size_t)a * p + q] = col[a];
      }
      if (gram_chol(coefm, Lm)) out.bounding = true;
    }
  }
  // rows handed to the orthogonalisation: U_m Qr for a bounding block (metric rows),
  // U Qr otherwise (the block's own rows)
  const std::vector<Mp>& Lr = out.bounding ? Lm : L;
  out.Abar.resize((size_t)r * n);
  std::vector<int> afrom(r, n), ato(r, 0);   // where the numbers of a row of Abar are
  for (int q = 0; q < r; ++q) {
    Mp t;
    for (int q2 = q; q2 < r; ++q2) {
      const Mp& l = Lr[(size_t)q2 * r + q];
      if (mpfr_zero_p(l.v)) continue;
      afrom[q] = std::min(afrom[q], qfrom[q2]);
      ato[q] = std::max(ato[q], qto[q2]);
      for (int k = qfrom[q2]; k < qto[q2]; ++k) {
        Mp& acc = out.Abar[(size_t)q * n + k];
        mpfr_mul(t.v, l.v, Qr[(size_t)q2 * n + k].v, MPFR_RNDN);
        mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
      }
    }
  }
  if (out.bounding) {
    // Ginv = U U_m^{-1}  (upper triangular): block rows = Ginv * metric rows
    out.Ginv.assign((size_t)r * r, Mp());
    for (int a = 0; a < r; ++a)
      for (int q = a; q < r; ++q) {
        Mp sacc = L[(size_t)q * r + a];
        for (int t = a; t < q; ++t) sacc -= out.Ginv[(size_t)a * r + t] * Lm[(size_t)q * r + t];
        out.Ginv[(size_t)a * r + q] = sacc / Lm[(size_t)q * r + q];
      }
  }
  // What the reduction left of the entries of the file (HiProblem::err_ent): B G Abar against A0, entry by entry, with
  // the rounding of this evaluation counted.  What the threshold of the reduction dropped is counted here too: the
  // certificate must see it.
  {
    const std::vector<Mp>* rows = &out.Abar;
    std::vector<Mp> GA;
    std::vector<Mag> aGA((size_t)r * n);
    if (out.bounding) {
      GA.assign((size_t)r * n, Mp());
      Mp t;
      for (int a = 0; a < r; ++a)
        for (int q = a; q < r; ++q) {
          const Mp& g = out.Ginv[(size_t)a * r + q];
          if (mpfr_zero_p(g.v)) continue;
          const Mag gtop = mag_top(g);
          for (int k = afrom[q]; k < ato[q]; ++k) {
            const Mp& v = out.Abar[(size_t)q * n + k];
            Mp& acc = GA[(size_t)a * n + k];
            mpfr_mul(t.v, g.v, v.v, MPFR_RNDN);
            mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
            aGA[(size_t)a * n + k] = aGA[(size_t)a * n + k] + gtop * mag_top(v);
          }
        }
      rows = &GA;
    } else
      for (size_t i = 0; i < (size_t)r * n; ++i) aGA[i] = mag_top(out.Abar[i]);
    std::vector<Mag> aB((size_t)p * r);
    for (size_t i = 0; i < (size_t)p * r; ++i) aB[i] = mag_top(out.B[i]);
    out.err.assign((size_t)p * n, HiProblem::ERR_EXACT);
    const double ops = 2.0 * r + 4.0;
    Mp acc, t;
    std::vector<Mag> known((size_t)p * n);   // what is left of a number, and its rounding
    for (int a = 0; a < p; ++a) {
      long top_left = LONG_MIN, top_row = LONG_MIN;   // exponents of the largest part that is left, and of the largest number of the entry
      if (as[a] != a) {   // (the sizes are those of the entry that this one repeats)
        for (int k = 0; k < n; ++k) out.err[(size_t)a * n + k] = err_exp(known[(size_t)as[a] * n + k] + Aerr[(size_t)a * n + k]);
        continue;
      }
      for (int k = 0; k < n; ++k) {
        const Mp& was = A0[(size_t)a * n + k];
        if (was.v[0]._mpfr_d) mpfr_set(acc.v, was.v, MPFR_RNDN);
        else mpfr_set_zero(acc.v, 1);
        Mag terms = mag_top(acc);
        if (mpfr_regular_p(acc.v)) top_row = std::max(top_row, (long)mpfr_get_exp(acc.v));
        for (int q = 0; q < r; ++q) {
          const Mp& bq = out.B[(size_t)a * r + q];
          if (mpfr_zero_p(bq.v)) continue;
          const Mp& v = (*rows)[(size_t)q * n + k];
          if (!mpfr_zero_p(v.v)) {
            mpfr_mul(t.v, bq.v, v.v, MPFR_RNDN);
            mpfr_sub(acc.v, acc.v, t.v, MPFR_RNDN);
          }
          terms = terms + aB[(size_t)a * r + q] * aGA[(size_t)q * n + k];
        }
        if (mpfr_regular_p(acc.v)) top_left = std::max(top_left, (long)mpfr_get_exp(acc.v));
        known[(size_t)a * n + k] = mag_top(acc) + terms * u * ops;
        out.err[(size_t)a * n + k] = err_exp(known[(size_t)a * n + k] + Aerr[(size_t)a * n + k]);
      }
      if (top_left != LONG_MIN && top_row != LONG_MIN) out.red_bits = std::max(out.red_bits, top_left - top_row);
    }
  }
}

// One pass over a matrix file into reduced form (not yet preconditioned); pmp::read (src/cone.hpp) adds the search for
// opposite pairs among `singles` and a second pass with `hook`.  again: a later reading, which repeats nothing that
// the first one printed.
inline void read_blocks(const std::string& path, HiProblem& P, long tolbits, bool verbose, std::vector<Mp>* nrm_out = nullptr, bool again = false,
                        const BlockHook* hook = nullptr, std::vector<Single>* singles = nullptr, bool may_bound = true) {
  if (again) verbose = false;
  int fd = open(path.c_str(), O_RDONLY);
  if (fd < 0) { perror(path.c_str()); exit(1); }
  struct stat st;
  fstat(fd, &st);
  size_t size = (size_t)st.st_size;
  const char* data = (const char*)mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
  if (data == MAP_FAILED) { perror("mmap"); exit(1); }
  madvise((void*)data, size, MADV_SEQUENTIAL);

  std::vector<Span> objS, nrmS;
  const char* blocks_begin = nullptr;
  BlockReader blocks;
  Cur c{data, data + size, data};
  expect(c, '{');
  while (true) {
    Span k = str(c);
    expect(c, ':');
    if (key_is(k, "objective")) parse_num_array(c, objS);
    else if (key_is(k, "normalization")) parse_num_array(c, nrmS);
    else if (key_is(k, "PositiveMatrixWithPrefactorArray")) {
      ws(c);
      blocks_begin = c.p;
      blocks.index.find(c);
      if (!blocks.index.ok) skip(c);
    }
    else skip(c);
    if (peek(c, ',')) { ++c.p; continue; }
    expect(c, '}');
    break;
  }
  if (!blocks_begin) { fprintf(stderr, "PMP file has no PositiveMatrixWithPrefactorArray\n"); exit(1); }
  if (objS.empty() || objS.size() != nrmS.size()) {
    fprintf(stderr, "PMP file: objective/normalization missing or of different lengths\n");
    exit(1);
  }
  const int nz = (int)objS.size(), n = hook ? hook->columns() : nz - 1;
  P.nz = nz;
  P.n = n;
  std::string buf;
  std::vector<Mp> obj(nz), nrm(nz);
  for (int k = 0; k < nz; ++k) { set_span(obj[k], objS[k], buf); set_span(nrm[k], nrmS[k], buf); }
  // the variable with the largest |normalization|, the first among equals, as pmp2sdp does
  int inorm = 0, nnz = 0;
  for (int k = 0; k < nz; ++k) {
    if (mpfr_zero_p(nrm[k].v) == 0) ++nnz;
    if (abs(nrm[k]) > abs(nrm[inorm])) inorm = k;
  }
  if (nnz == 0) { fprintf(stderr, "PMP file: zero normalization vector\n"); exit(1); }
  P.inorm = inorm;
  P.unit_norm = (nnz == 1 && mpfr_cmp_ui(nrm[inorm].v, 1) == 0);
  P.obj_const = obj[inorm] / nrm[inorm];
  P.b.clear();
  P.b_err.clear();
  {
    const Mag u = mag_2exp(-(long)Mp::prec), cmag = mag_up(P.obj_const);
    P.obj_const_err = cmag * u * (P.unit_norm ? 1.0 : 3.1);
    for (int k = 0; k < nz; ++k) {
      if (k == inorm) continue;
      P.b.push_back(obj[k] - nrm[k] * P.obj_const);
      Mag bound = mag_up(obj[k]) * u;
      if (!P.unit_norm && mpfr_zero_p(nrm[k].v) == 0) {
        bound = bound + mag_up(P.b.back()) * u + mag_up(nrm[k]) * cmag * u * 5.3;
        // (in doubt: recomputed in fractions where possible, else it keeps its bound, which the certificate counts)
        if (in_doubt(P.b.back(), bound)) {
          const int exact = exact_reduced(objS[k], nrmS[k], objS[inorm], nrmS[inorm], P.b.back());
          if (exact == 1) bound = Mag();
          else if (exact == 2) bound = mag_up(P.b.back()) * u;
        }
      }
      P.b_err.push_back(bound);
    }
  }

  std::vector<RedBlock> kept;
  long refused = -1;
  std::string refused_msg;
  const int BATCH = 512;
  std::vector<RawBlock> batch(BATCH);
  blocks.open(blocks_begin, data + size, data);
  long nraw = 0;
  while (!blocks.done) {
    const int nb = blocks.read(batch, BATCH, nz);
    std::vector<RedBlock> red(nb);
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < nb; ++i) reduce_block(batch[i], nz, inorm, nrm, P.unit_norm, tolbits, red[i], hook, nraw + i, &nrmS, may_bound);
    for (int i = 0; i < nb; ++i) {
      RedBlock& rb = red[i];
      rb.orig = nraw;
      rb.print = batch[i].print;
      ++nraw;
      if (singles && rb.side) singles->push_back(Single{rb.orig, (size_t)(batch[i].begin - data), rb.sig, rb.side});
      if (!rb.refused.empty()) {   // (the first such block of the file: the same at every run)
        if (refused < 0) { refused = rb.orig; refused_msg = rb.refused; }
        continue;
      }
      if (rb.settled) {
        // Settled by the substitution (BlockHook).  The two blocks of a pair (3) and a 1 x 1 block that vanishes
        // where the equalities hold (2) go to the final check, which judges them as equalities.
        if (rb.settled >= 2) {
          OnBoundary h;
          h.line = rb.orig;
          h.by_equalities = true;
          P.boundary.push_back(std::move(h));
        }
        if (rb.settled != 3) ++P.n_const_blocks;
        if (rb.settled < 0 && ++P.n_const_violated == 1) { P.const_violated = rb.orig; P.const_violated_by_equalities = true; }
        continue;
      }
      if (getenv("SCONE_DEBUG") && !again && rb.bounding && rb.d > 2)
        fprintf(stderr, "  [debug] block %ld (size %d, %d rows) is treated as norm-bounded\n", rb.orig, rb.d, rb.r);
      const int p = pdim(rb.d);
      if (rb.r == 0) {
        // A block that does not depend on y must be PSD: decided on the numbers of the file for the fixed
        // variable (signed by the normalisation), each with the rounding of its conversion.
        ++P.n_const_blocks;
        std::vector<Ball> M(p);
        for (int a = 0; a < p; ++a) {
          M[a] = ball_span(batch[i].ent[(size_t)a * nz + inorm], buf);
          if (mpfr_sgn(nrm[inorm].v) < 0) M[a] = -M[a];
        }
        Mp rel;
        const int sign = block_sign(rb.d, M.data(), &rel);
        if (sign < 0 && ++P.n_const_violated == 1) P.const_violated = rb.orig;
        if (sign == 0 && ++P.n_const_undecided == 1) P.const_undecided = rb.orig;
        continue;
      }
      if (rb.r < p) { ++P.n_reduced; P.rows_saved += p - rb.r; }
      kept.push_back(std::move(rb));
    }
    if (verbose) { fprintf(stderr, "\r  read %ld blocks", nraw); fflush(stderr); }
  }
  if (verbose) fprintf(stderr, "\n");
  munmap((void*)data, size);
  close(fd);
  if (refused >= 0) {
    fprintf(stderr, "%s, block %ld (counting from 0): %s\n", path.c_str(), refused, refused_msg.c_str());
    exit(1);
  }

  // bounding blocks first (they define the metric), the others after
  std::vector<long> order;
  for (size_t i = 0; i < kept.size(); ++i)
    if (kept[i].bounding) order.push_back((long)i);
  P.nblk_metric = (long)order.size();
  P.nblk_framed = P.nblk_two_sided = P.nblk_metric;
  for (size_t i = 0; i < kept.size(); ++i)
    if (!kept[i].bounding) order.push_back((long)i);
  for (long oi = 0; oi < (long)order.size(); ++oi) {
    RedBlock& rb = kept[order[oi]];
    P.d.push_back(rb.d);
    P.orig.push_back(rb.orig);
    if (keep_prints) P.print.push_back(rb.print);
    P.r.push_back(rb.r);
    P.offR.push_back(P.m);
    P.offS.push_back(P.ptot);
    P.offB.push_back((long)P.B.size());
    for (auto& v : rb.B) P.B.push_back(std::move(v));
    for (auto& v : rb.c) P.c.push_back(std::move(v));
    if (rb.bounding) {
      P.offG.push_back((long)P.Ginv.size());
      for (auto& v : rb.Ginv) P.Ginv.push_back(std::move(v));
    }
    P.m += rb.r;
    P.ptot += pdim(rb.d);
    ++P.nblk;
    if (oi + 1 == P.nblk_metric) P.m_metric = P.m;
  }
  const long m = P.m;
  P.Q.clear();
  P.Q.reserve((size_t)m * n);
  for (size_t i = 0; i < (size_t)m * n; ++i) P.Q.push_back(Mp::none());   // (every one is moved to below)
  P.err_row.clear();
  P.err_ent.assign((size_t)P.ptot * n, HiProblem::ERR_EXACT);
  P.c_err.assign((size_t)P.ptot, Mag());
  P.red_block = -1;
  P.red_bits = LONG_MIN;
#pragma omp parallel for schedule(dynamic, 16)
  for (long oi = 0; oi < (long)order.size(); ++oi) {
    RedBlock& rb = kept[order[oi]];
    for (int q = 0; q < rb.r; ++q)
      for (int k = 0; k < n; ++k) P.Q[(size_t)k * m + P.offR[oi] + q] = std::move(rb.Abar[(size_t)q * n + k]);
    const int p = pdim(rb.d);
    if ((long)rb.err.size() == (long)p * n) std::copy(rb.err.begin(), rb.err.end(), P.err_ent.begin() + (size_t)P.offS[oi] * n);
    for (int a = 0; a < p && a < (int)rb.cerr.size(); ++a) P.c_err[P.offS[oi] + a] = rb.cerr[a];
  }
  for (long oi = 0; oi < (long)order.size(); ++oi) {
    const RedBlock& rb = kept[order[oi]];
    if (rb.red_bits != LONG_MIN && (P.red_block < 0 || rb.red_bits > P.red_bits)) { P.red_block = rb.orig; P.red_bits = rb.red_bits; }
  }
  if (nrm_out) *nrm_out = nrm;
}

// --metric all on a matrix file whose reader took some blocks for bounding, not all: the inner product is widened to
// all rows, the other blocks entering with the unit matrix as Ginv (and no radius: HiProblem::radius).
inline void metric_over_all_rows(HiProblem& P) {
  if (!(P.nblk_metric > 0 && P.nblk_metric < P.nblk)) return;
  P.widened = true;
  P.nblk_bounding = P.nblk_metric;
  P.m_bounding = P.m_metric;
  for (long j = P.nblk_metric; j < P.nblk; ++j) {
    P.offG.push_back((long)P.Ginv.size());
    const int r = P.r[j];
    for (int a = 0; a < r; ++a)
      for (int b2 = 0; b2 < r; ++b2) P.Ginv.push_back(a != b2 ? Mp(0) : Mp(1));
  }
  P.nblk_metric = P.nblk;
  P.m_metric = P.m;
}

// Set by the driver for a run with a direct start: the exact products are made group by group where no row links the unknowns of
// one group with those of another (src/groups.hpp), and nothing is written before all of it is known to be good, so that weights of
// the rows that turn out to do harm (lone_rows) are taken back without reading the file again.  Off: one product for all, as
// before 1.0, whose rounding fills the zeros between the groups.
inline bool by_groups = false;
enum { GROUPS_MIN_N = 32 };   // fewer unknowns: groups are not looked for

// ---- weights of the rows --------------------------------------------------------------------------------------------
// The start of the centring gives every block a slack of one in the units that the inner product over all rows sets.  A row
// whose numbers are all tiny (a high spin near threshold) has at the centre a slack far below one: without weights the
// centring spends its iterations on that distance.
//
// Every row enters the inner product divided by 2^e, about its natural size min(T, WEIGHT_K |row|); in a block without
// constants, WEIGHT_K |row|.
//
// |row| is its norm with every unknown in a unit of its own, about the largest value that the unknown takes in the feasible
// set: the largest that it can take alone before a block is violated.  A block that bounds what it holds (a disc) limits an
// unknown on both sides; a diagonal entry of any other block, which is only positive, limits it on one side, and the unit is
// the larger of the two limits: y >= -1e-20 next to |y| <= 1 leaves the unit at one.
//
// T is the size of the block: its largest constant (1 for a block in the frame in which it bounds the unknowns), and where
// the block is only positive the size of its diagonal in these units, if that is larger.
//
// Ginv gives 2^e back, exactly.  Neither the units of the unknowns nor a common factor of a block matters.  Where every
// weight lies within 2^+-WEIGHT_BAND nothing is changed: the problem runs as without weights, bit for bit.
//
// A size by itself is no proof that the constant of a small row does not matter: precondition() counts the rows for which it
// does (lone_rows), and the driver then reads the file again without weights.
constexpr long WEIGHT_K = 1000, WEIGHT_BAND = 12;
constexpr double LONE_ROW = 0.9;
inline bool rows_weighted = false;   // set by the driver, for the inner product over all rows
inline void weigh_rows(HiProblem& P) {
  if (!rows_weighted) return;
  const long nblk = P.nblk, m = P.m;
  const int n = P.n;
  if (P.nblk_metric != 0 && P.nblk_metric != nblk) return;   // (an inner product over the bounding rows alone)
  // The entries of the blocks that are only positive as sums over their rows: entry a of block j is the sum of
  // factor * row over terms[first[P.offS[j] + a]], ..., terms[first[P.offS[j] + a + 1] - 1].
  struct Term { long row; const Mp* factor; };
  std::vector<Term> terms;
  std::vector<long> first(P.ptot + 1, 0), block_of(m);
  std::vector<char> diagonal(P.ptot, 0);
  std::vector<Mp> constant(nblk), size(nblk), unit(n);
  for (long j = 0; j < nblk; ++j) {
    const int r = P.r[j], p = pdim(P.d[j]);
    for (int q = 0; q < r; ++q) block_of[P.offR[j] + q] = j;
    for (int i = 0; i < P.d[j]; ++i) diagonal[P.offS[j] + pk(i, i)] = 1;
    for (int a = 0; a < p; ++a) {
      const Mp v = abs(P.c[P.offS[j] + a]);
      if (v > constant[j]) constant[j] = v;
      first[P.offS[j] + a] = (long)terms.size();
      if (j >= P.nblk_two_sided)
        for (int q = 0; q < r; ++q)
          if (const Mp& b = P.B[P.offB[j] + (size_t)a * r + q]; !mpfr_zero_p(b.v)) terms.push_back({P.offR[j] + q, &b});
    }
    if (j < P.nblk_framed) constant[j] = Mp(1);
    size[j] = constant[j];
  }
  first[P.ptot] = (long)terms.size();
  // v = the coefficient of unknown k in entry e of a block that is only positive; false: it is zero.  Where the file has a
  // zero and the rows of the block were combined, the sum leaves a rounding, which would pass for a very weak limit on the
  // unknown: it is taken for zero.
  struct Room { Mp v, part, most; };
  auto entry = [&](long e, int k, Room& w) {
    mpfr_set_zero(w.v.v, 1);
    mpfr_set_zero(w.most.v, 1);
    for (long t = first[e]; t < first[e + 1]; ++t) {
      const Mp& q = P.Q[(size_t)k * m + terms[t].row];
      if (mpfr_zero_p(q.v)) continue;
      mpfr_mul(w.part.v, terms[t].factor->v, q.v, MPFR_RNDN);
      mpfr_add(w.v.v, w.v.v, w.part.v, MPFR_RNDN);
      if (mpfr_cmpabs(w.part.v, w.most.v) > 0) mpfr_set(w.most.v, w.part.v, MPFR_RNDN);
    }
    if (mpfr_zero_p(w.v.v)) return false;
    mpfr_mul_2si(w.most.v, w.most.v, -(long)Mp::prec / 2, MPFR_RNDN);
    return mpfr_cmpabs(w.v.v, w.most.v) > 0;
  };
  // (the rows and the entries of the blocks that bound come first)
  const long m2 = P.nblk_two_sided < nblk ? P.offR[P.nblk_two_sided] : m;
  const long e2 = P.nblk_two_sided < nblk ? P.offS[P.nblk_two_sided] : P.ptot;
  std::vector<long> entry_block(P.ptot);
  for (long j = 0; j < nblk; ++j) for (int a = 0; a < pdim(P.d[j]); ++a) entry_block[P.offS[j] + a] = j;
  std::vector<char> known(n, 0), now(n, 0);
  // 1 / unit of an unknown, from its limits on the two sides.  First the limits by the blocks with constants, on the rows of
  // the blocks that bound and on the diagonals of the others; then, pass after pass, those by blocks that hold an unknown
  // whose unit is known.  An unknown that a pass leaves has no entry in any block that had a size: the next pass looks only at
  // the blocks that got theirs since (fresh), and every block is looked at once.
  std::vector<Mp> square(P.ptot);   // per diagonal entry: the sum over the unknowns with a unit of (coefficient * unit)^2
  std::vector<long> fresh;
  int left = n;
  for (int pass = 0; left > 0; ++pass) {
    int found = 0;
    std::fill(now.begin(), now.end(), 0);
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : found)
    for (int k = 0; k < n; ++k) {
      if (known[k]) continue;
      Room w;
      Mp side[2];
      bool shut[2] = {false, false};
      auto limit = [&](const Mp& v, long j, bool both) {
        const Mp a = abs(v);
        const int s = mpfr_sgn(v.v) < 0;
        for (int z = 0; z < 2; ++z) if ((both || z == s) && a > side[z] * size[j]) side[z] = a / size[j];
      };
      if (pass == 0) {
        for (long i = 0; i < m2; ++i) {
          const Mp& v = P.Q[(size_t)k * m + i];
          if (!mpfr_zero_p(v.v) && size[block_of[i]] > Mp(0)) limit(v, block_of[i], true);
        }
        for (long e = e2; e < P.ptot; ++e) {
          if (!diagonal[e] || !entry(e, k, w)) continue;
          // (a diagonal entry without a constant, y >= 0, shuts its side: the unit is then the limit on the other side)
          if (mpfr_zero_p(P.c[e].v)) shut[mpfr_sgn(w.v.v) < 0] = true;
          else if (size[entry_block[e]] > Mp(0)) limit(w.v, entry_block[e], false);
        }
      } else {
        for (const long j : fresh)
          for (long e = P.offS[j]; e < P.offS[j] + pdim(P.d[j]); ++e)
            if (entry(e, k, w)) limit(w.v, j, true);
      }
      Mp top;
      if (shut[0] != shut[1] && !mpfr_zero_p(side[shut[0] ? 1 : 0].v)) top = side[shut[0] ? 1 : 0];
      else top = mpfr_zero_p(side[0].v) ? side[1] : mpfr_zero_p(side[1].v) ? side[0] : side[0] < side[1] ? side[0] : side[1];
      if (top > Mp(0)) { unit[k] = Mp(1) / top; now[k] = 1; ++found; }
    }
    if (!found && pass > 0) {   // no constant reaches these unknowns by any chain of blocks: their largest number becomes one
#pragma omp parallel for schedule(dynamic, 1)
      for (int k = 0; k < n; ++k) {
        if (known[k]) continue;
        Mp top(0);
        for (long i = 0; i < m; ++i) { Mp a = abs(P.Q[(size_t)k * m + i]); if (a > top) top = a; }
        unit[k] = top > Mp(0) ? Mp(1) / top : Mp(1);
        now[k] = 1;
      }
      found = left;
    }
    for (int k = 0; k < n; ++k) if (now[k]) known[k] = 1;
    left -= found;
    std::vector<char> grown(nblk, 0);
#pragma omp parallel for schedule(dynamic, 16)
    for (long j = P.nblk_two_sided; j < nblk; ++j) {
      Room w;
      const bool had = size[j] > Mp(0);
      for (int i = 0; i < P.d[j]; ++i) {
        const long e = P.offS[j] + pk(i, i);
        for (int k = 0; k < n; ++k) {
          if (!now[k] || !entry(e, k, w)) continue;
          const Mp a = w.v * unit[k];
          square[e] += a * a;
        }
        const Mp nn = sqrt(square[e]);
        if (nn > size[j]) size[j] = nn;
      }
      grown[j] = size[j] > Mp(0) && (!had || pass == 0);
    }
    fresh.clear();
    for (long j = P.nblk_two_sided; j < nblk; ++j) if (grown[j]) fresh.push_back(j);
  }
  std::vector<long> ex(m, 0);
  std::vector<char> raised(m, 0);
  long lo = LONG_MAX, hi = LONG_MIN;
#pragma omp parallel for schedule(dynamic, 16) reduction(min : lo) reduction(max : hi)
  for (long i = 0; i < m; ++i) {
    Mp nn(0);
    for (int k = 0; k < n; ++k) {
      if (mpfr_zero_p(P.Q[(size_t)k * m + i].v)) continue;
      Mp a = P.Q[(size_t)k * m + i] * unit[k];
      nn += a * a;
    }
    if (!(nn > Mp(0))) continue;
    const long j = block_of[i];
    Mp s = sqrt(nn) * Mp((double)WEIGHT_K);
    if (!mpfr_zero_p(constant[j].v) && s > size[j]) s = size[j];
    raised[i] = mpfr_zero_p(constant[j].v) || s < constant[j];
    ex[i] = (long)mpfr_get_exp(s.v) - 1;   // (2^e <= s < 2^(e+1): a block with constants of one keeps its rows as they are)
    lo = std::min(lo, ex[i]);
    hi = std::max(hi, ex[i]);
  }
  if (lo > hi || (lo >= -WEIGHT_BAND && hi <= WEIGHT_BAND)) return;
  if (P.nblk_metric == 0) {   // (all rows, without maps: the unit matrices)
    P.offG.clear();
    P.Ginv.clear();
    for (long j = 0; j < nblk; ++j) {
      P.offG.push_back((long)P.Ginv.size());
      const int r = P.r[j];
      for (int a = 0; a < r; ++a)
        for (int b2 = 0; b2 < r; ++b2) P.Ginv.push_back(a != b2 ? Mp(0) : Mp(1));
    }
    P.nblk_metric = nblk;
    P.m_metric = m;
    P.unframed = true;
  }
  P.weighted = true;
  P.weight_lo = lo;
  P.weight_hi = hi;
  P.raised.swap(raised);
  P.weight_exp = ex;
#pragma omp parallel for schedule(dynamic, 16)
  for (long i = 0; i < m; ++i) {
    const long j = block_of[i], e = ex[i];
    const int r = P.r[j], q = (int)(i - P.offR[j]);
    if (e == 0) continue;
    for (int k = 0; k < n; ++k) {
      Mp& v = P.Q[(size_t)k * m + i];
      mpfr_mul_2si(v.v, v.v, -e, MPFR_RNDN);
      if (!P.err_row.empty()) {
        int32_t& er = P.err_row[(size_t)k * m + i];
        er = err_exp(err_mag(er) * mag_2exp(-e));
      }
    }
    for (int a = 0; a < r; ++a) {   // column q of the map back
      Mp& g = P.Ginv[P.offG[j] + (size_t)a * r + q];
      mpfr_mul_2si(g.v, g.v, e, MPFR_RNDN);
    }
  }
}

// Takes back what weigh_rows() did, exactly: the rows and the maps are again those of a reading without weights.
inline void unweigh_rows(HiProblem& P) {
  const int n = P.n;
#pragma omp parallel for schedule(dynamic, 16)
  for (long j = 0; j < P.nblk; ++j) {
    const int r = P.r[j];
    for (int q = 0; q < r; ++q) {
      const long i = P.offR[j] + q, e = P.weight_exp[i];
      if (e == 0) continue;
      for (int k = 0; k < n; ++k) {
        Mp& v = P.Q[(size_t)k * P.m + i];
        mpfr_mul_2si(v.v, v.v, e, MPFR_RNDN);
        if (!P.err_row.empty()) {
          // (weigh_rows() took er to err_exp(2^er 2^-e) = er - e + 1)
          int32_t& er = P.err_row[(size_t)k * P.m + i];
          if (er != HiProblem::ERR_EXACT) er = (int32_t)std::max<long>(INT32_MIN + 1, std::min<long>(INT32_MAX, (long)er + e - 1));
        }
      }
      for (int a = 0; a < r; ++a) {
        Mp& g = P.Ginv[P.offG[j] + (size_t)a * r + q];
        mpfr_mul_2si(g.v, g.v, -e, MPFR_RNDN);
      }
    }
  }
  if (P.unframed) {
    P.offG.clear();
    P.Ginv.clear();
    P.nblk_metric = P.m_metric = 0;
    P.unframed = false;
  }
  P.weighted = false;
  P.weight_lo = P.weight_hi = 0;
  P.raised.clear();
  P.weight_exp.clear();
}

// The change of variables as the rest of the program sees it: each map is a product with Rp or Tp, or a triangular
// solve with the other (HiProblem::basis).

// yt = Rp y
inline std::vector<Mp> to_solver(const HiProblem& P, const std::vector<Mp>& y) {
  const int n = P.n;
  std::vector<Mp> yt(n);
  if (P.basis == HiProblem::Basis::R) {
    for (int k = 0; k < n; ++k) {
      Mp acc(0);
      for (int l = k; l < n; ++l) acc += P.Rp[(size_t)k * n + l] * y[l];
      yt[k] = acc;
    }
  } else if (P.basis == HiProblem::Basis::T) {
    for (int k = n - 1; k >= 0; --k) {
      Mp sacc = Mp::rounded(y[k]);
      for (int l = k + 1; l < n; ++l) sacc -= P.Tp[(size_t)k * n + l] * yt[l];
      yt[k] = sacc / P.Tp[(size_t)k * n + k];
    }
  } else { fprintf(stderr, "internal error: the change of variables is used before it is computed\n"); exit(1); }
  return yt;
}
// y = Rp^-1 yt, the free variables of the file
inline std::vector<Mp> to_file(const HiProblem& P, const std::vector<Mp>& yt) {
  const int n = P.n;
  std::vector<Mp> yo(n);
  if (P.basis == HiProblem::Basis::R) {
    for (int k = n - 1; k >= 0; --k) {
      Mp sacc = yt[k];
      for (int l = k + 1; l < n; ++l) sacc -= P.Rp[(size_t)k * n + l] * yo[l];
      yo[k] = sacc / P.Rp[(size_t)k * n + k];
    }
  } else if (P.basis == HiProblem::Basis::T) {
    for (int k = 0; k < n; ++k) {
      Mp acc(0);
      for (int l = k; l < n; ++l) acc += P.Tp[(size_t)k * n + l] * yt[l];
      yo[k] = acc;
    }
  } else { fprintf(stderr, "internal error: the change of variables is used before it is computed\n"); exit(1); }
  return yo;
}
// bt = Rp^-T b, so that b.y = bt.yt
inline std::vector<Mp> objective_to_solver(const HiProblem& P, const std::vector<Mp>& b) {
  const int n = P.n;
  std::vector<Mp> bt(n);
  if (P.basis == HiProblem::Basis::R) {
    for (int k = 0; k < n; ++k) {
      Mp s = b[k];
      for (int l = 0; l < k; ++l) s -= P.Rp[(size_t)l * n + k] * bt[l];
      bt[k] = s / P.Rp[(size_t)k * n + k];
    }
  } else if (P.basis == HiProblem::Basis::T) {
    for (int k = 0; k < n; ++k) {
      Mp acc(0);
      for (int l = 0; l <= k; ++l) acc += P.Tp[(size_t)l * n + k] * b[l];
      bt[k] = acc;
    }
  } else { fprintf(stderr, "internal error: the change of variables is used before it is computed\n"); exit(1); }
  return bt;
}
// A bound on the 2-norm of the rounding in bt = objective_to_solver(P, b).  With Tp: (n + 2) 2^-prec sum_l |T_lk| |b_l|
// in component k.  With Rp (forward substitution, backward error (n + 1) 2^-prec |Rp|): 2 (n + 2) 2^-prec
// || |R| |R^-1| ||_F |bt|, from HiProblem::tri_cond.
inline Mp objective_rounding(const HiProblem& P, const std::vector<Mp>& b, const std::vector<Mp>& bt) {
  const int n = P.n;
  const long prec = (long)Mp::prec;
  Mag s2;
  if (P.basis == HiProblem::Basis::T) {
    for (int k = 0; k < n; ++k) {
      Mag acc;
      for (int l = 0; l <= k; ++l) acc = acc + mag_up(P.Tp[(size_t)l * n + k]) * mag_up(b[l]);
      s2 = s2 + acc * acc;
    }
    return mag_mp(mag_shift(mag_sqrt(s2), -prec) * ((double)n + 2.0));
  }
  for (int k = 0; k < n; ++k) { const Mag a = mag_up(bt[k]); s2 = s2 + a * a; }
  const Mag kf = mag_2exp((long)std::ceil(P.tri_cond));
  return mag_mp(mag_shift(mag_sqrt(s2) * kf, -prec) * (2.0 * ((double)n + 2.0)));
}
// The reader's bounds on the objective, b_err, in the solver's variables: an error d in b_k moves bt by <= d tau_k.
inline Mp objective_input_error(const HiProblem& P, const std::vector<Mag>& b_err) {
  Mag acc;
  for (int k = 0; k < P.n && k < (int)b_err.size() && k < (int)P.tau.size(); ++k) acc = acc + b_err[k] * P.tau[k];
  return mag_mp(acc);
}
// The solver's variables divided by 2^shift: Rp / 2^shift and Tp 2^shift, exact.  The caller multiplies Q by 2^shift.
inline void rescale_solver_variables(HiProblem& P, long shift) {
  const size_t nn = (size_t)P.n * P.n;
  if (P.basis == HiProblem::Basis::R) {
#pragma omp parallel for schedule(static)
    for (size_t q = 0; q < nn; ++q) mpfr_mul_2si(P.Rp[q].v, P.Rp[q].v, -shift, MPFR_RNDN);
  } else if (P.basis == HiProblem::Basis::T) {
#pragma omp parallel for schedule(static)
    for (size_t q = 0; q < nn; ++q) mpfr_mul_2si(P.Tp[q].v, P.Tp[q].v, shift, MPFR_RNDN);
  } else { fprintf(stderr, "internal error: the change of variables is used before it is computed\n"); exit(1); }
}

// First rule of the route (--ortho auto): the fast routine holds the rows to 2^-ROW_BITS, so it is used only for
// tolerances ORTHO_MARGIN_BITS above that (down to 2^-221 = 3.0e-67); below, a tolerance could be "reached" and
// mean nothing.
constexpr int ORTHO_MARGIN_BITS = 40;
inline double ortho_tightest_tolerance() { return std::ldexp(1.0, -(ortho_modular::ROW_BITS - ORTHO_MARGIN_BITS)); }
inline bool ortho_fast_allowed(double tol) { return tol >= ortho_tightest_tolerance(); }   // (false for a NaN)
// Second rule: the rows of the fast routine are orthonormal to 2^-ORTH_BITS only, so its variables mix with weights of
// that size, harmless while the scales of the file lie within 2^Scales::FAST of each other.  far_apart() checks the
// sizes that the iteration will see, before a common scale is removed; beyond, precondition() returns rows_again
// (not under --ortho fast).
static_assert(Scales::FAST < ortho_modular::ORTH_BITS, "the scales allowed to the fast route must stay below what it guarantees of its rows");
static_assert(Scales::FAST < Scales::AGREE, "a file from which a common scale is removed is one that the fast route leaves to Gram-Schmidt");
inline Apart far_apart(const Scales& S) {
  using End = Apart::End;
  Apart a;
  const long F = Scales::FAST;
  const bool scaled = S.shown && S.scale != LONG_MIN, columns = S.weak_block >= 0;
  auto ratio = [](long bits, long block) { return bits >= 0 ? End{Apart::constants, bits, block} : End{Apart::rows, -bits, block}; };
  // One measure too far by itself: a scale of the whole file first, then the ratios of blocks (independent of the
  // axes); the columns last, since a weak column of the fast route can be the mixing itself.
  if (scaled && S.scale > F) a.far = End{Apart::common, S.scale, S.scale_block};
  else if (S.have && S.hi < -F) a.far = End{Apart::common, S.hi, S.hi_block};
  else if (S.have && ((S.hi > F && S.hi >= -S.lo) || S.lo < -F)) {
    const bool top = S.hi > F && S.hi >= -S.lo;
    a.far = top ? ratio(S.hi, S.hi_block) : ratio(S.lo, S.lo_block);
    if (S.lo_block != S.hi_block) a.other = top ? ratio(S.lo, S.lo_block) : ratio(S.hi, S.hi_block);
  }
  else if (scaled && S.scale < -F) a.far = End{Apart::narrow, -S.scale, S.scale_block};
  else if (columns && S.strong > F) a.far = End{Apart::row, S.strong, S.strong_block};
  else if (columns && S.weak < -F) a.far = End{Apart::weak, -S.weak, S.weak_block};
  else if (S.loose_block >= 0 && S.loose < -F) a.far = End{Apart::loose, -S.loose, S.loose_block};
  else {
    // Or two measures together: the scale farthest above the unit and the one farthest below.
    End above, below;
    auto take = [](End& e, Apart::What w, long bits, long block) { if (bits > e.bits) e = End{w, bits, block}; };
    if (S.have) { take(above, Apart::constants, S.hi, S.hi_block); take(below, Apart::rows, -S.lo, S.lo_block); }
    if (scaled) { take(above, Apart::common, S.scale, S.scale_block); take(below, Apart::narrow, -S.scale, S.scale_block); }
    if (columns) { take(above, Apart::weak, -S.weak, S.weak_block); take(below, Apart::row, S.strong, S.strong_block); }
    if (S.loose_block >= 0) take(above, Apart::loose, -S.loose, S.loose_block);
    if (above.bits + below.bits > F) {
      a.far = above.bits >= below.bits ? above : below;
      a.other = above.bits >= below.bits ? below : above;
    }
  }
  return a;
}

// The larger limit.  With OrthoChoice::keep the exact products may be kept beyond 2^Scales::FAST, up to
// L = floor(-log2 mix) - ORTHO_KEEP_MARGIN, mix being a measured bound on the 2-norm of a column of Q^T Q - 1
// (row_mixing): the mixing then stays 2^-ORTHO_KEEP_MARGIN below the constants of every constraint (3 bits, as the
// measures of Scales are read from exponents).  A scale of the whole file is still compared with 2^Scales::FAST.
constexpr long ORTHO_KEEP_MARGIN = 3;
constexpr int ORTHO_KEEP_WIDE_DIGITS = 5;   // the digits of 24 bits of the triangular matrix in a second computation: 120 bits

// The scales farthest above and below the unit, with their measures and blocks, in bits (0: none on that side); their
// sum is the spread.  The same statements as the last branch of far_apart().
inline void scale_ends(const Scales& S, Apart::End& above, Apart::End& below) {
  using End = Apart::End;
  const bool scaled = S.shown && S.scale != LONG_MIN, columns = S.weak_block >= 0;
  above = End();
  below = End();
  auto take = [](End& e, Apart::What w, long bits, long block) { if (bits > e.bits) e = End{w, bits, block}; };
  if (S.have) { take(above, Apart::constants, S.hi, S.hi_block); take(below, Apart::rows, -S.lo, S.lo_block); }
  if (scaled) { take(above, Apart::common, S.scale, S.scale_block); take(below, Apart::narrow, -S.scale, S.scale_block); }
  if (columns) { take(above, Apart::weak, -S.weak, S.weak_block); take(below, Apart::row, S.strong, S.strong_block); }
  if (S.loose_block >= 0) take(above, Apart::loose, -S.loose, S.loose_block);
}
// far_apart() with `limit` in the place of Scales::FAST, but for a scale of the whole file, which is still compared
// with Scales::FAST (a file from which a common scale is removed stays with Gram-Schmidt).
inline Apart far_apart_within(const Scales& S, const long limit) {
  using End = Apart::End;
  Apart a;
  const long F = Scales::FAST, L = limit;
  const bool scaled = S.shown && S.scale != LONG_MIN, columns = S.weak_block >= 0;
  auto ratio = [](long bits, long block) { return bits >= 0 ? End{Apart::constants, bits, block} : End{Apart::rows, -bits, block}; };
  if (scaled && S.scale > F) a.far = End{Apart::common, S.scale, S.scale_block};
  else if (S.have && S.hi < -F) a.far = End{Apart::common, S.hi, S.hi_block};
  else if (S.have && ((S.hi > L && S.hi >= -S.lo) || S.lo < -L)) {
    const bool top = S.hi > L && S.hi >= -S.lo;
    a.far = top ? ratio(S.hi, S.hi_block) : ratio(S.lo, S.lo_block);
    if (S.lo_block != S.hi_block) a.other = top ? ratio(S.lo, S.lo_block) : ratio(S.hi, S.hi_block);
  }
  else if (scaled && S.scale < -L) a.far = End{Apart::narrow, -S.scale, S.scale_block};
  else if (columns && S.strong > L) a.far = End{Apart::row, S.strong, S.strong_block};
  else if (columns && S.weak < -L) a.far = End{Apart::weak, -S.weak, S.weak_block};
  else if (S.loose_block >= 0 && S.loose < -L) a.far = End{Apart::loose, -S.loose, S.loose_block};
  else {
    End above, below;
    scale_ends(S, above, below);
    if (above.bits + below.bits > L) {
      a.far = above.bits >= below.bits ? above : below;
      a.other = above.bits >= below.bits ? below : above;
    }
  }
  return a;
}

// The measure: how far the columns of the rows Q are from orthonormal.
struct RowMixing {
  bool ok = false;       // the product was formed and every number of it is finite
  double col = 0;        // a bound on the largest 2-norm of a column of Q^T Q - 1: the measure plus what it cannot see
  double entry = 0;      // the largest entry of |Q^T Q - 1| as it was measured
  double blind = 0;      // what the measure cannot see of an entry: the bound on the error of the product, the largest
  double seconds = 0;
};
// Rows per slab of the measure: at most 64 MB of double-double numbers, 1024 at least; a function of m and n alone.
inline long row_mixing_slab(const long m, const int n) {
  return std::min<long>(m, std::max<long>(1024, (long)(((size_t)64 << 20) / ((size_t)16 * (size_t)n))));
}
// What the product cannot see of an entry, in units of sqrt(S_kk S_ll): the bound of the kernel for a slab, 2 for
// the rounding of the rows to double-double, 4 per sum of slabs and for the 1 off the diagonal, 1% for second order.
inline double row_mixing_unit(const long m, const int n) {
  const long per = row_mixing_slab(m, n), slabs = (m + per - 1) / per;
  return (1243.0 + 3.0 * (double)per / 32.0 + 2.0 + 4.0 * (double)slabs) * 0x1p-106 * 1.01;
}
// What the measure returns for rows whose columns are orthonormal beyond what it sees: sqrt(n) times that unit.
inline double row_mixing_floor(const long m, const int n) { return row_mixing_unit(m, n) * std::sqrt((double)n); }
// Q: m x n, column-major, as the exact products left it (before any block operation); read, not written.  No memory,
// `fail` (a test), or a number that is not finite: ok is false.
inline RowMixing row_mixing(const std::vector<Mp>& Q, const long m, const int n, const bool fail = false) {
  RowMixing R;
  const double t0 = omp_get_wtime();
  if (m <= 0 || n <= 0) return R;
  const long per = row_mixing_slab(m, n);
  try {
    if (fail) throw std::bad_alloc();
    std::vector<dd> A((size_t)per * n), S((size_t)n * n), part((size_t)n * n);
    std::vector<double> diag(n);
    bool finite = true;
    long slabs = 0;
    for (long i0 = 0; i0 < m && finite; i0 += per, ++slabs) {
      const long rows = std::min(per, m - i0);
      bool fine = true;
#pragma omp parallel for schedule(static) reduction(&& : fine)
      for (int k = 0; k < n; ++k) {
        const Mp* col = &Q[(size_t)k * m + i0];
        dd* a = &A[(size_t)k * rows];
        for (long i = 0; i < rows; ++i) {
          from_mp(a[i], col[i]);
          if (!is_finite(a[i])) fine = false;
        }
      }
      if (!fine) { finite = false; break; }
      syrk_tiles::syrk(A.data(), rows, n, part.data());
      for (int l = 0; l < n; ++l)
        for (int k = 0; k <= l; ++k) {
          const size_t q = (size_t)l * n + k;
          S[q] = slabs == 0 ? part[q] : S[q] + part[q];
        }
    }
    const double unit = row_mixing_unit(m, n);
    for (int k = 0; k < n && finite; ++k) {
      diag[k] = std::fabs(S[(size_t)k * n + k].hi) + std::fabs(S[(size_t)k * n + k].lo);
      if (!std::isfinite(diag[k])) finite = false;
    }
    if (finite) {
      double worst_col = 0, worst_entry = 0, worst_blind = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(max : worst_col, worst_entry, worst_blind)
      for (int l = 0; l < n; ++l) {
        double acc = 0;
        for (int k = 0; k < n; ++k) {
          const dd s = k <= l ? S[(size_t)l * n + k] : S[(size_t)k * n + l];
          const double e = std::fabs(k == l ? (s - dd(1.0)).hi : s.hi + s.lo);
          const double blind = unit * std::sqrt(diag[k] * diag[l]);
          worst_entry = std::max(worst_entry, e);
          worst_blind = std::max(worst_blind, blind);
          acc += (e + blind) * (e + blind);
        }
        worst_col = std::max(worst_col, std::sqrt(acc));
      }
      R.col = worst_col;
      R.entry = worst_entry;
      R.blind = worst_blind;
      R.ok = std::isfinite(worst_col) && worst_col > 0;
    }
  } catch (const std::bad_alloc&) {
    R = RowMixing();
  }
  R.seconds = omp_get_wtime() - t0;
  return R;
}
// floor(-log2 col) - ORTHO_KEEP_MARGIN, from the exponent of col, not a logarithm: col = f 2^e with 1/2 <= f < 1, so
// floor(-log2 col) is 1 - e for f = 1/2 and -e otherwise.  col: positive and finite.
inline long ortho_keep_limit(const double col) {
  int e = 0;
  const double f = std::frexp(col, &e);
  return (f == 0.5 ? 1 - (long)e : -(long)e) - ORTHO_KEEP_MARGIN;
}
// Kept beyond the first limit only if no entry of the triangular matrix that must be zero came out nonzero (-1,
// no memory for the count, is not zero): each such entry fills places of the rows that are exact zeros, and costs
// every step.
inline bool keep_cost_ok(const ortho_modular::Result& res) { return res.zeros_lost == 0; }

// precondition() forms products of two numbers; beyond the exponents of MPFR, 2^+-(2^30), such a product becomes a
// zero or an infinity that the tests would misread.  A number beyond 2^+-REACH_BITS (about 1e+-150000000) is refused.
constexpr long REACH_BITS = 500000000;
static_assert(2 * REACH_BITS + 64 < (1L << 30), "the square of a number within the reach, summed over the rows, must stay inside the exponent range of MPFR");

enum class Preconditioned {
  done,
  rows_again,    // the exact products are not to be used (P.ortho.apart says why): read P again, precondition with gs
  out_of_reach   // a number is beyond 2^+-REACH_BITS (P.reach_block, P.reach_exp); nothing was computed
  // (returned only to a caller that set OrthoChoice::keep)
  , rows_again_wider   // 72 bits do not reach the scales of the file, 120 would: read P again for OrthoChoice::wide
};
// orthonormalise() for each group alone (count 1: for the whole).  Nothing is written if one of them fails.  With weights of the rows
// (P.raised) the rows that carry more than LONE_ROW of a direction alone are counted before anything is written: *lone; if there is
// one, nothing is written either, and the result is false with an empty res.why.
inline bool orthonormalise_groups(HiProblem& P, const Groups& G, const ortho_modular::Call& call, ortho_modular::Result& res, long* lone) {
  const long m = P.m;
  const int n = P.n, count = std::max(1, G.count);
  *lone = 0;
  res = ortho_modular::Result();
  res.depth = -1e300;
  std::vector<std::vector<long>> rows(count);
  std::vector<ortho_modular::Pending> part(count);
  if (count > 1)
    for (long i = 0; i < m; ++i) if (G.row[i] >= 0) rows[G.row[i]].push_back(i);
  // the numbers of group g, out of P.Q into an array of their own or back
  auto move = [&](const int g, std::vector<Mp>& Q, const bool out) {
    const std::vector<int>& cols = G.cols[g];
    const long mg = (long)rows[g].size();
    if (out) {
      Q.clear();
      Q.reserve((size_t)mg * cols.size());
      for (size_t i = 0; i < (size_t)mg * cols.size(); ++i) Q.push_back(Mp::none());
    }
#pragma omp parallel for schedule(static)
    for (size_t a = 0; a < cols.size(); ++a)
      for (long i = 0; i < mg; ++i) {
        Mp& here = P.Q[(size_t)cols[a] * m + rows[g][i]];
        Mp& there = Q[a * mg + i];
        if (out) there = std::move(here);
        else here = std::move(there);
      }
  };
  std::vector<Mp> Q;
  std::vector<double> square;
  for (int g = 0; g < count; ++g) {
    const long mg = count > 1 ? (long)rows[g].size() : m;
    const int ng = count > 1 ? (int)G.cols[g].size() : n;
    ortho_modular::Result one;
    if (count > 1) move(g, Q, true);
    const bool ok = ortho_modular::compute(count > 1 ? Q : P.Q, mg, ng, (size_t)ng * ng, call, one, part[g]);
    if (count > 1) move(g, Q, false);
    res.seconds += one.seconds;
    res.depth = std::max(res.depth, one.depth);
    res.rows_per_block = one.rows_per_block;
    res.t_digits = one.t_digits;
    if (one.zeros_must < 0 || res.zeros_must < 0) res.zeros_must = res.zeros_lost = -1;
    else { res.zeros_must += one.zeros_must; res.zeros_lost += one.zeros_lost; }
    res.zeros_seconds += one.zeros_seconds;
    if (!ok) { res.why = one.why; return false; }
    if (P.weighted) {   // |row of Q|^2 is the part of a direction that the row carries: at most 1
      ortho_modular::row_squares(part[g], mg, ng, square);
      for (long i = 0; i < mg; ++i) if (P.raised[count > 1 ? rows[g][i] : i] && square[i] > LONE_ROW) ++*lone;
    }
  }
  if (*lone) return false;
  const double t0 = omp_get_wtime();
  for (int g = 0; g < count; ++g) {
    if (count == 1) { ortho_modular::write_result(part[g], P.Q, m, n, P.Tp); continue; }
    const std::vector<int>& cols = G.cols[g];
    const int ng = (int)cols.size();
    std::vector<Mp> T((size_t)ng * ng, Mp());
    move(g, Q, true);
    ortho_modular::write_result(part[g], Q, (long)rows[g].size(), ng, T);
    move(g, Q, false);
    part[g] = ortho_modular::Pending();
    for (int a = 0; a < ng; ++a)
      for (int b = a; b < ng; ++b) P.Tp[(size_t)cols[a] * n + cols[b]] = std::move(T[(size_t)a * ng + b]);
  }
  part.clear();
  modmat::pool_clear();   // (the digits of the triangular matrices came from the pool, and have just gone back to it)
  res.seconds += omp_get_wtime() - t0;
  res.ok = true;
  return true;
}
struct OrthoChoice {
  enum Mode { automatic, fast, gs };
  Mode mode = automatic;
  bool allowed = true;     // ortho_fast_allowed() of the tightest tolerance (the first rule)
  std::string why_not;     // if !allowed: the reason, for the report
  bool stages = false;     // the stage times of the fast routine on stderr (--verbose)
  // keep: the exact products may be kept beyond the first limit (the larger limit); with keep false, wide and fault
  // do nothing in precondition().  wide: the second computation, with 120 bits.  fault: SCONE_KEEP_FAULT
  // (docs/DEVELOPING.md).
  enum Fault { no_fault, fault_exit, fault_count, fault_measure, fault_count2, fault_measure2, fault_giveup2, fault_exit2 };
  bool keep = false;
  bool wide = false;
  Fault fault = no_fault;
};
// A residual within RANK_GUARD bits of the roundoff is noise: the column is dependent.
const long RANK_GUARD = 100;
// The range of --prec: below RANK_GUARD + 1 bits no column passes the rank test; above 2^24, numbers within the reach
// times tolerances such as 2^-(2 prec) leave the exponent range of MPFR.
constexpr long PREC_MIN = RANK_GUARD + 1, PREC_MAX = 1L << 24;
static_assert(2 * REACH_BITS + 4 * PREC_MAX + 64 < (1L << 30), "two numbers within the reach times four tolerances of 2^-prec must stay inside the exponent range of MPFR");

// A hash of the values of a vector, for comparisons between builds, machines and thread counts (SCONE_ORTHO_HASH=1).
inline unsigned long long hash_values(const std::vector<Mp>& v) {
  unsigned long long h = 1469598103934665603ull;
  auto mix = [&](unsigned long long x) {
    for (int b = 0; b < 8; ++b) { h ^= (x >> (8 * b)) & 0xFF; h *= 1099511628211ull; }
  };
  mpz_t z;
  mpz_init(z);
  for (const Mp& x : v) {
    if (mpfr_zero_p(x.v)) { mix(0); continue; }
    if (!mpfr_number_p(x.v)) { mix(0xDEADull); continue; }
    long e = (long)mpfr_get_z_2exp(z, x.v);
    const size_t tz = mpz_scan1(z, 0);
    mpz_tdiv_q_2exp(z, z, tz);
    e += (long)tz;
    mix((unsigned long long)e);
    mix((unsigned long long)(long)mpz_sgn(z));
    const size_t nl = mpz_size(z);
    for (size_t i = 0; i < nl; ++i) mix((unsigned long long)mpz_getlimbn(z, i));
  }
  mpz_clear(z);
  return h;
}

// The note for a run with a developer setting of the fast routine in the environment (docs/DEVELOPING.md); empty if
// none.  ORTHO_ZETA, ORTHO_FY and ORTHO_SROWS change the bits of T and Q, and with them the hashes.
inline std::string ortho_developer_note() {
  static const char* const names[] = {"ORTHO_VERBOSE", "ORTHO_MB", "ORTHO_R0", "ORTHO_ZETA", "ORTHO_FY", "ORTHO_B1", "ORTHO_SROWS", "ORTHO_FALLBACK", "ORTHO_FAIL_LATE"};
  std::string set;
  bool bits = false;
  for (const char* name : names) {
    const char* value = getenv(name);
    if (!value) continue;
    set += (set.empty() ? "" : ", ") + std::string(name) + "=" + value;
    if (!strcmp(name, "ORTHO_ZETA") || !strcmp(name, "ORTHO_FY") || !strcmp(name, "ORTHO_SROWS")) bits = true;
  }
  if (set.empty()) return "";
  return "the change of variables was computed with developer settings (environment: " + set + ")" +
         (bits ? ": its hashes are then not the reference ones.\n    ORTHO_ZETA, ORTHO_FY and ORTHO_SROWS, unless they hold their defaults, change the bits of "
                 "its triangular matrix T and of its rows Q:\n    another valid pair. Another hash (SCONE_ORTHO_HASH=1) does not mean a wrong build here."
               : ".\n    None of these is meant to change the bits that the exact products compute (ORTHO_ZETA, ORTHO_FY and ORTHO_SROWS do).");
}

// Modified Gram-Schmidt, right-looking so that the trailing columns update in parallel: Abar = Q Rp, Q in place of
// Abar.  The inner product is over the first m_metric rows (all rows if 0); a column that those rows do not see falls
// back to all rows (n_null_dirs).  A column dependent at the working precision ends the run, naming the variable.
inline void gram_schmidt(HiProblem& P, bool verbose) {
  const long m = P.m;
  const int n = P.n;
  const long mu = P.m_metric > 0 ? P.m_metric : m;
  P.Rp.assign((size_t)n * n, Mp());
  // the size of each column over the metric rows (the scale of another row decides nothing), and over all rows
  std::vector<Mp> orig(n), orig_all(n);
#pragma omp parallel for schedule(static)
  for (int k = 0; k < n; ++k) {
    orig[k] = dot_k(&P.Q[(size_t)k * m], &P.Q[(size_t)k * m], mu);
    orig_all[k] = dot_k(&P.Q[(size_t)k * m], &P.Q[(size_t)k * m], m);
  }
  double worst = 0;   // log2 of the largest norm reduction of a column
  const long GUARD = RANK_GUARD;
  Mp floor_ratio, null_ratio;
  mpfr_set_ui_2exp(floor_ratio.v, 1, -((long)Mp::prec - GUARD), MPFR_RNDN);
  mpfr_set_ui_2exp(null_ratio.v, 1, -(long)(3 * Mp::prec) / 2, MPFR_RNDN);   // norm below 2^-(0.75 prec) of the column's
  P.n_null_dirs = 0;
  for (int k = 0; k < n; ++k) {
    Mp* ck = &P.Q[(size_t)k * m];
    long rows = mu;
    Mp nr2 = dot_k(ck, ck, rows);
    Mp ref = orig[k];
    if (rows < m && (mpfr_zero_p(orig[k].v) || !(nr2 > orig[k] * null_ratio))) {   // invisible to the metric rows
      rows = m;
      nr2 = dot_k(ck, ck, rows);
      ref = orig_all[k];
      ++P.n_null_dirs;
    }
    if (!(nr2 > ref * floor_ratio * floor_ratio)) {
      // Name the variable by its place in the file: after an elimination column k is another variable there (P.efree
      // counts without the variable that the normalisation of a matrix file fixes).
      const int free_k = P.n_full ? P.efree[k] : k, in_file = (free_k < P.inorm ? free_k : free_k + 1) + 1;
      const char* eq = P.n_full ? " once the equalities are imposed" : "";
      if (mpfr_zero_p(orig_all[k].v))
        fprintf(stderr,
                "variable %d of the file (counting from 1): no inequality constraint depends on it%s. "
                "Every variable must appear in a constraint.\n", in_file, eq);
      else
        fprintf(stderr,
                "variable %d of the file (counting from 1) is linearly dependent on the previous ones%s: "
                "the problem is rank deficient at %ld bits (raise --prec). What is left of its column once the previous ones are "
                "taken out is less than 2^-%ld of it. That is also what happens when the constraints that tell this variable from "
                "the others are written at a scale that far below the rest: then write the constraints in comparable units.\n",
                in_file, eq, (long)Mp::prec, (long)Mp::prec - GUARD);
      exit(1);
    }
    {   // bits by which orthogonalisation shrank this column (the cancellation depth)
      long e1, e2;
      double f1 = mpfr_get_d_2exp(&e1, ref.v, MPFR_RNDN), f2 = mpfr_get_d_2exp(&e2, nr2.v, MPFR_RNDN);
      double lg = 0.5 * ((std::log2(f1) + (double)e1) - (std::log2(f2) + (double)e2));
      if (lg > worst) worst = lg;
    }
    Mp nr = sqrt(nr2);
    P.Rp[(size_t)k * n + k] = nr;
    Mp inv = Mp(1) / nr;
#pragma omp parallel for schedule(static)
    for (long i0 = 0; i0 < m; i0 += 1024) {
      long i1 = std::min(m, i0 + 1024);
      for (long i = i0; i < i1; ++i) mpfr_mul(ck[i].v, ck[i].v, inv.v, MPFR_RNDN);
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (int j = k + 1; j < n; ++j) {
      Mp* cj = &P.Q[(size_t)j * m];
      Mp rkj = dot_k(ck, cj, rows);
      axpy_k(-rkj, ck, cj, m);
      P.Rp[(size_t)k * n + j] = std::move(rkj);
    }
    if (verbose && (k % 16 == 15 || k == n - 1)) { fprintf(stderr, "\r  orthogonalised %d / %d columns", k + 1, n); fflush(stderr); }
  }
  if (verbose) fprintf(stderr, "\n");
  P.cond_estimate = worst;
}

// || |R| |R^-1| ||_F for R = P.Rp: row i of Q as held is off by at most (n + 1) 2^-prec |q_i| times this (the
// backward error of Gram-Schmidt).  R^-1 at the working precision, of which only the sizes are used.  *tau: the
// 2-norms of the rows of R^-1, with a margin; *rcol2: the squared 2-norms of the columns of R.
inline Mag triangular_condition(const HiProblem& P, std::vector<Mag>* tau = nullptr, std::vector<Mag>* rcol2 = nullptr) {
  const int n = P.n;
  std::vector<Mag> aR((size_t)n * n), aX((size_t)n * n);
#pragma omp parallel for schedule(dynamic, 4)
  for (int j = 0; j < n; ++j) {
    std::vector<Mp> x(j + 1);
    x[j] = Mp(1) / P.Rp[(size_t)j * n + j];
    for (int i = j - 1; i >= 0; --i) {
      Mp acc(0);
      for (int k = i + 1; k <= j; ++k) acc += P.Rp[(size_t)i * n + k] * x[k];
      x[i] = -acc / P.Rp[(size_t)i * n + i];
    }
    for (int i = 0; i <= j; ++i) {
      aX[(size_t)i * n + j] = mpfr_number_p(x[i].v) ? mag_up(x[i]) : mag_2exp(LONG_MAX / 8);
      aR[(size_t)i * n + j] = mag_up(P.Rp[(size_t)i * n + j]);
    }
  }
  std::vector<Mag> col2(n);   // per column j, the sum over i of the squares of (|R| |R^-1|)_ij
#pragma omp parallel for schedule(dynamic, 4)
  for (int j = 0; j < n; ++j) {
    Mag acc;
    for (int i = 0; i <= j; ++i) {
      Mag kij;
      for (int k = i; k <= j; ++k) kij = kij + aR[(size_t)i * n + k] * aX[(size_t)k * n + j];
      acc = acc + kij * kij;
    }
    col2[j] = acc;
  }
  Mag f2;
  for (int j = 0; j < n; ++j) f2 = f2 + col2[j];
  if (tau) {
    tau->assign(n, Mag());
    for (int i = 0; i < n; ++i) {
      Mag t2;
      for (int j = i; j < n; ++j) t2 = t2 + aX[(size_t)i * n + j] * aX[(size_t)i * n + j];
      (*tau)[i] = mag_sqrt(t2) * 1.001;
    }
  }
  if (rcol2) {
    rcol2->assign(n, Mag());
    for (int j = 0; j < n; ++j) {
      Mag r2;
      for (int i = 0; i <= j; ++i) r2 = r2 + aR[(size_t)i * n + j] * aR[(size_t)i * n + j];
      (*rcol2)[j] = r2;
    }
  }
  return mag_sqrt(f2);
}
// The largest row sum of |Q^T Q - 1| over the first `rows` rows, in double precision with its rounding counted: by
// Gershgorin, every eigenvalue of Q^T Q is within that of 1.  Infinite if an entry is no double or beyond 2^400.
inline double gram_deviation(const HiProblem& P, long rows) {
  const int n = P.n;
  const long m = P.m;
  std::vector<double> Qd((size_t)rows * n);
  bool bad = false;
#pragma omp parallel for schedule(static) reduction(|| : bad)
  for (int k = 0; k < n; ++k)
    for (long i = 0; i < rows; ++i) {
      const double v = mpfr_get_d(P.Q[(size_t)k * m + i].v, MPFR_RNDN);
      if (!std::isfinite(v) || std::fabs(v) > 0x1p400) bad = true;
      Qd[(size_t)k * rows + i] = v;
    }
  if (bad) return std::numeric_limits<double>::infinity();
  std::vector<double> G((size_t)n * n);
#pragma omp parallel for schedule(dynamic, 4)
  for (int k = 0; k < n; ++k)
    for (int l = 0; l <= k; ++l) {
      const double* a = &Qd[(size_t)k * rows];
      const double* b = &Qd[(size_t)l * rows];
      double acc = 0;
      for (long i = 0; i < rows; ++i) acc += a[i] * b[i];
      G[(size_t)k * n + l] = acc;
      G[(size_t)l * n + k] = acc;
    }
  double top = 1, worst = 0;
  for (int k = 0; k < n; ++k) top = std::max(top, G[(size_t)k * n + k]);
  for (int k = 0; k < n; ++k) {
    double sum = 0;
    for (int l = 0; l < n; ++l) sum += std::fabs(G[(size_t)k * n + l] - (k == l ? 1.0 : 0.0));
    worst = std::max(worst, sum);
  }
  return worst * (1.0 + 0x1p-40) + (double)n * ((double)rows + 4.0) * 0x1p-52 * 1.01 * top;
}

// Change of variables yt = Rp y, Abar = Q Rp, Q in place of the rows; then every block is brought to unit size.  The
// exact products are tried where the inner product is over all rows and the first rule allows them (never under
// --ortho gs): they return Q and Tp = Rp^-1, or write nothing.  Gram-Schmidt otherwise; it alone has the rank test.
// P.cond_estimate is max_k log2(|a_k| / (Rp)_kk) on both routes.  rows_again: the file is to be read again.
inline Preconditioned precondition(HiProblem& P, bool verbose, const OrthoChoice& oc = OrthoChoice()) {
  const long m = P.m;
  const int n = P.n;
  const long mu = P.m_metric > 0 ? P.m_metric : m;
  const bool debug = getenv("SCONE_DEBUG") != nullptr, hashes = getenv("SCONE_ORTHO_HASH") != nullptr;
  const double t_reach = omp_get_wtime();
  P.basis = HiProblem::Basis::none;
  P.Rp.clear();
  P.Tp.clear();
  P.ortho = HiProblem::Ortho();
  P.frame = HiProblem::Frame();
  P.row_err.clear();
  P.row_in.clear();
  P.ent_err.clear();
  P.tau.clear();
  P.kappa = Mag();
  P.rows_rel = P.tri_cond = 0;
  {
    // Numbers beyond REACH_BITS.  What is reported does not depend on the threads: the objective first, else the first
    // block in the input, and of it the number farthest out.
    struct Far {
      long place = LONG_MAX, block = -1, exp = 0;   // place: HiProblem::orig of the block
      void take(long p, long j, long e) {
        if (p < place || (p == place && (labs(e) > labs(exp) || (labs(e) == labs(exp) && e > exp)))) { place = p; block = j; exp = e; }
      }
    } far;
    auto beyond = [](const Mp& x) { return mpfr_regular_p(x.v) && (mpfr_get_exp(x.v) > REACH_BITS || mpfr_get_exp(x.v) < -REACH_BITS); };
    for (int k = 0; k < n; ++k)
      if (beyond(P.b[k])) far.take(-1, -1, (long)mpfr_get_exp(P.b[k].v));
    if (far.place == LONG_MAX) {
#pragma omp parallel
      {
        Far mine;
#pragma omp for schedule(static) nowait
        for (int k = 0; k < n; ++k) {
          const Mp* col = &P.Q[(size_t)k * m];
          for (long i = 0; i < m; ++i) {
            if (!beyond(col[i])) continue;
            const long j = (long)(std::upper_bound(P.offR.begin(), P.offR.end(), i) - P.offR.begin()) - 1;
            mine.take(P.orig[j], j, (long)mpfr_get_exp(col[i].v));
          }
        }
#pragma omp critical(pmp_reach)
        if (mine.place != LONG_MAX) far.take(mine.place, mine.block, mine.exp);
      }
      for (long j = 0; j < P.nblk; ++j)
        for (int a = 0; a < pdim(P.d[j]); ++a)
          if (beyond(P.c[P.offS[j] + a])) far.take(P.orig[j], j, (long)mpfr_get_exp(P.c[P.offS[j] + a].v));
    }
    if (far.place != LONG_MAX) {
      P.reach_block = far.block;
      P.reach_exp = far.exp - 1;   // the number is between 2^reach_exp and twice that
      return Preconditioned::out_of_reach;
    }
  }
  // The squared norms of the columns of Abar, taken before Q replaces them, for kappa on the route without Rp:
  // column k of Rp is at most |column k of Abar| / sqrt(1 - dev) long.
  std::vector<Mag> acol2(n);
  auto column_squares = [&]() {
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n; ++k) {
      const Mp* col = &P.Q[(size_t)k * m];
      Mag acc;
      for (long i = 0; i < m; ++i) {
        if (mpfr_zero_p(col[i].v)) continue;
        const Mag a = mag_top(col[i]);
        acc = acc + a * a;
      }
      acol2[k] = acc;
    }
  };
  column_squares();
  const double t_begin = omp_get_wtime();
  if (oc.mode != OrthoChoice::gs) {
    char buf[400];
    bool tried = false;
    if (mu != m) {
      snprintf(buf, sizeof buf, "the inner product is over %ld of the %ld constraint rows (those of the norm-bounded blocks), and the exact "
               "products modulo primes handle only the inner product over all rows", mu, m);
      P.ortho.why_gs = buf;
    } else if (!oc.allowed) {
      P.ortho.why_gs = oc.why_not;
    } else {
      // A depth within RANK_GUARD + 1 bits of the precision is left to Gram-Schmidt to judge: one bit early, so that
      // the two never disagree by rounding.
      ortho_modular::Call call;
      call.verbose = oc.stages;
      call.max_depth = (double)((long)Mp::prec - RANK_GUARD - 1);
      if (oc.keep) {
        call.zeros = true;
        call.zeros_fail = oc.fault == (oc.wide ? OrthoChoice::fault_count2 : OrthoChoice::fault_count);
        if (oc.wide) call.t_digits = ORTHO_KEEP_WIDE_DIGITS;
      }
      ortho_modular::Result res;
      P.Tp.assign((size_t)n * n, Mp());
      tried = true;
      P.ortho.developer = ortho_developer_note();
      if (!P.ortho.developer.empty()) fprintf(stderr, "  NOTE: %s\n", P.ortho.developer.c_str());
      if (by_groups) {
        Groups groups;
        if (n >= GROUPS_MIN_N) {
          groups = find_groups(m, n, [&](long i, int k) { return mpfr_zero_p(P.Q[(size_t)k * m + i].v) != 0; });
          for (int g = 0; g < groups.count && groups.count > 1; ++g)
            if (groups.rows[g] < (long)groups.cols[g].size()) groups.count = 1;   // (dependent columns: the whole says why)
        }
        long lone = 0;
        P.ortho.fast = orthonormalise_groups(P, groups, call, res, &lone);
        if (lone) {   // the weights do harm: without them, from the rows that are still there
          const double first = res.seconds;
          unweigh_rows(P);
          P.lone_undone = lone;
          column_squares();
          P.ortho.fast = orthonormalise_groups(P, groups, call, res, &lone);
          res.seconds += first;
        }
        P.ortho.groups = P.ortho.fast ? std::max(1, groups.count) : 0;
        if (P.ortho.groups > 1) for (const std::vector<int>& c : groups.cols) P.ortho.group_sizes.push_back((int)c.size());
      } else P.ortho.fast = ortho_modular::orthonormalise(P.Q, m, n, P.Tp, call, res);
      if (oc.keep && oc.wide && oc.fault == OrthoChoice::fault_giveup2 && P.ortho.fast) {
        P.ortho.fast = false;
        res.why = "SCONE_KEEP_FAULT=giveup2 is set (a test)";
      }
      if (oc.keep && oc.wide && oc.fault == OrthoChoice::fault_exit2) {
        printf("NOTE: SCONE_KEEP_FAULT=exit2: this attempt ends here with exit status 1, in the change of variables, after its second computation of the exact "
               "products.\n");
        exit(1);
      }
      P.ortho.fast_seconds = res.seconds;
      if (P.ortho.fast) {
        P.basis = HiProblem::Basis::T;
        P.n_null_dirs = 0;
        P.cond_estimate = res.depth > 0 ? res.depth : 0;   // (Gram-Schmidt starts its maximum at 0 as well)
        if (oc.keep) {
          // Measured now, on the rows as the exact products left them: the block operations below change them.
          HiProblem::Ortho::Keep& K = P.ortho.keep;
          K.eligible = true;
          K.t_bits = 24 * res.t_digits;
          K.zeros_must = res.zeros_must;
          K.zeros_lost = res.zeros_lost;
          K.zeros_seconds = res.zeros_seconds;
          K.wide_limit = ortho_keep_limit(row_mixing_floor(m, n));
          RowMixing mixing;
          if (keep_cost_ok(res)) {
            mixing = row_mixing(P.Q, m, n, oc.fault == (oc.wide ? OrthoChoice::fault_measure2 : OrthoChoice::fault_measure));
            K.seconds = mixing.seconds;
            if (mixing.ok) {
              K.measured = true;
              K.mix_bits = -std::log2(mixing.col);
              K.limit = ortho_keep_limit(mixing.col);
            }
          }
          if (debug) {
            fprintf(stderr, "  [debug] exact products of an eligible run, %d bits after the binary point of their triangular matrix: ", K.t_bits);
            if (K.zeros_lost < 0) fprintf(stderr, "no memory for the count of its entries that must be zero");
            else fprintf(stderr, "%ld of its entries above the diagonal must be zero, %ld of them are not (%.3f s)", K.zeros_must, K.zeros_lost, K.zeros_seconds);
            if (K.measured)
              fprintf(stderr, "; Q^T Q - 1 in double-double, %.3f s: largest entry 2^%.1f, largest column 2^%.1f (with what the product cannot see, 2^%.1f an "
                      "entry); limit on the scales 2^%ld", K.seconds, mixing.entry > 0 ? std::log2(mixing.entry) : -1e300, -K.mix_bits, std::log2(mixing.blind), K.limit);
            else fprintf(stderr, "; no measure of Q^T Q - 1");
            fprintf(stderr, " (a measure that sees nothing gives the limit 2^%ld)\n", K.wide_limit);
          }
        }
      } else {
        std::vector<Mp>().swap(P.Tp);
        snprintf(buf, sizeof buf, "the exact products modulo primes could not certify their result after %.2f s (%s)", res.seconds, res.why.c_str());
        P.ortho.why_gs = buf;
      }
    }
    if (!P.ortho.fast && oc.mode == OrthoChoice::fast) {
      fprintf(stderr, "--ortho fast: %s. With --ortho auto, the default, modified Gram-Schmidt is used in this case.\n", P.ortho.why_gs.c_str());
      exit(1);
    }
    if (verbose && tried && !P.ortho.fast) fprintf(stderr, "  %s: modified Gram-Schmidt at %ld bits instead\n", P.ortho.why_gs.c_str(), (long)Mp::prec);
  }
  if (oc.keep && oc.wide && !P.ortho.fast) {
    P.ortho.keep.t_bits = 24 * ORTHO_KEEP_WIDE_DIGITS;
    P.ortho.keep.gave_up = P.ortho.why_gs;
    P.ortho.seconds = omp_get_wtime() - t_begin;
    return Preconditioned::rows_again;
  }
  if (!P.ortho.fast) {
    gram_schmidt(P, verbose);
    P.basis = HiProblem::Basis::R;
  }
  P.ortho.seconds = omp_get_wtime() - t_begin;
  if (hashes)
    fprintf(stderr, "  [hash] change of variables by %s: %s %016llx, Q %016llx\n", P.ortho.fast ? "exact products modulo primes" : "Gram-Schmidt",
            P.ortho.fast ? "T" : "Rp", hash_values(P.ortho.fast ? P.Tp : P.Rp), hash_values(P.Q));
  const double t_basis = omp_get_wtime();
  P.radius = 0;
  // (not where the inner product of a matrix file was widened to all rows, nor where its rows have weights: HiProblem::radius)
  if (P.nblk_metric > 0 && P.n_null_dirs == 0 && !P.widened && !P.weighted) {
    double sd = 0;
    for (long j = 0; j < P.nblk_metric; ++j) sd += (double)P.d[j] * P.d[j];
    P.radius = 2.0 * std::sqrt(sd);
  }
  // For the certificate: frame 0, and how far the rows are from those of the file (HiProblem::frame, row_err).
  const long prec_now = (long)Mp::prec;
  Mp wmin_frame;        // the smallest eigenvalue of W_j over the blocks of the inner product (a lower bound)
  double wtrace = 0;    // the largest trace of a W_j (an upper bound on its largest eigenvalue)
  Mag frob_rows2, frob_ent2;   // the squares of the Frobenius norms of the bounds on the rows and on the entries, in frame 0
  bool frame0 = true;
  {
    // (1) dev bounds |Q^T Q - 1| over the rows of the inner product: from ORTH_BITS for the exact products, measured
    // after Gram-Schmidt.  No frame 0 where Gram-Schmidt fell back to all rows: its columns are orthonormal over two
    // sets of rows.
    if (P.ortho.fast) P.frame.dev = (double)n * (std::ldexp(1.0, -ortho_modular::ORTH_BITS) + 2.0 * (double)m * 0x1p-53);
    else if (P.n_null_dirs == 0) P.frame.dev = gram_deviation(P, mu);
    else { frame0 = false; P.frame.why = "the change of variables met directions that the rows of its inner product do not see"; }
    if (frame0 && !(P.frame.dev < 0.5)) {
      frame0 = false;
      P.frame.why = "the rows of the change of variables are not orthonormal to the accuracy that the certificate asks (Gershgorin)";
    }
    // (2) The bound on the rows: the error of the routine (rel0, relative to each row) plus the reader's,
    // sum_k 2^err_row[i][k] tau_k, since an error d in coefficient k is d times row k of Tp.
    Mag rel0;
    std::vector<Mag> rcol2;   // the squares of the norms of the columns of Rp, or a bound on them
    if (P.ortho.fast) {
      rel0 = (mag_2exp(-(long)ortho_modular::ROW_BITS) + mag_2exp(-prec_now)) * std::sqrt((double)n);
      P.tau.assign(n, Mag());
#pragma omp parallel for schedule(dynamic, 16)
      for (int k = 0; k < n; ++k) {
        Mag t2;
        for (int l = k; l < n; ++l) {
          const Mp& v = P.Tp[(size_t)k * n + l];
          if (mpfr_zero_p(v.v)) continue;
          const Mag a = mpfr_number_p(v.v) ? mag_up(v) : mag_2exp(LONG_MAX / 8);
          t2 = t2 + a * a;
        }
        P.tau[k] = mag_sqrt(t2);
      }
      rcol2 = acol2;
      for (Mag& v : rcol2) v = v * (1.0 / std::max(0.25, 1.0 - P.frame.dev));
    } else {
      const Mag kf = triangular_condition(P, &P.tau, &rcol2);
      P.tri_cond = kf.m > 0 ? std::log2(kf.m) + (double)kf.e : 0;
      rel0 = mag_shift(kf, -prec_now) * (2.0 * ((double)n + 2.0));
    }
    {
      // kappa = sqrt(n) || Rp diag(tau) ||_F, column by column: not ||Rp|| ||Tp||, which a single row written at 1e150
      // would make 1e150.
      Mag t2;
      for (int k = 0; k < n; ++k) t2 = t2 + P.tau[k] * P.tau[k] * rcol2[k];
      P.kappa = mag_sqrt(t2) * std::sqrt((double)n);
    }
    if (P.err_row.size() != (size_t)m * n && P.err_ent.size() != (size_t)P.ptot * n) {
      // No reader handed on its bounds: a model instead, 2^(depth - prec) of each row.
      const long depth = (long)std::ceil(std::max(0.0, P.cond_estimate));
      rel0 = rel0 + mag_2exp(depth - prec_now) * (4.0 * ((double)n + 2.0));
    }
    P.rows_rel = rel0.m > 0 ? std::log2(rel0.m) + (double)rel0.e : -1e300;
    P.row_err.assign(m, Mag());
    P.row_in.assign(m, Mag());
    const bool have_rows = P.err_row.size() == (size_t)m * n;
#pragma omp parallel for schedule(static)
    for (long i0 = 0; i0 < m; i0 += 256) {
      const long i1 = std::min(m, i0 + 256);
      std::vector<Mag> n2(i1 - i0), in(i1 - i0);
      for (int k = 0; k < n; ++k) {
        const Mp* col = &P.Q[(size_t)k * m];
        const int32_t* ecol = have_rows ? &P.err_row[(size_t)k * m] : nullptr;
        const Mag tk = P.tau[k];
        for (long i = i0; i < i1; ++i) {
          const Mp& v = col[i];
          if (!mpfr_zero_p(v.v)) {
            const Mag a = mpfr_number_p(v.v) ? mag_up(v) : mag_2exp(LONG_MAX / 8);
            n2[i - i0] = n2[i - i0] + a * a;
          }
          if (ecol && ecol[i] != HiProblem::ERR_EXACT) in[i - i0] = in[i - i0] + err_mag(ecol[i]) * tk;
        }
      }
      for (long i = i0; i < i1; ++i) {
        P.row_in[i] = in[i - i0];
        P.row_err[i] = mag_sqrt(n2[i - i0]) * rel0 + in[i - i0];
      }
    }
    std::vector<int32_t>().swap(P.err_row);
    P.ent_err.assign((size_t)P.ptot, Mag());
    if (P.err_ent.size() == (size_t)P.ptot * n) {
#pragma omp parallel for schedule(static)
      for (long a = 0; a < P.ptot; ++a) {
        const int32_t* e = &P.err_ent[(size_t)a * n];
        Mag acc;
        for (int k = 0; k < n; ++k)
          if (e[k] != HiProblem::ERR_EXACT) acc = acc + err_mag(e[k]) * P.tau[k];
        P.ent_err[a] = acc;
      }
    }
    std::vector<int32_t>().swap(P.err_ent);
    if ((long)P.c_err.size() != P.ptot) P.c_err.assign((size_t)P.ptot, Mag());
    {
      // Frobenius norms, over the blocks of the inner product, of the bounds on the rows and the entries (frame 0).
      const long rows_used = mu, ent_used = (P.m_metric > 0 && P.nblk_metric < P.nblk) ? P.offS[P.nblk_metric] : P.ptot;
      for (long i = 0; i < rows_used; ++i) frob_rows2 = frob_rows2 + P.row_err[i] * P.row_err[i];
      long j = 0;
      for (long a = 0; a < ent_used; ++a) {
        while (j + 1 < P.nblk && P.offS[j + 1] <= a) ++j;
        // (an entry off the diagonal counts twice in the trace norm of its block)
        int i2 = 0;
        const long local = a - P.offS[j];
        while (pk(i2 + 1, 0) <= local) ++i2;
        const bool diag = local == pk(i2, i2);
        frob_ent2 = frob_ent2 + P.ent_err[a] * P.ent_err[a] * (diag ? 1.0 : 2.0);
      }
    }
    // (3) W_j = G_j^T (B_j^T B_j, in the trace product) G_j for the blocks of the inner product, in balls, and a
    //     floor under its eigenvalues
    const long nb_used = P.m_metric > 0 ? P.nblk_metric : P.nblk;
    P.frame.off.resize(P.nblk);
    long tot = 0;
    for (long j = 0; j < P.nblk; ++j) { P.frame.off[j] = tot; tot += P.d[j]; }
    P.frame.scale.assign(tot, Mp(1));
    if (frame0) {
      long nfail = 0;
#pragma omp parallel
      {
        Mp mine, lo;
        bool have = false;
        long failed = 0;
        double trace = 0;
#pragma omp for schedule(dynamic, 64) nowait
        for (long j = 0; j < nb_used; ++j) {
          const int d = P.d[j], r = P.r[j];
          const Mp* Bj = &P.B[P.offB[j]];
          {
            // B with one nonzero per row and a diagonal G (as the blocks of a native file have them): W_j is diagonal,
            // W_qq = g_q^2 sum_a wt_a B_aq^2, and its eigenvalues are read off instead of the O(r^3) way below.
            bool simple = true;
            for (int a = 0; a < pdim(d) && simple; ++a) {
              int nnz = 0;
              for (int q = 0; q < r; ++q)
                if (!mpfr_zero_p(Bj[(size_t)a * r + q].v)) ++nnz;
              if (nnz > 1) simple = false;
            }
            if (simple && j < P.nblk_metric) {
              const Mp* Gi = &P.Ginv[P.offG[j]];
              for (int a = 0; a < r && simple; ++a)
                for (int q = 0; q < r && simple; ++q)
                  if (a != q && !mpfr_zero_p(Gi[(size_t)a * r + q].v)) simple = false;
            }
            if (simple) {
              std::vector<Ball> diag(r);
              for (int a = 0; a < d; ++a)
                for (int b2 = 0; b2 <= a; ++b2)
                  for (int q = 0; q < r; ++q) {
                    const Mp& b = Bj[(size_t)pk(a, b2) * r + q];
                    if (mpfr_zero_p(b.v)) continue;
                    const Ball t = Ball(b) * Ball(b);
                    diag[q] = diag[q] + t;
                    if (a != b2) diag[q] = diag[q] + t;
                  }
              if (j < P.nblk_metric) {
                const Mp* Gi = &P.Ginv[P.offG[j]];
                for (int q = 0; q < r; ++q) diag[q] = diag[q] * (Ball(Gi[(size_t)q * r + q]) * Ball(Gi[(size_t)q * r + q]));
              }
              bool fine = true;
              double tr = 0;
              Mp least;
              for (int q = 0; q < r && fine; ++q) {
                Mp low;
                mpfr_sub(low.v, diag[q].v.v, diag[q].e.v, MPFR_RNDD);
                if (!(low > Mp(0))) { fine = false; break; }
                if (q == 0 || low < least) least = low;
                tr += mpfr_get_d(diag[q].v.v, MPFR_RNDU) + mpfr_get_d(diag[q].e.v, MPFR_RNDU);
              }
              if (!fine) { ++failed; continue; }
              if (!have || least < mine) { mine = least; have = true; }
              if (!(tr <= trace)) trace = tr;
              continue;
            }
          }
          std::vector<Ball> W((size_t)r * r), T((size_t)r * r), Wp(pdim(r));
          for (int q = 0; q < r; ++q)
            for (int q2 = 0; q2 <= q; ++q2) {
              Ball acc;
              for (int a = 0; a < d; ++a)
                for (int b2 = 0; b2 <= a; ++b2) {
                  const Ball t = Ball(Bj[(size_t)pk(a, b2) * r + q]) * Ball(Bj[(size_t)pk(a, b2) * r + q2]);
                  acc = acc + t;
                  if (a != b2) acc = acc + t;
                }
              W[(size_t)q * r + q2] = acc;
              W[(size_t)q2 * r + q] = acc;
            }
          if (j < P.nblk_metric) {   // G^T W G, G upper triangular
            const Mp* Gi = &P.Ginv[P.offG[j]];
            for (int a = 0; a < r; ++a)
              for (int q = 0; q < r; ++q) {   // T = W G
                Ball acc;
                for (int t2 = 0; t2 <= q; ++t2) acc = acc + W[(size_t)a * r + t2] * Ball(Gi[(size_t)t2 * r + q]);
                T[(size_t)a * r + q] = acc;
              }
            for (int a = 0; a < r; ++a)
              for (int q = 0; q <= a; ++q) {  // G^T T
                Ball acc;
                for (int t2 = 0; t2 <= a; ++t2) acc = acc + Ball(Gi[(size_t)t2 * r + a]) * T[(size_t)t2 * r + q];
                Wp[pk(a, q)] = acc;
              }
          } else
            for (int a = 0; a < r; ++a)
              for (int q = 0; q <= a; ++q) Wp[pk(a, q)] = W[(size_t)a * r + q];
          if (!eig_floor(r, Wp.data(), &lo)) { ++failed; continue; }
          if (!have || lo < mine) { mine = lo; have = true; }
          {
            double tr = 0;
            for (int a = 0; a < r; ++a) tr += mpfr_get_d(Wp[pk(a, a)].v.v, MPFR_RNDU) + mpfr_get_d(Wp[pk(a, a)].e.v, MPFR_RNDU);
            if (!(tr <= trace)) trace = tr;   // (also when it is not a number)
          }
        }
#pragma omp critical(pmp_frame)
        {
          nfail += failed;
          if (!(trace <= wtrace)) wtrace = trace;
          if (have && (mpfr_zero_p(wmin_frame.v) || mine < wmin_frame)) wmin_frame = mine;
        }
      }
      if (nfail || !(wmin_frame > Mp(0))) {
        frame0 = false;
        P.frame.why = "a block whose rows are not independent in the trace norm";
      }
    }
  }
  // The bounds on the rows through rows <- M rows (weight: |M|, r x r): the new row a is rounded by less than
  // (r + 2) 2^-prec sum_q |M_aq| |row q|.
  auto rows_through = [&](long j, const std::vector<Mag>& norm_before, const std::vector<Mag>& weight) {
    const int r = P.r[j];
    std::vector<Mag> next(r);
    const Mag unit = mag_2exp(-prec_now) * ((double)r + 2.0);
    std::vector<Mag> next_in(r);
    for (int a = 0; a < r; ++a) {
      Mag acc, acc_in;
      for (int q = 0; q < r; ++q) {
        const Mag& w = weight[(size_t)a * r + q];
        if (w.m == 0) continue;
        acc = acc + w * (P.row_err[P.offR[j] + q] + unit * norm_before[q]);
        acc_in = acc_in + w * P.row_in[P.offR[j] + q];
      }
      next[a] = acc;
      next_in[a] = acc_in;
    }
    for (int a = 0; a < r; ++a) { P.row_err[P.offR[j] + a] = next[a]; P.row_in[P.offR[j] + a] = next_in[a]; }
  };
  if (P.ortho.fast) {
    // radius and native_diam bound |Q (yt* - yt)| for orthonormal columns; those of the fast routine are orthonormal to
    // dev only, hence the factor 1 + dev (dev < 1/4).  The deviation of Gram-Schmidt, about 2^-RANK_GUARD at worst, is
    // neglected.
    const double dev = (double)n * (std::ldexp(1.0, -ortho_modular::ORTH_BITS) + 2.0 * (double)m * 0x1p-53);
    for (double* rad : {&P.radius, &P.native_diam}) *rad = dev < 0.25 ? *rad * (1.0 + dev) : 0.0;
  }
  P.lone_rows = 0;
  if (P.weighted) {   // |row of Q|^2 is the part of a direction that the row carries: at most 1
    long alone = 0;
    double most = 0;
#pragma omp parallel for schedule(static) reduction(+ : alone) reduction(max : most)
    for (long i = 0; i < m; ++i) {
      if (!P.raised[i]) continue;
      double part = 0;
      for (int k = 0; k < n; ++k) { const double q = mpfr_get_d(P.Q[(size_t)k * m + i].v, MPFR_RNDN); part += q * q; }
      alone += part > LONE_ROW;
      most = std::max(most, part);
    }
    P.lone_rows = alone;
    if (debug) fprintf(stderr, "  [debug] weights of the rows: 2^%ld to 2^%ld; raised rows that carry more than %g of a direction alone: %ld (the most: %.9f)\n",
                       -P.weight_hi, -P.weight_lo, LONE_ROW, alone, most);
  }
  // The blocks of the metric: metric rows -> the block's own rows, through Ginv (the unit matrix for one that does not
  // bound).
#pragma omp parallel for schedule(dynamic, 16)
  for (long j = 0; j < P.nblk_metric; ++j) {
    const int r = P.r[j];
    const Mp* Gi = &P.Ginv[P.offG[j]];
    std::vector<Mp> tmp(r);
    {   // (the bounds go through the same map; nothing to do where it is the unit matrix)
      bool unit_map = true;
      for (int a = 0; a < r && unit_map; ++a)
        for (int q = 0; q < r && unit_map; ++q)
          if (q < a ? false : (a == q ? mpfr_cmp_ui(Gi[(size_t)a * r + q].v, 1) != 0 : !mpfr_zero_p(Gi[(size_t)a * r + q].v))) unit_map = false;
      if (!unit_map) {
        std::vector<Mag> norm(r), weight((size_t)r * r);
        for (int q = 0; q < r; ++q) {
          Mag n2;
          for (int k = 0; k < n; ++k) {
            const Mp& v = P.Q[(size_t)k * m + P.offR[j] + q];
            if (mpfr_zero_p(v.v)) continue;
            const Mag a2 = mpfr_number_p(v.v) ? mag_up(v) : mag_2exp(LONG_MAX / 8);
            n2 = n2 + a2 * a2;
          }
          norm[q] = mag_sqrt(n2);
          for (int a = 0; a <= q; ++a) weight[(size_t)a * r + q] = mag_up(Gi[(size_t)a * r + q]);
        }
        rows_through(j, norm, weight);
      }
    }
    for (int k = 0; k < n; ++k) {
      Mp* col = &P.Q[(size_t)k * m + P.offR[j]];
      for (int a = 0; a < r; ++a) {
        Mp acc(0);
        for (int q = a; q < r; ++q) acc += Gi[(size_t)a * r + q] * col[q];
        tmp[a] = acc;
      }
      for (int a = 0; a < r; ++a) col[a] = tmp[a];
    }
  }
  // Bring every block to unit size: S -> D S D, an automorphism of the cone, with D making each diagonal entry, as a
  // function of yt, of size one (the larger of its constant and its row norm).  Then B is orthonormalised again.
  auto equilibrate = [&]() {
    P.dscale.resize(P.nblk);
#pragma omp parallel for schedule(dynamic, 16)
    for (long j = 0; j < P.nblk; ++j) {
      const int d = P.d[j], p = pdim(d), r = P.r[j];
      Mp* Bj = &P.B[P.offB[j]];
      Mp* cj = &P.c[P.offS[j]];
      std::vector<Mp> Gq((size_t)r * r), dl(d), K((size_t)r * r), tmp(r);
      for (int q = 0; q < r; ++q)
        for (int q2 = 0; q2 <= q; ++q2) {
          Mp acc(0);
          for (int k = 0; k < n; ++k) acc += P.Q[(size_t)k * m + P.offR[j] + q] * P.Q[(size_t)k * m + P.offR[j] + q2];
          Gq[(size_t)q * r + q2] = acc;
          Gq[(size_t)q2 * r + q] = acc;
        }
      for (int i = 0; i < d; ++i) {
        const Mp* v = &Bj[(size_t)pk(i, i) * r];
        Mp nn(0);
        for (int q = 0; q < r; ++q)
          for (int q2 = 0; q2 < r; ++q2) nn += v[q] * Gq[(size_t)q * r + q2] * v[q2];
        Mp rho = abs(cj[pk(i, i)]);
        if (nn > Mp(0)) { Mp rn = sqrt(nn); if (rn > rho) rho = rn; }
        dl[i] = (rho > Mp(0)) ? Mp(1) / sqrt(rho) : Mp(1);
        P.frame.scale[P.frame.off[j] + i] *= dl[i];   // (frame 0 of the certificate: HiProblem::frame)
      }
      if (P.dscale[j].empty()) P.dscale[j] = dl;
      else
        for (int i = 0; i < d; ++i) P.dscale[j][i] *= dl[i];
      // The bounds of the block under S -> D S D, D = diag(dl) as held: times |f|, f = dl_i dl_k, plus three
      // roundings of each constant (of f and of the product).  aBs: |B| after this step.
      const Mag unit = mag_2exp(-prec_now);
      std::vector<Mag> aBs((size_t)p * r);
      for (int i = 0; i < d; ++i)
        for (int k = 0; k <= i; ++k) {
          Mp f = dl[i] * dl[k];
          cj[pk(i, k)] *= f;
          for (int q = 0; q < r; ++q) Bj[(size_t)pk(i, k) * r + q] *= f;
          const long a = P.offS[j] + pk(i, k);
          const Mag fm = mpfr_number_p(f.v) ? mag_up(f) * 1.0000001 : mag_2exp(LONG_MAX / 8);
          P.c_err[a] = P.c_err[a] * fm + mag_up(cj[pk(i, k)]) * unit * 3.0;
          P.ent_err[a] = P.ent_err[a] * fm;
          for (int q = 0; q < r; ++q) aBs[(size_t)pk(i, k) * r + q] = mag_up(Bj[(size_t)pk(i, k) * r + q]);
        }
      for (int q = 0; q < r; ++q)
        for (int q2 = 0; q2 < r; ++q2) {
          Mp acc(0);
          for (int a = 0; a < d; ++a)
            for (int b2 = 0; b2 <= a; ++b2) {
              Mp t = Bj[(size_t)pk(a, b2) * r + q] * Bj[(size_t)pk(a, b2) * r + q2];
              acc += t;
              if (a != b2) acc += t;
            }
          K[(size_t)q * r + q2] = acc;
        }
      if (!sm::chol<Mp>(r, K.data())) {
        fprintf(stderr, "block %ld of the solver (counting from 0; block %ld of the file): at --prec %ld its rows are too close to dependent on one "
                "another to be brought to unit size a second time, which lost rank; raise --prec\n", j, j < (long)P.orig.size() ? P.orig[j] : -1L, (long)Mp::prec);
        end_now(1);
      }
      for (int a = 0; a < p; ++a)   // B <- B U^{-1}, U = L^T
        for (int q = 0; q < r; ++q) {
          Mp sacc = Bj[(size_t)a * r + q];
          for (int q2 = 0; q2 < q; ++q2) sacc -= Bj[(size_t)a * r + q2] * K[(size_t)q * r + q2];
          Bj[(size_t)a * r + q] = sacc / K[(size_t)q * r + q];
        }
      {   // (the bounds on the rows of this block go through rows <- U rows)
        std::vector<Mag> norm(r), weight((size_t)r * r);
        for (int q = 0; q < r; ++q) {
          norm[q] = mpfr_number_p(Gq[(size_t)q * r + q].v) ? mag_sqrt(mag_up(Gq[(size_t)q * r + q])) : mag_2exp(LONG_MAX / 8);
          for (int q2 = q; q2 < r; ++q2) weight[(size_t)q * r + q2] = mag_up(K[(size_t)q2 * r + q]);
        }
        // B U^-1 times U rows is the block exactly; the rounding adds to entry a at most
        // sum_q (3 u |Bs|_aq + 2 (r + 2) u (|B'| |U|)_aq) (|row q| + its bound), the rows as before this step
        // (the backward error of the substitution).
        for (int a = 0; a < p; ++a) {
          Mag acc;
          for (int q = 0; q < r; ++q) {
            Mag bu;   // (|B'| |U|)_aq
            for (int q2 = 0; q2 <= q; ++q2) {
              const Mp& b2 = Bj[(size_t)a * r + q2];
              if (mpfr_zero_p(b2.v)) continue;
              bu = bu + (mpfr_number_p(b2.v) ? mag_up(b2) : mag_2exp(LONG_MAX / 8)) * weight[(size_t)q2 * r + q];
            }
            const Mag coef = aBs[(size_t)a * r + q] * unit * 3.0 + bu * unit * (2.0 * ((double)r + 2.0));
            if (coef.m == 0) continue;
            acc = acc + coef * (norm[q] + P.row_err[P.offR[j] + q]);
          }
          P.ent_err[P.offS[j] + a] = P.ent_err[P.offS[j] + a] + acc;
        }
        rows_through(j, norm, weight);
      }
      for (int k = 0; k < n; ++k) {   // rows <- U rows
        Mp* col = &P.Q[(size_t)k * m + P.offR[j]];
        for (int q = 0; q < r; ++q) {
          Mp acc(0);
          for (int q2 = q; q2 < r; ++q2) acc += K[(size_t)q2 * r + q] * col[q2];
          tmp[q] = acc;
        }
        for (int q = 0; q < r; ++q) col[q] = tmp[q];
      }
    }
  };
  equilibrate();
  // The sizes that go to the iteration, and a scale common to all blocks (Scales).
  Scales& S = P.scales;
  auto measure = [&]() {
    S = Scales();
    std::vector<Mp> t(P.nblk), sg(P.nblk);   // per block: its t, and the scale it shows
    std::vector<char> has(P.nblk, 0), shows(P.nblk, 0);
    // Per row of the rows: the largest weight, as an exponent, with which it enters an entry that
    // a constant bounds (see Scales::loose): bound[i] for the weights r / c, parabola[i] for
    // the weights r^2 / c.  LONG_MIN: it enters none.
    std::vector<long> bound(m, LONG_MIN), parabola(m, LONG_MIN);
#pragma omp parallel for schedule(dynamic, 16)
    for (long j = 0; j < P.nblk; ++j) {
      const int d = P.d[j], r = P.r[j];
      const Mp* Bj = &P.B[P.offB[j]];
      const Mp* cj = &P.c[P.offS[j]];
      std::vector<Mp> Gq((size_t)r * r);
      for (int q = 0; q < r; ++q)
        for (int q2 = 0; q2 <= q; ++q2) {
          Mp acc(0);
          for (int k = 0; k < n; ++k) acc += P.Q[(size_t)k * m + P.offR[j] + q] * P.Q[(size_t)k * m + P.offR[j] + q2];
          Gq[(size_t)q * r + q2] = acc;
          Gq[(size_t)q2 * r + q] = acc;
        }
      Mp cmax(0), rmax(0);
      std::vector<Mp> rn(pdim(d));   // the size of each entry as a function of the new variables; zero if it has no row
      for (int i = 0; i < d; ++i)
        for (int k = 0; k <= i; ++k) {
          const Mp cv = abs(cj[pk(i, k)]);
          if (cv > cmax) cmax = cv;
          const Mp* v = &Bj[(size_t)pk(i, k) * r];
          Mp nn(0);
          for (int q = 0; q < r; ++q)
            for (int q2 = 0; q2 < r; ++q2) nn += v[q] * Gq[(size_t)q * r + q2] * v[q2];
          if (!(nn > Mp(0))) continue;
          rn[pk(i, k)] = sqrt(nn);
          if (rn[pk(i, k)] > rmax) rmax = rn[pk(i, k)];
        }
      {   // the scale that the block shows: the smallest of the bounds on sigma (see Scales)
        Mp sj;
        bool any = false;
        // (a quotient that is not a number comes from a row whose square is below what MPFR
        // holds: it bounds nothing)
        auto bound = [&](const Mp& x) {
          if (!mpfr_number_p(x.v)) return;
          if (!any || x < sj) sj = x;
          any = true;
        };
        for (int i = 0; i < d; ++i) {
          const Mp ci = abs(cj[pk(i, i)]);
          const bool ci_there = !mpfr_zero_p(ci.v);
          if (ci_there && !mpfr_zero_p(rn[pk(i, i)].v)) bound(ci / rn[pk(i, i)]);
          for (int k = 0; k < i; ++k) {
            const Mp& rik = rn[pk(i, k)];
            if (mpfr_zero_p(rik.v)) continue;
            const Mp ck = abs(cj[pk(k, k)]);
            const bool ck_there = !mpfr_zero_p(ck.v);
            if (ci_there && ck_there) bound(sqrt(ci * ck) / rik);
            // (an entry without constant and without row bounds sigma by zero: the block is
            // singular wherever this row does not vanish, and no scale is taken from it)
            else if (ci_there) bound(ci * rn[pk(k, k)] / (rik * rik));
            else if (ck_there) bound(ck * rn[pk(i, i)] / (rik * rik));
          }
        }
        if (any) { sg[j] = sj; shows[j] = 1; }
      }
      for (int i = 0; i < d; ++i)   // the weights of the rows of this block (Scales::loose)
        for (int k = 0; k <= i; ++k) {
          const Mp& ci = cj[pk(i, i)];
          const Mp& ck = cj[pk(k, k)];
          const bool ci_there = !mpfr_zero_p(ci.v), ck_there = !mpfr_zero_p(ck.v);
          if (!ci_there && !ck_there) continue;
          for (int q = 0; q < r; ++q) {
            const Mp& b = Bj[(size_t)pk(i, k) * r + q];
            if (mpfr_zero_p(b.v)) continue;
            long& w = ci_there && ck_there ? bound[P.offR[j] + q] : parabola[P.offR[j] + q];
            const long eb = (long)mpfr_get_exp(b.v);
            w = std::max(w, ci_there && ck_there ? eb - ((long)mpfr_get_exp(ci.v) + (long)mpfr_get_exp(ck.v)) / 2
                                                 : 2 * eb - (long)mpfr_get_exp((ci_there ? ci : ck).v));
          }
        }
      if (mpfr_zero_p(cmax.v) || mpfr_zero_p(rmax.v)) continue;
      t[j] = cmax / rmax;
      has[j] = 1;
    }
    for (long j = 0; j < P.nblk; ++j) {
      if (shows[j] && (!S.shown || sg[j] < sg[S.scale_block])) { S.scale_block = j; S.shown = true; }
      if (!has[j]) continue;
      if (!S.have || t[j] < t[S.lo_block]) S.lo_block = j;
      if (!S.have || t[j] > t[S.hi_block]) S.hi_block = j;
      S.have = true;
    }
    if (S.have) {
      S.lo = (long)mpfr_get_exp(t[S.lo_block].v) - 1;
      S.hi = (long)mpfr_get_exp(t[S.hi_block].v) - 1;
    }
    if (S.shown) S.scale = mpfr_zero_p(sg[S.scale_block].v) ? LONG_MIN : (long)mpfr_get_exp(sg[S.scale_block].v) - 1;
    std::vector<long> top(n, LONG_MIN), at(n, -1);   // per column of the rows: the exponent of its largest entry, and its row
    std::vector<long> held(n, LONG_MIN), held_at(n, -1);   // the same for the largest weight of an entry that a constant bounds
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n; ++k)
      for (long i = 0; i < m; ++i) {
        const Mp& v = P.Q[(size_t)k * m + i];
        if (mpfr_zero_p(v.v)) continue;
        const long e = mpfr_number_p(v.v) ? (long)mpfr_get_exp(v.v) : LONG_MAX;   // (not a number: as large as can be)
        if (e > top[k]) { top[k] = e; at[k] = i; }
        if (e == LONG_MAX) continue;
        const long h = std::max(bound[i] == LONG_MIN ? LONG_MIN : bound[i] + e, parabola[i] == LONG_MIN ? LONG_MIN : parabola[i] + 2 * e);
        if (h > held[k]) { held[k] = h; held_at[k] = i; }
      }
    long kw = -1, ks = -1, kl = -1;
    for (int k = 0; k < n; ++k) {
      if (held_at[k] >= 0 && (kl < 0 || held[k] < held[kl])) kl = k;
      if (at[k] < 0) continue;
      if (kw < 0 || top[k] < top[kw]) kw = k;
      if (ks < 0 || top[k] > top[ks]) ks = k;
    }
    auto block_of = [&](long row) {
      long j = 0;
      while (j + 1 < P.nblk && P.offR[j + 1] <= row) ++j;
      return j;
    };
    if (kw >= 0) {
      S.weak = top[kw] - 1; S.weak_block = block_of(at[kw]);
      S.strong = top[ks] == LONG_MAX ? LONG_MAX : top[ks] - 1; S.strong_block = block_of(at[ks]);
    }
    if (kl >= 0) { S.loose = held[kl] - 1; S.loose_block = block_of(held_at[kl]); }
  };
  measure();
  if (P.ortho.fast) {
    // The second rule of the route, on the sizes that the fast route would hand to the iteration.
    P.ortho.apart = far_apart(S);
    // Kept beyond the first limit where the measured limit L holds the scales.  Otherwise a second computation is
    // discarded, and a first one asks for a second with 120 bits where the limit of that one (wide_limit), less one
    // bit to spare, would hold them.
    if (oc.keep && P.ortho.keep.eligible && (oc.wide || P.ortho.apart.far.what != Apart::nothing)) {
      HiProblem::Ortho::Keep& K = P.ortho.keep;
      Apart::End above, below;
      scale_ends(S, above, below);
      K.judged = true;
      // (an end can be LONG_MAX, from a number of the rows that is not a number: no overflow)
      K.spread = below.bits > LONG_MAX - above.bits ? LONG_MAX : above.bits + below.bits;
      K.above = above;
      K.below = below;
      K.by_default = P.ortho.apart;
      if (K.measured && far_apart_within(S, K.limit).far.what == Apart::nothing) {
        P.ortho.beyond = K.t_bits;
        P.ortho.apart = Apart();
      } else if (oc.wide) {
        return Preconditioned::rows_again;
      } else if (K.measured && K.limit > Scales::FAST && far_apart_within(S, K.wide_limit - 1).far.what == Apart::nothing) {
        return Preconditioned::rows_again_wider;
      }
    }
    if (P.ortho.apart.far.what != Apart::nothing && oc.mode != OrthoChoice::fast) return Preconditioned::rows_again;
  }
  {
    long shift = 0;
    if (S.have && S.hi < -Scales::AGREE) shift = S.hi;
    else if (S.shown && S.scale > Scales::AGREE) shift = S.scale;
    if (shift != 0) {
      // rows in the variables yt / 2^shift, which are (Rp / 2^shift) y
#pragma omp parallel for schedule(static)
      for (int k = 0; k < n; ++k)
        for (long i = 0; i < m; ++i) mpfr_mul_2si(P.Q[(size_t)k * m + i].v, P.Q[(size_t)k * m + i].v, shift, MPFR_RNDN);
      rescale_solver_variables(P, shift);
      for (double* rad : {&P.radius, &P.native_diam}) {
        *rad = std::ldexp(*rad, (int)-shift);
        if (!std::isnormal(*rad)) *rad = 0;
      }
      for (long i = 0; i < m; ++i) {   // (the rows, and every entry with them, were multiplied by 2^shift)
        P.row_err[i] = mag_shift(P.row_err[i], shift);
        P.row_in[i] = mag_shift(P.row_in[i], shift);
      }
      for (Mag& v : P.ent_err) v = mag_shift(v, shift);
      for (Mag& v : P.tau) v = mag_shift(v, shift);   // (Tp was multiplied by 2^shift; kappa does not change)
      equilibrate();
      measure();
      S.shift = shift;
    }
  }
  {
    // The frame of the certificate (HiProblem::frame).  The rows of frame 0 are 2^shift Q: with shift = 2 h + odd
    // the factor 4^h goes into the scales of the blocks, exactly, and 4^odd stays with sigma^2.
    const long shift = S.shift, h = shift >= 0 ? shift / 2 : -((-shift + 1) / 2), odd = shift - 2 * h;
    if (h != 0)
      for (Mp& v : P.frame.scale) mpfr_mul_2si(v.v, v.v, h, MPFR_RNDN);
    if (frame0) {
      // sigma >= sqrt(wmin (1 - dev)) for the rows as held, less what the rows of the file differ from them
      // (row_err, seen through at most sqrt(wtrace), and ent_err): a singular value moves by at most the Frobenius
      // norm of the difference.
      Mp keep, sig, lost;
      mpfr_set_d(keep.v, P.frame.dev, MPFR_RNDU);
      mpfr_ui_sub(keep.v, 1, keep.v, MPFR_RNDD);
      mpfr_mul(sig.v, wmin_frame.v, keep.v, MPFR_RNDD);
      mpfr_sqrt(sig.v, sig.v, MPFR_RNDD);
      mpfr_set_d(lost.v, std::sqrt(wtrace) * (1.0 + 0x1p-40), MPFR_RNDU);
      mpfr_mul(lost.v, lost.v, mag_mp(mag_sqrt(frob_rows2)).v, MPFR_RNDU);
      mpfr_add(lost.v, lost.v, mag_mp(mag_sqrt(frob_ent2)).v, MPFR_RNDU);
      mpfr_sub(sig.v, sig.v, lost.v, MPFR_RNDD);
      if (mpfr_sgn(sig.v) > 0) mpfr_mul(P.frame.sig2.v, sig.v, sig.v, MPFR_RNDD);
      mpfr_mul_2si(P.frame.sig2.v, P.frame.sig2.v, 2 * odd, MPFR_RNDD);
      P.frame.wmin = mpfr_get_d(wmin_frame.v, MPFR_RNDD);
      P.frame.ok = mpfr_number_p(P.frame.sig2.v) && P.frame.sig2 > Mp(0);
      if (!P.frame.ok) P.frame.why = "the floor under the rows of the change of variables is not a positive number";
      // (a row whose weight is far above one stands in frame 0 at its small size, and sigma with it)
      P.frame.weak = P.frame.ok && P.weighted && mpfr_cmp_d(P.frame.sig2.v, 0x1p-12) < 0;
    }
    if (!P.frame.ok)   // (no frame 0: the multipliers are taken as the solver holds them, and sigma comes from Ipm::rows_floor)
      for (Mp& v : P.frame.scale) v = Mp(1);
  }
  P.bt = objective_to_solver(P, P.b);
  if (debug)
    fprintf(stderr, "  [debug] preconditioning: change of variables %.3f s (of which the exact products %.3f s), blocks to unit size and their scales %.3f s, "
            "the pass over the sizes of the numbers before them %.3f s\n", P.ortho.seconds, P.ortho.fast_seconds, omp_get_wtime() - t_basis, t_begin - t_reach);
  return Preconditioned::done;
}

// Independent check of a solution against the matrix file: the file is read again and every block evaluated at z
// from its own numbers, with error bounds; nothing derived by the solver is used.  Signs are those of block_sign.
struct FileVerdict {
  long n_blocks = 0, n_violated = 0, n_undecided = 0;
  long first_violated = -1, first_undecided = -1;   // blocks by their number in the file, counting from 0
  // the 1 x 1 blocks judged as equalities (see verify), by their numbers in the file, increasing
  std::vector<long> as_equalities;
  // the smallest slack of a block on its own scale (block_sign), as text, since it can be below the range of a double
  std::string worst_text = "none";
  long worst_block = -1;
  Mp objective;
};

// What verify() evaluates, for the output folder in SDPB's layout: z, and every block of the file at z (packed, in the
// order of the file) with its other keys.
struct Evaluated {
  std::vector<Mp> z;
  // Set by the caller: variables of the file (indices of z) whose coefficients are kept too, in every entry
  // (Block::coef) and in the objective; empty: none.
  std::vector<int> columns;
  std::vector<Mp> objective;
  struct Block {
    int d = 0;
    std::vector<Mp> entry;
    std::vector<std::pair<std::string, std::string>> keys;
    std::vector<Mp> coef;   // entry a (packed), column q of `columns`: coef[a * columns.size() + q]
  };
  std::vector<Block> blocks;
  void take(long j, const RawBlock& rb, const std::vector<Ball>& mat, int nz, std::string& buf) {   // (each block by one thread)
    Block& b = blocks[j];
    b.d = rb.d;
    for (const Ball& e : mat) b.entry.push_back(e.v);
    for (const std::pair<Span, Span>& kv : rb.keys) b.keys.emplace_back(std::string(kv.first.p, kv.first.len), std::string(kv.second.p, kv.second.len));
    if (!columns.empty()) {
      b.coef.resize(mat.size() * columns.size());
      for (size_t a = 0; a < mat.size(); ++a)
        for (size_t q = 0; q < columns.size(); ++q) set_span(b.coef[a * columns.size() + q], rb.ent[a * (size_t)nz + columns[q]], buf);
    }
  }
};

// y_rounded: the components of y that were rounded on conversion; their rounding enters the bounds.
// boundary: 1 x 1 blocks that the reader found to vanish where the equalities hold (OnBoundary; `line`: the number of
// the block).  At a rounded y such a block is rounding of either sign, so it is judged as an equality: zero to
// 2^-(prec/2) of the size of its terms.
inline FileVerdict verify(const std::string& path, const std::vector<Mp>& y, int inorm, const std::vector<char>* y_rounded = nullptr,
                          const std::vector<OnBoundary>* boundary = nullptr, Evaluated* keep = nullptr) {
  FileVerdict V;
  int fd = open(path.c_str(), O_RDONLY);
  if (fd < 0) { perror(path.c_str()); exit(1); }
  struct stat st;
  fstat(fd, &st);
  size_t size = (size_t)st.st_size;
  const char* data = (const char*)mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
  if (data == MAP_FAILED) { perror("mmap"); exit(1); }
  std::vector<Span> objS, nrmS;
  const char* blocks_begin = nullptr;
  BlockReader blocks;
  Cur c{data, data + size, data};
  expect(c, '{');
  while (true) {
    Span k = str(c);
    expect(c, ':');
    if (key_is(k, "objective")) parse_num_array(c, objS);
    else if (key_is(k, "normalization")) parse_num_array(c, nrmS);
    else if (key_is(k, "PositiveMatrixWithPrefactorArray")) {
      ws(c);
      blocks_begin = c.p;
      blocks.index.find(c);
      if (!blocks.index.ok) skip(c);
    }
    else skip(c);
    if (peek(c, ',')) { ++c.p; continue; }
    expect(c, '}');
    break;
  }
  const int nz = (int)objS.size();
  if (!blocks_begin || nz == 0 || nrmS.size() != objS.size() || (int)y.size() != nz - 1 || inorm < 0 || inorm >= nz) {
    fprintf(stderr, "%s: the file is not what it was when it was first read\n", path.c_str());
    exit(1);
  }
  // z: y fills it exactly, except the variable that n.z = 1 fixes, which is computed with a bound on its rounding
  std::string buf;
  std::vector<Ball> z(nz);
  {
    Ball acc(Mp(1));
    int kk = 0;
    for (int k = 0; k < nz; ++k) {
      if (k == inorm) continue;
      z[k] = Ball(y[kk]);
      if (y_rounded) ball_rounded(z[k], (*y_rounded)[kk]);
      ++kk;
      acc = acc - ball_span(nrmS[k], buf) * z[k];
    }
    z[inorm] = acc / ball_span(nrmS[inorm], buf);
  }
  if (keep) {
    std::vector<int> columns;
    columns.swap(keep->columns);
    *keep = Evaluated();
    for (const Ball& zk : z) keep->z.push_back(zk.v);
    for (const int k : columns)
      if (k < 0 || k >= nz) { columns.clear(); break; }   // (not a variable of this file: nothing is kept)
    keep->columns.swap(columns);
    keep->objective.resize(keep->columns.size());
    for (size_t q = 0; q < keep->columns.size(); ++q) set_span(keep->objective[q], objS[keep->columns[q]], buf);
  }
  Mp t;
  for (int k = 0; k < nz; ++k) { set_span(t, objS[k], buf); V.objective += t * z[k].v; }
  const int BATCH = 512;
  std::vector<RawBlock> batch(BATCH);
  blocks.open(blocks_begin, data + size, data);
  long base = 0;
  Mp worst_all;
  while (!blocks.done) {
    const int nb = blocks.read(batch, BATCH, nz);
    if (keep) keep->blocks.resize(base + nb);
#pragma omp parallel
    {
      std::string lbuf;
      std::vector<Ball> mat;
      std::vector<long> held;   // the blocks that hold as equalities
      Mp v, tk, mag, w, rel, worst, top, room;
      long lv = 0, lu = 0, fv = -1, fu = -1, lw = -1;
#pragma omp for schedule(dynamic, 4) nowait
      for (int i = 0; i < nb; ++i) {
        const RawBlock& rb = batch[i];
        const int d = rb.d, p = pdim(d);
        mat.assign(p, Ball());
        for (int a = 0; a < p; ++a) {
          // Entry a, sum_k v_k z_k.  A term is rounded at most once in its coefficient and once as a
          // product, and the running sum nz times: the result is off by less than (nz + 4) 2^-prec
          // times the size of its terms, plus what the bound of the computed z does to its own term.
          Ball& out = mat[a];
          int rounded = 0;
          mpfr_set_zero(mag.v, 1);
          for (int k = 0; k < nz; ++k) {
            if (set_span(v, rb.ent[(size_t)a * nz + k], lbuf)) rounded = 1;
            if (mpfr_zero_p(v.v)) continue;
            rounded |= mpfr_mul(tk.v, v.v, z[k].v.v, MPFR_RNDN);
            rounded |= mpfr_add(out.v.v, out.v.v, tk.v, MPFR_RNDN);
            mpfr_abs(tk.v, tk.v, MPFR_RNDU);
            mpfr_add(mag.v, mag.v, tk.v, MPFR_RNDU);
            if (!mpfr_zero_p(z[k].e.v)) {   // |(v + dv)(z + dz) - v z| <= |v| |dz| (1 + 2^-prec) + |z| |dv|
              mpfr_abs(w.v, v.v, MPFR_RNDU);
              mpfr_mul(w.v, w.v, z[k].e.v, MPFR_RNDU);
              mpfr_nextabove(w.v);
              mpfr_add(out.e.v, out.e.v, w.v, MPFR_RNDU);
            }
          }
          if (rounded) {
            mpfr_mul_ui(w.v, mag.v, (unsigned long)nz + 4, MPFR_RNDU);
            mpfr_mul_2si(w.v, w.v, -(long)mpfr_get_prec(out.v.v), MPFR_RNDU);
            mpfr_add(out.e.v, out.e.v, w.v, MPFR_RNDU);
          }
        }
        if (keep) keep->take(base + i, rb, mat, nz, lbuf);
        bool as_equality = false;
        if (d == 1 && boundary) {
          const auto it = std::lower_bound(boundary->begin(), boundary->end(), base + i, [](const OnBoundary& b, long number) { return b.line < number; });
          if (it != boundary->end() && it->line == base + i) {
            mpfr_abs(top.v, mat[0].v.v, MPFR_RNDU);
            mpfr_add(top.v, top.v, mat[0].e.v, MPFR_RNDU);
            mpfr_mul_2si(room.v, mag.v, -(long)(Mp::prec / 2), MPFR_RNDD);
            as_equality = top <= room;
          }
        }
        int sign = block_sign(d, mat.data(), &rel);
        if (as_equality && sign != 1) {
          sign = 1;
          rel = Mp(0);
          held.push_back(base + i);
        }
        if (sign < 0) { ++lv; if (fv < 0 || base + i < fv) fv = base + i; }
        if (sign == 0) { ++lu; if (fu < 0 || base + i < fu) fu = base + i; }
        // (ties go to the block that comes first, here and below: the report must not depend on the threads)
        if (lw < 0 || rel < worst || (rel == worst && base + i < lw)) { worst = rel; lw = base + i; }
      }
#pragma omp critical
      {
        V.n_violated += lv;
        V.n_undecided += lu;
        if (fv >= 0 && (V.first_violated < 0 || fv < V.first_violated)) V.first_violated = fv;
        if (fu >= 0 && (V.first_undecided < 0 || fu < V.first_undecided)) V.first_undecided = fu;
        if (lw >= 0 && (V.worst_block < 0 || worst < worst_all || (worst == worst_all && lw < V.worst_block))) { worst_all = worst; V.worst_block = lw; }
        V.as_equalities.insert(V.as_equalities.end(), held.begin(), held.end());
      }
    }
    base += nb;
  }
  V.n_blocks = base;
  std::sort(V.as_equalities.begin(), V.as_equalities.end());
  if (V.worst_block >= 0) V.worst_text = mp_str(worst_all, 4);
  munmap((void*)data, size);
  close(fd);
  return V;
}

}  // namespace pmp
