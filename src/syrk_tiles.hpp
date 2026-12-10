// S = A^T A for a dense m x n matrix of double-double numbers (the Schur product of scone).
//
//   void syrk_tiles::syrk(const dd* A, long m, int n, dd* S);
//
//   A: m x n, column-major.  S: n x n, row-major; on return S[l*n + k] = sum_i A[i,k] A[i,l] for l >= k.
//   The strict upper triangle of S is not touched.
//
// Every entry goes through the same operations in the same order, whatever the number of threads and
// the tiling.  The lower end of the window of the biased kernel (SYRK_TAME_MIN, with its derivation at
// piece_scale) decides between the two kernels for some blocks; the tiles are narrower when there
// would be fewer than two per thread (SYRK_WKMIN_FEW); no prefetch address is formed outside its
// array; and there is an optional argument for tests.  tests/syrk_selftest.sh checks every entry
// against MPFR and compares one hash of S per case with tests/syrk_selftest.expected.
//
// Method ("tiles and packing").
//
//  * S is cut into tiles: a strip of WL = 32 columns l against a chunk of columns k <= l.  A tile has
//    its own accumulators and one owner at a time, so nothing is reduced across threads.
//  * Rows go in blocks of NB = 32, and blocks in slabs of a few MB.  All threads work on the same slab:
//    first it is packed (strip by strip, block by block, row-major, leading and trailing parts in
//    separate arrays) while the block norms of the columns are taken; this is the only pass that reads
//    A from memory.  Then the tiles are handed out.  A tile runs, block by block, every column k of its
//    chunk against the 32 x 32 packed panel of its strip (16 kB: it stays in L1).  For one k and four
//    rows at a time the update acc[l] += A[i,k] * P[i][l] is a unit-stride simd loop over l.
//  * The arithmetic is not a double-double multiply and add (about 28 operations) but 6 operations per
//    product.  The accumulator of the leading parts starts from a bias B that dominates the block
//    (B >= 2.25 sum |a b|, by Cauchy-Schwarz from the block norms of the two columns), so that
//        s = fma(a, b, h)      rounds h + a*b,
//        d = h - s             is exact (Sterbenz), and
//        fma(a, b, d)          is the rounding error of s, correctly rounded;
//    these errors and the two cross terms a.hi*b.lo, a.lo*b.hi are summed in a second double.  After
//    each block the pair (h - B, errors) is added to a master double-double with exact two-sums.
//    Blocks with entries that are not finite, or so extreme that the norms could overflow or
//    underflow, use a slower kernel without bias (exact product, exact two-sum; 12 operations).
//
// The result is a function of the data alone: it does not depend on the number of threads, on the
// tiling or on the vector length, because every entry is computed by the same sequence of operations.
// All fused operations are explicit std::fma calls, and no other expression has the form a*b+c unless
// the product is exact, so the code computes the same with -ffp-contract=off and with Apple clang's
// default (contraction inside an expression).  Do not compile with -ffp-contract=fast or -ffast-math.
#pragma once
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>
#include "dd.hpp"

static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8, "IEEE-754 binary64 needed");
#ifdef __FAST_MATH__
#error "src/syrk_tiles.hpp must not be compiled with -ffast-math: its sums and products are meant as they stand"
#endif

// ---- tunables ---------------------------------------------------------------------------------
#ifndef SYRK_NB
#define SYRK_NB 32   // rows per block: height of the packed panel and period of the fold
#endif
#ifndef SYRK_WL
#define SYRK_WL 32   // width of a strip of columns l (the packed side); NB*WL*16 bytes must fit in L1
#endif
#ifndef SYRK_WKMAX
#define SYRK_WKMAX 256   // most columns k of one tile
#endif
#ifndef SYRK_WKMIN
#define SYRK_WKMIN 16    // fewest, when the strip allows it
#endif
#ifndef SYRK_WKMIN_FEW
#define SYRK_WKMIN_FEW 4   // fewest when there would be fewer than two tiles per thread (small n, many threads); SYRK_WKMIN: never
#endif
#ifndef SYRK_TILES_PER_THREAD
#define SYRK_TILES_PER_THREAD 8
#endif
#ifndef SYRK_WK_SWITCH
#define SYRK_WK_SWITCH 24   // strips are halved when the chunks of columns k would be narrower than this on average
#endif
#ifndef SYRK_SLAB_BYTES
#define SYRK_SLAB_BYTES (4 << 20)   // bytes of A per slab of rows
#endif
#ifndef SYRK_PAR_MIN
#define SYRK_PAR_MIN 1000000   // below this many multiply-adds (m n (n+1)/2) one thread is used
#endif
#ifndef SYRK_BIAS
#define SYRK_BIAS 1   // 1: biased kernel where its conditions are certified; 0: general kernel everywhere
#endif
#ifndef SYRK_PREFETCH_ON
#define SYRK_PREFETCH_ON 1
#endif
// Number of doubles per vector the simd loops are expected to get.  It only rounds loop bounds (so that
// no remainder iterations run) and, on AVX-512, asks for 512-bit vectors, which GCC does not choose by
// default for Skylake-class targets.  -DSYRK_VL=4 on such a machine gives the 256-bit code.
#ifndef SYRK_VL
#if defined(__AVX512F__)
#define SYRK_VL 8
#elif defined(__AVX__)
#define SYRK_VL 4
#else
#define SYRK_VL 2
#endif
#endif
#if SYRK_VL == 8 && defined(__AVX512F__)
#define SYRK_SIMD _Pragma("omp simd simdlen(8)")
#else
#define SYRK_SIMD _Pragma("omp simd")
#endif

static_assert(SYRK_NB % 4 == 0 && SYRK_NB >= 4, "SYRK_NB: a multiple of 4");
static_assert(SYRK_WL % 16 == 0 && SYRK_WL >= 16, "SYRK_WL: a multiple of 16 (it may be halved once)");
static_assert(SYRK_VL == 2 || SYRK_VL == 4 || SYRK_VL == 8, "SYRK_VL: 2, 4 or 8");

#if defined(__GNUC__) || defined(__clang__)
#define SYRK_INLINE inline __attribute__((always_inline))
#if SYRK_PREFETCH_ON
#define SYRK_PREFETCH(p) __builtin_prefetch((p), 0, 2)
#else
#define SYRK_PREFETCH(p) ((void)0)
#endif
#else
#define SYRK_INLINE inline
#define SYRK_PREFETCH(p) ((void)0)
#endif

namespace syrk_tiles {

typedef std::ptrdiff_t idx;

// ---- one product a*b added to a running sum (h, x): two variants -----------------------------
//
// StepB ("biased").  Needs h/2 <= s <= 2h.  With h_0 = B and T = sum |ah*bh| over the block, that holds
// at every step as soon as B >= 2T (a step moves h by at most what is left of T, and h >= B - T); the
// bias has B >= 2.25 T.  Then s = fl(h + ah*bh); d = h - s is exact (Sterbenz); fma(ah, bh, d) =
// fl(h + ah*bh - s) is the rounding error of s to working precision; the two cross terms are added to
// it.  The term al*bl is dropped, as in the product of src/dd.hpp.
struct StepB {
  static SYRK_INLINE void run(const double ah, const double al, const double bh, const double bl, double& h, double& x) {
    const double s = std::fma(ah, bh, h);
    const double d = h - s;
    double y = std::fma(ah, bh, d);
    y = std::fma(ah, bl, y);
    y = std::fma(al, bh, y);
    h = s;
    x = y;
  }
};
// StepG ("general").  No assumption: p + (-en) = ah*bh exactly, s + t = h + p exactly.
struct StepG {
  static SYRK_INLINE void run(const double ah, const double al, const double bh, const double bl, double& h, double& x) {
    const double p = ah * bh;
    const double en = std::fma(-ah, bh, p);
    const double s = h + p;
    const double bb = s - h;
    const double t = (h - (s - bb)) + (p - bb);
    double y = t - en;
    y = std::fma(ah, bl, y);
    y = std::fma(al, bh, y);
    h = s;
    x = y;
  }
};

// (sh, sl)[j] += a_r * P[r][j], j0 <= j < j1, for four consecutive rows r of the packed panel
template <class Step>
SYRK_INLINE void pass4(const dd& a0, const dd& a1, const dd& a2, const dd& a3, const double* ph, const double* pl,
                       const idx ld, double* sh, double* sl, const idx j0, const idx j1) {
  const double a0h = a0.hi, a0l = a0.lo, a1h = a1.hi, a1l = a1.lo;
  const double a2h = a2.hi, a2l = a2.lo, a3h = a3.hi, a3l = a3.lo;
  const double* p0h = ph;
  const double* p1h = ph + ld;
  const double* p2h = ph + 2 * ld;
  const double* p3h = ph + 3 * ld;
  const double* p0l = pl;
  const double* p1l = pl + ld;
  const double* p2l = pl + 2 * ld;
  const double* p3l = pl + 3 * ld;
  SYRK_SIMD
  for (idx j = j0; j < j1; ++j) {
    double h = sh[j];
    double x0, x1, x2, x3;
    Step::run(a0h, a0l, p0h[j], p0l[j], h, x0);
    Step::run(a1h, a1l, p1h[j], p1l[j], h, x1);
    Step::run(a2h, a2l, p2h[j], p2l[j], h, x2);
    Step::run(a3h, a3l, p3h[j], p3l[j], h, x3);
    sh[j] = h;
    sl[j] = sl[j] + ((x0 + x1) + (x2 + x3));
  }
}

// all nr rows of one block for one column k (ck: its entries in the block)
template <class Step>
SYRK_INLINE void sweep(const dd* ck, const int nr, const double* Ph, const double* Pl, const idx ld, double* sh,
                       double* sl, const idx j0, const idx j1) {
  int i = 0;
  for (; i + 4 <= nr; i += 4)
    pass4<Step>(ck[i], ck[i + 1], ck[i + 2], ck[i + 3], Ph + (idx)i * ld, Pl + (idx)i * ld, ld, sh, sl, j0, j1);
  if (i < nr) {   // last rows of the matrix: the panel rows beyond nr are zero, and so are these factors
    dd a[4];
    for (int q = 0; i + q < nr; ++q) a[q] = ck[i + q];
    pass4<Step>(a[0], a[1], a[2], a[3], Ph + (idx)i * ld, Pl + (idx)i * ld, ld, sh, sl, j0, j1);
  }
}

// master double-double (mh, ml) += (h, l), where (h, l) is any pair of doubles: two-sum of the leading
// parts, the rest in one double, exact renormalisation.  The result is a normalised double-double.
SYRK_INLINE void fold_one(const double h, const double l, double& mh, double& ml) {
  const double H = mh;
  const double s = H + h;
  const double bb = s - H;
  const double e = (H - (s - bb)) + (h - bb);
  const double v = ml + l;
  const double w = e + v;
  const double hi = s + w;
  const double b2 = hi - s;
  const double lo = (s - (hi - b2)) + (w - b2);
  mh = hi;
  ml = lo;
}

SYRK_INLINE void init_b(double* sh, double* sl, const double bk, const double* bl, const idx j0, const idx j1) {
  SYRK_SIMD
  for (idx j = j0; j < j1; ++j) {
    sh[j] = bk * bl[j];   // the bias; exact: both factors have at most 8 significant bits
    sl[j] = 0.0;
  }
}
SYRK_INLINE void fold_b(const double* sh, const double* sl, const double bk, const double* bl, double* mh, double* ml,
                        const idx j0, const idx j1) {
  SYRK_SIMD
  for (idx j = j0; j < j1; ++j) {
    const double B = bk * bl[j];
    const double h = sh[j] - B;   // exact: sh[j] is within [5/9, 13/9] of B
    fold_one(h, sl[j], mh[j], ml[j]);
  }
}
SYRK_INLINE void init_g(double* sh, double* sl, const idx j0, const idx j1) {
  SYRK_SIMD
  for (idx j = j0; j < j1; ++j) {
    sh[j] = 0.0;
    sl[j] = 0.0;
  }
}
SYRK_INLINE void fold_g(const double* sh, const double* sl, double* mh, double* ml, const idx j0, const idx j1) {
  SYRK_SIMD
  for (idx j = j0; j < j1; ++j) fold_one(sh[j], sl[j], mh[j], ml[j]);
}

// smallest double >= x (x >= 0, finite) with at most 8 significant bits
inline double round_up_8bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  const std::uint64_t mask = (std::uint64_t(1) << 45) - 1;
  b = (b + mask) & ~mask;
  std::memcpy(&x, &b, sizeof b);
  return x;
}

// ---- the lower end of the window of the biased kernel --------------------------------------------
// A piece (the entries of one column in one block of rows) is "tame" if the sum of the squares of its
// leading parts, sig, lies in [SYRK_TAME_MIN, 2^800]; a block uses the biased kernel if all its pieces
// are tame or zero.  The lower end is 2^-914 (pieces of norm 2^-457) and not 2^-800, where a window
// symmetric about 1 would end: on the matrices of the solver some columns are tiny in the last rows
// (pieces of norm 2^-400 and below next to columns of ordinary size), and with 2^-800 a good part
// of the blocks goes to the general kernel for that reason alone.  How many depends on the route
// of the change of variables.  With Gram-Schmidt (--ortho gs, and every matrix file), on bootstrap
// files of one amplitude, 12.4 to 17.6% of the blocks are outside a window that ends at 2^-800 and
// 0.08 to 1.1% are outside this one; a matrix file whose smallest pieces have norm 2^-488 keeps
// 17.5% on the general kernel (23.9% with 2^-800).  With the default change of variables, by exact
// products, no block of the same files is on the general kernel at either limit: the smallest
// pieces there have norms of 2^-314.6 to 2^-328.5.  What the biased
// kernel needs, derived for sig >= 2^-914 in both pieces of an entry (u = 2^-53; IEEE arithmetic
// with gradual underflow, i.e. never -ffast-math, which may flush denormals to zero):
//
//  * The bias.  A scale is c >= 1.5 * 2^-457: sig >= 2^-914 gives sqrt(sig) >= 2^-457, and the correctly
//    rounded sqrt, the product by 1.500002 and the rounding up to 8 bits keep that order.  So B = c_k c_l
//    >= 2.25 * 2^-914, a normal number, and the product of two numbers of 8 bits is exact: its last bit is
//    at 2^-928 or above.  (With rounding up B <= 2.29 times the product of the two norms.)
//  * The accumulator of the leading parts.  h and s stay within [5/9, 13/9] of B, by ratios alone (see
//    StepB), hence above 1.25 * 2^-914: normal numbers with a last bit at 2^-966 or above.  The product
//    ah*bh is never formed on its own: s = fma(ah, bh, h) is rounded once, to 53 bits, however small
//    the product is.  d = h - s, and h - B in the fold, are exact (Sterbenz), multiples of 2^-966.
//  * The error of s and the two cross terms: y = fma(ah, bh, d), then fma(ah, bl, y), fma(al, bh, y).
//    Each is one correctly rounded operation on exact operands.  If its result is at least 2^-1022 its
//    error is relative, at most u times the result, which is what the error bound of the kernel
//    takes.  If the result is smaller it is rounded to a multiple of 2^-1074: an error of at most 2^-1075.
//    That is not special to the lower limit: a row much smaller than its block gives such results at any
//    limit, also at 2^-800.  At most 3 such operations per row and 32 rows: 96 * 2^-1075 = 2^-1068.4
//    per entry and block.
//  * The sums: the four errors of a pass, the running sum of a block, and the fold.  These are additions
//    and subtractions of doubles, which are exact whenever the result is below 2^-1021 (every double is
//    a multiple of 2^-1074); above that their errors are relative as usual, and the two-sums of the fold
//    stay exact.  Nothing is lost here at any size.
//
// The bound for one block is 450 u^2 B.  Its unit is u^2 B >= 2.25 * 2^-1020 = 2^-1018.8,
// still a normal number: that is the reason for the value 2^-914.  The underflows add 2^-1068.4, which
// is 2^-49.6 of that unit: the bound (1243 + 3 m / 32) u^2 sqrt(S_kk S_ll)
// stands.  Below the limit such blocks use the general kernel.
// -DSYRK_TAME_MIN=VALUE at the build sets another limit.
#ifndef SYRK_TAME_MIN
#define SYRK_TAME_MIN 0x1p-914
#endif

// Scale of the leading parts of nr consecutive entries of a column:
//   a number c >= 1.5 sqrt(sum hi^2) with at most 8 significant bits, if SYRK_TAME_MIN <= sum hi^2 <= 2^800
//       (then 2^-457 < c < 2^401, and the product of two scales is exact and neither overflows nor
//       underflows).  The product of the scales of two columns is the bias: at least 2.25 times the
//       product of the two norms, which bounds sum |a b| (Cauchy-Schwarz);
//   0 if all leading parts are zero;
//   -1 otherwise (a non-finite entry, or magnitudes for which the squares overflow or underflow): the
//       piece is "not tame" and the general kernel is used.
// The sum is a fixed sequence of fma (four chains), so the scale is the same everywhere.
inline double piece_scale(const dd* c, const int nr) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 4 <= nr; i += 4) {
    s0 = std::fma(c[i].hi, c[i].hi, s0);
    s1 = std::fma(c[i + 1].hi, c[i + 1].hi, s1);
    s2 = std::fma(c[i + 2].hi, c[i + 2].hi, s2);
    s3 = std::fma(c[i + 3].hi, c[i + 3].hi, s3);
  }
  for (; i < nr; ++i) s0 = std::fma(c[i].hi, c[i].hi, s0);
  const double sig = (s0 + s1) + (s2 + s3);
  if (sig >= SYRK_TAME_MIN && sig <= 0x1p+800) return round_up_8bits(std::sqrt(sig) * 1.500002);
  for (i = 0; i < nr; ++i)
    if (!(c[i].hi == 0.0)) return -1.0;
  return 0.0;
}

struct Tile {
  int l0, l1, k0, k1;   // columns l0 <= l < l1 against columns k0 <= k < k1 (entries with l >= k)
  size_t off;           // of its accumulators in the shared array
  double cost;
};

inline int round_up(int x, int g) { return (x + g - 1) / g * g; }

// Strips of wL columns l, each split into chunks of columns k of about equal cost, about ntarget tiles.
// The strips are aligned to the right: strip s is [s*wL - off0, (s+1)*wL - off0) with off0 = (-n) mod wL, so
// that the one narrow strip is the first.  Its padding lanes are then run only against the few columns
// k to its left, instead of against all n columns.  wkmin: the fewest columns k of a chunk.
inline void make_tiles(const int n, const int wL, const int G, const long ntarget, const int wkmin, std::vector<Tile>& tiles, double& avg_wk) {
  tiles.clear();
  const int off0 = (wL - n % wL) % wL, nstrip = (n + off0) / wL;
  std::vector<double> scost((size_t)nstrip);
  double total = 0;
  for (int s = 0; s < nstrip; ++s) {
    const int l0 = std::max(0, s * wL - off0), l1 = (s + 1) * wL - off0, wlp = round_up(l1 - l0, G);
    double c = (double)l0 * wlp;
    for (int k = l0; k < l1; ++k) c += wlp - ((k - l0) / G) * G;
    scost[(size_t)s] = c;
    total += c;
  }
  const double unit = total / (double)ntarget;
  long nk_sum = 0;
  for (int s = 0; s < nstrip; ++s) {
    const int l0 = std::max(0, s * wL - off0), l1 = (s + 1) * wL - off0, wlp = round_up(l1 - l0, G);
    long nc = (long)std::floor(scost[(size_t)s] / unit + 0.5);
    nc = std::min<long>(nc, std::max(1, l1 / wkmin));
    nc = std::max<long>(nc, (l1 + SYRK_WKMAX - 1) / SYRK_WKMAX);
    nc = std::max<long>(nc, 1);
    for (long c = 0; c < nc; ++c) {
      Tile t;
      t.l0 = l0;
      t.l1 = l1;
      t.k0 = (int)((long)l1 * c / nc);
      t.k1 = (int)((long)l1 * (c + 1) / nc);
      t.off = 0;
      double cost = 0;
      for (int k = t.k0; k < t.k1; ++k) cost += wlp - (k > l0 ? ((k - l0) / G) * G : 0);
      t.cost = cost + 0.5 * (l1 - l0);
      nk_sum += t.k1 - t.k0;
      tiles.push_back(t);
    }
  }
  avg_wk = (double)nk_sum / (double)tiles.size();
}

inline double* align_up(double* p0, const std::uintptr_t a) {
  std::uintptr_t p = (std::uintptr_t)p0;
  p = (p + a - 1) & ~(a - 1);
  return (double*)p;
}

// The product.  The threads are those of OpenMP (omp_get_max_threads()).  tile_threads > 0 makes the
// tiling that this many threads would get, whatever the number of threads that then run it: the result
// does not depend on it, and the self-test uses it to check that for the tilings of 20 to 80 threads.
inline void syrk(const dd* A, long m, int n, dd* S, const int tile_threads = 0) {
  if (n <= 0) return;
  if (m <= 0) {
    for (int l = 0; l < n; ++l)
      for (int k = 0; k <= l; ++k) S[(size_t)l * n + k] = dd(0.0);
    return;
  }
  // tiny products are not worth waking the other threads for
  const bool par = (double)m * (double)n * (double)(n + 1) * 0.5 >= (double)SYRK_PAR_MIN;
  const int nth = par ? std::max(1, tile_threads > 0 ? tile_threads : omp_get_max_threads()) : 1;
  const int G = SYRK_VL;    // loop bounds over l are multiples of G
  const int NB = SYRK_NB;
  const long nblk = (m + NB - 1) / NB;

  // ---- tiles ----
  std::vector<Tile> tiles;
  int wL = SYRK_WL;
  {
    const long ntarget = nth == 1 ? 1 : (long)SYRK_TILES_PER_THREAD * nth;
    double avg_wk = 0;
    make_tiles(n, wL, G, ntarget, SYRK_WKMIN, tiles, avg_wk);
    if (nth > 1 && wL >= 32 && avg_wk < (double)SYRK_WK_SWITCH) {   // small problem, many threads: narrower strips
      wL /= 2;
      make_tiles(n, wL, G, ntarget, SYRK_WKMIN, tiles, avg_wk);
    }
    // Still fewer than two tiles per thread (with chunks of at least 16 columns n = 131 has at most 37
    // tiles and n = 205 at most 79; n >= 295 has enough for 80 threads): narrower chunks.  The result does
    // not depend on the tiling.  On few threads the narrower chunks cost slightly more than the wide ones (145
    // tiles against 37 for n = 131); what they gain on 20 to 80 threads is modelled (a largest-first schedule),
    // not measured.
    if (nth > 1 && (long)tiles.size() < 2L * nth) make_tiles(n, wL, G, ntarget, SYRK_WKMIN_FEW, tiles, avg_wk);
  }
  const int wLp = round_up(wL, 8);   // row stride of the packed panel and of the accumulators (64 bytes)
  // largest first: with a dynamic schedule the last tiles handed out are the small ones
  std::stable_sort(tiles.begin(), tiles.end(), [](const Tile& a, const Tile& b) { return a.cost > b.cost; });
  const long ntiles = (long)tiles.size();
  size_t macc = 0;
  for (auto& t : tiles) {
    t.off = macc;
    macc += (2 * (size_t)(t.k1 - t.k0) * wLp + 15) / 16 * 16;   // tiles never share a cache line
  }
  // master accumulators of all tiles (leading parts, then trailing parts, row k of the tile after row k);
  // not initialised here: the thread that first works on a tile zeroes (and so places) its part
  const std::unique_ptr<double[]> macc_mem(new double[macc + 16]);
  double* const Macc = align_up(macc_mem.get(), 128);

  // ---- slabs of rows ----
  long SB = (long)SYRK_SLAB_BYTES / ((long)n * 16 * NB);
  SB = std::max<long>(1, std::min(SB, nblk));
  const long nslab = (nblk + SB - 1) / SB;
  const int off0 = (wL - n % wL) % wL;   // strip s is [max(0, s*wL - off0), (s+1)*wL - off0): see make_tiles
  const int nstrip = (n + off0) / wL;
  const size_t npan = (size_t)NB * wLp;   // doubles in one panel (NB rows of wLp)
  // The slab, packed: for strip s and block bb of the slab, the leading parts of rows 0..NB-1 (row-major,
  // wLp per row) at pack + (s*SB + bb)*2*npan, followed by the trailing parts.  Shared by all threads.
  const size_t npack = (size_t)nstrip * SB * 2 * npan;
  const std::unique_ptr<double[]> pack_mem(new double[npack + 16]);
  double* const pack = align_up(pack_mem.get(), 128);
  // scales of the pieces (block of the slab, column), and for each block of the slab the last slab in
  // which one of its pieces was not tame
  const std::unique_ptr<double[]> tab_mem(new double[SYRK_BIAS ? (size_t)SB * n : 1]);
  double* const tab = tab_mem.get();
  std::vector<long> wild_v((size_t)SB, -1);
  long* const wild = wild_v.data();
  const int gps = (wL + 15) / 16;   // a strip is packed in groups of 16 lanes: two groups never write one cache line

#pragma omp parallel if (par)
  {
    const std::unique_ptr<double[]> buf(new double[3 * (size_t)wLp + 16]);
    double* const acch = align_up(buf.get(), 128);   // accumulators of the current column k and block
    double* const accl = acch + wLp;
    double* const bl = accl + wLp;                    // scales of the strip columns in the current block

    // zero the packed slab once: the padding lanes of the narrow strip are never written again
#pragma omp for schedule(static)
    for (int s = 0; s < nstrip; ++s) std::fill(pack + (size_t)s * SB * 2 * npan, pack + (size_t)(s + 1) * SB * 2 * npan, 0.0);

    for (long slab = 0; slab < nslab; ++slab) {
      const long b0 = slab * SB, b1 = std::min(nblk, b0 + SB);
      // Pack the slab and compute the scales of its pieces: the one pass that reads A from memory.
#pragma omp for schedule(static)
      for (int u = 0; u < nstrip * gps; ++u) {
        const int st = u / gps, l0 = std::max(0, st * wL - off0), wl = (st + 1) * wL - off0 - l0;
        double* const ps = pack + (size_t)st * SB * 2 * npan;
        for (int j = (u % gps) * 16; j < std::min(wl, (u % gps) * 16 + 16); ++j) {
          const int c = l0 + j;
          const dd* col = A + (size_t)c * m;
          for (long b = b0; b < b1; ++b) {
            const long r0 = b * NB;
            const int nr = (int)std::min<long>(NB, m - r0);
            const dd* piece = col + r0;
            if (SYRK_BIAS) {
              const double sc = piece_scale(piece, nr);
              tab[(size_t)(b - b0) * n + c] = sc;
              if (!(sc >= 0.0)) {
#pragma omp atomic write
                wild[b - b0] = slab;
              }
            }
            double* const ph = ps + (size_t)(b - b0) * 2 * npan + j;
            double* const pl = ph + npan;
            for (int i = 0; i < nr; ++i) {
              ph[(size_t)i * wLp] = piece[i].hi;
              pl[(size_t)i * wLp] = piece[i].lo;
            }
            for (int i = nr; i < NB; ++i) {   // only in the last block of the matrix
              ph[(size_t)i * wLp] = 0.0;
              pl[(size_t)i * wLp] = 0.0;
            }
          }
        }
      }
#pragma omp for schedule(dynamic, 1)
      for (long q = 0; q < ntiles; ++q) {
        const Tile& t = tiles[q];
        const int l0 = t.l0, wl = t.l1 - t.l0, k0 = t.k0, nk = t.k1 - t.k0;
        const idx wlp = round_up(wl, G);   // lanes wl <= j < wlp are padding: zero data, results unused
        double* const Mh = Macc + t.off;
        double* const Ml = Mh + (size_t)nk * wLp;
        if (slab == 0) std::fill(Mh, Mh + 2 * (size_t)nk * wLp, 0.0);
        const double* const ps = pack + (size_t)((l0 + off0) / wL) * SB * 2 * npan;
        // lines of the next panel to prefetch per column k, so that all of it has been asked for at the end
        const int npf = (int)((2 * npan * sizeof(double) / 64 + nk - 1) / nk);
        for (long b = b0; b < b1; ++b) {
          const long r0 = b * NB;
          const int nr = (int)std::min<long>(NB, m - r0);
          const double* const Ph = ps + (size_t)(b - b0) * 2 * npan;
          const double* const Pl = Ph + npan;
          // The biased kernel is used for a block only if all n pieces of the block are tame: the choice
          // then depends on the data alone, not on the tiling, and so does every bit of the result.
          const bool tame = SYRK_BIAS != 0 && wild[b - b0] != slab;
          const double* const bk = tame ? tab + (size_t)(b - b0) * n + k0 : tab;   // (read only if tame; with SYRK_BIAS = 0 tab has one entry)
          if (tame) {
            for (int j = 0; j < wl; ++j) bl[j] = tab[(size_t)(b - b0) * n + l0 + j];
            for (idx j = wl; j < wlp; ++j) bl[j] = 0.0;   // padding lanes: bias zero, data zero
          }
          // What is prefetched lies inside its array: the rows of the next block of A that exist (none after
          // the last block, fewer than NB if the next one is the short last block), and the cache lines of
          // the next packed panel if there is one in this slab.
          const int nr_next = (int)std::min<long>(NB, m - r0 - nr);
          const bool more_p = b + 1 < b1;     // the next panel is packed
          const size_t pf_lines = more_p ? 2 * npan * sizeof(double) / 64 : 0;
          for (int kk = 0; kk < nk; ++kk) {
            const int k = k0 + kk;
            // in the tiles on the diagonal the lanes left of l = k are skipped, down to a multiple of G
            const idx j0 = k > l0 ? ((k - l0) / G) * G : 0;
            const dd* ck = A + (size_t)k * m + r0;
            for (int i = 0; i < nr_next; i += 4) SYRK_PREFETCH(ck + NB + i);
            for (size_t i = (size_t)kk * npf; i < std::min((size_t)(kk + 1) * npf, pf_lines); ++i) SYRK_PREFETCH(Ph + 2 * npan + i * 8);
            double* mh = Mh + (size_t)kk * wLp;
            double* ml = Ml + (size_t)kk * wLp;
            if (tame) {
              init_b(acch, accl, bk[kk], bl, j0, wlp);
              sweep<StepB>(ck, nr, Ph, Pl, wLp, acch, accl, j0, wlp);
              fold_b(acch, accl, bk[kk], bl, mh, ml, j0, wlp);
            } else {
              init_g(acch, accl, j0, wlp);
              sweep<StepG>(ck, nr, Ph, Pl, wLp, acch, accl, j0, wlp);
              fold_g(acch, accl, mh, ml, j0, wlp);
            }
          }
        }
      }
    }
    // the master accumulators are normalised double-doubles: copy the lower triangle
#pragma omp for schedule(static)
    for (long q = 0; q < ntiles; ++q) {
      const Tile& t = tiles[q];
      const int nk = t.k1 - t.k0;
      const double* Mh = Macc + t.off;
      const double* Ml = Mh + (size_t)nk * wLp;
      for (int kk = 0; kk < nk; ++kk) {
        const int k = t.k0 + kk;
        const double* mh = Mh + (size_t)kk * wLp;
        const double* ml = Ml + (size_t)kk * wLp;
        for (int l = std::max(t.l0, k); l < t.l1; ++l) S[(size_t)l * n + k] = dd(mh[l - t.l0], ml[l - t.l0]);
      }
    }
  }
}

}  // namespace syrk_tiles
