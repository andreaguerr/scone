// S = A^T A for a dense m x n matrix of double-double numbers (the Schur product of scone).  A: m x n, column-major;
// S: n x n, row-major, S[l*n + k] = sum_i A[i,k] A[i,l] for l >= k, its strict upper triangle not touched.
// Every entry goes through the same operations in the same order, whatever the number of threads and the tiling.
// Fused operations are explicit std::fma, and no other a*b+c has an inexact product, so contraction inside an
// expression (Apple clang's default) changes nothing; never -ffp-contract=fast or -ffast-math.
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
// Doubles per simd vector: only rounds the loop bounds (no remainder iterations) and, on AVX-512, asks for 512-bit
// vectors, which GCC does not choose by default for Skylake-class targets (-DSYRK_VL=4 gives the 256-bit code).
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
// StepB ("biased") needs h/2 <= s <= 2h, which holds at every step when the bias B >= 2 sum |ah*bh| over the block
// (here B >= 2.25 times it).  Then d = h - s is exact (Sterbenz), fma(ah, bh, d) is the rounding error of s, and the
// two cross terms are added to it; al*bl is dropped, as in the product of src/dd.hpp.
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
// A piece (one column in one block of rows) is tame if sig, the sum of the squares of its leading parts, lies in
// [SYRK_TAME_MIN, 2^800]; a block takes the biased kernel only if all its pieces are tame or zero.  2^-914, below the
// symmetric 2^-800, keeps blocks with tiny last rows on that kernel, while u^2 B >= 2^-1018.8, the unit of its error
// bound, stays a normal number (gradual underflow assumed: never -ffast-math, which may flush denormals to zero).
#ifndef SYRK_TAME_MIN
#define SYRK_TAME_MIN 0x1p-914
#endif

// Scale of the leading parts of nr entries of a column.  Tame piece: c >= 1.5 sqrt(sum hi^2) with at most 8 significant
// bits, 2^-457 < c < 2^401, so that the product of two scales, the bias, is exact and at least 2.25 times the product
// of the norms, which bounds sum |a b|.  0 if all leading parts are zero; -1 otherwise (the general kernel).  A fixed
// sequence of fma (four chains): the scale is the same everywhere.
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

// Strips of wL columns l, each cut into chunks of columns k of about equal cost, about ntarget tiles.  The strips are
// aligned to the right (off0 = (-n) mod wL), so that the one narrow strip is the first and its padding lanes meet only
// the few columns k to its left.  wkmin: the fewest columns k of a chunk.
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

// The product, on the threads of OpenMP.  tile_threads > 0: the tiling that this many threads would get, whatever the
// number that then runs it (for the self-test; the result does not depend on the tiling).
inline void syrk(const dd* A, long m, int n, dd* S, const int tile_threads = 0) {
  if (n <= 0) return;
  if (m <= 0) {
    for (int l = 0; l < n; ++l)
      for (int k = 0; k <= l; ++k) S[(size_t)l * n + k] = dd(0.0);
    return;
  }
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
    if (nth > 1 && wL >= 32 && avg_wk < (double)SYRK_WK_SWITCH) {
      wL /= 2;
      make_tiles(n, wL, G, ntarget, SYRK_WKMIN, tiles, avg_wk);
    }
    // still fewer than two tiles per thread: narrower chunks (the result does not depend on the tiling)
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
  // master accumulators of all tiles (leading parts, then trailing parts), not zeroed here: the thread that first
  // works on a tile zeroes, and so places, its part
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
          // Prefetched addresses lie inside their arrays: the rows of the next block of A that exist, and the next
          // packed panel if this slab has one.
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
