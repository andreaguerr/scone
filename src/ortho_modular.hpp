// The one-time change of variables of scone through exact integer matrix products modulo 24-bit
// primes (double-precision kernels).
//
//   bool ortho_modular::orthonormalise(std::vector<Mp>& A, long m, int n, std::vector<Mp>& T,
//                                      const Call& call, Result& res);
//
//   A: m x n, column-major, MPFR numbers of any precisions (the constraint rows).
//   T: n x n, row-major, all zeros on entry.
//
// It returns true, and then A holds Q = A T and T is upper triangular with a positive diagonal, the
// columns of Q being orthonormal; or it returns false, and then NOTHING has been written to A or to
// T and res.why says in a few words why the result could not be certified.  The caller keeps its
// own orthogonalisation for that case (pmp::precondition in src/pmp.hpp: modified Gram-Schmidt,
// which has the rank test and the messages that name the offending variable).
//
// What a true return certifies (ROW_BITS, ORTH_BITS below):
//   - every entry of row i of Q is within 2^-261 |q_i| of the exact product of the A that was given
//     with the T that is returned, |q_i| being the norm of that row of Q;
//   - Q^T Q = 1 to 2^-41 entry by entry, as far as a product in double precision shows (it comes
//     out at 2^-50 to 2^-52 there, and at 2^-70 when measured at high precision);
//   - diag(T) > 0, T upper triangular, and max_k log2(|a_k| T_kk) <= call.max_depth.
// T has 72 bits after the binary point of its largest entries (relative to the column scales):
// it is the inverse Cholesky factor of A^T A to 2^-44 or so, not to the precision of the data.
// That is what the solver needs: any well-conditioned basis will do, as long as Q is the product
// of the rows with the T that is kept.
//
// Outline (all quantities are fixed-point integers, base 2^24):
//   0. scan      column scales 2^cs[k] (norms in (1/2, 1]) and row sizes 2^rs[i].
//   1. sketch    B = S A, S a sparse sign matrix with 2n+64 rows; Gram matrix of B exactly;
//                T1 = inverse Cholesky factor of it in fixed point, with as many bits as the
//                size of T1 turns out to need (found by trying: this is where the depth of
//                the cancellation is measured).  A T1 is well conditioned.
//   2. refine    Y = A T1 to 72 bits absolute (exact product, leading digits only), its Gram
//                matrix exactly, T2 = inverse Cholesky factor, T = T1 T2 rounded to 72 bits.
//   3. product   Q = A T: exact integer product row block by row block, each row scaled by
//                its own power of two, reconstruction of the leading digits only.
//   4. checks    every row of Q against a random combination of the columns computed with
//                more primes (wrap-around of the reconstruction), and Q^T Q = 1 in double
//                precision.  Only then are T and Q written.
//
// docs/HOW_IT_WORKS.md, in its section on the change of variables, says where this routine stands
// in the solver.  How it behaves as a part of it:
//   - it has no fallback of its own: where it cannot certify its result it returns false, and
//     the caller's Gram-Schmidt does the work;
//   - the reason for giving up goes to res.why (with ORTHO_VERBOSE it is printed on stderr as
//     well); no case gives up without one;
//   - every call starts from the default options, with an empty buffer pool and cleared profile
//     counters: the routine may be called any number of times in a process, one call at a time;
//   - m < n is refused at once;
//   - the cancellation depth max_k log2(|a_k| T_kk) is computed from the scan and from T before
//     anything is written, reported in res.depth, and the routine gives up if it exceeds
//     call.max_depth (the caller's rank test: what the precision of the data can resolve);
//   - ORTHO_FAIL_LATE is a testing knob (see below).
//
// Limits.  Entries of T up to about 2^490 relative to the column scales for matrices of the
// size of the solver's problems (128 primes; a 4 x 3 matrix went to 2^565, one at 2^648 did
// not); beyond that it returns false after having tried.  Memory: about 52 bytes per entry of
// A until the checks have passed, 8 bytes x primes x n^2 for the Gram matrix of the sketch
// (about 50 primes) and for the packed T, 50 MB of buffers per thread: the peak of a
// 14,987 x 815 problem was 4.2 GB on 4 threads, its input included.  An internal inconsistency (none was ever seen) or an
// allocation that fails ends the process with a message that starts with "ortho_modular:".
// The code reads MPFR mantissas through _mpfr_d and builds results with mpz_roinit_n.
//
// Environment variables, for testing (read at each call; none is needed in normal use):
//   ORTHO_VERBOSE=1   stage times (wall and CPU), sizes, primes, kernel throughput on stderr
//                     (the solver's --verbose sets this)
//   ORTHO_MB          rows per block of the products with A  [96 on aarch64, 192 elsewhere;
//                     lowered to m / (4 threads)]
//   ORTHO_R0          small rows are assumed to cancel down to 2^R0 times their size  [40]
//   ORTHO_ZETA        non-zeros of the sketch per row of A  [4]
//   ORTHO_FY          digits (24 bits) of A T1 after the point in the refinement  [3]
//   ORTHO_B1, ORTHO_SROWS   force the redo path of the refinement, a poor sketch
//   ORTHO_FALLBACK=1  give up at once
//   ORTHO_FAIL_LATE=1 give up at the last moment, after all the work and all the checks, just
//                     before T and Q would be written: shows that a failed call leaves its input
//                     untouched
// Compile-time: MM_MR, MM_NR, MM_NB (src/modmat.hpp).
#pragma once
#include <omp.h>
#include <time.h>
#include <climits>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>   // [keep-beyond] std::bad_alloc, for the count (structural_zeros)
#include <string>
#include <vector>
#include "mp.hpp"
#include "modmat.hpp"

namespace ortho_modular {
using namespace modmat;

// What this file takes for granted about the machine, as src/modmat.hpp does, checked when it is
// compiled: scan() reads the leading limb of an MPFR mantissa as a number of 64 bits; make_sketch()
// sums digits in longs to more than 32 bits; the carries of the balanced digits shift negative
// numbers to the right, in long and in int64_t, and expect the sign to be kept.  (These assertions
// add no code.)
static_assert(GMP_NUMB_BITS == 64 && sizeof(mp_limb_t) == 8,
              "ortho_modular.hpp reads the leading limb of an MPFR mantissa as 64 bits (scan): it needs a GMP with 64-bit limbs and no nail bits");
static_assert(sizeof(long) == 8, "ortho_modular.hpp uses long as a 64-bit integer (make_sketch, the bit counts): it needs a target where long has 64 bits");
static_assert((-1L >> 1) == -1L && (int64_t(-1) >> 1) == int64_t(-1),
              "ortho_modular.hpp takes the carries of balanced digits by shifting negative numbers to the right: the shift must keep the sign (an arithmetic shift)");

// What a successful call certifies.  In the product (stage 3) row i of A is cut to an integer of
// BA = LT + GUARD_BITS bits, 2^LT being twice the largest column 1-norm of the integer T.  The
// cut costs less than 2^LT units of the product, the digits that are dropped at most 2^(LT+1)
// (and 2^-17 of that for the carries not formed), while the row of Q has a norm of at least
// 2^(BA + 71) units: 3 x 2^LT / 2^(LT + GUARD_BITS + 71) < 2^-(GUARD_BITS + 69).
enum {
  GUARD_BITS = 192,
  ROW_BITS = GUARD_BITS + 69,   // 261: each entry of row i of Q is within 2^-ROW_BITS |q_i| of (A T)_i
  ORTH_BITS = 41                // |Q^T Q - 1| <= 2^-ORTH_BITS, entry by entry, in the double-precision check
};

struct Call {
  bool verbose = false;       // stage times and sizes on stderr (as ORTHO_VERBOSE=1)
  double max_depth = 1e300;   // give up, writing nothing, if max_k log2(|a_k| T_kk) exceeds this
  // [keep-beyond]
  // Two things that a caller can ask for; with neither, every statement that runs is one that the routine always had.
  // zeros: count the entries of T that must be zero and are not (structural_zeros below).  The count reads the zeros of
  // A and the digits of T and writes nothing but Result::zeros_must, zeros_lost and zeros_seconds: T and Q are, bit
  // for bit, what they are without it.  zeros_fail (a test): the count ends as it does when it finds no memory.
  // t_digits: the digits of 24 bits that T keeps after the binary point (relative to the column scales).  3, the 72
  // bits of the header, is what the routine always did.  A caller that needs columns closer to orthonormal than 2^-70
  // asks for more (4 to 6): the refinement then carries A T1 with as many digits (ORTHO_FY, unless the environment sets
  // it), T is rounded there, and the product A T takes the primes that the longer T needs.  What a true return
  // certifies does not change: the bound on the rows is 3 x 2^LT / 2^(LT + GUARD_BITS + 24 t_digits - 1), which is
  // below 2^-ROW_BITS for every t_digits >= 3, and the checks of stage 4 are made on the T and the Q of that call.
  bool zeros = false;
  bool zeros_fail = false;
  int t_digits = 3;
  // [keep-beyond]
};
struct Result {
  bool ok = false;
  std::string why;            // if !ok: why the result could not be certified
  double depth = 0;           // max_k log2(|a_k| T_kk), |a_k| the norm of column k of A (set when T was found)
  double seconds = 0;         // wall-clock time of the call
  int rows_per_block = 0;     // the block size that was used (ORTHO_MB or its default)
  // [keep-beyond] (set only where Call::zeros or Call::t_digits asks: see there)
  long zeros_must = 0;        // entries of T above its diagonal that must be zero (-1: there was no memory for the count)
  long zeros_lost = 0;        // of them, those that are not zero in the T of this call (-1: there was no memory for the count)
  double zeros_seconds = 0;   // the time of that count
  int t_digits = 3;           // the digits after the binary point that T was given
  // [keep-beyond]
};

// ---- tunables (environment variables override) ------------------------------------------------
struct Opt {
  int verbose = 0;    // ORTHO_VERBOSE=1: timings and sizes on stderr
#if defined(__aarch64__)
  int MB = 96;        // ORTHO_MB: rows per block of the products with A (96 x 128 doubles: the L1 cache)
#else
  int MB = 192;       // (192 x 128 doubles: a quarter of a megabyte, for an L2 cache of 0.5-1 MB)
#endif
  int zeta = 4;       // ORTHO_ZETA: non-zeros of the sketch per row of A
  int R0 = 40;        // ORTHO_R0: rows are assumed to cancel down to 2^R0 times their size (checked)
  int fY = 3;         // ORTHO_FY: digits (24 bits) after the point of A T1 in the refinement
  int fT = 3;         // [keep-beyond] digits (24 bits) after the point of T (Call::t_digits)
  int force_fallback = 0;   // ORTHO_FALLBACK=1: give up at once (testing)
  int fail_late = 0;        // ORTHO_FAIL_LATE=1: give up just before the outputs are written (testing)
  int B1 = 3;         // ORTHO_B1: |A T1| < 2^B1 assumed in the refinement (testing: negative values force the redo path)
  long srows = 0;     // ORTHO_SROWS: rows of the first sketch (testing: n+1 gives a poor sketch); 0: 2n + 64
};
static int env_int(const char* name, int def) {
  const char* s = getenv(name);
  return s ? atoi(s) : def;
}
static Opt g_opt;
#define ORTHO_VLOG(...) do { if (g_opt.verbose) fprintf(stderr, __VA_ARGS__); } while (0)
// Why the call in progress gives up: the last reason stands (a poor first sketch is tried again
// with a larger one, and may then succeed).
static std::string g_why;
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 1, 2)))
#endif
static void why(const char* fmt, ...) {
  char buf[320];
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(buf, sizeof buf, fmt, ap);
  va_end(ap);
  g_why = buf;
  ORTHO_VLOG("  gives up: %s\n", buf);
}
// wall-clock and process CPU time: on a busy machine only the second one says how much work a
// stage is
struct Tick {
  double w, c;
};
static Tick tick() { return Tick{omp_get_wtime(), (double)clock() / (double)CLOCKS_PER_SEC}; }
static Tick operator-(const Tick& a, const Tick& b) { return Tick{a.w - b.w, a.c - b.c}; }
// CPU time of the calling thread (for the profile: wall-clock times are useless on a busy machine)
static double thread_cpu() {
#if defined(CLOCK_THREAD_CPUTIME_ID)
  struct timespec ts;
  if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) == 0) return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
#endif
  return omp_get_wtime();
}

// ---- 0. scan ------------------------------------------------------------------------------------
struct Scan {
  std::vector<long> cs;   // column k times 2^cs[k] has norm in (1/2, 1]
  std::vector<long> rs;   // largest entry of the scaled row i is in [2^(rs-1), 2^rs); LONG_MIN: zero row
  std::vector<double> nl2;   // log2 of the norm of column k (for the cancellation depth)
  bool finite = true, nonzero_cols = true;
};
static void scan(const Mp* A, long m, int n, Scan& sc) {
  sc.cs.assign(n, 0);
  sc.rs.assign(m, LONG_MIN);
  sc.nl2.assign(n, 0.0);
  bool finite = true, nonzero = true;
#pragma omp parallel
  {
    std::vector<long> lrs(m, LONG_MIN);
    bool lf = true, lnz = true;
#pragma omp for schedule(static) nowait
    for (int k = 0; k < n; ++k) {
      const Mp* col = A + (size_t)k * m;
      long emax = LONG_MIN;
      for (long i = 0; i < m; ++i) {
        mpfr_srcptr x = col[i].v;
        if (mpfr_zero_p(x)) continue;
        if (!mpfr_number_p(x)) { lf = false; continue; }
        const long e = mpfr_get_exp(x);
        if (e > emax) emax = e;
      }
      if (emax == LONG_MIN) { lnz = false; continue; }
      double s = 0.0;
      for (long i = 0; i < m; ++i) {
        mpfr_srcptr x = col[i].v;
        if (!mpfr_regular_p(x)) continue;
        const long e = mpfr_get_exp(x);
        if (e < emax - 500) continue;
        const long nl = (mpfr_get_prec(x) + 63) / 64;
        const double fr = std::ldexp((double)x->_mpfr_d[nl - 1], (int)(e - emax) - 64);
        s += fr * fr;
      }
      const long c = -(long)std::ceil(0.5 * std::log2(s) + (double)emax);
      sc.cs[k] = c;
      sc.nl2[k] = 0.5 * std::log2(s) + (double)emax;
      for (long i = 0; i < m; ++i) {
        mpfr_srcptr x = col[i].v;
        if (!mpfr_regular_p(x)) continue;
        const long t = mpfr_get_exp(x) + c;
        if (t > lrs[i]) lrs[i] = t;
      }
    }
#pragma omp critical(ortho_scan)
    {
      for (long i = 0; i < m; ++i)
        if (lrs[i] > sc.rs[i]) sc.rs[i] = lrs[i];
      if (!lf) finite = false;
      if (!lnz) nonzero = false;
    }
  }
  sc.finite = finite;
  sc.nonzero_cols = nonzero;
}

// ---- 1. sketch -----------------------------------------------------------------------------------
static inline uint64_t splitmix(uint64_t& st) {
  st += 0x9E3779B97F4A7C15ull;
  uint64_t z = st;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
}
// Bt (n x s): column b is row b of S Ahat in fixed point with fB digits after the point, Ahat
// the column-scaled A truncated at 2^(-24 fB).  Each row of A goes to zeta rows of the sketch
// with random signs.
static void make_sketch(const Mp* A, long m, int n, const Scan& sc, int fB, long s, int zeta, uint64_t seed, DM& Bt) {
  if (zeta > s) zeta = (int)s;
  std::vector<int32_t> bk((size_t)m * zeta);
  std::vector<signed char> sg((size_t)m * zeta);
  uint64_t st = seed;
  for (long i = 0; i < m; ++i)
    for (int z = 0; z < zeta; ++z) {
      int32_t b;
      bool dup;
      do {
        b = (int32_t)(splitmix(st) % (uint64_t)s);
        dup = false;
        for (int y = 0; y < z; ++y)
          if (bk[(size_t)i * zeta + y] == b) dup = true;
      } while (dup);
      bk[(size_t)i * zeta + z] = b;
      sg[(size_t)i * zeta + z] = (splitmix(st) & 1) ? 1 : -1;
    }
  const int nde = fB + 1;   // digits of an entry: bits [-24 fB, 24)
  Bt.init(n, s, fB + 2, -fB);
#pragma omp parallel
  {
    std::vector<double> acc((size_t)s * nde), tmp(nde);
#pragma omp for schedule(dynamic, 4)
    for (int k = 0; k < n; ++k) {
      std::fill(acc.begin(), acc.end(), 0.0);
      const Mp* col = A + (size_t)k * m;
      const long c = sc.cs[k];
      for (long i = 0; i < m; ++i) {
        mpfr_srcptr x = col[i].v;
        if (!mpfr_regular_p(x)) continue;
        const long t = mpfr_get_exp(x) + c;   // |scaled entry| < 2^t, t <= 1
        if (t <= -24L * fB) continue;
        int qhi = (int)((t - 1 + 24L * fB) / 24);
        if (qhi > nde - 1) qhi = nde - 1;
        const long lowbit = t - (long)mpfr_get_prec(x) + 24L * fB;
        const int qlo = lowbit > 0 ? (int)(lowbit / 24) : 0;
        const int cnt = qhi - qlo + 1;
        mpfr_to_udigits(x, -24L * fB - c + 24L * qlo, cnt, tmp.data(), 1);
        for (int z = 0; z < zeta; ++z) {
          double* a = &acc[(size_t)bk[(size_t)i * zeta + z] * nde + qlo];
          const double sgn = (double)sg[(size_t)i * zeta + z];
          for (int q = 0; q < cnt; ++q) a[q] += sgn * tmp[q];
        }
      }
      for (long b = 0; b < s; ++b) {
        const double* a = &acc[(size_t)b * nde];
        dig* out = Bt.e(k, b);
        long carry = 0;
        for (int q = 0; q < nde; ++q) {
          const long v = (long)a[q] + carry;
          carry = (v + (1L << 23)) >> 24;
          out[q] = (dig)(v - carry * (1L << 24));
        }
        out[nde] = (dig)carry;
      }
    }
  }
}

// ---- products with A, row block by row block ------------------------------------------------------
struct Blk {
  std::vector<long> rows;        // row indices of A
  int P = 0, Pchk = 0;           // primes of the reconstruction, primes of the check
  long nbpad = 0;
  int ndout = 0;
  std::vector<dig> dg;           // mode 0: digits cut.. of entry (r, l): dg[((size_t)l*nbpad + r)*ndout + q]
  std::vector<unsigned char> bad;
};
struct Prod {
  const Mp* A = nullptr;
  long m = 0;
  int n = 0;
  const long* cs = nullptr;      // integer matrix: trunc(A_ik 2^(cs[k] + Erow[i]))
  const long* Erow = nullptr;
  int ndA = 0;                   // its digits
  const TPack* tp = nullptr;     // [T | w] packed, n+1 columns
  int cut = 0;                   // first digit of the product that is kept
  const int64_t* v = nullptr;    // multipliers of the check: w = T v
  int mode = 0;                  // 0: keep the digits in the block, accumulate Q^T Q in double; 1: fill Yt
  long e2base = 0;               // mode 0: entry = integer 2^(24 cut - Erow[i] + e2base)
  DM* Yt = nullptr;              // mode 1: Yt (n x rows), column ycol[i] is row i
  const long* ycol = nullptr;
  Aligned* Gd = nullptr;         // mode 0: npadM x npadN, sum over the rows of q_i q_i^T (upper tiles)
  double t_conv = 0, t_kern = 0, t_crt = 0, t_sink = 0;
  double flops = 0;
};
// Runs the blocks; rows that fail the check are flagged in blk.bad.  Returns their number.
static long run_blocks(Prod& pr, std::vector<Blk>& blks) {
  const Primes& prm = primes();
  const int n = pr.n, N1 = n + 1;
  const long Npad = roundup(N1, NR), npadM = roundup(n, MR), npadN = roundup(n, NR);
  long maxnb = 0;
  int maxP = 0;
  for (auto& b : blks) {
    maxnb = std::max<long>(maxnb, roundup((long)b.rows.size(), MR));
    maxP = std::max(maxP, b.Pchk);
  }
  if (blks.empty()) return 0;
  const size_t gsize = (size_t)npadM * npadN;
  long nbad_total = 0;
  double tc = 0, tk = 0, tr = 0, ts = 0, fl = 0;
  const int nthr = omp_get_max_threads();
  Aligned Gall;   // mode 0: one accumulator of Q^T Q per thread
  if (pr.mode == 0) Gall.alloc(gsize * nthr);
  std::vector<unsigned char> gused(nthr, 0);
#pragma omp parallel
  {
    const long nstrmax = maxnb / MR;
    Aligned xap((size_t)maxP * n * nstrmax * MR), C((size_t)maxP * maxnb * Npad), zres((size_t)maxP * maxnb);
    Aligned tabs((size_t)((maxP + NR - 1) / NR) * QMAX * NR), scratch, apd, bpd;
    for (int grp = 0; grp * NR < maxP; ++grp) conv_table(grp * NR, std::min<int>(NR, maxP - grp * NR), pr.ndA, tabs.p + (size_t)grp * QMAX * NR);
    double* Gl = nullptr;
    if (pr.mode == 0) {
      const int me = omp_get_thread_num();
      Gl = Gall.p + gsize * (me < nthr ? me : 0);
      if (me < nthr) { memset(Gl, 0, gsize * sizeof(double)); gused[me] = 1; }
      apd.alloc((size_t)npadM * maxnb);
      bpd.alloc((size_t)npadN * maxnb);
    }
    std::vector<dig> dgb, zd;
    std::vector<double> ylo, yhi;
    CrtTab ct, ctz;
    int ctP = -1, ctzP = -1, ctdlo = -1;
    double dgt[QMAX * MR], res[NR * MR];
    double ltc = 0, ltk = 0, ltr = 0, lts = 0, lfl = 0;
    long lbad = 0;
#pragma omp for schedule(dynamic, 1) nowait
    for (long bi = 0; bi < (long)blks.size(); ++bi) {
      Blk& blk = blks[bi];
      const long nb = (long)blk.rows.size(), nbpad = roundup(nb, MR), nstr = nbpad / MR;
      const int P = blk.P, Pc = blk.Pchk;
      const size_t aper = (size_t)n * nstr * MR, csize = (size_t)nbpad * Npad;
      double t0 = thread_cpu();
      // 1. residues of the integer rows, a-packed
      for (int k = 0; k < n; ++k) {
        const long kc = k / KC, kk = k % KC, Kc = std::min<long>(KC, n - kc * KC);
        const Mp* col = pr.A + (size_t)k * pr.m;
        const long c = pr.cs[k];
        for (long is = 0; is < nstr; ++is) {
          for (int ii = 0; ii < MR; ++ii) {
            const long r = is * MR + ii;
            if (r < nb) mpfr_to_udigits(col[blk.rows[r]].v, -(c + pr.Erow[blk.rows[r]]), pr.ndA, dgt + ii, MR);
            else
              for (int q = 0; q < pr.ndA; ++q) dgt[q * MR + ii] = 0.0;
          }
          const size_t pos = ((size_t)kc * KC * nstr + is * Kc + kk) * MR;
          for (int grp = 0; grp * NR < Pc; ++grp) {
            const int j0 = grp * NR, g = std::min<int>(NR, Pc - j0);
            conv_strip(dgt, pr.ndA, tabs.p + (size_t)grp * QMAX * NR, j0, g, res);
            for (int t = 0; t < g; ++t) memcpy(xap.p + (size_t)(j0 + t) * aper + pos, res + t * MR, MR * sizeof(double));
          }
        }
      }
      double t1 = thread_cpu();
      // 2. products modulo each prime
      memset(C.p, 0, csize * Pc * sizeof(double));
      for (int j = 0; j < P; ++j) qprod_prime(xap.p + (size_t)j * aper, nstr, *pr.tp, j, C.p + (size_t)j * csize, nbpad);
      for (int j = P; j < Pc; ++j) qprod_prime(xap.p + (size_t)j * aper, nstr, *pr.tp, j, C.p + (size_t)j * csize, nbpad, n / NR);
      lfl += (double)P * nbpad * 0.5 * n * n;
      double t2 = thread_cpu();
      // 3. factors of the reconstruction
      const Crt& ctx = crt_ctx(P);
      const Crt& ctxz = crt_ctx(Pc);
      for (int j = 0; j < Pc; ++j) {
        double* z = zres.p + (size_t)j * nbpad;
        memcpy(z, C.p + (size_t)j * csize + (size_t)n * nbpad, nbpad * sizeof(double));
        mulred_inplace(z, nbpad, ctxz.c[j], prm.p[j], prm.pinv[j]);
      }
      for (int j = 0; j < P; ++j) mulred_inplace(C.p + (size_t)j * csize, (long)n * nbpad, ctx.c[j], prm.p[j], prm.pinv[j]);
      // 4. digits
      int dlo = pr.cut >= 2 ? pr.cut - 2 : 0;
      if (dlo > ctx.Dm - 1) dlo = ctx.Dm - 1;
      if (ctP != P || ctdlo != dlo) { crt_make_tab(P, dlo, ct); ctP = P; }
      if (ctzP != Pc || ctdlo != dlo) { crt_make_tab(Pc, dlo, ctz); ctzP = Pc; }
      ctdlo = dlo;
      int ndout = ctx.Dm - pr.cut;
      if (ndout < 1) ndout = 1;
      if (scratch.n < crt_scratch(ctz)) scratch.alloc(crt_scratch(ctz));
      dgb.assign((size_t)n * nbpad * ndout, 0);
      ylo.assign((size_t)nbpad * ct.ndig, 0.0);   // [strip][digit][MR]
      yhi.assign((size_t)nbpad * ct.ndig, 0.0);
      bool okall = true;
      for (int l = 0; l < n; ++l) {
        const double wlo = (double)(pr.v[l] & 0x3FFF), whi = (double)(pr.v[l] >> 14);
        for (long i0 = 0; i0 < nb; i0 += MR) {
          const int cnt = (int)std::min<long>(MR, nb - i0);
          if (!crt_strip(ct, C.p + (size_t)l * nbpad + i0, (long)csize, cnt, pr.cut, ndout, dgb.data() + ((size_t)l * nbpad + i0) * ndout, ndout, scratch.p,
                         ylo.data() + (size_t)i0 * ct.ndig, yhi.data() + (size_t)i0 * ct.ndig, wlo, whi))
            okall = false;
        }
      }
      // 5. check: z_i = sum_k A_ik w_k (reconstructed with Pc primes) against sum_l Q_il v_l
      zd.assign((size_t)nbpad * ctz.ndig, 0);
      for (long i0 = 0; i0 < nb; i0 += MR) {
        const int cnt = (int)std::min<long>(MR, nb - i0);
        if (!crt_strip(ctz, zres.p + i0, nbpad, cnt, dlo, ctz.ndig, zd.data() + (size_t)i0 * ctz.ndig, ctz.ndig, scratch.p)) okall = false;
      }
      blk.bad.assign(nb, okall ? 0 : 1);
      for (long r = 0; r < nb; ++r) {
        int64_t carry = 0;
        bool bad = false;
        const size_t ybase = (size_t)(r / MR) * MR * ct.ndig + r % MR;   // [strip][digit][MR]
        for (int q = 0; q < ctz.ndig; ++q) {
          int64_t y = 0;
          if (q < ct.ndig) y = (int64_t)ylo[ybase + (size_t)q * MR] + (int64_t)yhi[ybase + (size_t)q * MR] * 16384;   // (not "<< 14": yhi may be negative)
          const int64_t d = (int64_t)zd[(size_t)r * ctz.ndig + q] - y + carry;
          carry = (d + (1 << 23)) >> 24;
          if (q >= 3 && d - carry * (1 << 24) != 0) bad = true;
        }
        if (carry != 0) bad = true;
        if (bad) blk.bad[r] = 1;
      }
      double t3 = thread_cpu();
      // 6. sink
      blk.nbpad = nbpad;
      blk.ndout = ndout;
      if (pr.mode == 1) {
        DM& Yt = *pr.Yt;
        for (long r = 0; r < nb; ++r) {
          if (blk.bad[r]) continue;
          const long yc = pr.ycol[blk.rows[r]];
          for (int l = 0; l < n; ++l) {
            const dig* src = dgb.data() + ((size_t)l * nbpad + r) * ndout;
            dig* dst = Yt.e(l, yc);
            for (int q = 0; q < Yt.nd; ++q) dst[q] = q < ndout ? src[q] : 0;
            for (int q = Yt.nd; q < ndout; ++q)
              if (src[q] != 0) blk.bad[r] = 1;   // larger than the assumed bound
          }
        }
      } else {
        // the rows as doubles, packed for the rank update Gl += Q_blk^T Q_blk
        const long nstrM = npadM / MR, nstrN = npadN / NR;
        memset(apd.p, 0, (size_t)npadM * nb * sizeof(double));
        memset(bpd.p, 0, (size_t)npadN * nb * sizeof(double));
        for (long r = 0; r < nb; ++r) {
          if (blk.bad[r]) continue;
          const long e2 = 24L * pr.cut - pr.Erow[blk.rows[r]] + pr.e2base;
          for (int l = 0; l < n; ++l) {
            const dig* x = dgb.data() + ((size_t)l * nbpad + r) * ndout;
            int q = ndout - 1;
            while (q >= 0 && x[q] == 0) --q;
            double val = 0.0;
            if (q >= 0) {
              val = (double)x[q];
              if (q >= 1) val += (double)x[q - 1] * (1.0 / 16777216.0);
              if (q >= 2) val += (double)x[q - 2] * (1.0 / 16777216.0 / 16777216.0);
              // entries below 2^-150 cannot matter at 2^-41, and their products would be
              // denormal (slow on x86)
              const long ex = 24L * q + e2;
              val = ex < -150 ? 0.0 : std::ldexp(val, (int)ex);
            }
            apd.p[((size_t)(l / MR) * nb + r) * MR + l % MR] = val;
            bpd.p[((size_t)(l / NR) * nb + r) * NR + l % NR] = val;
          }
        }
        const long IB = 16;
        for (long isb = 0; isb < nstrM; isb += IB)
          for (long js = (isb * MR) / NR; js < nstrN; ++js) {
            const double* b = bpd.p + (size_t)js * nb * NR;
            const long ismax = std::min<long>(std::min(isb + IB, nstrM), (js * NR + NR - 1) / MR + 1);
            for (long is = isb; is < ismax; ++is) mk_add(apd.p + (size_t)is * nb * MR, b, (int)nb, Gl + (size_t)js * NR * npadM + is * MR, npadM);
          }
        blk.dg.swap(dgb);
      }
      for (long r = 0; r < nb; ++r)
        if (blk.bad[r]) ++lbad;
      double t4 = thread_cpu();
      ltc += t1 - t0; ltk += t2 - t1; ltr += t3 - t2; lts += t4 - t3;
    }
#pragma omp critical(ortho_blocks)
    {
      nbad_total += lbad;
      tc += ltc; tk += ltk; tr += ltr; ts += lts; fl += lfl;
    }
  }
  if (pr.mode == 0 && pr.Gd) {
    double* dst = pr.Gd->p;
#pragma omp parallel for schedule(static)
    for (long q0 = 0; q0 < (long)gsize; q0 += 4096) {
      const long q1 = std::min<long>((long)gsize, q0 + 4096);
      for (int t = 0; t < nthr; ++t) {
        if (!gused[t]) continue;
        const double* src = Gall.p + gsize * t;
        for (long q = q0; q < q1; ++q) dst[q] += src[q];
      }
    }
  }
  pr.t_conv += tc; pr.t_kern += tk; pr.t_crt += tr; pr.t_sink += ts; pr.flops += fl;
  return nbad_total;
}
// Rows grouped by (P, Pchk) into blocks of at most MB rows; `order` lists the rows class by class.
static void make_blocks(const std::vector<long>& rows, const std::vector<int>& P, const std::vector<int>& Pchk, int MB, std::vector<Blk>& blks) {
  std::vector<long> ord(rows.size());
  for (size_t q = 0; q < ord.size(); ++q) ord[q] = (long)q;
  std::sort(ord.begin(), ord.end(), [&](long a, long b) {
    if (P[a] != P[b]) return P[a] > P[b];
    if (Pchk[a] != Pchk[b]) return Pchk[a] > Pchk[b];
    return rows[a] < rows[b];
  });
  for (size_t q = 0; q < ord.size();) {
    size_t e = q;
    while (e < ord.size() && e - q < (size_t)MB && P[ord[e]] == P[ord[q]] && Pchk[ord[e]] == Pchk[ord[q]]) ++e;
    Blk b;
    b.P = P[ord[q]];
    b.Pchk = Pchk[ord[q]];
    for (size_t t = q; t < e; ++t) b.rows.push_back(rows[ord[t]]);
    blks.push_back(std::move(b));
    q = e;
  }
}

// [T | w]: w = T v with the integer multipliers v (exact).  Returns ceil(log2(sum_k |w_k|)).
static long append_check_column(const DM& T, const std::vector<int64_t>& v, DM& Tw) {
  const long n = T.r;
  const int nd = T.nd + 4;
  Tw.init(n, n + 1, nd, T.lo);
  for (long l = 0; l < n; ++l)
    for (long k = 0; k <= l; ++k) memcpy(Tw.e(k, l), T.e(k, l), sizeof(dig) * T.nd);
#pragma omp parallel for schedule(static)
  for (long k = 0; k < n; ++k) {
    std::vector<int64_t> acc(nd, 0);
    for (long l = k; l < n; ++l) {
      const dig* x = T.e(k, l);
      for (int q = 0; q < T.nd; ++q) acc[q] += (int64_t)x[q] * v[l];
    }
    int64_t carry = 0;
    dig* w = Tw.e(k, n);
    for (int q = 0; q < nd; ++q) {
      const int64_t t = acc[q] + carry;
      carry = (t + (1 << 23)) >> 24;
      w[q] = (dig)(t - carry * (1 << 24));
    }
    if (carry != 0) { fprintf(stderr, "ortho_modular: internal error (check column overflow)\n"); abort(); }
  }
  DM wcol;
  dm_block(Tw, 0, n, n, n + 1, wcol);
  const double l1 = dm_col1_log2(wcol);
  return l1 < -1e200 ? 0 : (long)std::ceil(l1 + 1e-9) + 1;
}

// ---- the pipeline ------------------------------------------------------------------------------------
// Multipliers of the row check: v_l in [1, 2^vbits), small enough for the sums over the columns
// to stay below 2^61.
static void check_multipliers(int n, uint64_t seed, std::vector<int64_t>& v, int& vbits) {
  vbits = 61 - 23 - ceil_log2((unsigned long)n);
  if (vbits > 28) vbits = 28;
  if (vbits < 2) vbits = 2;
  v.resize(n);
  uint64_t st = seed;
  for (int l = 0; l < n; ++l) v[l] = 1 + (int64_t)(splitmix(st) % ((1ull << vbits) - 1));
}
// Blocks for the rows flagged bad, with the primes that need no assumption.
static long collect_bad(const std::vector<Blk>& blks, std::vector<long>& rr) {
  long nb = 0;
  for (const Blk& b : blks)
    for (size_t r = 0; r < b.rows.size(); ++r)
      if (b.bad[r]) { rr.push_back(b.rows[r]); ++nb; }
  return nb;
}

struct Stats {
  int f1 = 0;
  double t1bits = 0, t2bits = 0, t_sketch = 0;
  Tick t_stage1{0, 0}, t_stage2{0, 0};
};
// Stages 1 and 2: the triangular matrix T (72 bits after the point, columns of A scaled by
// 2^cs) such that A T has orthonormal columns to about 2^-45.
// Returns 0: found;  1: not with this sketch (a larger one is tried once);  2: dependent
// columns, or beyond the limits of the routine.
static int find_T(const Mp* A, long m, int n, const Scan& sc, long srows, uint64_t seed, DM& T, Stats& stt) {
  const double lg2n = std::log2((double)std::max(n, 2));
  const int lgn = ceil_log2((unsigned long)n);
  const Tick Ta = tick();

  // ---- 1. sketch and its inverse Cholesky factor ----
  // Precisions tried for the factorisation (digits of 24 bits after the point): T1 with entries
  // up to 2^u needs about 2u + 2 log2(n) + 18 bits.  The sketch and its Gram matrix are formed
  // for a whole tier at once.  An attempt that runs out of precision stops at the first block
  // where T1 outgrows its digits: early when the first columns already carry the full depth.
  DM T1;
  {
    const int ladder[] = {12, 16, 20, 24, 28, 32, 37, 42, 46, 50};   // beyond 46 digits or so the products need more than NPMAX primes
    const int tiers[] = {24, 32, 42, 50};
    const int nl = (int)(sizeof(ladder) / sizeof(ladder[0]));
    DM G;
    int fG = 0;
    bool done = false;
    for (int li = 0; li < nl && !done; ++li) {
      const int f = ladder[li];
      if (f > fG) {
        int ft = tiers[sizeof(tiers) / sizeof(tiers[0]) - 1];
        for (int t : tiers)
          if (t >= f) { ft = t; break; }
        const Tick ts = tick();
        DM Bt;
        make_sketch(A, m, n, sc, ft, srows, g_opt.zeta, seed, Bt);
        dm_trim(Bt);
        const Tick tg = tick();
        if (!dm_gram(Bt, ft, G)) break;
        fG = ft;
        stt.t_sketch += (tg - ts).w;
        const Tick te = tick();
        ORTHO_VLOG("  sketch (%ld rows) at %d digits: %.3f s (cpu %.3f); its Gram matrix: %.3f s (cpu %.3f)\n", srows, ft, (tg - ts).w, (tg - ts).c, (te - tg).w, (te - tg).c);
      }
      const long tcap = (long)std::floor((24.0 * f - 2 * lg2n - 6 - 12) / 2);
      FacInfo info;
      const Tick tf = tick();
      DM Tt;
      prof().clear();
      const bool ok = factor(G, f, tcap, Tt, info);
      double tb = 0;
      bool cert = false;
      if (ok) {
        tb = dm_col1_log2(Tt) - 24.0 * f;
        cert = 2 * tb + 2 * lg2n + 6 + 12 <= 24.0 * f;
      }
      const Tick tfe = tick();
      ORTHO_VLOG("  factor at %d digits (cap 2^%ld): %s%s, %.3f s (cpu %.3f)", f, tcap, ok ? "completed" : "stopped", ok ? (cert ? ", accepted" : ", not accurate enough") : "",
           (tfe - tf).w, (tfe - tf).c);
      if (ok) ORTHO_VLOG(", |T1|_1 = 2^%.1f", tb);
      else ORTHO_VLOG(" at column %ld%s", info.failcol, info.toobig ? " (too many primes)" : "");
      ORTHO_VLOG("   [base %.3f  pack %.3f  mul %.3f + crt %.3f  gram %.3f + crt %.3f]\n", prof().base, prof().tpack, prof().mul_kern, prof().mul_crt, prof().gram_kern,
           prof().gram_crt);
      if (ok && cert) { T1 = std::move(Tt); stt.f1 = f; stt.t1bits = tb; done = true; }
    }
    if (!done) {
      why("the columns (or their sketch) are dependent to within about 2^-490: beyond the range of this routine");
      return srows >= 2L * n ? 2 : 1;   // a sketch with 2n rows does not lose rank by accident
    }
  }
  pool_clear();
  const Tick Tb = tick();
  stt.t_stage1 = Tb - Ta;

  // ---- 2. refinement: Y = A T1 to 24 fY bits (absolute), G2 = Y^T Y, T2, T = T1 T2 ----
  {
    const int fY = g_opt.fY;
    DM T1r;                         // one digit after the point is enough for a preconditioner
    dm_block(T1, 0, n, 0, n, T1r, -1 - T1.lo);
    T1.d.release();
    dm_trim(T1r);
    const long LT1 = (long)std::ceil(dm_col1_log2(T1r) + 1e-9) + 1;   // sum_k |T1r_kl| < 2^LT1 (integers)
    // integer rows trunc(A 2^(24 e1)): the truncation costs 2^LT1 units of the product, which
    // has 24 (e1 + 1) bits after the point
    const int e1 = (int)((LT1 - 23 + 24L * fY + 23) / 24);
    const int cutY = e1 + 1 - fY;
    const int B1 = g_opt.B1;        // |A T1| < 2^B1 assumed (checked: the sketch decides)
    std::vector<int64_t> v;
    int vbits;
    check_multipliers(n, 0xC0FFEE123ull, v, vbits);
    DM Tw;
    const long LW = append_check_column(T1r, v, Tw);
    std::vector<long> rows, Erow(m, 24L * e1), ycol(m, -1), BAi(m, 0);
    std::vector<int> Pr, Pc;
    int Pmax = 0;
    long ny = 0;
    for (long i = 0; i < m; ++i) {
      if (sc.rs[i] == LONG_MIN) continue;
      const long BA = sc.rs[i] + 24L * e1;       // bits of the integer row
      if (BA <= 0) continue;
      const long nocancel = BA + LT1;            // |product| < 2^nocancel whatever happens
      if (nocancel < 24L * cutY - 1) continue;   // below the last digit kept
      const long assumed = 24L * (e1 + 1) + B1;
      BAi[i] = BA;
      int P, Pck;
      if (nocancel <= assumed) {
        P = primes_for_bits(nocancel);
        Pck = primes_for_bits(std::min(nocancel + vbits + lgn + 1, BA + LW));
      } else {
        P = primes_for_bits(assumed);
        Pck = primes_for_bits(std::min(assumed + vbits + lgn + 1, BA + LW));
        if (P > 0 && Pck > 0 && Pck < P + 2) Pck = P + 2;
      }
      if (P < 0 || Pck < 0 || Pck > NPMAX) { why("too many primes in the refinement"); return 2; }
      rows.push_back(i);
      Pr.push_back(P);
      Pc.push_back(std::max(Pck, P));
      Pmax = std::max(Pmax, Pc.back());
      ycol[i] = ny++;
    }
    const int ndA = e1 + 1;
    if (ndA > 48) { why("internal limit (digits of A in the refinement)"); return 2; }
    TPack tp;
    tpack_build(Tw, Pmax, true, nullptr, tp);
    DM Yt;
    Yt.init(n, ny, fY + 1, -fY);
    std::vector<Blk> blks;
    make_blocks(rows, Pr, Pc, g_opt.MB, blks);
    Prod pr;
    pr.A = A; pr.m = m; pr.n = n; pr.cs = sc.cs.data(); pr.Erow = Erow.data(); pr.ndA = ndA; pr.tp = &tp; pr.cut = cutY; pr.v = v.data();
    pr.mode = 1; pr.Yt = &Yt; pr.ycol = ycol.data();
    const Tick ta = tick();
    long nbad = run_blocks(pr, blks);
    const Tick tb = tick();
    ORTHO_VLOG("  A T1: %ld rows, %d digits of A, primes up to %d (+check %d), %.3f s (cpu %.2f: conv %.2f kern %.2f crt %.2f sink %.2f; %.1f G mul-add/s per thread)\n", ny, ndA,
         blks.empty() ? 0 : blks[0].P, Pmax, (tb - ta).w, (tb - ta).c, pr.t_conv, pr.t_kern, pr.t_crt, pr.t_sink, pr.t_kern > 0 ? pr.flops / pr.t_kern * 1e-9 : 0.0);
    if (nbad > 0) {
      // rows larger than assumed: again with the modulus that needs no assumption
      std::vector<long> rr;
      std::vector<int> p1, p2;
      collect_bad(blks, rr);
      int Pm2 = 0;
      for (long i : rr) {
        const int P = primes_for_bits(BAi[i] + LT1), Pck = primes_for_bits(BAi[i] + LW);
        if (P < 0 || Pck < 0) { why("too many primes in the refinement"); return 2; }
        p1.push_back(P);
        p2.push_back(std::max(P, Pck));
        Pm2 = std::max(Pm2, p2.back());
      }
      ORTHO_VLOG("  %ld rows of A T1 larger than assumed: recomputed with up to %d primes\n", nbad, Pm2);
      TPack tp2;
      tpack_build(Tw, Pm2, true, nullptr, tp2);
      std::vector<Blk> redo;
      make_blocks(rr, p1, p2, g_opt.MB, redo);
      Prod pr2 = pr;
      pr2.tp = &tp2;
      nbad = run_blocks(pr2, redo);
      if (nbad > 0) { why("%ld rows of A T1 are too large or fail the product check (poor sketch)", nbad); return 1; }
    }
    DM G2;
    if (!dm_gram(Yt, 0, G2)) { why("too many primes in the refinement (Gram matrix of A T1)"); return 2; }
    const Tick tc = tick();
    // G2 against the Gram matrix of A T1: |dG| <= 2 sqrt(rows) |y|_col dY + rows dY^2, dY = 2^(-24 fY)
    const double ymax2 = dm_maxbits(G2) + 24.0 * G2.lo;   // log2 of an upper bound of the largest entry of G2
    const double errG2 = 1.0 + 0.5 * std::log2((double)std::max<long>(ny, 1)) + 0.5 * std::max(ymax2, 0.0) - 24.0 * fY + 1.0;
    const int f2 = 2 * fY - 1 > 4 ? 2 * fY - 1 : 4;
    FacInfo info;
    DM T2;
    prof().clear();
    if (!factor(G2, f2, 64, T2, info)) { why("refinement factorisation failed (poor sketch)"); return 1; }
    stt.t2bits = dm_col1_log2(T2) - 24.0 * f2;
    const double errF = 6 + 2 * lg2n - 24.0 * f2;
    const double cert = 2 * stt.t2bits + std::max(errG2, errF) + 1;
    const Tick td = tick();
    ORTHO_VLOG("  Gram of A T1 %.3f s (cpu %.3f); its factor %.3f s (cpu %.3f); |T2|_1 = 2^%.1f, largest entry of G2 2^%.1f; orthonormality bound 2^%.1f\n", (tc - tb).w, (tc - tb).c,
         (td - tc).w, (td - tc).c, stt.t2bits, ymax2, cert);
    if (cert > -44) { why("refinement not accurate enough (bound 2^%.1f; poor sketch)", cert); return 1; }
    // T = T1r T2 rounded to 72 bits after the point (T1r: exactly the matrix used for Y)
    // [keep-beyond] (Or to 24 fT bits, where the caller asked for more than the 72 with Call::t_digits: the product has
    // 1 + f2 digits after the point, and fT is never above that.  Without such a call g_opt.fT is 3, and the two
    // statements of the else branch are the two that always stood here.)
    if (g_opt.fT > 3) {
      const int fT = std::min(g_opt.fT, 1 + f2);
      if (!dm_mul(T1r, T2, true, 1 + f2 - fT, T, true)) { why("too many primes in the refinement (T = T1 T2)"); return 2; }
      dm_set_frac(T, fT);
    } else {
    // [keep-beyond]
    if (!dm_mul(T1r, T2, true, 1 + f2 - 3, T, true)) { why("too many primes in the refinement (T = T1 T2)"); return 2; }
    dm_set_frac(T, 3);
    }   // [keep-beyond]
#pragma omp parallel for schedule(dynamic, 16)
    for (long l = 0; l < n; ++l)   // exact zeros below the diagonal
      for (long k = l + 1; k < n; ++k) memset(T.e(k, l), 0, sizeof(dig) * T.nd);
    const Tick te = tick();
    ORTHO_VLOG("  T = T1 T2: %.3f s (cpu %.3f)\n", (te - td).w, (te - td).c);
  }
  pool_clear();
  stt.t_stage2 = tick() - Tb;
  return 0;
}

// [keep-beyond]
// The zeros that the triangular matrix must have, counted (Call::zeros).  Which entries of A are exactly zero is all
// that is read of A.  Gram-Schmidt on the columns of A, in exact arithmetic, takes column k out of a later column j
// only if the two have a row in common at that moment, and column j then gains the rows of column k.  Followed on the
// patterns alone (one bit per row and column) this gives, for every column k, the first later column that it reaches,
// parent[k]; and the entry (k, l) of the inverse triangular factor T, k < l, can differ from zero only if l is
// reached from k along parent, parent of parent, and so on.  Every other entry of the exact T is zero whatever the
// numbers of A are: such an entry "must be zero".  The T of this routine is the exact one to the bits that it keeps
// only, and has there what its rounding leaves, +-2^-72 of the column (or zero, where the rounding took it): every such
// entry puts a number of that size where the rows Q = A T, formed in exact arithmetic, have an exact zero.
// The function reads the zeros of A and the digits of T, and writes its own arrays and its results: neither A nor T is
// changed.  Returns the number of entries of T above the diagonal that must be zero; *lost: how many of them are not
// zero in T.  Without memory for its arrays (n m / 8 + n^2 bytes), or with `fail` (a test of that case), it returns
// -1 and *lost is -1: the caller then knows nothing of these zeros, and takes that for a count that is not zero.
static long structural_zeros(const Mp* A, const long m, const int n, const DM& T, const bool fail, long* lost, double* seconds) {
  const double t0 = omp_get_wtime();
  const long W = (m + 63) / 64;
  std::vector<uint64_t> sup;            // per column, one bit per row: the rows that the column has
  std::vector<int> parent;              // per column, the first later column that it reaches (-1: none)
  std::vector<unsigned char> allowed;   // allowed[k * n + l], k < l: l is reached from k
  try {
    if (fail) throw std::bad_alloc();
    sup.assign((size_t)n * W, 0);
    parent.assign(n, -1);
    allowed.assign((size_t)n * n, 0);
  } catch (const std::bad_alloc&) {
    *lost = -1;
    *seconds = omp_get_wtime() - t0;
    return -1;
  }
#pragma omp parallel for schedule(static)
  for (int k = 0; k < n; ++k) {
    const Mp* col = A + (size_t)k * m;
    uint64_t* s = &sup[(size_t)k * W];
    for (long i = 0; i < m; ++i)
      if (!mpfr_zero_p(col[i].v)) s[i >> 6] |= (uint64_t)1 << (i & 63);
  }
  for (int k = 0; k < n; ++k) {
    const uint64_t* sk = &sup[(size_t)k * W];
    int first = n;
#pragma omp parallel for schedule(static) reduction(min : first)
    for (int j = k + 1; j < n; ++j) {
      uint64_t* sj = &sup[(size_t)j * W];
      bool meet = false;
      for (long w = 0; w < W; ++w)
        if (sk[w] & sj[w]) { meet = true; break; }
      if (!meet) continue;
      for (long w = 0; w < W; ++w) sj[w] |= sk[w];
      if (j < first) first = j;
    }
    parent[k] = first < n ? first : -1;
  }
  for (int k = 0; k < n; ++k)
    for (int l = parent[k]; l >= 0; l = parent[l]) allowed[(size_t)k * n + l] = 1;
  long must = 0, there = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : must, there)
  for (long l = 0; l < n; ++l)
    for (long k = 0; k < l; ++k) {
      if (allowed[(size_t)k * n + l]) continue;
      ++must;
      const dig* x = T.e(k, l);
      for (int q = 0; q < T.nd; ++q)
        if (x[q] != 0) { ++there; break; }
    }
  *lost = there;
  *seconds = omp_get_wtime() - t0;
  return must;
}
// [keep-beyond]

// Returns false (leaving A and T untouched) if something could not be certified.
static bool attempt(std::vector<Mp>& Av, long m, int n, std::vector<Mp>& Tv, const Call& call, Result& res) {
  const Mp* A = Av.data();
  const Tick T0 = tick();
  primes();
  const int lgn = ceil_log2((unsigned long)n);

  // ---- 0. scan ----
  Scan sc;
  scan(A, m, n, sc);
  if (!sc.finite) { why("non-finite entries in the input"); return false; }
  if (!sc.nonzero_cols) { why("a column of zeros (rank deficient)"); return false; }
  const Tick T1s = tick();

  // ---- 1, 2. T ----
  DM T;
  Stats stt;
  {
    int status = find_T(A, m, n, sc, g_opt.srows > 0 ? g_opt.srows : 2L * n + 64, 0x5C0E5EEDull, T, stt);
    if (status == 1) {
      ORTHO_VLOG("  trying a larger sketch\n");
      pool_clear();
      status = find_T(A, m, n, sc, 4L * n + 256, 0xA11CE5EEDull, T, stt);
    }
    if (status != 0) return false;
  }
  // [keep-beyond] (the count, where the caller asks for it: T is found and nothing is computed from it yet.  It reads
  // A and T and writes three members of the result.)
  if (call.zeros) res.zeros_must = structural_zeros(A, m, n, T, call.zeros_fail, &res.zeros_lost, &res.zeros_seconds);
  // The cancellation depth max_k log2(|a_k| T_kk), from the three leading digits of the diagonal:
  // T_kk = (digits of T) 2^(24 T.lo + cs[k]).  (A diagonal entry that is not positive is left to
  // the checks of stage 4.)  Beyond the caller's limit there is no point in forming the product.
  res.depth = -1e300;
  for (long k = 0; k < n; ++k) {
    const dig* x = T.e(k, k);
    int q = T.nd - 1;
    while (q >= 0 && x[q] == 0) --q;
    if (q < 0 || x[q] < 0) continue;
    double tkk = (double)x[q];
    if (q >= 1) tkk += (double)x[q - 1] * (1.0 / 16777216.0);
    if (q >= 2) tkk += (double)x[q - 2] * (1.0 / 16777216.0 / 16777216.0);
    const double d = sc.nl2[k] + (double)sc.cs[k] + std::log2(tkk) + 24.0 * (double)(q + T.lo);
    if (d > res.depth) res.depth = d;
  }
  ORTHO_VLOG("  cancellation depth, max_k |a_k| T_kk: 2^%.1f\n", res.depth);
  if (!(res.depth <= call.max_depth)) {
    why("the cancellation depth 2^%.0f is beyond what the precision of the data resolves (2^%.0f)", res.depth, call.max_depth);
    return false;
  }
  const Tick T3s = tick();

  // ---- 3. Q = A T ----
  // Integers: T 2^72 (digits of T), rows trunc(A_i 2^(cs + E_i)) with BA bits, product
  // Q_i 2^(E_i + 72).  The truncation of A costs sum_k |T_kl| < 2^LT units, the digits dropped
  // below 2^(24 cut) at most 2^(LT+1); the row has norm at least 2^(rs_i - 1), that is
  // 2^(BA + 71) units: BA = LT + 192 leaves 2^-261.
  // [keep-beyond] (With fT digits of T after the point in the place of 3 (Call::t_digits) the integers are T 2^(24 fT),
  // the product is Q_i 2^(E_i + 24 fT) and the row has a norm of 2^(BA + 24 fT - 1) units at least: the same bound with
  // 24 (fT - 3) bits to spare.  No statement below names the 72: each reads T.lo.)
  const long LT = (long)std::ceil(dm_col1_log2(T) + 1e-9) + 1;
  const int fT = -T.lo;
  const long BA = LT + GUARD_BITS;
  const int ndA = (int)((BA + 23) / 24);
  const int cut = (int)((LT + 2) / 24);
  if (ndA > 48) { why("internal limit (digits of A)"); return false; }
  std::vector<int64_t> v;
  int vbits;
  check_multipliers(n, 0xFEEDFACE77ull, v, vbits);
  DM Tw;
  const long LW = append_check_column(T, v, Tw);
  const long nocancel = BA + LT;                         // |product| < 2^nocancel whatever happens
  const int Prig = primes_for_bits(nocancel), Prigc = primes_for_bits(BA + LW);
  if (Prig < 0 || Prigc < 0) { why("too many primes in the product"); return false; }
  // Rows by the bound used for their product:
  //   sure:       min(|q_i| <= 1 (orthonormal columns), no cancellation at all)
  //   optimistic: |q_i| <= 2^(rs_i + R0), i.e. the row cancels like the large ones do.  Checked
  //               with a modulus that needs no assumption; rows that fail are redone.
  std::vector<long> rows_a, rows_o, Erow(m, 0);
  std::vector<int> Pa, Pca, Po, Pco;
  std::vector<unsigned char> isopt(m, 0);
  for (long i = 0; i < m; ++i) {
    if (sc.rs[i] == LONG_MIN) continue;
    Erow[i] = BA - sc.rs[i];
    const long sure = std::min(BA - sc.rs[i] + 24L * fT + 1, nocancel);
    const long optim = BA + 24L * fT + 1 + g_opt.R0;
    if (optim < sure) {
      isopt[i] = 1;
      rows_o.push_back(i);
      Po.push_back(primes_for_bits(optim));
      Pco.push_back(std::max(Po.back() + 2, Prigc));
    } else {
      rows_a.push_back(i);
      Pa.push_back(primes_for_bits(sure));
      int pc = primes_for_bits(std::min(sure + vbits + lgn + 1, BA + LW));
      if (sure < nocancel && pc < Pa.back() + 2) pc = Pa.back() + 2;
      Pca.push_back(std::max(pc, Pa.back()));
    }
  }
  for (int p : Pa) if (p < 0) { why("too many primes in the product"); return false; }
  for (int p : Po) if (p < 0) { why("too many primes in the product"); return false; }
  for (int p : Pca) if (p < 0 || p > NPMAX) { why("too many primes in the product"); return false; }
  for (int p : Pco) if (p < 0 || p > NPMAX) { why("too many primes in the product"); return false; }
  // a sample of the optimistic rows goes first: if many of them fail, the others are computed
  // without the assumption straight away
  std::vector<long> rows_b;
  std::vector<int> Pb, Pcb;
  {
    const long no = (long)rows_o.size();
    const long npilot = std::min<long>(no, 2L * g_opt.MB);
    const long step = npilot > 0 ? std::max<long>(1, no / npilot) : 1;
    for (long q = 0; q < no; ++q) {
      if (q % step == 0 && q / step < npilot) { rows_a.push_back(rows_o[q]); Pa.push_back(Po[q]); Pca.push_back(Pco[q]); }
      else { rows_b.push_back(rows_o[q]); Pb.push_back(Po[q]); Pcb.push_back(Pco[q]); }
    }
  }
  const long npadM = roundup(n, MR), npadN = roundup(n, NR);
  Aligned Gd((size_t)npadM * npadN);
  Gd.zero();
  TPack tp;
  int tpP = 0;
  auto need_primes = [&](int P) {
    if (P > tpP) { tpack_build(Tw, P, true, nullptr, tp); tpP = P; }
  };
  Prod pr;
  pr.A = A; pr.m = m; pr.n = n; pr.cs = sc.cs.data(); pr.Erow = Erow.data(); pr.ndA = ndA; pr.tp = &tp; pr.cut = cut; pr.v = v.data();
  pr.mode = 0; pr.e2base = 24L * T.lo; pr.Gd = &Gd;
  std::vector<Blk> blks_a, blks_b, blks_r;
  const Tick ta = tick();
  {
    int Pm = 0;
    for (int p : Pca) Pm = std::max(Pm, p);
    need_primes(Pm);
  }
  make_blocks(rows_a, Pa, Pca, g_opt.MB, blks_a);
  long nbad = run_blocks(pr, blks_a);
  bool distrust = false;
  if (!rows_b.empty()) {
    // failures among the sample
    long ns = 0, nf = 0;
    for (const Blk& b : blks_a)
      for (size_t r = 0; r < b.rows.size(); ++r)
        if (isopt[b.rows[r]]) { ++ns; if (b.bad[r]) ++nf; }
    distrust = nf * 10 > ns;
    if (distrust) {
      for (size_t q = 0; q < rows_b.size(); ++q) { Pb[q] = Prig; Pcb[q] = std::max(Prig, Prigc); }
      ORTHO_VLOG("  %ld of %ld sampled small rows do not cancel as assumed: the other %zu are computed without the assumption\n", nf, ns, rows_b.size());
    }
    int Pm = 0;
    for (int p : Pcb) Pm = std::max(Pm, p);
    need_primes(Pm);
    make_blocks(rows_b, Pb, Pcb, g_opt.MB, blks_b);
    nbad += run_blocks(pr, blks_b);
  }
  const Tick tb = tick();
  ORTHO_VLOG("  A T: %zu + %zu rows, %d digits of A, primes %d..%d, %.3f s (cpu %.2f: conv %.2f kern %.2f crt %.2f sink %.2f; %.1f G mul-add/s per thread)\n", rows_a.size(),
       rows_b.size(), ndA, blks_a.empty() ? 0 : blks_a.back().P, blks_a.empty() ? 0 : blks_a[0].P, (tb - ta).w, (tb - ta).c, pr.t_conv, pr.t_kern, pr.t_crt, pr.t_sink,
       pr.t_kern > 0 ? pr.flops / pr.t_kern * 1e-9 : 0.0);
  if (nbad > 0) {
    std::vector<long> rr;
    collect_bad(blks_a, rr);
    collect_bad(blks_b, rr);
    std::vector<int> p1(rr.size(), Prig), p2(rr.size(), std::max(Prig, Prigc));
    ORTHO_VLOG("  %ld rows exceed the assumed cancellation: recomputed with %d primes\n", nbad, Prig);
    need_primes(std::max(Prig, Prigc));
    make_blocks(rr, p1, p2, g_opt.MB, blks_r);
    const long nbad2 = run_blocks(pr, blks_r);
    if (nbad2 > 0) { why("%ld rows fail the product check", nbad2); return false; }
  }
  const Tick T4s = tick();

  // ---- 4. checks ----
  // orthonormality of Q in double precision (the rounding of the check itself is about 2^-45)
  double worst = 0.0;
  for (long b = 0; b < n; ++b)
    for (long a = 0; a <= b; ++a) {
      const double g = Gd.p[(size_t)b * npadM + a] - (a == b ? 1.0 : 0.0);
      if (!(std::fabs(g) <= worst)) worst = std::fabs(g);
    }
  ORTHO_VLOG("  |Q^T Q - 1| = 2^%.1f (double precision)\n", worst > 0 ? std::log2(worst) : -999.0);
  if (!(worst <= std::ldexp(1.0, -41))) { why("orthonormality check failed (2^%.1f)", std::log2(worst)); return false; }
  for (long k = 0; k < n; ++k) {   // diagonal of T
    const dig* x = T.e(k, k);
    int q = T.nd - 1;
    while (q >= 0 && x[q] == 0) --q;
    if (q < 0 || x[q] < 0) { why("non-positive diagonal of T"); return false; }
  }
  if (g_opt.fail_late) { why("ORTHO_FAIL_LATE is set (a test: the result was complete and had passed its checks)"); return false; }

  // ---- 5. outputs (nothing was written to A or T before this point) ----
  const long tbits = dm_maxbits(T) + 8;
#pragma omp parallel for schedule(dynamic, 8)
  for (long k = 0; k < n; ++k)
    for (long l = k; l < n; ++l) {
      mpfr_ptr x = Tv[(size_t)k * n + l].v;
      if (mpfr_get_prec(x) < tbits) mpfr_set_prec(x, roundup(tbits, 64));
      digits_to_mpfr(x, T.e(k, l), T.nd, 24L * T.lo + sc.cs[k]);
    }
  for (int pass = 0; pass < 3; ++pass) {
    const std::vector<Blk>& bl = pass == 0 ? blks_a : (pass == 1 ? blks_b : blks_r);
#pragma omp parallel for schedule(dynamic, 1)
    for (long bi = 0; bi < (long)bl.size(); ++bi) {
      const Blk& b = bl[bi];
      const long need = 24L * b.ndout + 8;
      for (int l = 0; l < n; ++l) {
        Mp* col = Av.data() + (size_t)l * m;
        for (size_t r = 0; r < b.rows.size(); ++r) {
          if (b.bad[r]) continue;
          mpfr_ptr x = col[b.rows[r]].v;
          if (mpfr_get_prec(x) < need) mpfr_set_prec(x, roundup(need, 64));
          digits_to_mpfr(x, b.dg.data() + ((size_t)l * b.nbpad + r) * b.ndout, b.ndout, 24L * cut - Erow[b.rows[r]] + 24L * T.lo);
        }
      }
    }
  }
  const Tick T5s = tick();
  ORTHO_VLOG("ortho_modular: %ld x %d  wall (cpu) s:  scan %.2f (%.2f)  sketch+factor %.2f (%.2f)  refine %.2f (%.2f)  product %.2f (%.2f)  output %.2f (%.2f)  total %.2f (%.2f)\n", m, n,
       (T1s - T0).w, (T1s - T0).c, stt.t_stage1.w, stt.t_stage1.c, stt.t_stage2.w, stt.t_stage2.c, (T4s - T3s).w, (T4s - T3s).c, (T5s - T4s).w, (T5s - T4s).c, (T5s - T0).w,
       (T5s - T0).c);
  ORTHO_VLOG("               f1 %d digits, |T1|_1 2^%.1f, |T2|_1 2^%.1f, LT %ld, of which sketch %.2f s\n", stt.f1, stt.t1bits, stt.t2bits, LT, stt.t_sketch);
  return true;
}

// A (m x n, column-major) -> Q = A T in place, T (n x n, row-major, zeros on entry) upper
// triangular with a positive diagonal.  Returns false, with A and T untouched and res.why set, if
// the result cannot be certified.  One call at a time; any number of calls in a process.
inline bool orthonormalise(std::vector<Mp>& A, long m, int n, std::vector<Mp>& T, const Call& call, Result& res) {
  const double t0 = omp_get_wtime();
  res = Result();
  // every call starts from the defaults, with nothing left over from an earlier one
  g_opt = Opt();
  g_why.clear();
  pool_clear();
  prof().clear();
  g_opt.verbose = env_int("ORTHO_VERBOSE", call.verbose ? 1 : 0);
  g_opt.MB = env_int("ORTHO_MB", g_opt.MB);
  g_opt.zeta = env_int("ORTHO_ZETA", g_opt.zeta);
  g_opt.R0 = env_int("ORTHO_R0", g_opt.R0);
  g_opt.fY = env_int("ORTHO_FY", g_opt.fY);
  g_opt.force_fallback = env_int("ORTHO_FALLBACK", 0);
  g_opt.fail_late = env_int("ORTHO_FAIL_LATE", 0);
  g_opt.B1 = env_int("ORTHO_B1", g_opt.B1);
  g_opt.srows = env_int("ORTHO_SROWS", 0);
  if (!getenv("ORTHO_MB")) {
    // at least four blocks per thread, so that the dynamic schedule balances
    const long per = m / (4L * omp_get_max_threads());
    if (per < g_opt.MB) g_opt.MB = (int)std::max<long>(per, 2 * MR);
  }
  if (g_opt.MB < MR) g_opt.MB = MR;
  g_opt.MB = (int)roundup(g_opt.MB, MR);
  if (g_opt.zeta < 1) g_opt.zeta = 1;
  // [keep-beyond] (the digits of T that the caller asks for, where it asks for more than the 3 that the routine always
  // kept: Call::t_digits.  The refinement follows them unless ORTHO_FY sets its own digits.)
  if (call.t_digits > 3) {
    g_opt.fT = call.t_digits > 6 ? 6 : call.t_digits;
    if (!getenv("ORTHO_FY")) g_opt.fY = g_opt.fT;
  }
  // [keep-beyond]
  if (g_opt.fY < 2) g_opt.fY = 2;
  if (g_opt.fY > 6) g_opt.fY = 6;
  res.rows_per_block = g_opt.MB;
  if (g_opt.fT > 3) res.t_digits = std::min(g_opt.fT, 1 + std::max(2 * g_opt.fY - 1, 4));   // [keep-beyond] (as find_T rounds T)
  bool ok = false;
  if (m <= 0 || n <= 0) why("an empty matrix");
  else if ((size_t)m * (size_t)n != A.size() || (size_t)n * (size_t)n != T.size()) why("the sizes of the arguments do not fit");
  else if (m < n) why("fewer rows than columns: the columns are dependent");
  else if (g_opt.force_fallback) why("ORTHO_FALLBACK is set (a test)");
  else ok = attempt(A, m, n, T, call, res);
  pool_clear();
  res.ok = ok;
  if (!ok) res.why = g_why.empty() ? std::string("no reason was recorded") : g_why;
  res.seconds = omp_get_wtime() - t0;
  return ok;
}

}   // namespace ortho_modular
