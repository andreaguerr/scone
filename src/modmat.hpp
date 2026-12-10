// Exact products of integer matrices through residues modulo 24-bit primes, in double precision.
//
// Everything in this file is plain C++17 with OpenMP pragmas.  The only floating-point facts
// used are: sums, products and fused multiply-adds of integers are exact while every result
// stays below 2^53 in absolute value.  That holds whether or not the compiler contracts
// a*b+c, so the code gives the same bits with clang (contraction on) and with
// g++ -ffp-contract=off.
//
// Conventions
//   digit     balanced base-2^24 digit, |d| <= 2^23, stored in int32_t
//   DM        fixed-point matrix: entry = sum_q d[q] 2^(24 (lo+q)), column-major
//   residue   balanced residue modulo a prime p < 2^24, |r| <= (p+1)/2 < 2^23, stored in a double
//   a-packed  [k][MR]: for each summation index k, MR consecutive entries of the left operand
//   b-packed  [k][NR]: for each summation index k, NR consecutive entries of the right operand
//
// The micro-kernel adds KC = 128 products of two residues (each < 2^46) before it reduces:
// 128 * 2^46 = 2^53.  The conversions (digits -> residues, residues -> digits) are the same
// micro-kernel applied to small tables: no multi-limb arithmetic anywhere in the hot paths.
//
// Contents: primes and Chinese-remainder tables; the two micro-kernels; conversions; fixed-point
// matrices (DM) with exact products dm_mul (X B, B upper triangular) and dm_gram (X^T X); the
// inverse Cholesky factor in fixed point (recursive, built on those two products).
//
// Used by src/ortho_modular.hpp, the change of variables of scone.  The message of an allocation
// that fails names the option of the solver that avoids the routine.  Global state: the pool of
// buffers (pool_clear() empties it), the profile counters (prof().clear()), and two tables that
// are filled once and never change (the primes, the Chinese-remainder contexts).  A failed
// internal check or allocation ends the process (abort) with a message that starts with
// "ortho_modular:".
#pragma once
#include <gmp.h>
#include <mpfr.h>
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

namespace modmat {

// ---- what this file takes for granted about the machine, checked when it is compiled ----
// All of it holds on x86-64 and on ARM64 under Linux and macOS, the machines the solver runs
// on.  On another target a build stops here instead of computing other bits without a word.
// (Not checked, because it cannot be at compile time: the layout of an MPFR mantissa, which is
// (precision + 63) / 64 limbs, the least significant first, with the leading bit of the number
// in the top bit of the last limb.  MPFR 3 and 4 store it so.  These assertions add no code.)
static_assert(GMP_NUMB_BITS == 64 && sizeof(mp_limb_t) == 8,
              "modmat.hpp reads and builds the mantissa of an MPFR number as limbs of 64 bits (mpfr_to_udigits, digits_to_mpfr): it needs a GMP with 64-bit limbs and no nail bits");
static_assert(sizeof(long) == 8 && sizeof(unsigned long) == 8,
              "modmat.hpp uses long as a 64-bit integer (ceil_log2 shifts 1ul by up to 62 bits; bit counts and carries are longs): it needs a target where long has 64 bits");
static_assert(sizeof(double) == 8 && 9007199254740991.0 + 1.0 == 9007199254740992.0 && 9007199254740992.0 + 1.0 == 9007199254740992.0,
              "modmat.hpp keeps integers below 2^53 in doubles and relies on their sums and products being exact: it needs IEEE-754 binary64, rounded to nearest");
static_assert((-1L >> 1) == -1L && (-(1L << 30) >> 24) == -64L,
              "modmat.hpp takes the carries of balanced digits by shifting negative numbers to the right: the shift must keep the sign (an arithmetic shift)");

// ---- tunables ---------------------------------------------------------------------------
// Register block of the micro-kernel: MR x NR accumulators (doubles).  The compiler must keep
// MR*NR/V accumulators, MR/V vectors of the left operand and NR broadcast entries of the right
// operand in registers at the same time (V doubles per vector register), so
//     MR*NR/V + MR/V + NR  <=  number of vector registers  (with a couple to spare):
//   NEON (32 registers of 2 doubles):                  8 x 5  -> 20 + 4 + 5 = 29
//   AVX-512 (32 registers; 4 or 8 doubles):            16 x 5 -> 20 + 4 + 5 = 29  (ymm), 10 + 2 + 5 (zmm)
//   AVX2 and anything else (16 registers of 4 doubles): 8 x 4 -> 8 + 2 + 4 = 14
// (8 x 6 on NEON needs 34: g++ then spills two accumulators and the kernel runs at half speed.)
#ifndef MM_MR
#if defined(__AVX512F__)
#define MM_MR 16
#else
#define MM_MR 8
#endif
#endif
#ifndef MM_NR
#if defined(__AVX512F__) || defined(__aarch64__)
#define MM_NR 5
#else
#define MM_NR 4
#endif
#endif
enum {
  MR = MM_MR,
  NR = MM_NR,
  KC = 128,      // products accumulated between two reductions; needs p < 2^24
  NPMAX = 128,   // primes available (the reconstruction adds them in two halves of 64 products below 2^46)
  QMAX = 96      // digits per entry accepted by the digit -> residue conversion (96 * 2^46 < 2^53)
};

// a*b + c in the micro-kernels.  std::fma where the target has the instruction (so that
// -ffp-contract=off still gives one operation instead of two); a*b + c elsewhere, where
// std::fma would be a library call.  The results are the same integers either way.
#if defined(__FP_FAST_FMA) || defined(__FMA__) || defined(__aarch64__) || defined(__AVX512F__)
#define MM_MADD(a, b, c) std::fma((a), (b), (c))
#else
#define MM_MADD(a, b, c) ((a) * (b) + (c))
#endif
#if defined(__GNUC__) || defined(__clang__)
#define MM_RESTRICT __restrict__
#define MM_NOINLINE __attribute__((noinline))
#else
#define MM_RESTRICT
#define MM_NOINLINE
#endif

typedef int32_t dig;

// wall-clock time spent in the parts of the fixed-point linear algebra (ORTHO_VERBOSE)
struct Prof {
  double base = 0, tpack = 0, mul_kern = 0, mul_crt = 0, gram_kern = 0, gram_crt = 0;
  void clear() { *this = Prof(); }
};
static inline Prof& prof() {
  static Prof p;
  return p;
}
static const double RND = 6755399441055744.0;   // 1.5 * 2^52: (x + RND) - RND rounds x to an integer
// Below this many digits (or residues) a loop is not worth a parallel region.
enum { MM_PAR_MIN = 1 << 15 };

static inline long roundup(long x, long q) { return (x + q - 1) / q * q; }
static inline int ceil_log2(unsigned long x) {
  int b = 0;
  while (b < 63 && (1ul << b) < x) ++b;
  return b;
}
static inline int bitlen64(uint64_t x) {
  int b = 0;
  while (x) { ++b; x >>= 1; }
  return b;
}

// ---- pool of large buffers ----------------------------------------------------------------------
// Large temporaries are recycled instead of being returned to the system: a fresh allocation of
// tens of megabytes costs a page fault per page each time (and, with many threads, contention
// in the kernel).  pool_clear() gives everything back.
struct PoolItem {
  void* p;
  size_t bytes;
};
static inline std::vector<PoolItem>& pool_items() {
  static std::vector<PoolItem> v;
  return v;
}
enum { POOL_MIN = 1 << 18 };   // smaller blocks go straight to malloc
// [keep-beyond] What a caller wants called where the allocator refuses a block (below), before the routine says so and
// ends the process: nullptr, which is every call but one, means nothing, and the statement that reads it is reached
// only where the process is about to be ended.  (src/main.cpp sets it for the second computation of the exact products
// in a run that may keep them beyond their first limit, and takes it back after: second::refused.)
static void (*pool_refused)() = nullptr;
static inline void* pool_take(size_t bytes, size_t& cap) {
  if (bytes < 64) bytes = 64;
  void* r = nullptr;
  if (bytes >= POOL_MIN) {
#pragma omp critical(mm_pool)
    {
      std::vector<PoolItem>& v = pool_items();
      long best = -1;
      for (long i = 0; i < (long)v.size(); ++i)
        if (v[i].bytes >= bytes && v[i].bytes <= 4 * bytes && (best < 0 || v[i].bytes < v[best].bytes)) best = i;
      if (best >= 0) {
        r = v[best].p;
        cap = v[best].bytes;
        v[best] = v.back();
        v.pop_back();
      }
    }
  }
  if (!r) {
    cap = (bytes + 63) / 64 * 64;
    r = std::aligned_alloc(64, cap);
    if (!r && pool_refused) pool_refused();   // [keep-beyond] (it returns unless it has started the program again)
    if (!r) { fprintf(stderr, "ortho_modular: out of memory (%zu bytes); scone --ortho gs avoids this routine\n", cap); abort(); }
  }
  return r;
}
static inline void pool_give(void* p, size_t cap) {
  if (cap < POOL_MIN) { std::free(p); return; }
#pragma omp critical(mm_pool)
  pool_items().push_back(PoolItem{p, cap});
}
static inline void pool_clear() {
#pragma omp critical(mm_pool)
  {
    for (PoolItem& it : pool_items()) std::free(it.p);
    pool_items().clear();
  }
}

// 64-byte aligned array of doubles
struct Aligned {
  double* p = nullptr;
  size_t n = 0, cap = 0;
  Aligned() {}
  explicit Aligned(size_t n_) { alloc(n_); }
  Aligned(const Aligned&) = delete;
  Aligned& operator=(const Aligned&) = delete;
  ~Aligned() { release(); }
  void alloc(size_t n_) {
    release();
    n = n_;
    p = (double*)pool_take(n_ * sizeof(double), cap);
  }
  void zero() { if (n) memset(p, 0, n * sizeof(double)); }
  void release() { if (p) pool_give(p, cap); p = nullptr; n = cap = 0; }
};
// array of digits (the storage of a DM), value semantics
struct DigBuf {
  int32_t* p = nullptr;
  size_t n = 0, cap = 0;
  DigBuf() {}
  ~DigBuf() { release(); }
  DigBuf(const DigBuf& o) { if (o.n) { alloc(o.n); memcpy(p, o.p, o.n * sizeof(int32_t)); } }
  DigBuf& operator=(const DigBuf& o) {
    if (this != &o) { alloc(o.n); if (o.n) memcpy(p, o.p, o.n * sizeof(int32_t)); }
    return *this;
  }
  DigBuf(DigBuf&& o) noexcept : p(o.p), n(o.n), cap(o.cap) { o.p = nullptr; o.n = o.cap = 0; }
  DigBuf& operator=(DigBuf&& o) noexcept {
    if (this != &o) { release(); p = o.p; n = o.n; cap = o.cap; o.p = nullptr; o.n = o.cap = 0; }
    return *this;
  }
  void alloc(size_t n_) {
    release();
    n = n_;
    if (n) p = (int32_t*)pool_take(n * sizeof(int32_t), cap);
  }
  void assign_zero(size_t n_) { alloc(n_); if (n) memset(p, 0, n * sizeof(int32_t)); }
  void release() { if (p) pool_give(p, cap); p = nullptr; n = cap = 0; }
  void swap(DigBuf& o) { std::swap(p, o.p); std::swap(n, o.n); std::swap(cap, o.cap); }
  int32_t* data() { return p; }
  const int32_t* data() const { return p; }
  size_t size() const { return n; }
  int32_t& operator[](size_t i) { return p[i]; }
  const int32_t& operator[](size_t i) const { return p[i]; }
};

// ---- primes -----------------------------------------------------------------------------
struct Primes {
  double p[NPMAX + NR], pinv[NPMAX + NR];
  double pw[QMAX][NPMAX + NR];   // 2^(24 q) mod p_j, balanced
  long mbits[NPMAX + 1];         // floor(log2(p_0 ... p_{P-1}))
  static bool isprime(uint32_t c) {
    if (c % 2 == 0) return c == 2;
    for (uint32_t d = 3; (uint64_t)d * d <= c; d += 2)
      if (c % d == 0) return false;
    return true;
  }
  Primes() {
    uint32_t c = (1u << 24) - 1;
    int k = 0;
    while (k < NPMAX) {
      if (isprime(c)) { p[k] = (double)c; pinv[k] = 1.0 / (double)c; ++k; }
      c -= 2;
    }
    for (int j = NPMAX; j < NPMAX + NR; ++j) { p[j] = 1.0; pinv[j] = 1.0; }   // padding
    for (int j = 0; j < NPMAX + NR; ++j) {
      uint64_t pj = (uint64_t)p[j], r = 1 % pj;
      for (int q = 0; q < QMAX; ++q) {
        pw[q][j] = (r > pj / 2) ? (double)r - (double)pj : (double)r;
        r = (r << 24) % pj;
      }
    }
    mpz_t M;
    mpz_init_set_ui(M, 1);
    mbits[0] = 0;
    for (int j = 0; j < NPMAX; ++j) {
      mpz_mul_ui(M, M, (unsigned long)p[j]);
      mbits[j + 1] = (long)mpz_sizeinbase(M, 2) - 1;
    }
    mpz_clear(M);
  }
};
static inline const Primes& primes() {
  static const Primes P;
  return P;
}
// Smallest number of primes whose product is at least 2^(bbits+2): any integer of absolute value
// below 2^bbits is then recovered from its residues with |x|/M <= 1/4 (the rounding that
// finds the multiple of M to subtract is safe).  -1 if NPMAX primes do not suffice.
static inline int primes_for_bits(long bbits) {
  const Primes& pr = primes();
  if (bbits < 1) bbits = 1;
  for (int P = 1; P <= NPMAX; ++P)
    if (pr.mbits[P] >= bbits + 2) return P;
  return -1;
}

// ---- Chinese remainder context for the first P primes ------------------------------------
struct Crt {
  int P = 0;
  int Dm = 0;                // digits of M = p_0...p_{P-1} (balanced), one more than needed
  std::vector<double> c;     // c[j] = (M / p_j)^-1 mod p_j, balanced
  std::vector<double> dg;    // (P + 1) x Dm: digits of M / p_j; row P: digits of M
  const double* row(int j) const { return dg.data() + (size_t)j * Dm; }
};
static inline void mpz_to_balanced(mpz_srcptr z, int nd, double* out) {   // z >= 0
  std::vector<uint32_t> w((size_t)nd + 2, 0);
  size_t cnt = 0;
  if (mpz_sgn(z) != 0) {
    const size_t need = (mpz_sizeinbase(z, 2) + 23) / 24;
    if (need > w.size()) w.assign(need + 2, 0);
    mpz_export(w.data(), &cnt, -1, sizeof(uint32_t), 0, 8, z);
  }
  long carry = 0;
  for (int q = 0; q < nd; ++q) {
    long t = (q < (int)cnt ? (long)w[q] : 0) + carry;
    carry = (t + (1L << 23)) >> 24;
    out[q] = (double)(t - (carry << 24));
  }
  if (carry != 0) { fprintf(stderr, "ortho_modular: internal error (mpz_to_balanced overflow)\n"); abort(); }
}
static inline const Crt& crt_ctx(int P) {
  static std::unique_ptr<Crt> cache[NPMAX + 1];
  const Crt* got = nullptr;
#pragma omp critical(mm_crt_cache)
  {
    if (!cache[P]) {
      const Primes& pr = primes();
      std::unique_ptr<Crt> ctx(new Crt);
      ctx->P = P;
      mpz_t M, Mj, t;
      mpz_inits(M, Mj, t, NULL);
      mpz_set_ui(M, 1);
      for (int j = 0; j < P; ++j) mpz_mul_ui(M, M, (unsigned long)pr.p[j]);
      ctx->Dm = (int)((mpz_sizeinbase(M, 2) + 23) / 24) + 1;
      ctx->c.resize(P);
      ctx->dg.assign((size_t)(P + 1) * ctx->Dm, 0.0);
      for (int j = 0; j < P; ++j) {
        const unsigned long pj = (unsigned long)pr.p[j];
        mpz_divexact_ui(Mj, M, pj);
        const unsigned long r = mpz_fdiv_ui(Mj, pj);
        mpz_set_ui(t, r);
        mpz_t pz;
        mpz_init_set_ui(pz, pj);
        mpz_invert(t, t, pz);
        mpz_clear(pz);
        const unsigned long inv = mpz_get_ui(t);
        ctx->c[j] = (inv > pj / 2) ? (double)inv - (double)pj : (double)inv;
        mpz_to_balanced(Mj, ctx->Dm, ctx->dg.data() + (size_t)j * ctx->Dm);
      }
      mpz_to_balanced(M, ctx->Dm, ctx->dg.data() + (size_t)P * ctx->Dm);
      mpz_clears(M, Mj, t, NULL);
      cache[P] = std::move(ctx);
    }
    got = cache[P].get();
  }
  return *got;
}

// ---- micro-kernels ------------------------------------------------------------------------
// c[j][i] = sum_{k < kc} a[k*MR + i] * b[k*NR + j],  i < MR, j < NR, then added to C.
// The accumulators are a local array.  Both compilers keep them in vector registers when the
// loops are written exactly like this (clang through its SLP vectoriser, seeded by the "+="
// stores of the epilogue; GCC through the loop vectoriser, complete unrolling and store motion).
// The shape is fragile: after a change of compiler or of these few lines, look at the
// assembly.  The loop over k must consist of MR*NR/V fused multiply-adds on registers, MR/V
// loads of a, NR loads of b and nothing else.

// C[j*ldc + i] += (c[j][i] mod p), balanced.
static MM_NOINLINE void mk_mod(const double* MM_RESTRICT a, const double* MM_RESTRICT b, int kc, double* MM_RESTRICT C, long ldc, double p, double pinv) {
  double c[NR][MR];
  for (int j = 0; j < NR; ++j)
    for (int i = 0; i < MR; ++i) c[j][i] = 0.0;
  for (int k = 0; k < kc; ++k) {
    const double* ak = a + (long)k * MR;
    const double* bk = b + (long)k * NR;
    for (int j = 0; j < NR; ++j) {
      const double bj = bk[j];
#pragma omp simd
      for (int i = 0; i < MR; ++i) c[j][i] = MM_MADD(ak[i], bj, c[j][i]);
    }
  }
  for (int j = 0; j < NR; ++j) {
    double* cj = C + (long)j * ldc;
#pragma omp simd
    for (int i = 0; i < MR; ++i) {
      const double v = c[j][i];
      const double q = (v * pinv + RND) - RND;
      cj[i] += v - q * p;
    }
  }
}
// C[j*ldc + i] += c[j][i].  Exact while the sums stay below 2^53 (conversions between digits
// and residues); ordinary rounding otherwise (the check of orthonormality in double precision).
static MM_NOINLINE void mk_add(const double* MM_RESTRICT a, const double* MM_RESTRICT b, int kc, double* MM_RESTRICT C, long ldc) {
  double c[NR][MR];
  for (int j = 0; j < NR; ++j)
    for (int i = 0; i < MR; ++i) c[j][i] = 0.0;
  for (int k = 0; k < kc; ++k) {
    const double* ak = a + (long)k * MR;
    const double* bk = b + (long)k * NR;
    for (int j = 0; j < NR; ++j) {
      const double bj = bk[j];
#pragma omp simd
      for (int i = 0; i < MR; ++i) c[j][i] = MM_MADD(ak[i], bj, c[j][i]);
    }
  }
  for (int j = 0; j < NR; ++j) {
    double* cj = C + (long)j * ldc;
#pragma omp simd
    for (int i = 0; i < MR; ++i) cj[i] += c[j][i];
  }
}

// x[i] <- x[i] mod p (balanced)
static inline void reduce_inplace(double* MM_RESTRICT x, long n, double p, double pinv) {
#pragma omp simd
  for (long i = 0; i < n; ++i) {
    const double v = x[i];
    const double q = (v * pinv + RND) - RND;
    x[i] = v - q * p;
  }
}
// x[i] <- (x[i] mod p) * c mod p (balanced).  |x| < 2^52 on entry.
static inline void mulred_inplace(double* MM_RESTRICT x, long n, double c, double p, double pinv) {
#pragma omp simd
  for (long i = 0; i < n; ++i) {
    const double v = x[i];
    const double q = (v * pinv + RND) - RND;
    const double r = (v - q * p) * c;
    const double q2 = (r * pinv + RND) - RND;
    x[i] = r - q2 * p;
  }
}

// ---- digit -> residue conversion -----------------------------------------------------------
// Table for the primes j0 .. j0+g-1 (g <= NR): tab[q*NR + t] = 2^(24 q) mod p_{j0+t}.
static inline void conv_table(int j0, int g, int nd, double* tab) {
  const Primes& pr = primes();
  for (int q = 0; q < nd; ++q)
    for (int t = 0; t < NR; ++t) tab[q * NR + t] = (t < g) ? pr.pw[q][j0 + t] : 0.0;
}
// dgt: digits of MR entries, [q][MR] (doubles; |d| < 2^24 and nd <= 48, or |d| <= 2^23 and nd <= QMAX).
// res[t*MR + i]: residue of entry i modulo p_{j0+t}, t < g.
static inline void conv_strip(const double* dgt, int nd, const double* tab, int j0, int g, double* res) {
  const Primes& pr = primes();
  for (int q = 0; q < NR * MR; ++q) res[q] = 0.0;
  mk_add(dgt, tab, nd, res, MR);
  for (int t = 0; t < g; ++t) reduce_inplace(res + t * MR, MR, pr.p[j0 + t], pr.pinv[j0 + t]);
}

// ---- residues -> digits (Chinese remainders) ------------------------------------------------
// For an integer x, |x| < M/2, with residues r_j:  x = sum_j r'_j (M/p_j) - k M,
// r'_j = r_j c_j mod p_j, k = round(sum_j r'_j / p_j).  The digits of M/p_j are tabulated, so
// the digits of x are P-term sums of products below 2^46 (exact), followed by carries.
// Only the digits from `dlo` upwards are formed; the digits [dlo, dlo+2) of the result are
// then polluted by the missing carries (by less than 2^30 units of digit dlo) and are dropped
// by the callers when dlo > 0.
struct CrtTab {
  const Crt* ctx = nullptr;
  int P = 0, dlo = 0, ndig = 0;   // digits dlo .. dlo+ndig-1 (ndig = Dm - dlo)
  int nstrip = 0;                 // strips of NR columns: ndig digit columns, then the column 1/p_j
  Aligned tab;                    // [strip][j][NR]
  std::vector<double> Md;         // digits of M from dlo
  const double* strip(int s) const { return tab.p + (size_t)s * P * NR; }
};
static inline void crt_make_tab(int P, int dlo, CrtTab& t) {
  const Crt& ctx = crt_ctx(P);
  const Primes& pr = primes();
  t.ctx = &ctx;
  t.P = P;
  if (dlo > ctx.Dm - 1) dlo = ctx.Dm - 1;
  if (dlo < 0) dlo = 0;
  t.dlo = dlo;
  t.ndig = ctx.Dm - dlo;
  const int ncol = t.ndig + 1;
  t.nstrip = (ncol + NR - 1) / NR;
  t.tab.alloc((size_t)t.nstrip * P * NR);
  t.tab.zero();
  for (int s = 0; s < t.nstrip; ++s)
    for (int j = 0; j < P; ++j)
      for (int u = 0; u < NR; ++u) {
        const int col = s * NR + u;
        double v = 0.0;
        if (col < t.ndig) v = ctx.row(j)[dlo + col];
        else if (col == t.ndig) v = pr.pinv[j];
        t.tab.p[((size_t)s * P + j) * NR + u] = v;
      }
  t.Md.resize(t.ndig);
  for (int d = 0; d < t.ndig; ++d) t.Md[d] = ctx.row(P)[dlo + d];
}
// Scratch needed by crt_strip, in doubles.
static inline size_t crt_scratch(const CrtTab& t) { return (size_t)2 * t.nstrip * NR * MR + (size_t)t.P * MR + 2 * MR; }
// res: residues r'_j (already multiplied by c_j) of MR entries: res[j*rstride + i].
// dg[i*dstride + q], q < ndout: digits cut .. cut+ndout-1 of entry i (cut >= t.dlo), i < cnt.
// Returns false if some entry does not fit in the window (a digit beyond cut+ndout-1 is non-zero).
// ylo, yhi (optional, [d][MR], d < t.ndig): ylo += wlo * digit, yhi += whi * digit, for the
// check sums over the columns (exact in double: digit < 2^23, w < 2^14, up to 2^14 columns).
static inline bool crt_strip(const CrtTab& t, const double* res, long rstride, int cnt, int cut, int ndout, dig* dg, long dstride, double* scratch,
                             double* MM_RESTRICT ylo = nullptr, double* MM_RESTRICT yhi = nullptr, double wlo = 0.0, double whi = 0.0) {
  const size_t ssz = (size_t)t.nstrip * NR * MR;
  double* MM_RESTRICT S = scratch;        // digit sums [col][MR]
  double* MM_RESTRICT S2 = scratch + ssz; // second half of the primes when P > 64
  double* pack = S2 + ssz;                // residues, a-packed [j][MR]
  double* MM_RESTRICT kk = pack + (size_t)t.P * MR;
  double* MM_RESTRICT carry = kk + MR;
  const int ndig = t.ndig;
  for (int j = 0; j < t.P; ++j) {
    const double* rj = res + (long)j * rstride;
    for (int i = 0; i < MR; ++i) pack[(size_t)j * MR + i] = rj[i];
  }
  const int P1 = t.P <= 64 ? t.P : 64;
  memset(S, 0, ssz * sizeof(double));
  for (int s = 0; s < t.nstrip; ++s) mk_add(pack, t.strip(s), P1, S + (size_t)s * NR * MR, MR);
  const double* Md = t.Md.data();
  const double B = 16777216.0, Binv = 1.0 / 16777216.0;
  if (t.P <= 64) {
    // sums below 64 * 2^46 = 2^52: v = S - k M_d + carry is exact
    for (int i = 0; i < MR; ++i) { kk[i] = (S[(size_t)ndig * MR + i] + RND) - RND; carry[i] = 0.0; }
    for (int d = 0; d < ndig; ++d) {
      const double md = Md[d];
      double* MM_RESTRICT Sd = S + (size_t)d * MR;
#pragma omp simd
      for (int i = 0; i < MR; ++i) {
        const double v = (Sd[i] - kk[i] * md) + carry[i];
        const double c = (v * Binv + RND) - RND;
        Sd[i] = v - c * B;
        carry[i] = c;
      }
    }
  } else {
    memset(S2, 0, ssz * sizeof(double));
    for (int s = 0; s < t.nstrip; ++s) mk_add(pack + (size_t)64 * MR, t.strip(s) + (size_t)64 * NR, t.P - 64, S2 + (size_t)s * NR * MR, MR);
    for (int i = 0; i < MR; ++i) { kk[i] = ((S[(size_t)ndig * MR + i] + S2[(size_t)ndig * MR + i]) + RND) - RND; carry[i] = 0.0; }
    for (int d = 0; d < ndig; ++d) {
      const double md = Md[d];
      double* MM_RESTRICT Sd = S + (size_t)d * MR;
      const double* MM_RESTRICT Td = S2 + (size_t)d * MR;
#pragma omp simd
      for (int i = 0; i < MR; ++i) {
        const double v1 = Sd[i] + carry[i];
        const double c1 = (v1 * Binv + RND) - RND;
        const double v2 = ((v1 - c1 * B) + Td[i]) - kk[i] * md;
        const double c2 = (v2 * Binv + RND) - RND;
        Sd[i] = v2 - c2 * B;
        carry[i] = c1 + c2;
      }
    }
  }
  bool ok = true;
  for (int i = 0; i < cnt; ++i)
    if (carry[i] != 0.0) ok = false;
  const int shift = cut - t.dlo;
  for (int d = shift + ndout; d < ndig; ++d)
    for (int i = 0; i < cnt; ++i)
      if (S[(size_t)d * MR + i] != 0.0) ok = false;
  for (int i = 0; i < cnt; ++i) {
    dig* out = dg + (long)i * dstride;
    for (int o = 0; o < ndout; ++o) {
      const int d = shift + o;
      out[o] = d < ndig ? (dig)S[(size_t)d * MR + i] : 0;
    }
  }
  if (ylo) {
#pragma omp simd
    for (int q = 0; q < ndig * MR; ++q) {
      ylo[q] += S[q] * wlo;
      yhi[q] += S[q] * whi;
    }
  }
  return ok;
}

// ---- fixed-point matrices ---------------------------------------------------------------------
struct DM {
  long r = 0, c = 0;
  int nd = 0;   // digits per entry
  int lo = 0;   // entry = sum_q d[q] 2^(24 (lo + q))
  DigBuf d;
  void init(long r_, long c_, int nd_, int lo_) {
    r = r_; c = c_; nd = nd_; lo = lo_;
    d.assign_zero((size_t)r * c * nd);
  }
  dig* e(long i, long j) { return d.data() + ((size_t)j * r + i) * nd; }
  const dig* e(long i, long j) const { return d.data() + ((size_t)j * r + i) * nd; }
};
// B with |entry integer| < 2^B for every entry (the integer is sum_q d[q] 2^(24 q)); 0 if X = 0
static inline long dm_maxbits(const DM& X) {
  long best = 0;
  const long ne = X.r * X.c;
#pragma omp parallel for schedule(static) reduction(max : best) if (ne * X.nd >= MM_PAR_MIN)
  for (long e = 0; e < ne; ++e) {
    const dig* x = X.d.data() + (size_t)e * X.nd;
    int q = X.nd - 1;
    while (q >= 0 && x[q] == 0) --q;
    if (q < 0) continue;
    const long b = 24L * q + bitlen64((uint64_t)(x[q] < 0 ? -(int64_t)x[q] : (int64_t)x[q]) + 1);
    if (b > best) best = b;
  }
  return best;
}
// Remove the leading digits that vanish in every entry (keeps at least one digit).
static inline void dm_trim(DM& X) {
  const long mb = dm_maxbits(X);
  int need = (int)((mb + 23) / 24) + 1;   // one digit of head-room for the balanced representation
  if (need < 1) need = 1;
  if (need >= X.nd) return;
  const long ne = X.r * X.c;
  DigBuf nw;
  nw.alloc((size_t)ne * need);
#pragma omp parallel for schedule(static) if (ne * need >= MM_PAR_MIN)
  for (long e = 0; e < ne; ++e)
    for (int q = 0; q < need; ++q) nw[(size_t)e * need + q] = X.d[(size_t)e * X.nd + q];
  X.d.swap(nw);
  X.nd = need;
}
// Drop the `k` lowest digits (rounding: the digits are balanced), or add -k zero digits below.
static inline void dm_shift_lo(DM& X, int k) {
  if (k == 0) return;
  const long ne = X.r * X.c;
  int nn = X.nd - k;
  if (nn < 1) nn = 1;
  DigBuf nw;
  nw.alloc((size_t)ne * nn);
#pragma omp parallel for schedule(static) if (ne * nn >= MM_PAR_MIN)
  for (long e = 0; e < ne; ++e)
    for (int q = 0; q < nn; ++q) {
      const int s = q + k;
      nw[(size_t)e * nn + q] = (s >= 0 && s < X.nd) ? X.d[(size_t)e * X.nd + s] : 0;
    }
  X.d.swap(nw);
  X.nd = nn;
  X.lo += k;
}
static inline void dm_transpose(const DM& X, DM& Y) {
  Y.r = X.c; Y.c = X.r; Y.nd = X.nd; Y.lo = X.lo;
  Y.d.alloc((size_t)X.r * X.c * X.nd);
#pragma omp parallel for schedule(static) if (X.r * X.c * X.nd >= MM_PAR_MIN)
  for (long i = 0; i < X.r; ++i)
    for (long j = 0; j < X.c; ++j) memcpy(Y.e(j, i), X.e(i, j), sizeof(dig) * X.nd);
}
// Y = X[i0:i1, j0:j1] with the digits from `skip` on (skip > 0 drops low digits: rounding)
static inline void dm_block(const DM& X, long i0, long i1, long j0, long j1, DM& Y, int skip = 0) {
  Y.r = i1 - i0; Y.c = j1 - j0; Y.nd = X.nd - skip; Y.lo = X.lo + skip;
  Y.d.alloc((size_t)Y.r * Y.c * Y.nd);
#pragma omp parallel for schedule(static) if (Y.r * Y.c * Y.nd >= MM_PAR_MIN)
  for (long j = j0; j < j1; ++j)
    for (long i = i0; i < i1; ++i) memcpy(Y.e(i - i0, j - j0), X.e(i, j) + skip, sizeof(dig) * Y.nd);
}

// digits (balanced) -> mpfr, exactly if the precision of x allows:  x = (sum_q d[q] 2^(24 q)) 2^e2
static inline void digits_to_mpfr(mpfr_ptr x, const dig* dg, int nd, long e2) {
  int top = nd - 1;
  while (top >= 0 && dg[top] == 0) --top;
  if (top < 0) { mpfr_set_zero(x, 1); return; }
  const int neg = dg[top] < 0;
  enum { LMAX = (QMAX + 64) * 24 / 64 + 3 };
  mp_limb_t lim[LMAX];
  const int nl = (24 * (top + 1) + 63) / 64 + 1;
  if (nl > LMAX) { fprintf(stderr, "ortho_modular: internal error (digits_to_mpfr)\n"); abort(); }
  for (int i = 0; i < nl; ++i) lim[i] = 0;
  long borrow = 0;
  for (int q = 0; q <= top; ++q) {
    long v = (neg ? -(long)dg[q] : (long)dg[q]) - borrow;
    borrow = 0;
    if (v < 0) { v += (1L << 24); borrow = 1; }
    const int bit = 24 * q, li = bit >> 6, sh = bit & 63;
    lim[li] |= (mp_limb_t)v << sh;
    if (sh > 40) lim[li + 1] |= (mp_limb_t)v >> (64 - sh);
  }
  int used = nl;
  while (used > 0 && lim[used - 1] == 0) --used;
  mpz_t z;
  mpz_roinit_n(z, lim, neg ? -used : used);
  mpfr_set_z_2exp(x, z, e2, MPFR_RNDN);
}
// Unsigned digits of trunc(|x| 2^-lobit): out[q*stride] = sign * (bits [lobit+24q, lobit+24q+24) of |x|),
// q < nd.  The caller guarantees |x| < 2^(lobit + 24 nd).
static inline void mpfr_to_udigits(mpfr_srcptr x, long lobit, int nd, double* out, long stride) {
  int q = 0;
  if (mpfr_regular_p(x)) {
    const long nl = (mpfr_get_prec(x) + 63) / 64;
    const mp_limb_t* d = x->_mpfr_d;
    const double sg = mpfr_sgn(x) < 0 ? -1.0 : 1.0;
    const long top = 64 * nl;
    long s = lobit - (long)mpfr_get_exp(x) + top;   // bit of the limb array where digit 0 starts
    for (; q < nd && s <= -24; ++q, s += 24) out[q * stride] = 0.0;
    if (q < nd && s < 0) {
      out[q * stride] = sg * (double)(((uint64_t)d[0] << (-s)) & 0xFFFFFFu);
      ++q;
      s += 24;
    }
    for (; q < nd && s < top - 64; ++q, s += 24) {   // limb j and the one above
      const long j = s >> 6;
      const int b = (int)(s & 63);
      const uint64_t v = ((uint64_t)d[j] >> b) | (((uint64_t)d[j + 1] << 1) << (63 - b));
      out[q * stride] = sg * (double)(v & 0xFFFFFFu);
    }
    for (; q < nd && s < top; ++q, s += 24) out[q * stride] = sg * (double)(((uint64_t)d[nl - 1] >> (s & 63)) & 0xFFFFFFu);
  }
  for (; q < nd; ++q) out[q * stride] = 0.0;
}
// Balanced digits lo .. lo+nd-1 (in units of 24 bits) of x, truncated towards zero below.
static inline void mpfr_to_digits(mpfr_srcptr x, int lo, int nd, dig* out) {
  double tmp[QMAX + 64];
  if (nd > QMAX + 64) { fprintf(stderr, "ortho_modular: internal error (mpfr_to_digits size)\n"); abort(); }
  mpfr_to_udigits(x, 24L * lo, nd, tmp, 1);
  long carry = 0;
  for (int q = 0; q < nd; ++q) {
    const long t = (long)tmp[q] + carry;
    carry = (t + (1L << 23)) >> 24;
    out[q] = (dig)(t - carry * (1L << 24));
  }
  if (carry != 0) { fprintf(stderr, "ortho_modular: internal error (mpfr_to_digits overflow)\n"); abort(); }
}

// ---- conversion of a DM to residues ------------------------------------------------------------
// Residues of the entries (i, col), i < nrows, modulo the primes j0..j0+g-1, in strips of MR
// rows.  dst(t, is) returns where the MR residues of strip `is` modulo p_{j0+t} go.
template <class Dst> static inline void conv_dm_col(const DM& X, long col, long nrows, const double* tab, int j0, int g, Dst&& dst) {
  const int nd = X.nd;
  if (nd > QMAX) { fprintf(stderr, "ortho_modular: internal error (more than QMAX digits)\n"); abort(); }
  double dgt[QMAX * MR];
  double res[NR * MR];
  for (long is = 0; is * MR < nrows; ++is) {
    const long i0 = is * MR;
    const int cnt = (int)std::min<long>(MR, nrows - i0);
    const dig* src = X.e(i0, col);
    for (int q = 0; q < nd; ++q) {
      for (int i = 0; i < cnt; ++i) dgt[q * MR + i] = (double)src[(long)i * nd + q];
      for (int i = cnt; i < MR; ++i) dgt[q * MR + i] = 0.0;
    }
    conv_strip(dgt, nd, tab, j0, g, res);
    for (int t = 0; t < g; ++t) {
      double* o = dst(t, is);
      for (int i = 0; i < MR; ++i) o[i] = res[t * MR + i];
    }
  }
}

// ---- right operand, packed --------------------------------------------------------------------
// B is K x N.  With tri = true its entries (k, l) vanish for k > l (upper triangular, possibly
// followed by dense columns l >= K): for the chunk of rows [k0, k0+Kc) only the column strips
// from k0/NR on are stored.
struct TPack {
  int K = 0, N = 0, nstrN = 0, nchunk = 0, P = 0;
  bool tri = false;
  std::vector<long> off;
  std::vector<int> js0, kcnt;
  long per = 0;
  Aligned data;
  const double* strip(int j, int kc, int js) const { return data.p + (size_t)j * per + off[kc] + (long)(js - js0[kc]) * kcnt[kc] * NR; }
  double* strip_w(int j, int kc, int js) { return data.p + (size_t)j * per + off[kc] + (long)(js - js0[kc]) * kcnt[kc] * NR; }
  // rows of the chunk kc that can be non-zero in the column strip js
  int kuse(int kc, int js) const {
    if (!tri) return kcnt[kc];
    const long last = (long)(js + 1) * NR - 1;        // last column of the strip
    if (last >= K) return kcnt[kc];                    // dense columns after the triangle
    const long k = last - (long)kc * KC + 1;
    return (int)std::min<long>(kcnt[kc], k);
  }
  void layout(int K_, int N_, int P_, bool tri_) {
    K = K_; N = N_; P = P_; tri = tri_;
    nstrN = (N + NR - 1) / NR;
    nchunk = (K + KC - 1) / KC;
    off.assign(nchunk, 0); js0.assign(nchunk, 0); kcnt.assign(nchunk, 0);
    per = 0;
    for (int kc = 0; kc < nchunk; ++kc) {
      const int k0 = kc * KC;
      kcnt[kc] = std::min<int>(KC, K - k0);
      js0[kc] = tri ? std::min(k0 / NR, nstrN) : 0;
      off[kc] = per;
      per += (long)(nstrN - js0[kc]) * kcnt[kc] * NR;
    }
    data.alloc((size_t)per * P);
#pragma omp parallel for schedule(static) if ((long)per * P >= MM_PAR_MIN)
    for (int j = 0; j < P; ++j) memset(data.p + (size_t)j * per, 0, (size_t)per * sizeof(double));
  }
};
// Pack B (a DM) for the first P primes.  If cfold is non-null, the residues modulo p_j are
// multiplied by cfold[j] (the factor of the Chinese remainder reconstruction).
static inline void tpack_build(const DM& B, int P, bool tri, const double* cfold, TPack& tp) {
  const Primes& pr = primes();
  tp.layout((int)B.r, (int)B.c, P, tri);
  const long rpad = roundup(B.r, MR);
  const int ngroups = (P + NR - 1) / NR;
#pragma omp parallel if (B.r * B.c * (long)B.nd * P >= 8 * MM_PAR_MIN)
  {
    Aligned col((size_t)NR * rpad);
    double tab[QMAX * NR];
#pragma omp for schedule(dynamic, 1) collapse(2)
    for (int grp = 0; grp < ngroups; ++grp)
      for (long l = 0; l < B.c; ++l) {
        const int j0 = grp * NR, g = std::min<int>(NR, P - j0);
        conv_table(j0, g, B.nd, tab);
        const long nrows = tri ? std::min<long>(B.r, l + 1) : B.r;
        conv_dm_col(B, l, nrows, tab, j0, g, [&](int t, long is) { return col.p + (size_t)t * rpad + is * MR; });
        const int js = (int)(l / NR), u = (int)(l % NR);
        for (int t = 0; t < g; ++t) {
          const int j = j0 + t;
          double* cj = col.p + (size_t)t * rpad;
          if (cfold) mulred_inplace(cj, nrows, cfold[j], pr.p[j], pr.pinv[j]);
          for (int kc = 0; kc < tp.nchunk; ++kc) {
            const int k0 = kc * KC;
            if (k0 >= nrows) break;
            if (js < tp.js0[kc]) continue;
            double* w = tp.strip_w(j, kc, js);
            const int kend = (int)std::min<long>(tp.kcnt[kc], nrows - k0);
            for (int kk = 0; kk < kend; ++kk) w[(long)kk * NR + u] = cj[k0 + kk];
          }
        }
      }
  }
}

// C (ldc x N, column-major, ldc = nstr*MR) += X T modulo p_j.  X a-packed for this prime:
// xap[(k0*nstr + is*Kc + kk) * MR + i] = X[is*MR + i][k0 + kk].
// xtri: X is upper triangular (X[i][k] = 0 for i > k): the row strips below the chunk are skipped.
static inline void qprod_prime(const double* xap, long nstr, const TPack& tp, int j, double* C, long ldc, int jsfirst = 0, bool xtri = false) {
  const Primes& pr = primes();
  const double p = pr.p[j], pinv = pr.pinv[j];
  for (int kc = 0; kc < tp.nchunk; ++kc) {
    const int k0 = kc * KC, Kc = tp.kcnt[kc];
    const double* xa = xap + (size_t)k0 * nstr * MR;
    const long nsu = xtri ? std::min<long>(nstr, (k0 + Kc - 1) / MR + 1) : nstr;
    for (int js = std::max(tp.js0[kc], jsfirst); js < tp.nstrN; ++js) {
      const double* tb = tp.strip(j, kc, js);
      double* Cj = C + (size_t)js * NR * ldc;
      const int ku = tp.kuse(kc, js);
      for (long is = 0; is < nsu; ++is) mk_mod(xa + (size_t)is * Kc * MR, tb, ku, Cj + is * MR, ldc, p, pinv);
    }
  }
}

// ---- Z = X B (exact), digits from `cut` upwards ----------------------------------------------
// X: r x K.  B: K x N, upper triangular in its first min(K, N) columns if tri.
// Returns false if more than NPMAX primes would be needed.
static inline bool dm_mul(const DM& X, const DM& B, bool tri, int cut, DM& Z, bool xtri = false) {
  const long r = X.r, K = X.c, N = B.c;
  if (B.r != K) { fprintf(stderr, "ortho_modular: internal error (dm_mul shapes)\n"); abort(); }
  const long bbits = dm_maxbits(X) + dm_maxbits(B) + ceil_log2((unsigned long)std::max<long>(K, 1));
  const int P = primes_for_bits(bbits);
  if (P < 0) return false;
  const Crt& ctx = crt_ctx(P);
  const double tm0 = omp_get_wtime();
  TPack tp;
  tpack_build(B, P, tri, ctx.c.data(), tp);
  const double tm1 = omp_get_wtime();
  const long rpad = roundup(r, MR), nstr = rpad / MR, Npad = roundup(N, NR);
  const size_t csize = (size_t)rpad * Npad;
  Aligned Cres(csize * P);
  const int nth = omp_get_max_threads();
  int g = (P + nth - 1) / nth;
  if (g > NR) g = NR;
  if (g < 1) g = 1;
  const int ngroups = (P + g - 1) / g;
  const bool par = (double)r * K * N * P >= 4e6;   // mul-adds worth a parallel region
#pragma omp parallel if (par)
  {
    Aligned xap((size_t)g * K * nstr * MR);
    double tab[QMAX * NR];
#pragma omp for schedule(dynamic, 1)
    for (int grp = 0; grp < ngroups; ++grp) {
      const int j0 = grp * g, gg = std::min(g, P - j0);
      conv_table(j0, gg, X.nd, tab);
      const size_t per = (size_t)K * nstr * MR;
      if (xtri) memset(xap.p, 0, per * gg * sizeof(double));
      for (long k = 0; k < K; ++k) {
        const long kc = k / KC, kk = k % KC, Kc = std::min<long>(KC, K - kc * KC);
        conv_dm_col(X, k, xtri ? std::min<long>(r, k + 1) : r, tab, j0, gg, [&](int t, long is) { return xap.p + (size_t)t * per + ((size_t)kc * KC * nstr + is * Kc + kk) * MR; });
      }
      for (int t = 0; t < gg; ++t) {
        const int j = j0 + t;
        double* C = Cres.p + csize * j;
        memset(C, 0, csize * sizeof(double));
        qprod_prime(xap.p + (size_t)t * per, nstr, tp, j, C, rpad, 0, xtri);
        reduce_inplace(C, (long)csize, primes().p[j], primes().pinv[j]);
      }
    }
  }
  const double tm2 = omp_get_wtime();
  CrtTab ct;
  const int dlo = cut >= 2 ? cut - 2 : 0;
  crt_make_tab(P, dlo, ct);
  int ndout = ctx.Dm - cut;
  if (ndout < 1) ndout = 1;
  Z.r = r; Z.c = N; Z.nd = ndout; Z.lo = X.lo + B.lo + cut;
  Z.d.alloc((size_t)r * N * ndout);   // every entry is written below
  bool ok = true;
#pragma omp parallel if (par)
  {
    Aligned scratch(crt_scratch(ct));
    bool lok = true;
#pragma omp for schedule(static) nowait
    for (long l = 0; l < N; ++l)
      for (long i0 = 0; i0 < r; i0 += MR) {
        const int cnt = (int)std::min<long>(MR, r - i0);
        if (!crt_strip(ct, Cres.p + (size_t)l * rpad + i0, (long)csize, cnt, cut, ndout, Z.e(i0, l), Z.nd, scratch.p)) lok = false;
      }
#pragma omp critical(mm_flag)
    if (!lok) ok = false;
  }
  if (!ok) { fprintf(stderr, "ortho_modular: internal error (dm_mul: result outside its bound)\n"); abort(); }
  dm_trim(Z);
  const double tm3 = omp_get_wtime();
  prof().tpack += tm1 - tm0; prof().mul_kern += tm2 - tm1; prof().mul_crt += tm3 - tm2;
  return true;
}

// ---- G = Xt Xt^T (exact), digits from `cut` upwards --------------------------------------------
// Xt: c x r (the transpose of the matrix whose Gram matrix is wanted: the columns of Xt are its
// rows).  Only the upper triangle of G is computed; it is mirrored into the lower one.
static inline bool dm_gram(const DM& Xt, int cut, DM& G) {
  const Primes& pr = primes();
  const long c = Xt.r, r = Xt.c;
  const long bbits = 2 * dm_maxbits(Xt) + ceil_log2((unsigned long)std::max<long>(r, 1));
  const int P = primes_for_bits(bbits);
  if (P < 0) return false;
  const Crt& ctx = crt_ctx(P);
  const double tg0 = omp_get_wtime();
  const long cpadM = roundup(c, MR), cpadN = roundup(c, NR), nstrM = cpadM / MR, nstrN = cpadN / NR;
  const size_t gsize = (size_t)cpadM * cpadN;
  Aligned Gres(gsize * P);
  const bool par = (double)c * c * r * P >= 8e6;   // mul-adds worth a parallel region
#pragma omp parallel for schedule(static) if (par)
  for (int j = 0; j < P; ++j) memset(Gres.p + gsize * j, 0, gsize * sizeof(double));
  const int nth = omp_get_max_threads();
  int g = (P + nth - 1) / nth;
  if (g > NR) g = NR;
  if (g < 1) g = 1;
  const int ngroups = (P + g - 1) / g;
  const long nchunk = (r + KC - 1) / KC;
  // Tasks: (group of g primes) x (range of rows), about four per thread so that the dynamic
  // schedule balances.  With one range per group a task adds straight into Gres; otherwise
  // each task has its own accumulators, which are added up afterwards (in parallel).
  long nrange = par ? (4L * nth + ngroups - 1) / ngroups : 1;
  if (nrange > nchunk) nrange = nchunk;
  const long cap = (long)((size_t)1 << 27) / (long)std::max<size_t>(1, gsize * (size_t)ngroups * g);   // at most 1 GB of accumulators
  if (nrange > cap) nrange = cap;
  if (nrange < 1) nrange = 1;
  const long ntask = (long)ngroups * nrange;
  const size_t tsize = gsize * g;   // accumulators of one task
  Aligned accs;
  if (nrange > 1) accs.alloc(tsize * ntask);
#pragma omp parallel if (par)
  {
    Aligned ap((size_t)g * KC * nstrM * MR), bp((size_t)KC * nstrN * NR);
    double tab[QMAX * NR];
#pragma omp for schedule(dynamic, 1)
    for (long task = 0; task < ntask; ++task) {
      const int grp = (int)(task / nrange);
      const long rg = task % nrange;
      const int j0 = grp * g, gg = std::min(g, P - j0);
      const long ch0 = nchunk * rg / nrange, ch1 = nchunk * (rg + 1) / nrange;
      conv_table(j0, gg, Xt.nd, tab);
      double* acc = nrange > 1 ? accs.p + tsize * task : Gres.p + gsize * j0;
      if (nrange > 1) memset(acc, 0, gsize * gg * sizeof(double));
      const size_t aper = (size_t)KC * nstrM * MR;
      for (long ch = ch0; ch < ch1; ++ch) {
        const long k0 = ch * KC, Kc = std::min<long>(KC, r - k0);
        for (long kk = 0; kk < Kc; ++kk)
          conv_dm_col(Xt, k0 + kk, c, tab, j0, gg, [&](int t, long is) { return ap.p + (size_t)t * aper + ((size_t)is * Kc + kk) * MR; });
        for (int t = 0; t < gg; ++t) {
          const int j = j0 + t;
          const double* a = ap.p + (size_t)t * aper;
          for (long js = 0; js < nstrN; ++js)
            for (long kk = 0; kk < Kc; ++kk)
              for (int u = 0; u < NR; ++u) {
                const long row = js * NR + u;
                bp.p[((size_t)js * Kc + kk) * NR + u] = row < c ? a[((size_t)(row / MR) * Kc + kk) * MR + row % MR] : 0.0;
              }
          double* A = acc + gsize * t;
          const long IB = 16;
          for (long isb = 0; isb < nstrM; isb += IB)
            for (long js = (isb * MR) / NR; js < nstrN; ++js) {
              const double* b = bp.p + (size_t)js * Kc * NR;
              const long ismax = std::min<long>(std::min(isb + IB, nstrM), (js * NR + NR - 1) / MR + 1);
              for (long is = isb; is < ismax; ++is) mk_mod(a + (size_t)is * Kc * MR, b, (int)Kc, A + (size_t)js * NR * cpadM + is * MR, cpadM, pr.p[j], pr.pinv[j]);
            }
        }
      }
    }
#pragma omp for schedule(static)
    for (int j = 0; j < P; ++j) {
      double* dst = Gres.p + gsize * j;
      if (nrange > 1) {
        const int grp = j / g, t = j % g;
        for (long rg = 0; rg < nrange; ++rg) {
          const double* src = accs.p + tsize * ((long)grp * nrange + rg) + gsize * t;
#pragma omp simd
          for (size_t q = 0; q < gsize; ++q) dst[q] += src[q];
        }
      }
      mulred_inplace(dst, (long)gsize, ctx.c[j], pr.p[j], pr.pinv[j]);
    }
  }
  accs.release();
  const double tg1 = omp_get_wtime();
  CrtTab ct;
  const int dlo = cut >= 2 ? cut - 2 : 0;
  crt_make_tab(P, dlo, ct);
  int ndout = ctx.Dm - cut;
  if (ndout < 1) ndout = 1;
  G.r = c; G.c = c; G.nd = ndout; G.lo = 2 * Xt.lo + cut;
  G.d.alloc((size_t)c * c * ndout);   // upper triangle written below, then mirrored
  bool ok = true;
#pragma omp parallel if (par)
  {
    Aligned scratch(crt_scratch(ct));
    bool lok = true;
#pragma omp for schedule(dynamic, 8) nowait
    for (long b = 0; b < c; ++b)
      for (long i0 = 0; i0 <= b; i0 += MR) {
        const int cnt = (int)std::min<long>(MR, b + 1 - i0);
        if (!crt_strip(ct, Gres.p + (size_t)b * cpadM + i0, (long)gsize, cnt, cut, ndout, G.e(i0, b), G.nd, scratch.p)) lok = false;
      }
#pragma omp critical(mm_flag)
    if (!lok) ok = false;
  }
  if (!ok) { fprintf(stderr, "ortho_modular: internal error (dm_gram: result outside its bound)\n"); abort(); }
#pragma omp parallel for schedule(dynamic, 16) if (par)
  for (long a = 0; a < c; ++a)
    for (long b = a + 1; b < c; ++b) memcpy(G.e(b, a), G.e(a, b), sizeof(dig) * G.nd);
  dm_trim(G);
  const double tg2 = omp_get_wtime();
  prof().gram_kern += tg1 - tg0; prof().gram_crt += tg2 - tg1;
  return true;
}

// ---- inverse Cholesky factor in fixed point ---------------------------------------------------
// T upper triangular with T^T S T = I, all quantities kept with f fractional digits (24 f bits,
// absolute): every rounding is an absolute perturbation of S of that size, so the result is
// the exact factor of a matrix S + dS, |dS| of the order of n^2 2^(-24 f).  The caller decides
// from the size of T whether that is accurate enough.
// Recursion on halves with exact modular products; MPFR at or below MM_NB columns (serial there:
// the smaller the blocks, the smaller the part of the routine that does not use the threads).
#ifndef MM_NB
#define MM_NB 24
#endif
struct FacInfo {
  long failcol = -1;     // column where an entry of T reached 2^tcap or a pivot was lost
  bool toobig = false;   // a product needed more than NPMAX primes
};
struct MpArr {
  std::vector<__mpfr_struct> v;
  MpArr(size_t n, mpfr_prec_t prec) : v(n) { for (auto& x : v) mpfr_init2(&x, prec); }
  ~MpArr() { for (auto& x : v) mpfr_clear(&x); }
  mpfr_ptr operator[](size_t i) { return &v[i]; }
};
static inline void dm_set_frac(DM& S, int f) { dm_shift_lo(S, -f - S.lo); }
// A -= B (same lo), digits renormalised
static inline void dm_sub_inplace(DM& A, const DM& B) {
  if (A.lo != B.lo || A.r != B.r || A.c != B.c) { fprintf(stderr, "ortho_modular: internal error (dm_sub)\n"); abort(); }
  const int nd = std::max(A.nd, B.nd) + 1;
  const long ne = A.r * A.c;
  DigBuf nw;
  nw.alloc((size_t)ne * nd);
#pragma omp parallel for schedule(static) if (ne * nd >= MM_PAR_MIN)
  for (long e = 0; e < ne; ++e) {
    const dig* a = A.d.data() + (size_t)e * A.nd;
    const dig* b = B.d.data() + (size_t)e * B.nd;
    long carry = 0;
    for (int q = 0; q < nd; ++q) {
      const long t = (q < A.nd ? (long)a[q] : 0) - (q < B.nd ? (long)b[q] : 0) + carry;
      carry = (t + (1L << 23)) >> 24;
      nw[(size_t)e * nd + q] = (dig)(t - carry * (1L << 24));
    }
  }
  A.d.swap(nw);
  A.nd = nd;
}
// log2 of the largest column 1-norm of X (entries as integers sum_q d[q] 2^(24 q)); -1e300 if X = 0
static inline double dm_col1_log2(const DM& X) {
  const long mb = dm_maxbits(X);
  if (mb == 0) return -1e300;
  const int qref = (int)((mb - 1) / 24);   // top digit index of the largest entry
  double best = 0.0;
#pragma omp parallel for schedule(static) reduction(max : best) if (X.r * X.c * X.nd >= MM_PAR_MIN)
  for (long j = 0; j < X.c; ++j) {
    double s = 0.0;
    for (long i = 0; i < X.r; ++i) {
      const dig* x = X.e(i, j);
      int q = X.nd - 1;
      while (q >= 0 && x[q] == 0) --q;
      if (q < 0) continue;
      double v = (double)x[q];
      if (q >= 1) v += (double)x[q - 1] * (1.0 / 16777216.0);
      if (q >= 2) v += (double)x[q - 2] * (1.0 / 16777216.0 / 16777216.0);
      if (q - qref >= -8) s += std::ldexp(std::fabs(v), 24 * (q - qref));   // smaller entries: below 2^-190 of the largest
    }
    if (s > best) best = s;
  }
  return std::log2(best) + 24.0 * qref;
}

static bool factor_base(const DM& S, int f, long tcap, DM& T, FacInfo& info, long col0) {
  const long n = S.r;
  const mpfr_prec_t precR = std::max<long>(24L * f + 64, 24L * S.nd + 32);
  const mpfr_prec_t precT = 24L * f + tcap + 64;
  MpArr R((size_t)n * n, precR), Ti((size_t)n * n, precT);
  const int nth = omp_get_max_threads();
  bool ok = true;
  // Cholesky by rows: R_kl = (S_kl - sum_{j<k} R_jk R_jl) / R_kk
  long fail = -1;
#pragma omp parallel num_threads(nth) if (n >= 40)
  {
    mpfr_t t, acc;
    mpfr_init2(t, precR);
    mpfr_init2(acc, precR);
    for (long k = 0; k < n; ++k) {
#pragma omp for schedule(static)
      for (long l = k; l < n; ++l) {
        if (fail >= 0) continue;
        digits_to_mpfr(acc, S.e(k, l), S.nd, 24L * S.lo);
        for (long j = 0; j < k; ++j) {
          mpfr_mul(t, R[j * n + k], R[j * n + l], MPFR_RNDN);
          mpfr_sub(acc, acc, t, MPFR_RNDN);
        }
        mpfr_set(R[k * n + l], acc, MPFR_RNDN);
      }
#pragma omp single
      {
        if (fail < 0) {
          mpfr_ptr piv = R[k * n + k];
          if (mpfr_sgn(piv) <= 0 || mpfr_get_exp(piv) < -2 * tcap) fail = k;
          else {
            mpfr_sqrt(piv, piv, MPFR_RNDN);
            for (long l = k + 1; l < n; ++l) mpfr_div(R[k * n + l], R[k * n + l], piv, MPFR_RNDN);
          }
        }
      }
    }
    mpfr_clear(t);
    mpfr_clear(acc);
  }
  if (fail >= 0) { info.failcol = col0 + fail; ok = false; }
  if (ok) {
    const int ndT = f + (int)((tcap + 2 + 23) / 24) + 1;
    T.init(n, n, ndT, -f);
    long badcol = -1;
#pragma omp parallel num_threads(nth) if (n >= 40)
    {
      mpfr_t tt, acct;
      mpfr_init2(tt, precT);
      mpfr_init2(acct, precT);
      long lbad = -1;
#pragma omp for schedule(dynamic, 1) nowait
      for (long l = 0; l < n; ++l) {
        mpfr_ui_div(Ti[l * n + l], 1, R[l * n + l], MPFR_RNDN);
        for (long k = l - 1; k >= 0; --k) {
          mpfr_set_zero(acct, 1);
          for (long j = k + 1; j <= l; ++j) {
            mpfr_mul(tt, R[k * n + j], Ti[j * n + l], MPFR_RNDN);
            mpfr_add(acct, acct, tt, MPFR_RNDN);
          }
          mpfr_div(acct, acct, R[k * n + k], MPFR_RNDN);
          mpfr_neg(Ti[k * n + l], acct, MPFR_RNDN);
        }
        for (long k = 0; k <= l; ++k) {
          mpfr_ptr x = Ti[k * n + l];
          if (mpfr_zero_p(x)) continue;
          if (mpfr_get_exp(x) > tcap) { if (lbad < 0 || l < lbad) lbad = l; continue; }
          mpfr_to_digits(x, -f, ndT, T.e(k, l));
        }
      }
#pragma omp critical(mm_base)
      if (lbad >= 0 && (badcol < 0 || lbad < badcol)) badcol = lbad;
      mpfr_clear(tt);
      mpfr_clear(acct);
    }
    if (badcol >= 0) { info.failcol = col0 + badcol; ok = false; }
  }
  return ok;
}

static bool factor_rec(const DM& S, int f, long tcap, DM& T, FacInfo& info, long col0) {
  const long n = S.r;
  if (n <= MM_NB) {
    const double tb0 = omp_get_wtime();
    const bool okb = factor_base(S, f, tcap, T, info, col0);
    prof().base += omp_get_wtime() - tb0;
    return okb;
  }
  const long n1 = n / 2, n2 = n - n1;
  DM T11, T22, Zp;
  {
    DM S11;
    dm_block(S, 0, n1, 0, n1, S11);
    if (!factor_rec(S11, f, tcap, T11, info, col0)) return false;
  }
  {
    DM S12t, Wt, WW, S22, W, X, Xp, Tp;
    {
      DM S12;
      dm_block(S, 0, n1, n1, n, S12);
      dm_transpose(S12, S12t);
    }
    if (!dm_mul(S12t, T11, true, f, Wt)) { info.toobig = true; return false; }   // W^T = S12^T T11
    if (!dm_gram(Wt, f, WW)) { info.toobig = true; return false; }               // W^T W
    dm_block(S, n1, n, n1, n, S22);
    dm_set_frac(WW, f);
    dm_sub_inplace(S22, WW);
    WW.d.release();
    if (!factor_rec(S22, f, tcap, T22, info, col0 + n1)) return false;
    S22.d.release();
    dm_transpose(Wt, W);
    Wt.d.release();
    if (!dm_mul(W, T22, true, f, X)) { info.toobig = true; return false; }       // X = W T22
    W.d.release();
    dm_set_frac(X, f);
    // T12 = -T11 X, as a product with an upper triangular right factor: reverse the order of
    // the first block's indices and transpose.
    Xp.r = n2; Xp.c = n1; Xp.nd = X.nd; Xp.lo = X.lo;
    Xp.d.alloc((size_t)n1 * n2 * X.nd);
#pragma omp parallel for schedule(static) if (n1 * n2 * X.nd >= MM_PAR_MIN)
    for (long k = 0; k < n1; ++k)
      for (long l = 0; l < n2; ++l) memcpy(Xp.e(l, n1 - 1 - k), X.e(k, l), sizeof(dig) * X.nd);
    X.d.release();
    Tp.init(n1, n1, T11.nd, T11.lo);
#pragma omp parallel for schedule(static) if (n1 * n1 * T11.nd >= MM_PAR_MIN)
    for (long i = 0; i < n1; ++i)
      for (long k = i; k < n1; ++k) memcpy(Tp.e(n1 - 1 - k, n1 - 1 - i), T11.e(i, k), sizeof(dig) * T11.nd);
    if (!dm_mul(Xp, Tp, true, f, Zp)) { info.toobig = true; return false; }
    dm_set_frac(Zp, f);
  }
  if (dm_maxbits(Zp) - 24L * f > tcap) { info.failcol = col0 + n - 1; return false; }
  const int nd = std::max(std::max(T11.nd, T22.nd), Zp.nd);
  T.init(n, n, nd, -f);
#pragma omp parallel for schedule(static) if (n * n * nd >= MM_PAR_MIN)
  for (long l = 0; l < n1; ++l)
    for (long k = 0; k <= l; ++k) memcpy(T.e(k, l), T11.e(k, l), sizeof(dig) * T11.nd);
#pragma omp parallel for schedule(static) if (n * n * nd >= MM_PAR_MIN)
  for (long l = 0; l < n2; ++l) {
    for (long k = 0; k <= l; ++k) memcpy(T.e(n1 + k, n1 + l), T22.e(k, l), sizeof(dig) * T22.nd);
    for (long i = 0; i < n1; ++i) {
      const dig* z = Zp.e(l, n1 - 1 - i);
      dig* t = T.e(i, n1 + l);
      for (int q = 0; q < Zp.nd; ++q) t[q] = -z[q];
    }
  }
  return true;
}
// S: symmetric, entries of order one, at least f digits after the point.
static bool factor(const DM& Sin, int f, long tcap, DM& T, FacInfo& info) {
  if (Sin.lo == -f) return factor_rec(Sin, f, tcap, T, info, 0);
  DM S;
  if (Sin.lo < -f) dm_block(Sin, 0, Sin.r, 0, Sin.c, S, -f - Sin.lo);
  else { S = Sin; dm_set_frac(S, f); }
  return factor_rec(S, f, tcap, T, info, 0);
}

}   // namespace modmat
