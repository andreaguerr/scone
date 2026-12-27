// The Schur product and its Cholesky factor in machine numbers, for a factor that conjugate gradients in double-double make exact
// (Ipm::solve_in_doubles): about a fifth of the work of the same in double-double.  Every entry goes through the same
// operations in the same order, whatever the number of threads.  Fused operations are explicit std::fma.
#pragma once
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>
#include "syrk_tiles.hpp"

#if defined(__ARM_NEON) && defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__AVX2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace doubles {
// The kernel keeps LM x KM sums in registers: LM columns l against KM columns k.
#if defined(__AVX512F__)
enum { LM = 24, KM = 8 };
#elif defined(__AVX2__) && defined(__FMA__)
enum { LM = 12, KM = 4 };
#elif defined(__ARM_NEON) && defined(__aarch64__)
enum { LM = 8, KM = 6 };
#else
enum { LM = 8, KM = 4 };
#endif
enum { SLAB = 192, CHOL_NB = 64 };   // rows packed at a time; columns of a block of the factor

// c[k][l] = sum over i < nr of a[i][l] b[i][k]
inline void kernel(const int nr, const double* a, const double* b, double* c) {
#if defined(__AVX512F__)
  __m512d s[KM][3];
  for (int k = 0; k < KM; ++k) for (int v = 0; v < 3; ++v) s[k][v] = _mm512_setzero_pd();
  for (int i = 0; i < nr; ++i, a += LM, b += KM) {
    const __m512d a0 = _mm512_loadu_pd(a), a1 = _mm512_loadu_pd(a + 8), a2 = _mm512_loadu_pd(a + 16);
#pragma GCC unroll 8
    for (int k = 0; k < KM; ++k) {
      const __m512d bk = _mm512_set1_pd(b[k]);
      s[k][0] = _mm512_fmadd_pd(a0, bk, s[k][0]);
      s[k][1] = _mm512_fmadd_pd(a1, bk, s[k][1]);
      s[k][2] = _mm512_fmadd_pd(a2, bk, s[k][2]);
    }
  }
  for (int k = 0; k < KM; ++k) for (int v = 0; v < 3; ++v) _mm512_storeu_pd(c + k * LM + 8 * v, s[k][v]);
#elif defined(__AVX2__) && defined(__FMA__)
  __m256d s[KM][3];
  for (int k = 0; k < KM; ++k) for (int v = 0; v < 3; ++v) s[k][v] = _mm256_setzero_pd();
  for (int i = 0; i < nr; ++i, a += LM, b += KM) {
    const __m256d a0 = _mm256_loadu_pd(a), a1 = _mm256_loadu_pd(a + 4), a2 = _mm256_loadu_pd(a + 8);
#pragma GCC unroll 4
    for (int k = 0; k < KM; ++k) {
      const __m256d bk = _mm256_broadcast_sd(b + k);
      s[k][0] = _mm256_fmadd_pd(a0, bk, s[k][0]);
      s[k][1] = _mm256_fmadd_pd(a1, bk, s[k][1]);
      s[k][2] = _mm256_fmadd_pd(a2, bk, s[k][2]);
    }
  }
  for (int k = 0; k < KM; ++k) for (int v = 0; v < 3; ++v) _mm256_storeu_pd(c + k * LM + 4 * v, s[k][v]);
#elif defined(__ARM_NEON) && defined(__aarch64__)
  float64x2_t s00 = vdupq_n_f64(0), s01 = s00, s02 = s00, s03 = s00, s10 = s00, s11 = s00, s12 = s00, s13 = s00, s20 = s00, s21 = s00, s22 = s00, s23 = s00;
  float64x2_t s30 = s00, s31 = s00, s32 = s00, s33 = s00, s40 = s00, s41 = s00, s42 = s00, s43 = s00, s50 = s00, s51 = s00, s52 = s00, s53 = s00;
  for (int i = 0; i < nr; ++i, a += LM, b += KM) {
    const float64x2_t a0 = vld1q_f64(a), a1 = vld1q_f64(a + 2), a2 = vld1q_f64(a + 4), a3 = vld1q_f64(a + 6);
    const float64x2_t b0 = vld1q_f64(b), b1 = vld1q_f64(b + 2), b2 = vld1q_f64(b + 4);
    s00 = vfmaq_laneq_f64(s00, a0, b0, 0); s01 = vfmaq_laneq_f64(s01, a1, b0, 0); s02 = vfmaq_laneq_f64(s02, a2, b0, 0); s03 = vfmaq_laneq_f64(s03, a3, b0, 0);
    s10 = vfmaq_laneq_f64(s10, a0, b0, 1); s11 = vfmaq_laneq_f64(s11, a1, b0, 1); s12 = vfmaq_laneq_f64(s12, a2, b0, 1); s13 = vfmaq_laneq_f64(s13, a3, b0, 1);
    s20 = vfmaq_laneq_f64(s20, a0, b1, 0); s21 = vfmaq_laneq_f64(s21, a1, b1, 0); s22 = vfmaq_laneq_f64(s22, a2, b1, 0); s23 = vfmaq_laneq_f64(s23, a3, b1, 0);
    s30 = vfmaq_laneq_f64(s30, a0, b1, 1); s31 = vfmaq_laneq_f64(s31, a1, b1, 1); s32 = vfmaq_laneq_f64(s32, a2, b1, 1); s33 = vfmaq_laneq_f64(s33, a3, b1, 1);
    s40 = vfmaq_laneq_f64(s40, a0, b2, 0); s41 = vfmaq_laneq_f64(s41, a1, b2, 0); s42 = vfmaq_laneq_f64(s42, a2, b2, 0); s43 = vfmaq_laneq_f64(s43, a3, b2, 0);
    s50 = vfmaq_laneq_f64(s50, a0, b2, 1); s51 = vfmaq_laneq_f64(s51, a1, b2, 1); s52 = vfmaq_laneq_f64(s52, a2, b2, 1); s53 = vfmaq_laneq_f64(s53, a3, b2, 1);
  }
  const float64x2_t s[24] = {s00, s01, s02, s03, s10, s11, s12, s13, s20, s21, s22, s23, s30, s31, s32, s33, s40, s41, s42, s43, s50, s51, s52, s53};
  for (int v = 0; v < 24; ++v) vst1q_f64(c + 2 * v, s[v]);
#else
  double s[KM * LM] = {0};
  for (int i = 0; i < nr; ++i, a += LM, b += KM)
    for (int k = 0; k < KM; ++k)
      for (int l = 0; l < LM; ++l) s[k * LM + l] = std::fma(a[l], b[k], s[k * LM + l]);
  std::copy(s, s + KM * LM, c);
#endif
}

// S[l ld + k] += sign sum_i A[i, k] A[i, l] for l >= k; A: m x n, column-major.  The strict upper triangle is not touched.
inline void syrk_add(const double* A, const long m, const int n, const double sign, double* S, const long ld, std::vector<double>& pack) {
  if (m <= 0 || n <= 0) return;
  const int nl = (n + LM - 1) / LM, nk = (n + KM - 1) / KM, nth = omp_get_max_threads();
  [[maybe_unused]] const bool par = (double)m * n * (n + 1.0) > 4e5;
  const long slab = std::min<long>(m, SLAB);
  // the slab twice: in panels of LM columns and in panels of KM
  const size_t size_l = (size_t)nl * slab * LM, size_k = (size_t)nk * slab * KM;
  if (pack.size() < size_l + size_k + 48) pack.resize(size_l + size_k + 48);
  double* const Pl = syrk_tiles::align_up(pack.data(), 128);
  double* const Pk = syrk_tiles::align_up(Pl + size_l, 128);
  struct Piece { int k0, k1, l0, l1; };   // panels
  std::vector<Piece> tiles;
  const int wide_l = std::max(1, 96 / LM), wide_k = std::max(1, std::min(8, nk / (2 * std::max(1, nth)) + 1));
  for (int k0 = 0; k0 < nk; k0 += wide_k)
    for (int l0 = k0 * KM / LM; l0 < nl; l0 += wide_l) tiles.push_back({k0, std::min(nk, k0 + wide_k), l0, std::min(nl, l0 + wide_l)});
#pragma omp parallel if (par)
  for (long from = 0; from < m; from += slab) {
    const int nr = (int)std::min(slab, m - from);
    auto packed = [&](double* P, const int wide, const int p) {
      double* const q = P + (size_t)p * slab * wide;
      for (int j = 0; j < wide; ++j) {
        const int c = p * wide + j;
        const double* const col = c < n ? A + (size_t)c * m + from : nullptr;
        for (int i = 0; i < nr; ++i) q[(size_t)i * wide + j] = col ? col[i] : 0.0;
      }
    };
#pragma omp for schedule(static) nowait
    for (int p = 0; p < nl; ++p) packed(Pl, LM, p);
#pragma omp for schedule(static)
    for (int p = 0; p < nk; ++p) packed(Pk, KM, p);
#pragma omp for schedule(dynamic, 1)
    for (long q = 0; q < (long)tiles.size(); ++q) {
      const Piece& t = tiles[q];
      double c[LM * KM];
      for (int p = t.k0; p < t.k1; ++p)
        for (int r = t.l0; r < t.l1; ++r) {
          if ((r + 1) * LM <= p * KM) continue;   // (above the diagonal)
          kernel(nr, Pl + (size_t)r * slab * LM, Pk + (size_t)p * slab * KM, c);
          for (int k = p * KM; k < std::min(n, (p + 1) * KM); ++k)
            for (int l = std::max(k, r * LM); l < std::min(n, (r + 1) * LM); ++l) S[(size_t)l * ld + k] += sign * c[(k - p * KM) * LM + l - r * LM];
        }
    }
  }
}

// S = L L^T, L in place of the lower triangle of S (n x n, row-major).  false: a pivot was not positive or not a number.
inline bool factor(double* S, const int n, double* dmin, double* dmax) {
  std::vector<double> pack, W;
  *dmin = std::numeric_limits<double>::infinity();
  *dmax = 0;
  for (int j0 = 0; j0 < n; j0 += CHOL_NB) {
    const int j1 = std::min(n, j0 + CHOL_NB), nb = j1 - j0, N = n - j1;
    double inv[CHOL_NB];
    for (int j = j0; j < j1; ++j) {
      double* const row = S + (size_t)j * n + j0;
      for (int k = j0; k <= j; ++k) {
        const double* const rk = S + (size_t)k * n + j0;
        double v = row[k - j0];
        for (int i = 0; i < k - j0; ++i) v = std::fma(-row[i], rk[i], v);
        if (k < j) { row[k - j0] = v * inv[k - j0]; continue; }
        if (!(v > 0) || !std::isfinite(v)) return false;
        const double l = std::sqrt(v);
        row[k - j0] = l;
        inv[k - j0] = 1.0 / l;
        *dmin = std::min(*dmin, l);
        *dmax = std::max(*dmax, l);
      }
    }
    if (N == 0) break;
    if (W.size() < (size_t)N * nb) W.resize((size_t)N * nb);
    // the triangle of the block, column by column, so that a row below it is solved by sums over what is left of it
    double T[CHOL_NB * CHOL_NB];
    for (int k = 0; k < nb; ++k)
      for (int i = 0; i < nb; ++i) T[k * CHOL_NB + i] = i > k ? S[(size_t)(j0 + i) * n + j0 + k] : 0.0;
#pragma omp parallel for schedule(static) if ((double)N * nb * nb > 1e5)
    for (int c = 0; c < N; ++c) {
      double* const row = S + (size_t)(j1 + c) * n + j0;
      for (int k = 0; k < nb; ++k) {
        const double x = row[k] * inv[k];
        row[k] = x;
        const double* const col = &T[k * CHOL_NB];
#pragma omp simd
        for (int i = k + 1; i < nb; ++i) row[i] = std::fma(-x, col[i], row[i]);
      }
      std::copy(row, row + nb, &W[(size_t)c * nb]);
    }
    syrk_add(W.data(), nb, N, -1.0, S + (size_t)j1 * n + j1, n, pack);
  }
  return true;
}

// v <- (L L^T)^-1 v
inline void solve(const double* L, const int n, double* v) {
  for (int i = 0; i < n; ++i) {
    const double* const row = L + (size_t)i * n;
    double h[8] = {0};
    int k = 0;
    for (; k + 8 <= i; k += 8) {
      SYRK_SIMD
      for (int j = 0; j < 8; ++j) h[j] = std::fma(row[k + j], v[k + j], h[j]);
    }
    double s = ((h[0] + h[1]) + (h[2] + h[3])) + ((h[4] + h[5]) + (h[6] + h[7]));
    for (; k < i; ++k) s = std::fma(row[k], v[k], s);
    v[i] = (v[i] - s) / row[i];
  }
  for (int i = n - 1; i >= 0; --i) {
    const double* const row = L + (size_t)i * n;
    const double x = v[i] / row[i];
    v[i] = x;
    SYRK_SIMD
    for (int k = 0; k < i; ++k) v[k] = std::fma(-x, row[k], v[k]);
  }
}
}  // namespace doubles
