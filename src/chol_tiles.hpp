// The Cholesky factor of a symmetric positive definite matrix of double-double numbers, by blocks of columns: what is left
// of the matrix after each block is updated by the kernels of src/syrk_tiles.hpp, in which nearly all of the work then is.
// The result does not depend on the number of threads.
#pragma once
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "real.hpp"
#include "syrk_tiles.hpp"

namespace chol_tiles {
enum { NB = 2 * SYRK_NB };   // columns per block

// S[l][k] -= sum over i < nb of W[k][i] W[l][i], for the rows and columns l >= k from j1 on of the n x n matrix S (row-major).
// W: nb numbers for each of them, one after the other.  nb: a multiple of SYRK_NB, or less than that in the last block.
inline void update(dd* S, const int n, const int j1, const dd* W, const int nb, std::vector<double>& pack, std::vector<double>& scale) {
  using namespace syrk_tiles;
  const int N = n - j1, wL = SYRK_WL, nblk = (nb + SYRK_NB - 1) / SYRK_NB, G = SYRK_VL;
  const int nstrip = (N + wL - 1) / wL;
  const size_t npan = (size_t)SYRK_NB * wL;
  if (pack.size() < (size_t)nstrip * nblk * 2 * npan + 16) pack.resize((size_t)nstrip * nblk * 2 * npan + 16);
  if (scale.size() < (size_t)nblk * N) scale.resize((size_t)nblk * N);
  double* const P = align_up(pack.data(), 128);
  std::vector<char> wild(nblk, 0);
#pragma omp parallel for schedule(static)
  for (int s = 0; s < nstrip; ++s) {
    double* const ps = P + (size_t)s * nblk * 2 * npan;
    std::fill(ps, ps + (size_t)nblk * 2 * npan, 0.0);
    for (int c = s * wL; c < std::min(N, (s + 1) * wL); ++c)
      for (int b = 0; b < nblk; ++b) {
        const int nr = std::min<int>(SYRK_NB, nb - b * SYRK_NB);
        const dd* const piece = W + (size_t)c * nb + b * SYRK_NB;
        const double sc = piece_scale(piece, nr);
        scale[(size_t)b * N + c] = sc;
        if (!(sc >= 0.0)) {
#pragma omp atomic write
          wild[b] = 1;
        }
        double* const ph = ps + (size_t)b * 2 * npan + (c - s * wL);
        for (int i = 0; i < nr; ++i) { ph[(size_t)i * wL] = piece[i].hi; ph[npan + (size_t)i * wL] = piece[i].lo; }
      }
  }
  // tiles: a strip of columns l against a chunk of columns k
  struct Piece { int s, k0, k1; };
  std::vector<Piece> tiles;
  const int chunk = std::max(16, std::min(128, N / (2 * omp_get_max_threads()) + 1));
  for (int s = nstrip - 1; s >= 0; --s)
    for (int k0 = 0; k0 < std::min(N, (s + 1) * wL); k0 += chunk) tiles.push_back({s, k0, std::min(std::min(N, (s + 1) * wL), k0 + chunk)});
#pragma omp parallel for schedule(dynamic, 1)
  for (long q = 0; q < (long)tiles.size(); ++q) {
    const Piece& t = tiles[q];
    const int l0 = t.s * wL, wl = std::min(N, l0 + wL) - l0;
    const idx wlp = round_up(wl, G);
    alignas(128) double acch[SYRK_WL], accl[SYRK_WL], bl[SYRK_WL], mh[SYRK_WL], ml[SYRK_WL];
    const double* const ps = P + (size_t)t.s * nblk * 2 * npan;
    for (int k = t.k0; k < t.k1; ++k) {
      const idx j0 = k > l0 ? ((k - l0) / G) * G : 0;
      for (idx j = j0; j < wlp; ++j) mh[j] = ml[j] = 0.0;
      for (int b = 0; b < nblk; ++b) {
        const int nr = std::min<int>(SYRK_NB, nb - b * SYRK_NB);
        const dd* const ck = W + (size_t)k * nb + b * SYRK_NB;
        const double* const Ph = ps + (size_t)b * 2 * npan;
        if (!wild[b]) {
          const double bk = scale[(size_t)b * N + k];
          for (int j = 0; j < wl; ++j) bl[j] = scale[(size_t)b * N + l0 + j];
          for (idx j = wl; j < wlp; ++j) bl[j] = 0.0;
          init_b(acch, accl, bk, bl, j0, wlp);
          sweep<StepB>(ck, nr, Ph, Ph + npan, wL, acch, accl, j0, wlp);
          fold_b(acch, accl, bk, bl, mh, ml, j0, wlp);
        } else {
          init_g(acch, accl, j0, wlp);
          sweep<StepG>(ck, nr, Ph, Ph + npan, wL, acch, accl, j0, wlp);
          fold_g(acch, accl, mh, ml, j0, wlp);
        }
      }
      for (int l = std::max(l0, k); l < l0 + wl; ++l) {
        dd& here = S[(size_t)(j1 + l) * n + j1 + k];
        here = here - dd(mh[l - l0], ml[l - l0]);
      }
    }
  }
}

// S = L L^T, L in place of the lower triangle of S (n x n, row-major).  false: a pivot was not positive or not a number.
// *dmin, *dmax: the smallest and the largest number on the diagonal of L (of those computed).
inline bool factor(dd* S, const int n, double* dmin, double* dmax) {
  std::vector<double> pack, scale;
  std::vector<dd> W;
  *dmin = std::numeric_limits<double>::infinity();
  *dmax = 0;
  for (int j0 = 0; j0 < n; j0 += NB) {
    const int j1 = std::min(n, j0 + NB), nb = j1 - j0;
    dd inv[NB];
    for (int j = j0; j < j1; ++j) {   // the diagonal block, row by row
      dd* const row = S + (size_t)j * n + j0;
      for (int k = j0; k < j; ++k) {
        const dd* const rk = S + (size_t)k * n + j0;
        row[k - j0] = (row[k - j0] - dot_k(row, rk, (long)(k - j0))) * inv[k - j0];
      }
      const dd piv = row[j - j0] - dot_k(row, row, (long)(j - j0));
      if (!(piv > dd(0.0)) || !is_finite(piv)) return false;
      const dd l = sqrt(piv);
      row[j - j0] = l;
      inv[j - j0] = dd(1.0) / l;
      *dmin = std::min(*dmin, l.hi);
      *dmax = std::max(*dmax, l.hi);
    }
    const int N = n - j1;
    if (N == 0) break;
    if (W.size() < (size_t)N * nb) W.resize((size_t)N * nb);
#pragma omp parallel for schedule(static)
    for (int c = 0; c < N; ++c) {     // the rows below it, and a copy of them close together
      dd* const row = S + (size_t)(j1 + c) * n + j0;
      for (int k = 0; k < nb; ++k) row[k] = (row[k] - dot_k(row, S + (size_t)(j0 + k) * n + j0, (long)k)) * inv[k];
      std::copy(row, row + nb, &W[(size_t)c * nb]);
    }
    update(S, n, j1, W.data(), nb, pack, scale);
  }
  return true;
}
// sum over i < m of a[i] b[i], in eight running sums whose rounding errors are kept (the general step of src/syrk_tiles.hpp)
inline dd dot(const dd* a, const dd* b, const long m) {
  constexpr int V = 8;
  double h[V] = {0}, l[V] = {0};
  long i = 0;
  for (; i + V <= m; i += V) {
    const double* const A = &a[i].hi;
    const double* const B = &b[i].hi;
    SYRK_SIMD
    for (int j = 0; j < V; ++j) {
      double x;
      syrk_tiles::StepG::run(A[2 * j], A[2 * j + 1], B[2 * j], B[2 * j + 1], h[j], x);
      l[j] += x;
    }
  }
  dd s(0.0);
  for (int j = 0; j < V; ++j) {
    double p, e;
    ddi::two_sum(h[j], l[j], p, e);
    s = s + dd(p, e);
  }
  for (; i < m; ++i) s = s + a[i] * b[i];
  return s;
}
// y += al x: the product and the sum with their errors, renormalised once
inline void axpy(const dd& al, const dd* x, dd* y, const long m) {
  static_assert(sizeof(dd) == 2 * sizeof(double), "two doubles, one after the other");
  const double ah = al.hi, a2 = al.lo;
  const double* const X = &x[0].hi;
  double* const Y = &y[0].hi;
  SYRK_SIMD
  for (long i = 0; i < m; ++i) {
    const double xh = X[2 * i], xl = X[2 * i + 1], yh = Y[2 * i], yl = Y[2 * i + 1];
    const double p = ah * xh;
    double e = std::fma(ah, xh, -p);
    e = std::fma(ah, xl, e);
    e = std::fma(a2, xh, e);
    const double s = yh + p, bb = s - yh, t = (yh - (s - bb)) + (p - bb);
    const double w = t + (yl + e), hi = s + w;
    Y[2 * i] = hi;
    Y[2 * i + 1] = w - (hi - s);
  }
}

// v <- (L L^T)^-1 v.  On one thread: the forty or more rounds that sharing it out would take cost more, on a machine that does
// other work too, than they save.
inline void solve(const dd* L, const int n, dd* v) {
  for (int i = 0; i < n; ++i) {
    const dd* const row = L + (size_t)i * n;
    v[i] = (v[i] - dot(row, v, i)) / row[i];
  }
  for (int i = n - 1; i >= 0; --i) {
    const dd* const row = L + (size_t)i * n;
    v[i] = v[i] / row[i];
    axpy(-v[i], row, v, i);
  }
}
}  // namespace chol_tiles
