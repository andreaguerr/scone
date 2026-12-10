// Tiny dense linear algebra on d x d matrices (d = 1, 2, 4, 8, ...), generic in
// the scalar type.  Matrices are row-major arrays; symmetric matrices travel
// between routines in packed lower-triangular form:
//   (0,0), (1,0), (1,1), (2,0), ...      index pk(i,j) = i(i+1)/2 + j, i >= j
// and the inner product on packed vectors is the trace inner product
//   <U, V> = sum_i U_ii V_ii + 2 sum_{i>j} U_ij V_ij.
#pragma once
#include <cmath>
#include "real.hpp"

inline int pk(int i, int j) { return i * (i + 1) / 2 + j; }
inline int pdim(int d) { return d * (d + 1) / 2; }

namespace sm {

template <class R> void unpack(int d, const R* p, R* F) {
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) {
      F[i * d + j] = p[pk(i, j)];
      if (j != i) F[j * d + i] = p[pk(i, j)];
    }
}
template <class R> void pack(int d, const R* F, R* p) {
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) p[pk(i, j)] = F[i * d + j];
}
template <class R> R ip(int d, const R* a, const R* b) {
  R acc(0);
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j < i; ++j) {
      R t = a[pk(i, j)] * b[pk(i, j)];
      acc += t;
      acc += t;
    }
    acc += a[pk(i, i)] * b[pk(i, i)];
  }
  return acc;
}

// C = A B
template <class R> void mul(int d, const R* A, const R* B, R* C) {
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j) {
      R acc(0);
      for (int k = 0; k < d; ++k) acc += A[i * d + k] * B[k * d + j];
      C[i * d + j] = acc;
    }
}
// C = A^T B
template <class R> void tmul(int d, const R* A, const R* B, R* C) {
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j) {
      R acc(0);
      for (int k = 0; k < d; ++k) acc += A[k * d + i] * B[k * d + j];
      C[i * d + j] = acc;
    }
}
// C = A B^T
template <class R> void mult(int d, const R* A, const R* B, R* C) {
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j) {
      R acc(0);
      for (int k = 0; k < d; ++k) acc += A[i * d + k] * B[j * d + k];
      C[i * d + j] = acc;
    }
}

// In-place Cholesky A = L L^T; L in the lower triangle, upper triangle zeroed.
// Returns false if A is not (numerically) positive definite.
template <class R> bool chol(int d, R* A) {
  for (int j = 0; j < d; ++j) {
    R s = A[j * d + j];
    for (int k = 0; k < j; ++k) s -= A[j * d + k] * A[j * d + k];
    if (!(s > R(0)) || !is_finite(s)) return false;
    R l = sqrt(s);
    A[j * d + j] = l;
    for (int i = j + 1; i < d; ++i) {
      R t = A[i * d + j];
      for (int k = 0; k < j; ++k) t -= A[i * d + k] * A[j * d + k];
      A[i * d + j] = t / l;
    }
    for (int i = 0; i < j; ++i) A[i * d + j] = R(0);
  }
  return true;
}

// Inverse of a lower-triangular matrix.
template <class R> void tri_inv(int d, const R* L, R* Li) {
  for (int i = 0; i < d * d; ++i) Li[i] = R(0);
  for (int j = 0; j < d; ++j) {
    Li[j * d + j] = R(1) / L[j * d + j];
    for (int i = j + 1; i < d; ++i) {
      R s(0);
      for (int k = j; k < i; ++k) s += L[i * d + k] * Li[k * d + j];
      Li[i * d + j] = -s / L[i * d + i];
    }
  }
}

// Cyclic Jacobi eigenvalue iteration for a symmetric matrix (full storage,
// destroyed).  w = eigenvalues; if V != nullptr, A = V diag(w) V^T (columns).
template <class R> void jacobi(int d, R* A, R* w, R* V) {
  if (V) {
    for (int i = 0; i < d * d; ++i) V[i] = R(0);
    for (int i = 0; i < d; ++i) V[i * d + i] = R(1);
  }
  if (d > 1) {
    R eps = RealInfo<R>::eps();
    R tol = eps * eps;
    for (int sweep = 0; sweep < 64; ++sweep) {
      R off(0), dg(0);
      for (int i = 0; i < d; ++i) {
        dg += A[i * d + i] * A[i * d + i];
        for (int j = 0; j < i; ++j) off += A[i * d + j] * A[i * d + j];
      }
      if (off <= tol * dg) break;
      for (int p = 0; p < d - 1; ++p)
        for (int q = p + 1; q < d; ++q) {
          R apq = A[p * d + q];
          if (apq == R(0)) continue;
          const R diff = A[q * d + q] - A[p * d + p];
          // A coupling below eps^2 |diff| moves the eigenvalues by less than eps^4 |diff|:
          // drop it.  (It also keeps theta^2 from overflowing in double-double.)
          if (rabs(apq) <= tol * rabs(diff)) { A[p * d + q] = R(0); A[q * d + p] = R(0); continue; }
          R theta = diff / (R(2) * apq);
          R at = rabs(theta);
          R t = R(1) / (at + sqrt(theta * theta + R(1)));
          if (theta < R(0)) t = -t;
          R c = R(1) / sqrt(t * t + R(1));
          R s = t * c;
          for (int k = 0; k < d; ++k) {
            R akp = A[k * d + p], akq = A[k * d + q];
            A[k * d + p] = c * akp - s * akq;
            A[k * d + q] = s * akp + c * akq;
          }
          for (int k = 0; k < d; ++k) {
            R apk = A[p * d + k], aqk = A[q * d + k];
            A[p * d + k] = c * apk - s * aqk;
            A[q * d + k] = s * apk + c * aqk;
          }
          A[p * d + q] = R(0);
          A[q * d + p] = R(0);
          if (V)
            for (int k = 0; k < d; ++k) {
              R vkp = V[k * d + p], vkq = V[k * d + q];
              V[k * d + p] = c * vkp - s * vkq;
              V[k * d + q] = s * vkp + c * vkq;
            }
        }
    }
  }
  for (int i = 0; i < d; ++i) w[i] = A[i * d + i];
}

// smallest eigenvalue of a packed symmetric matrix (scratch: 2 d^2 + d)
template <class R> R min_eig(int d, const R* packed, R* scr) {
  R* F = scr;
  R* w = scr + d * d;
  unpack(d, packed, F);
  jacobi<R>(d, F, w, nullptr);
  R mn = w[0];
  for (int i = 0; i < d; ++i) {
    if (!is_finite(w[i])) return R(std::nan(""));   // a failed block must never count as "positive"
    if (w[i] < mn) mn = w[i];
  }
  return mn;
}

// Is a symmetric matrix of Balls (packed, destroyed) positive semidefinite?
//   +1  every matrix inside the balls is;   -1  none is;   0  the precision does not decide.
//
// min_eig cannot answer this for the final checks: the Jacobi sweeps stop relative to
// the largest diagonal entry, so in a block whose entries differ by more than the
// working precision (a wave near threshold next to one of order one) they return the
// diagonal and miss a negative eigenvalue.  Here the matrix is eliminated with pivoting
// on the diagonal, and the pivot is the entry that has kept the largest fraction of its
// original value (the first such entry when several have): nothing changes when rows
// and columns are rescaled (S -> D S D), and every block is judged on its own scale.
// A step first looks for a diagonal entry that is certainly negative.  When no
// certainly positive pivot is left, what remains is positive semidefinite only if it
// vanishes; if it does not vanish exactly nothing can be said, unless a 2 x 2 minor is
// certainly negative.
// *pivot: the smallest pivot met, or the entry that decided, in the units of the matrix.
inline int psd_sign(int d, Ball* A, Mp* pivot) {
  std::vector<Mp> first(d);   // the original diagonal: the scale of each row
  std::vector<char> gone(d, 0);
  for (int i = 0; i < d; ++i) first[i] = A[pk(i, i)].v;
  bool have = false;
  auto note = [&](const Mp& p) { if (!have || p < *pivot) { *pivot = p; have = true; } };
  for (int left = d; left > 0; --left) {
    int k = -1;
    Mp best;
    for (int i = 0; i < d; ++i) {
      if (gone[i]) continue;
      const Ball& a = A[pk(i, i)];
      if (certainly_neg(a)) { *pivot = a.v; return -1; }
      if (!certainly_pos(a)) continue;
      const Mp kept = first[i] > Mp(0) ? a.v / first[i] : Mp(1);
      if (k < 0 || kept > best) { k = i; best = kept; }
    }
    if (k < 0) break;
    note(A[pk(k, k)].v);
    gone[k] = 1;
    for (int i = 0; i < d; ++i) {
      if (gone[i]) continue;
      const Ball& aik = A[i > k ? pk(i, k) : pk(k, i)];
      if (exactly_zero(aik)) continue;
      const Ball f = aik / A[pk(k, k)];
      for (int j = 0; j <= i; ++j) {
        if (gone[j]) continue;
        const Ball& ajk = A[j > k ? pk(j, k) : pk(k, j)];
        if (!exactly_zero(ajk)) A[pk(i, j)] = A[pk(i, j)] - f * ajk;
      }
    }
  }
  bool any = false, zero = true;
  for (int i = 0; i < d; ++i) {
    if (gone[i]) continue;
    any = true;
    for (int j = 0; j <= i; ++j)
      if (!gone[j] && !exactly_zero(A[pk(i, j)])) zero = false;
  }
  if (zero) {
    if (any) note(Mp(0));   // a direction on which the block vanishes: on the boundary of the cone
    return 1;
  }
  for (int i = 0; i < d; ++i) {
    if (gone[i]) continue;
    for (int j = 0; j < i; ++j) {
      if (gone[j]) continue;
      const Ball& aij = A[pk(i, j)];
      if (certainly_neg(A[pk(i, i)] * A[pk(j, j)] - aij * aij)) { *pivot = -abs(aij.v); return -1; }
    }
  }
  for (int i = 0; i < d; ++i)
    if (!gone[i]) note(A[pk(i, i)].v);
  return 0;
}

}  // namespace sm
