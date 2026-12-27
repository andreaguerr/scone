// Groups of unknowns that no row of the constraints links: every row is zero outside the unknowns of one group.  (Several
// amplitudes with coefficients of their own, for instance: each row is a constant times one of them.)  The Gram matrix of the
// rows is then block-diagonal, and so is the change of variables; where that is computed group by group the rows of the new
// variables keep their zeros exactly, and the products with them need only the numbers that are there.
#pragma once
#include <omp.h>
#include <algorithm>
#include <cstddef>
#include <numeric>
#include <vector>

struct Groups {
  int count = 0;                        // the number of groups (0: not looked for)
  std::vector<int> of;                  // per unknown its group, numbered in the order of their first unknowns
  std::vector<std::vector<int>> cols;   // per group its unknowns, ascending
  std::vector<int> row;                 // per row its group (-1: a row of zeros)
  std::vector<long> rows;               // per group the number of its rows
};

// zero(i, k): is entry (i, k) of the m x n matrix exactly zero?  Called from several threads.
template <class Zero> Groups find_groups(const long m, const int n, const Zero& zero) {
  Groups G;
  std::vector<int> up(n);
  std::iota(up.begin(), up.end(), 0);
  auto root = [](std::vector<int>& u, int k) {
    while (u[k] != k) k = u[k] = u[u[k]];
    return k;
  };
  auto link = [&](std::vector<int>& u, int a, int b) {
    a = root(u, a);
    b = root(u, b);
    if (a != b) u[std::max(a, b)] = std::min(a, b);
  };
  std::vector<int> first(m, -1);
#pragma omp parallel
  {
    std::vector<int> mine(n);
    std::iota(mine.begin(), mine.end(), 0);
#pragma omp for schedule(static) nowait
    for (long from = 0; from < m; from += 256) {
      const long to = std::min(m, from + 256);
      for (int k = 0; k < n; ++k)
        for (long i = from; i < to; ++i) {
          if (zero(i, k)) continue;
          if (first[i] < 0) first[i] = k;
          else if (mine[k] != mine[first[i]]) link(mine, first[i], k);
        }
    }
#pragma omp critical(find_groups)
    for (int k = 0; k < n; ++k) link(up, k, root(mine, k));
  }
  std::vector<int> number(n, -1);
  G.of.resize(n);
  for (int k = 0; k < n; ++k) {
    const int r = root(up, k);
    if (number[r] < 0) { number[r] = G.count++; G.cols.emplace_back(); }
    G.of[k] = number[r];
    G.cols[number[r]].push_back(k);
  }
  G.rows.assign(G.count, 0);
  G.row.resize(m);
  for (long i = 0; i < m; ++i) {
    G.row[i] = first[i] < 0 ? -1 : G.of[first[i]];
    if (G.row[i] >= 0) ++G.rows[G.row[i]];
  }
  return G;
}
