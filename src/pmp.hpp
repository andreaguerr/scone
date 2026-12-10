// Reader for SDPB "polynomial matrix program" JSON files of degree zero
// (every matrix entry is a constant: the form S-matrix bootstrap problems take
// once the unitarity/positivity constraints are sampled on a grid), and the
// two high-precision preprocessing steps that turn it into the solver's form:
//
//   maximize  b.y   subject to   C_j + sum_k y_k M_jk  >= 0   (d_j x d_j, PSD)
//
// (1) Block reduction.  Each block's dependence on y is written
//         svec(sum_k y_k M_jk) = B_j (Abar_j y),
//     Abar_j: r_j x n,  B_j: p_j x r_j with orthonormal columns in the trace
//     inner product, p_j = d_j(d_j+1)/2.  r_j is the number of independent
//     amplitude components the block really depends on: a single-channel
//     unitarity block is a 2x2 matrix (p = 3) but depends only on Re f and
//     Im f (r = 2).  The Schur complement is built from the r_j rows only.
//
// (2) Preconditioning.  The stacked rows Abar (m x n) are orthonormalised in
//     high precision, Abar = Q Rp.  In the variables yt = Rp y the constraint
//     matrix is Q: the huge cancellations of the original basis (coefficients
//     ~1e50-1e74) are gone, and the iterations can run at low precision.
//     Two routes compute it (precondition() below): exact integer products modulo
//     primes (src/ortho_modular.hpp), which give Q and Rp^-1, when the inner product
//     is over all rows; modified Gram-Schmidt, which gives Q and Rp, otherwise,
//     whenever the first cannot certify its result, and for a file whose constraints
//     are written at scales too far apart for the first.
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
#include "mp.hpp"
#include "real.hpp"
#include "smallmat.hpp"
#include "ortho_modular.hpp"
#include "syrk_tiles.hpp"   // [keep-beyond] the blocked product in double-double, for pmp::row_mixing

// A record of a native file whose matrix vanishes on some directions for every y (for
// every y that satisfies the equalities, if `by_equalities`): a closed channel, a block
// padded with zeros, an inequality that repeats an equality.  The reader removes those
// directions (src/cone.hpp) and leaves this description for the final check, which
// verifies it at the y that is written instead of taking it on trust.
struct OnBoundary {
  long line = 0;                // index of the record's first line
  bool by_equalities = false;   // the directions are there only where the equalities hold
  std::vector<int> keep;        // indices of the record's matrix that the solver keeps, increasing
  // For every other index j, increasing, one coefficient per kept index i:
  // e_j - sum_i null[.] e_i is a direction on which the matrix vanishes.
  std::vector<Mp> null;
};

// The signature of a record, for the search of pairs of opposite inequalities (src/cone.hpp, "two opposite records: an
// equality"): the signs and the zeros of its numbers, in their order, relative to the sign of the first that is not
// zero, which is its side.  Two records of which one is a negative multiple of the other have the same signature and
// opposite sides, exactly: a number of a file is stored as zero only if it is zero, and its sign is its sign.  It is
// taken from the numbers as they are read, by both readers.
struct Signature {
  unsigned long long plus, minus;   // what it is if the first number that is not zero is positive, and if it is negative
  int side = 0;                     // the sign of that number; 0: every number is zero so far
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

// The sizes of the numbers that precondition() hands to the iteration.
//
// After the change of variables every block is brought to unit size: each diagonal entry,
// as a function of the new variables, has size one, the larger of its constant and of its
// row.  What that leaves open is how the constants of a block stand to its rows, the ratio
//     t = (largest constant of the block) / (largest row of the block).
//   t >> 1 in every block   the rows are small everywhere: the feasible set is far larger
//                           than one unit of the new variables, and the Schur complement
//                           of the rows, of size t^-2, leaves the range of a double at
//                           t ~ 1e154;
//   t << 1 in every block   the constants are small everywhere: the feasible set is far
//                           smaller than the unit by which the starting point is shifted
//                           into the cone, and the iteration does not get there.
// Both happen when every number of a file is written at a scale of 1e155, or of 1e-300:
// the new variables are y times the size of the rows, and the constants have that size
// too.  One factor for all the variables repairs both and changes no ratio between two
// constraints: the variables are divided by 2^shift, in MPFR, and the blocks are brought
// to unit size again.  (A scale per record would be something else: it would change the
// metric of the change of variables, which is made of the rows in the units of the file.)
//
// When, and by how much.
//   - Every block has t < 2^-64: by the largest t.
//   - Every block that shows a scale shows one above 2^64: by the smallest of them.
// In both cases all the constraints agree that a scale is there, and after the division
// no constant has fallen below the row it stands next to (first case: no row below its
// constant): an ordinary problem cannot be made worse.
//
// The scale that a block shows is the largest factor sigma by which the variables can be
// divided before one of its rows outgrows what it stands next to.  Divide by sigma and
// bring the block to unit size again: a diagonal entry with constant c and row r has the
// size max(c, sigma r), and an off-diagonal entry is measured against the square roots of
// its two diagonal entries, which bound it (|s_ik|^2 <= s_ii s_kk).  So sigma must leave
//     sigma r_ii <= c_ii                on a diagonal entry that has a constant and a row,
//     sigma r_ik <= sqrt(c_ii c_kk)     off the diagonal, between two entries with constants,
//     sigma r_ik^2 <= c_ii r_kk         between an entry with a constant and one without,
// and nothing ties two entries without constants: they are homogeneous, and so is the
// entry between them.  A block without constants (a row through the origin) shows no
// scale: it is the same constraint in any units.  t is not this measure: a unitarity block
// has t = 1 whatever the size of its amplitude, because its entry Im g.y has no constant
// and is of size one by its row alone.  The scale it shows is the smaller of 2 / |Im g|,
// where 2 - Im g.y vanishes, and 2 |Im g| / |Re g|^2, the size of y at which |g.y|^2 meets
// 2 Im g.y: of order one for an amplitude of order one, and for one near threshold.  On
// S-matrix bootstrap files the smallest scale was found at 2^-5 or 2^-6 (2^-33 and 2^-46
// in the variables of two large matrix files): nothing is touched there.
// Every r above is the size of a row over all the new variables, which no rotation of
// these variables alters: the rule does not depend on the axes that the change of
// variables happened to choose.  (A rule that asks, for a file with unitarity
// records, for a weak COLUMN of the rows (a direction seen only by rows below 2^-64 that
// is also a coordinate axis) does depend on them: next to a disc written at 1e300 it finds the scale with
// the record 'U 1 0 0 1' and not with 'U 0.3 0.4 -0.2 0.5'; and three unitarity records
// next to rows through the origin written at 1e50, where no direction is weak, are left
// to an iteration that has to travel 1e50 units.)
//
// What one factor cannot repair is a file whose records are at scales too far apart: a
// direction that is seen only by rows 1e-160 of their constants, next to blocks with
// t ~ 1.  That is found here (weak, strong, loose) and reported by the driver, with the
// record, instead of being left to fail in the iteration.  These are sizes of columns,
// which is what the exponents of the iteration's doubles are about; they do depend on the
// axes.  `loose` is `weak` for the entries that a constant bounds.  A row through the origin
// sees a direction at unit size and bounds nothing: with y1 >= 0 at scale one next to
// 2e170 - 1e170 y1 >= 0 no column is weak, yet the one constraint that says where y1 ends
// has rows whose squares are below the smallest double.  The iteration did not see it, and
// neither that the objective grew along it: it stopped at y1 = 0 and reported "optimal".
struct Scales {
  long shift = 0;               // the new variables were divided by 2^shift
  bool have = false;            // some block has both a constant and a row: lo and hi exist
  long lo = 0, hi = 0;          // floor(log2 t) of the smallest and of the largest t (after the shift)
  long lo_block = -1, hi_block = -1;
  // The smallest of the scales that the blocks show (floor(log2), after the shift) and the
  // block that shows it; shown = false if no block shows one.
  bool shown = false;
  long scale = 0, scale_block = -1;
  // Of the rows as the iteration gets them: the column whose largest entry is smallest
  // (floor(log2) of that entry, and the block that holds it), and the largest entry of all.
  long weak = 0, weak_block = -1, strong = 0, strong_block = -1;
  // The column that the constraints with constants bound least.  An entry of a block bounds the
  // variables when a constant stands on its diagonal, or on one of the two diagonal entries
  // it lies between: with the weight r / c of its row for the first, r / sqrt(c_ii c_kk) between
  // two constants, r^2 / c next to one constant (there |s_ik|^2 <= s_ii s_kk is a parabola).
  // loose: floor(log2) of the largest such weight in the column where it is smallest, estimated
  // from the exponents (the variables can run to 2^-loose there); loose_block: its block.
  long loose = 0, loose_block = -1;
  static constexpr long AGREE = 64;   // the margin, in bits, by which all blocks must agree on a scale
  // How far apart, in bits, the scales of a file may lie for the change of variables by exact
  // products to be kept (see "which route computes the change of variables" below).
  static constexpr long FAST = 40;
  // The squares of these numbers, and the inverses of the squares, must be doubles: with a
  // margin for the sums and products the iteration forms of them, 2^-480 to 2^480.
  static constexpr long RANGE = 480;
  // For loose the limit is where the squares stop being normal doubles, 2^-1022, without the
  // margin: the column is of unit size through another row.  Measured on small files whose
  // far constraint is written at 1eK (README, "Limits"): up to K = 153 (2^-510) such a file
  // is solved or not as it is without this measure, and some are solved correctly
  // there; from 154 on none converged, and from 162 on, where the squares are zero, two of
  // them ended "optimal" with a wrong bound.
  static constexpr long LOOSEST = 511;
  bool out_of_range() const { return (weak_block >= 0 && (weak < -RANGE || strong > RANGE)) || (loose_block >= 0 && loose < -LOOSEST); }
  // How far, in the solver's variables, the feasible set can extend along the direction that the constraints
  // with constants bound least: 2^-loose, and 1 when they bound every direction at unit weight or more, or when
  // no constraint has a constant.  The driver takes it for a distance to which the optimum may lie from a point
  // that no centring has placed (the residual term of the gap of a generic start).  Like loose it is an estimate
  // from the exponents of the columns, and depends on the axes: a lower bound on an honest distance, not a
  // bound on the feasible set.
  double reach() const { return loose_block >= 0 && loose < 0 ? std::ldexp(1.0, (int)std::min<long>(-loose, 1023)) : 1.0; }
};

// The scales of a file lie more than 2^Scales::FAST apart: which of the measures of Scales
// shows it, on which block, and by how many bits; and, if there is one, the measure at the
// other end.  For the report (the driver turns it into a sentence).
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
  std::vector<Mp> Q;    // m x n, column-major.  Abar before precondition(), Q after
  // The change of variables yt = Rp y, with Abar = Q Rp and Rp upper triangular.  precondition()
  // leaves ONE of two triangular matrices, `basis` says which, and the other vector stays empty:
  //   Basis::R   Rp            modified Gram-Schmidt
  //   Basis::T   Tp = Rp^-1    exact modular products (src/ortho_modular.hpp): Q = Abar Tp
  // Neither is ever inverted to get the other (slow at this precision, and it loses digits).
  // Nothing reads them but four functions, pmp::to_solver, pmp::to_file, pmp::objective_to_solver
  // and pmp::rescale_solver_variables (and the hash that SCONE_ORTHO_HASH=1 prints).
  enum class Basis { none, R, T };
  Basis basis = Basis::none;
  std::vector<Mp> Rp;   // n x n upper triangular, row-major
  std::vector<Mp> Tp;   // n x n upper triangular, row-major
  // How the change of variables was computed, for the report (set by precondition()).
  struct Ortho {
    bool fast = false;         // the exact modular products ran and certified their result
    double seconds = 0;        // wall-clock time of the change of variables, a failed attempt of the fast routine included
    double fast_seconds = 0;   // of which in the fast routine (also when it gave up)
    std::string why_gs;        // if !fast: why Gram-Schmidt ran; empty if it was asked for (--ortho gs)
    // The scales of the file are beyond what the fast route is safe for: its result was kept all
    // the same (--ortho fast), or is to be discarded (precondition() then returns rows_again).
    Apart apart;
    // The fast routine was called with developer settings in the environment: the note for the
    // report (pmp::ortho_developer_note); empty otherwise.
    std::string developer;
    // [keep-beyond]
    // The exact products kept beyond their first limit ("the larger limit", in front of pmp::far_apart_within).  What
    // one computation of the exact products in an eligible run (pmp::OrthoChoice::keep) found: the count of the
    // entries of its triangular matrix that must be zero and are not, the measure of its rows, the limit that follows,
    // and the spread of the file on its rows.  Read by the decision of the route in precondition() and by the report
    // of the driver, and by nothing else: no number of the iteration or of the certificate depends on it.
    struct Keep {
      bool eligible = false;      // the exact products certified their result in an eligible run: what follows is set
      int t_bits = 72;            // bits after the binary point of their triangular matrix (72; 120 in a second computation)
      long zeros_must = 0;        // Z: entries of that matrix above its diagonal that must be zero (-1: no memory for the count)
      long zeros_lost = 0;        // C: of them, those that are not zero (-1: no memory for the count)
      double zeros_seconds = 0;   // the time of that count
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
    // [keep-beyond]
  } ortho;
  // precondition() returned out_of_reach: the block that holds a number it cannot take (-1: the
  // objective) and the exponent of that number.
  long reach_block = -1, reach_exp = 0;
  std::vector<Mp> B;    // per block p x r, row-major
  std::vector<Mp> c;    // per block p (packed constant matrix)
  std::vector<Mp> b;    // objective, original variables
  std::vector<Mp> bt;   // objective, preconditioned variables: bt = Rp^{-T} b (pmp::objective_to_solver)
  Mp obj_const;
  // Bounding blocks (unitarity: constant trace in their canonical frame, so they
  // bound the amplitude and have an intrinsic scale) come first: nblk_metric
  // blocks, m_metric rows.  The remaining blocks (positivity rows a.y >= 0, ...)
  // are half-spaces or cones without a scale of their own.
  long nblk_metric = 0, m_metric = 0, n_null_dirs = 0;
  // In the preconditioned variables two feasible points are at most `radius`
  // apart: a bounding block is positive semidefinite with trace d in its metric
  // frame, so two of its values differ by at most sqrt(2) d in the trace norm,
  // which is the norm of the difference of its (naturally normalised) rows;
  // radius = 2 sqrt(sum d^2) is a bound with a margin.  (The feasible set itself
  // need not be near the origin: a fixed part of the amplitude moves it.)
  // 0 if unknown.
  double radius = 0;
  std::vector<long> orig;      // index in the input file of each kept block
  std::vector<Mp> Ginv;        // per bounding block r x r: block rows = Ginv * metric rows
  std::vector<long> offG;
  Scales scales;               // set by precondition()
  // [sdpb-out]
  // Per block, the diagonal congruence that precondition() has applied to it, the product of the factors of
  // its "equilibrate": the block as the solver holds it is D S D, with S the block as the reader left it.
  // For the multipliers of the blocks of a matrix file (src/sdpb_out.hpp); nothing else reads it.
  std::vector<std::vector<Mp>> dscale;
  // [sdpb-out]
  long n_const_blocks = 0, n_const_violated = 0, n_reduced = 0, rows_saved = 0;
  // matrix files: the constant blocks whose sign the precision does not decide, and the first block of
  // each kind (its number in the file, counting from 0; -1: none)
  long n_const_undecided = 0, const_violated = -1, const_undecided = -1;
  // (the block const_violated depends on the variables in the file, and no longer does once the equalities that pairs
  // of opposite blocks state are substituted: for the message, which must not say that of a block without variables)
  bool const_violated_by_equalities = false;
  double cond_estimate = 0;
  // Equalities of a native problem are eliminated when the file is read (src/cone.hpp).
  // With n_full > 0 the file has n_full variables, of which n are free:
  //   y_file[efree[f]] = y[f],   y_file[epiv[p]] = eh0[p] + sum_f eH[p*n + f] y[f].
  int n_full = 0;
  std::vector<int> efree, epiv;
  std::vector<Mp> eh0, eH;
  // What the rounding of the elimination can do to a substitution: for numbers x of the
  // file, x_f + sum_p x_p eH[p*n + f] computed at the working precision is off by at most
  //   1.05 (rank + 10) 2^-prec |result| + sum_p |x_p| eHw[p*n + f],
  // and sum_p x_p eh0[p] by at most sum_p |x_p| eh0w[p]  (see FILE_ROUNDINGS in src/cone.hpp).
  std::vector<Mag> eHw, eh0w;
  long n_eq = 0, n_eq_dependent = 0;
  std::vector<OnBoundary> boundary;   // by line
  // [sdpb-out]
  // Matrix files: the pairs of opposite 1 x 1 blocks that the reader read as equalities and eliminated (src/cone.hpp,
  // pmp::read), each as the numbers of its two blocks in the file, counting from 0.  The solver does not hold these
  // blocks; the writer of the output folder in SDPB's layout gives them their multipliers (src/sdpb_out.hpp).
  std::vector<std::pair<long, long>> eq_pairs;
  // [sdpb-out]
  std::vector<std::string> notes;     // what the reader dropped, removed or neglected: for the report
  // native file read with the metric of the norm-bounded blocks: bound on the distance between two
  // feasible points in that metric (src/cone.hpp); 0 otherwise
  double native_diam = 0;
  // ---- for the certificate of the driver (src/main.cpp, "the certificate"); set by precondition() ----
  // The certificate needs a lower bound sigma on the smallest singular value of the constraint rows,
  //     ||A u|| >= sigma |u|     (||.||: the trace norm on the blocks, |.|: the 2-norm of the solver's variables),
  // and it needs to know how far the rows that the solver holds are from the rows of the file.
  //
  // sigma.  The blocks that the iteration gets are brought to unit size (equilibrate() in precondition()), so their
  // rows are not orthonormal and nothing simple bounds their smallest singular value.  Before that step they are:
  // the change of variables leaves rows Q with Q^T Q = 1 (over the rows of its inner product), and block j is
  //     S0_j(yt) = c0_j + B0_j (G_j Q_j yt)        (G_j: the map from the metric rows to the block's own rows)
  // so that  ||A0 u||^2 = sum_j (Q_j u)^T W_j (Q_j u) >= wmin |Q u|^2 >= wmin (1 - dev) |u|^2,  with
  // W_j = G_j^T B0_j^T [trace product] B0_j G_j, wmin a lower bound on the smallest eigenvalue of every W_j (ball
  // arithmetic), and dev a bound on the largest row sum of |Q^T Q - 1| (Gershgorin).  Call this "frame 0".  Bringing
  // the blocks to unit size is a congruence S_j = D_j S0_j D_j with D_j diagonal and positive, under which the
  // multipliers go over as x0_j = D_j x_j D_j and x.S, A^T x are unchanged.  So the certificate keeps the
  // multipliers, the slacks and the residual of the multiplier equation as the solver holds them, and takes
  //     sigma = sqrt(sig2),      lam = smallest eigenvalue over the blocks of scale_j x_j scale_j,
  // where scale_j is D_j times a power of two that holds the common scale, if one was removed (the rows are then
  // 2^shift Q; shift = 2 h + odd, scale = 2^h D, sig2 = 4^odd wmin (1 - dev)).  All of it at --prec bits.
  struct Frame {
    bool ok = false;           // frame 0 exists and sig2 is established
    Mp sig2;                   // sigma^2 >= sig2 > 0
    std::vector<Mp> scale;     // per block, its d numbers scale_j (block j at off[j])
    std::vector<long> off;
    double dev = 0, wmin = 0;  // for the report
    std::string why;           // if !ok: what stood in the way
  } frame;
  // Row i of Q as it is held differs from the row of the file in the solver's variables (the row of the file times the
  // triangular matrix of the change of variables, then the block operations in exact arithmetic) by at most
  // row_err[i] in the 2-norm.  What goes in: the bound of the routine that made the change of variables (2^-261 of
  // the row for the exact products, certified by that routine; for Gram-Schmidt the backward error of the
  // orthogonalisation, 2 (n + 2) 2^-prec || |R| |R^-1| ||_F of the row, with that norm measured), the rounding of the
  // numbers of the file to --prec bits (counted as (n + 2) 2^(depth - prec) of the row: a model, the depth being
  // measured per column), and the rounding of every block operation that follows, carried along with it.
  std::vector<Mag> row_err;
  double rows_rel = 0;         // the relative size of the first of these terms, for the report
  double tri_cond = 0;         // Gram-Schmidt: log2 of || |R| |R^-1| ||_F (0 with the exact products)
  // ---- how far the numbers that a reader hands on are from the numbers of the FILE ----
  // Entry a of block j is the affine function  c_ja + (B_j G_j Abar_j)_a . y  of the free variables (G_j: the map
  // from the metric rows to the block's own rows, Ginv; the unit matrix where there is none).  The readers hold these
  // numbers rounded, and after an elimination (the equalities of a native file, the normalisation of a matrix file,
  // the equalities that pairs of opposite blocks state) or a block reduction they are no longer the numbers of the
  // file to one rounding: a coefficient that is what is left of two terms of size 1e209 is known to 1e209 2^-prec,
  // whatever its own size.  The readers know these bounds (src/cone.hpp carries one with every number it derives)
  // and must not keep them to themselves: a certificate that counts a model instead, 2^(depth - prec) of each row,
  // "certifies" a bound of 1 for an optimum of 101.  They are handed on here, as the readers have them:
  //   err_row   m x n, column-major like Q: ceil(log2) of a bound on |Abar_ik - what the file gives for it|
  //             (ERR_EXACT: the number is exactly the file's).  Native files, whose B and G are exact.
  //   err_ent   ptot x n, entry by entry: the same for |(B G Abar)_ak - the file's entry a, coefficient of variable k|.
  //             Matrix files: what the block reduction leaves of the entries of the file, measured after it
  //             (pmp::reduce_block), whatever that reduction did or dropped.
  //   c_err     ptot: for the constants c.
  //   b_err, obj_const_err: for the objective of the file in the free variables (n numbers and the constant).
  // precondition() turns the first two into bounds in the solver's variables and frees them:
  //   row_err   (above) now holds, for each row, the bound of the routine that made the change of variables PLUS
  //             sum_k 2^err_row[i][k] tau_k, carried through the block operations;
  //   row_in    the second part alone (what the reader handed on), for the report;
  //   ent_err   ptot: per packed entry, a bound on the 2-norm of what that entry, as a linear function of the solver's
  //             variables, differs from the file's by, beyond what row_err says of its rows: sum_k 2^err_ent[a][k] tau_k,
  //             and the rounding of the operations that bring the blocks to unit size in what they do to B;
  //   c_err     carried through the same operations;
  //   tau       n: the 2-norm of row k of Tp (of Rp^-1): an error d in the coefficient of variable k of the file is an
  //             error of at most d tau_k, in the 2-norm, in the solver's variables (rows and objective alike);
  //   kappa     sqrt(n) times the Frobenius norm of Rp with column k scaled by tau_k: the rounding of y = Tp yt (of
  //             Rp y = yt) moves the point of the solver's variables that y stands for by at most
  //             2 (n + 2) 2^-prec kappa |yt|.
  static constexpr int32_t ERR_EXACT = INT32_MIN;
  std::vector<int32_t> err_row, err_ent;
  std::vector<Mag> c_err, b_err;
  Mag obj_const_err;
  std::vector<Mag> row_in, ent_err, tau;
  Mag kappa;
  // matrix files: the block whose reduction leaves the largest part of an entry (relative to that entry) and that
  // part as an exponent of two; -1: no block was reduced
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
struct Cur { const char* p; const char* e; const char* base; };

[[noreturn]] inline void fail(const Cur& c, const char* msg) {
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
  while (c.p < c.e && *c.p != '"') { if (*c.p == '\\') ++c.p; ++c.p; }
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
// A number of the file into x, rounded to nearest at the precision of x.  Returns whether that rounding
// changed it: where a sign is decided (a constant block, the final check) the number then carries a
// bound on its error.  (mpfr_set_str, which this replaces, is the same conversion and does not say.)
inline bool set_span(Mp& x, Span s, std::string& buf) {
  buf.assign(s.p, s.len);
  char* end;
  const int inexact = mpfr_strtofr(x.v, buf.c_str(), &end, 10, MPFR_RNDN);
  if (buf.empty() || *end != '\0' || !mpfr_number_p(x.v)) {   // also rejects nan / inf
    fprintf(stderr, "PMP parse error: bad number '%s'\n", buf.c_str());
    end_now(1);
  }
  return inexact != 0;
}
// the same as a Ball: the number with the bound on the error of its conversion
inline Ball ball_span(Span s, std::string& buf) {
  Ball b;
  ball_rounded(b, set_span(b.v, s, buf));
  return b;
}
// Is this number of the file zero?  Asked of the coefficients of degree one and above, which must all be
// zero in a file that this program reads.  Decided on the number itself: asked of a double, 1e-400 is
// zero and so is text that is no number, and a file of degree one with such coefficients would be read as one
// of degree zero, to the end and to "certified".
inline bool span_is_zero(Span s) {
  Mp x;
  std::string buf;
  const bool rounded = set_span(x, s, buf);
  return mpfr_zero_p(x.v) && !rounded;   // (a zero that was rounded is a number too small to hold: not zero)
}

// Is a symmetric d x d matrix positive semidefinite?  +1 it is, -1 it is not, 0 the precision does not
// decide.  The answer is that of sm::psd_sign, which eliminates with a bound on the error of every
// number and judges a block on its own scale.  sm::min_eig, which this replaces wherever a sign decides
// a verdict, stops its sweeps relative to the largest diagonal entry: it took [[1e300, 2], [2, 1e-300]],
// of determinant -3, for positive, and an infeasible matrix file ended "certified".
// M: the matrix, packed (destroyed).  *rel: the smallest pivot met, or the entry that decided, divided
// by the largest diagonal entry: a slack on the scale of the block.  Negative whenever the answer is -1.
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

// A lower bound on the smallest eigenvalue of a symmetric d x d matrix known to within balls (packed): true, and
// *lo > 0 is at most the smallest eigenvalue of EVERY matrix inside the balls; false if none could be established
// (the matrix is not positive definite, or not far enough above the rounding to show it).
// An estimate comes from the centres: 1 / tr(X^-1) is at most the smallest eigenvalue and at least a d-th of it
// (the trace of the inverse is the sum of the inverse eigenvalues).  The proof is the elimination of sm::psd_sign
// on X - tau, with tau half the estimate, a quarter, ... : if every matrix inside the balls of X - tau is positive
// semidefinite, tau is a floor.  Nothing is taken from the estimate but the value to try.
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
  const char* begin = nullptr;   // where the block stands in the file
  std::vector<Span> ent;         // lower triangle, packed order, nz spans per entry
  // [sdpb-out]
  // the keys of the block other than "polynomials", each with the text of its value: the sample scaling
  // of SDPB is in them (src/sdpb_out.hpp)
  std::vector<std::pair<Span, Span>> keys;
  // [sdpb-out]
};
struct RedBlock {
  int d = 0, r = 0;
  bool bounding = false;   // has a constant-trace frame (see reduce_block): its rows define the metric
  long orig = -1;          // index of the block in the input file
  std::vector<Mp> Ginv;    // r x r: (block rows) = Ginv (metric rows), bounding blocks only
  std::vector<Mp> Abar;    // r x n
  std::vector<Mp> B;       // p x r
  std::vector<Mp> c;       // p
  // A 1 x 1 block, for the search of pairs of opposite blocks: the signature of its numbers and its side (0: none).
  unsigned long long sig = 0;
  int side = 0;
  // Set by BlockHook::substitute for a block that the equalities of such pairs reach:
  //   settled  +1  it does not depend on the variables any more, and it holds;  +2  the same for a 1 x 1 block that vanishes
  //            there (it repeats an equality: on the boundary of its cone);  +3  one of the two blocks of a pair;
  //            -1  it does not depend on the variables any more, and it does not hold
  //   refused  not empty: the run must stop, with this message
  int settled = 0;
  std::string refused;
  // For the certificate (HiProblem::err_ent, c_err): per entry and variable, a bound on what B G Abar differs from the
  // entry of the file by, as an exponent (p x n; empty if the block does not depend on the variables), and a bound on
  // each constant.  red_bits: the largest of these bounds relative to the size of its row, as an exponent of two.
  std::vector<int32_t> err;
  std::vector<Mag> cerr;
  long red_bits = LONG_MIN;
};

// Two opposite 1 x 1 blocks state an equality, which is eliminated before the blocks are reduced.  The search for such
// pairs, the solution of their equalities and the substitution are with the exact arithmetic of the readers, in
// src/cone.hpp ("matrix files: two opposite 1 x 1 blocks"); this is what reduce_block and read_blocks know of them.
struct BlockHook {
  virtual ~BlockHook() {}
  // the variables that are left
  virtual int columns() const = 0;
  // Block `number` of the file, its entries as functions of the free variables of the file: constants c (p of them) and
  // coefficients A (p x n).  On return A has columns() columns, and out.settled or out.refused may be set.
  // cerr, Aerr: the bounds on c and A against the numbers of the file, on entry and on return (see HiProblem::err_ent).
  virtual void substitute(long number, const RawBlock& rb, int nz, int inorm, std::vector<Mp>& c, std::vector<Mp>& A, int& n, RedBlock& out,
                          std::vector<Mag>& cerr, std::vector<Mag>& Aerr) const = 0;
};
// what read_blocks keeps of a 1 x 1 block for that search
struct Single {
  long number;          // its number in the file
  size_t offset;        // where it stands in the file: the byte at which it begins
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
              if (!span_is_zero(hi)) fail(c, "polynomial of degree > 0: only degree-0 (sampled) programs are supported");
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
  // [sdpb-out]
  rb.keys.clear();
  // [sdpb-out]
  while (true) {
    Span k = str(c);
    expect(c, ':');
    if (key_is(k, "polynomials")) { parse_matrix(c, rb, nz); got = true; }
    // [sdpb-out] (any other key is kept with the text of its value)
    else {
      ws(c);
      const char* value = c.p;
      skip(c);
      rb.keys.push_back({k, Span{value, (int)std::min<long>((long)(c.p - value), INT_MAX)}});
    }
    // [sdpb-out]
    if (peek(c, ',')) { ++c.p; continue; }
    expect(c, '}');
    break;
  }
  if (!got) fail(c, "block without \"polynomials\"");
}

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

// ---- a coefficient that the substitution of the normalisation leaves in doubt ------------------------------------
// With a normalisation that is not a unit vector a coefficient of a block, and of the objective, is
// e_k - n_k (e_i / n_i), computed in rounded numbers with a bound on its error (i: the variable that the normalisation
// fixes).  Where the two terms cancel, what comes out can be the rounding of the terms and not the number of the file:
// zero for a coefficient that is 1e-240, or 1e-231 for one that is zero.  A block whose coefficients all come out as
// zero would then be taken for one that does not depend on the variables, and a file with a feasible point be called
// infeasible on the sign of its constant.  A coefficient that does not stand DOUBT_BITS above its bound is therefore
// computed again from the decimal numbers of the file, in fractions: it is then zero exactly, or the number of the
// file rounded once.  Where the fractions are not to be had the run stops: nothing is concluded from such a number.

// A decimal number of the file as a fraction: a sign, digits with an optional point, an optional exponent.  false if
// the text has another form, or an exponent beyond `reach` in size (the fraction would have that many digits).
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
// Is a number that was computed with the bound `bound` in doubt: zero under a bound that is not zero, or not
// DOUBT_BITS above its bound?
inline bool in_doubt(const Mp& v, const Mag& bound) {
  if (bound.m == 0) return false;
  return mpfr_zero_p(v.v) || cmp_abs(v, mag_shift(bound, DOUBT_BITS)) < 0;
}

// Reduce one block (see the header comment).  tolbits: a row whose residual
// norm is below 2^-tolbits times the largest row norm counts as dependent.
// hook, number: see BlockHook; `number` is the number of the block in the file.
// nrm_text: the numbers of the normalisation as the file writes them (for exact_reduced, above).
// may_bound: the block is asked whether it bounds the variables ("Metric frame", below).  false: it is not asked, and is
// handed on by its own rows, as a block that does not bound them is.  (Only the second attempt of the driver on a
// matrix file reads that way: src/main.cpp, "the second attempt".)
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
  // What each number that is formed here can differ by from what the file says (HiProblem::err_ent).  A number of
  // the file is rounded once when it is read, by at most u = 2^-prec of itself.  With a normalisation that is not a
  // unit vector the constant is a quotient of two such numbers (three roundings), and a coefficient is
  // e_k - n_k (e / n): the rounding of e_k and of the result, and five roundings of the product that was taken off.
  // That product can be far larger than what is left: then the bound says so, where the number itself does not.
  std::vector<Mag> Aerr((size_t)p * n), cerr(p);
  const Mag u = mag_2exp(-(long)Mp::prec);
  // A 1 x 1 block is an inequality.  Its signature: of its row, the numbers of the variables that are free, when the
  // normalisation is a unit vector (the number of the variable it fixes is the constant); of all its numbers otherwise.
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
          // (what is left of two terms that cancel: from the numbers of the file, in fractions)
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
  Mp maxn(0);
  for (int a = 0; a < p; ++a) {
    Mp v = dot_k(&A[(size_t)a * n], &A[(size_t)a * n], n);
    if (v > maxn) maxn = v;
  }
  if (mpfr_zero_p(maxn.v)) { out.r = 0; return; }
  out.cerr = cerr;
  if (p == 1) {
    out.r = 1;
    out.err.resize(n);
    for (int k = 0; k < n; ++k) out.err[k] = err_exp(Aerr[k]);
    out.Abar = std::move(A);
    out.B.assign(1, Mp(1));
    return;
  }
  // (the entries as they stand, before the reduction works on them in place: it is measured against these at the end)
  const std::vector<Mp> A0 = A;
  // The rows (matrix entries as functions of y) can differ in size by hundreds of
  // orders of magnitude within one block (a unitarity block of spin 26 near
  // threshold has |Re f| ~ 1e-170 and |Im f| ~ 1e-340) and a diagonal congruence
  // changes their relative size at will.  Linear dependence must therefore be
  // judged on the DIRECTIONS of the rows: normalise each row first.
  std::vector<Mp> sig(p);
  for (int a = 0; a < p; ++a) {
    Mp v = dot_k(&A[(size_t)a * n], &A[(size_t)a * n], n);
    if (mpfr_zero_p(v.v)) continue;
    sig[a] = sqrt(v);
    Mp inv = Mp(1) / sig[a];
    for (int k = 0; k < n; ++k) mpfr_mul(A[(size_t)a * n + k].v, A[(size_t)a * n + k].v, inv.v, MPFR_RNDN);
  }
  Mp thr(1);
  mpfr_mul_2si(thr.v, thr.v, -2 * tolbits, MPFR_RNDN);
  std::vector<Mp> Qr((size_t)p * n), coef((size_t)p * p);
  int r = 0;
  for (int step = 0; step < p; ++step) {
    // Rank is judged on directions (normalised residual above the threshold), but
    // among the rows that qualify the pivot is the one largest in ORIGINAL size:
    // each column of coef is then dominated by its own pivot row and the Gram
    // matrix below stays well conditioned (with unit rows the order would be
    // decided by rounding).
    int best = -1;
    Mp bn(0), bsize(0);
    for (int a = 0; a < p; ++a) {
      Mp v = dot_k(&A[(size_t)a * n], &A[(size_t)a * n], n);
      if (!(v > thr)) continue;
      Mp sz = v * sig[a] * sig[a];
      if (best < 0 || sz > bsize) { bsize = sz; bn = v; best = a; }
    }
    if (best < 0) break;
    Mp inv = Mp(1) / sqrt(bn);
    for (int k = 0; k < n; ++k) Qr[(size_t)r * n + k] = A[(size_t)best * n + k] * inv;
    for (int a = 0; a < p; ++a) {
      Mp cf = dot_k(&A[(size_t)a * n], &Qr[(size_t)r * n], n);
      coef[(size_t)a * p + r] = cf;
      axpy_k(-cf, &Qr[(size_t)r * n], &A[(size_t)a * n], n);
    }
    ++r;
  }
  for (int a = 0; a < p; ++a)   // undo the row normalisation in the coefficients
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
    // (not an error of the program: the entries of the block are independent only to the last digits of --prec)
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

  // Metric frame.  If a positive definite G is orthogonal (trace inner product) to
  // every coefficient matrix of the block, then <G, S(y)> = <G, C> is constant: the
  // block bounds the amplitude.  With G = T T^T the congruent block T^T S T has
  // constant trace, so all its entries are bounded: it is the disc |S| <= 1 written
  // as [[1 + Re S, Im S], [Im S, 1 - Re S]].  The rows of the block in THAT frame
  // (naturally normalised) are what the change of variables is built from: they are
  // bounded on the feasible set whatever diagonal equilibration was applied upstream.
  // The block itself stays in its own frame, where a small slack is stored as a small
  // number rather than as a difference of numbers of order one.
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
    // G must be positive definite and tau positive by a margin: a pivot or a tau at
    // the level of the rounding (2^-prec/2 of the natural size) means "singular" or
    // "zero", i.e. the block does not bound the amplitude.
    Mp margin, gtr(0), cn2(0), gn2(0);
    mpfr_set_ui_2exp(margin.v, 1, -(long)Mp::prec / 2, MPFR_RNDN);
    for (int i = 0; i < d; ++i) gtr += G[(size_t)i * d + i];
    for (int a = 0; a < p; ++a) { cn2 += out.c[a] * out.c[a]; gn2 += g[a] * g[a]; }
    // G is the identity minus its projection on the coefficient matrices.  When the
    // identity lies in their span (a block of "positivity" type, such as M(y) >= 0
    // with equal diagonal entries) G is zero and what is left is rounding noise,
    // which can be positive definite by chance: G must have a size comparable with
    // the identity it came from.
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
  for (int q = 0; q < r; ++q)
    for (int k = 0; k < n; ++k) {
      Mp acc(0);
      for (int q2 = q; q2 < r; ++q2) acc += Lr[(size_t)q2 * r + q] * Qr[(size_t)q2 * n + k];
      out.Abar[(size_t)q * n + k] = acc;
    }
  if (out.bounding) {
    // Ginv = U U_m^{-1}  (upper triangular): block rows = Ginv * metric rows
    out.Ginv.assign((size_t)r * r, Mp());
    for (int a = 0; a < r; ++a)
      for (int q = a; q < r; ++q) {
        // (Ginv U_m)[a][q] = U[a][q]  ->  Ginv[a][q] = (U[a][q] - sum_{t<q} Ginv[a][t] U_m[t][q]) / U_m[q][q]
        Mp sacc = L[(size_t)q * r + a];
        for (int t = a; t < q; ++t) sacc -= out.Ginv[(size_t)a * r + t] * Lm[(size_t)q * r + t];
        out.Ginv[(size_t)a * r + q] = sacc / Lm[(size_t)q * r + q];
      }
  }
  // ---- what the reduction has left of the entries of the file (HiProblem::err_ent) ----
  // The block that is handed on is c + B (G Abar y).  Its entries as functions of y, B G Abar, are compared here with
  // the entries as they stood before the reduction, A0, number by number: whatever the reduction did (a row that it
  // took for dependent on the others and dropped, the rounding of its orthogonalisation and of its two triangular
  // factors) is in that difference, and nothing has to be known about how it came to be.  (The threshold of the
  // reduction, 2^-tolbits on the direction of a row, drops what lies below it without a word: uncounted, the block
  // [[1 + y1, y1 + 1e-80 y2], [., 1 + y1]] loses its y2, and with y2 at 1e85 a run ends "certified" at -99999.5
  // for an optimum of -49999.5.)  The difference is evaluated at --prec bits with the rounding of its own evaluation
  // counted: 2 r + 3 operations on terms of size |A0| + |B| |G| |Abar|.
  {
    const std::vector<Mp>* rows = &out.Abar;
    std::vector<Mp> GA;
    std::vector<Mag> aGA((size_t)r * n);
    if (out.bounding) {
      GA.assign((size_t)r * n, Mp());
      for (int a = 0; a < r; ++a)
        for (int k = 0; k < n; ++k) {
          Mp acc(0);
          Mag ma;
          for (int q = a; q < r; ++q) {
            acc += out.Ginv[(size_t)a * r + q] * out.Abar[(size_t)q * n + k];
            ma = ma + mag_top(out.Ginv[(size_t)a * r + q]) * mag_top(out.Abar[(size_t)q * n + k]);
          }
          GA[(size_t)a * n + k] = acc;
          aGA[(size_t)a * n + k] = ma;
        }
      rows = &GA;
    } else
      for (size_t i = 0; i < (size_t)r * n; ++i) aGA[i] = mag_top(out.Abar[i]);
    std::vector<Mag> aB((size_t)p * r);
    for (size_t i = 0; i < (size_t)p * r; ++i) aB[i] = mag_top(out.B[i]);
    out.err.assign((size_t)p * n, HiProblem::ERR_EXACT);
    const double ops = 2.0 * r + 4.0;
    Mp acc;
    for (int a = 0; a < p; ++a) {
      long top_left = LONG_MIN, top_row = LONG_MIN;   // exponents of the largest part that is left, and of the largest number of the entry
      for (int k = 0; k < n; ++k) {
        acc = A0[(size_t)a * n + k];
        Mag terms = mag_top(acc);
        if (mpfr_regular_p(acc.v)) top_row = std::max(top_row, (long)mpfr_get_exp(acc.v));
        for (int q = 0; q < r; ++q) {
          const Mp& bq = out.B[(size_t)a * r + q];
          if (mpfr_zero_p(bq.v)) continue;
          acc -= bq * (*rows)[(size_t)q * n + k];
          terms = terms + aB[(size_t)a * r + q] * aGA[(size_t)q * n + k];
        }
        if (mpfr_regular_p(acc.v)) top_left = std::max(top_left, (long)mpfr_get_exp(acc.v));
        const Mag left = mag_top(acc);
        out.err[(size_t)a * n + k] = err_exp(left + terms * u * ops + Aerr[(size_t)a * n + k]);
      }
      if (top_left != LONG_MIN && top_row != LONG_MIN) out.red_bits = std::max(out.red_bits, top_left - top_row);
    }
  }
}

// Read a PMP JSON file into reduced form (not yet preconditioned).
// again: the file is read a second time because precondition() wants its rows back (see there);
// nothing that the first reading printed is printed once more.
// This is one pass over the file.  The reader that the driver calls is pmp::read, in src/cone.hpp: this pass, the search
// for pairs of opposite 1 x 1 blocks among `singles` (if asked for: every 1 x 1 block that depends on a variable), and,
// if there are any, a second pass with `hook`, which substitutes the equalities that they state.
// may_bound: whether a block may be taken for bounding (see reduce_block); if not, P.nblk_metric and P.m_metric come out
// as zero, and the inner product of the change of variables is over all rows.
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
  Cur c{data, data + size, data};
  expect(c, '{');
  while (true) {
    Span k = str(c);
    expect(c, ':');
    if (key_is(k, "objective")) parse_num_array(c, objS);
    else if (key_is(k, "normalization")) parse_num_array(c, nrmS);
    else if (key_is(k, "PositiveMatrixWithPrefactorArray")) { ws(c); blocks_begin = c.p; skip(c); }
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
  const int nz = (int)objS.size(), n = hook ? hook->columns() : nz - 1;   // (n: the variables that are left)
  P.nz = nz;
  P.n = n;
  std::string buf;
  std::vector<Mp> obj(nz), nrm(nz);
  for (int k = 0; k < nz; ++k) { set_span(obj[k], objS[k], buf); set_span(nrm[k], nrmS[k], buf); }
  // eliminate the variable with the largest normalization component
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
  // (the objective with the bound on each of its numbers, as the entries of the blocks have theirs: reduce_block)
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
        // (a coefficient that is what two terms leave when they cancel: from the numbers of the file, in fractions, where
        // these are to be had; otherwise it keeps its bound, which the certificate counts.  See exact_reduced.)
        if (in_doubt(P.b.back(), bound)) {
          const int exact = exact_reduced(objS[k], nrmS[k], objS[inorm], nrmS[inorm], P.b.back());
          if (exact == 1) bound = Mag();
          else if (exact == 2) bound = mag_up(P.b.back()) * u;
        }
      }
      P.b_err.push_back(bound);
    }
  }

  std::vector<RedBlock> kept;   // reduced blocks that depend on y
  long refused = -1;            // a block that the substitution of the hook cannot take, and why
  std::string refused_msg;
  const int BATCH = 512;
  std::vector<RawBlock> batch(BATCH);
  Cur bc{blocks_begin, data + size, data};
  expect(bc, '[');
  bool done = peek(bc, ']');
  long nraw = 0;
  while (!done) {
    int nb = 0;
    while (nb < BATCH && !done) {
      parse_block(bc, batch[nb++], nz);
      if (peek(bc, ',')) ++bc.p;
      else { expect(bc, ']'); done = true; }
    }
    std::vector<RedBlock> red(nb);
#pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < nb; ++i) reduce_block(batch[i], nz, inorm, nrm, P.unit_norm, tolbits, red[i], hook, nraw + i, &nrmS, may_bound);
    for (int i = 0; i < nb; ++i) {
      RedBlock& rb = red[i];
      rb.orig = nraw;
      ++nraw;
      if (singles && rb.side) singles->push_back(Single{rb.orig, (size_t)(batch[i].begin - data), rb.sig, rb.side});
      if (!rb.refused.empty()) {   // (the first such block of the file: the same at every run)
        if (refused < 0) { refused = rb.orig; refused_msg = rb.refused; }
        continue;
      }
      if (rb.settled) {
        // Decided where the equalities of the pairs were substituted, on the numbers of the file (BlockHook).  The two
        // blocks of a pair are not constraints any more; a 1 x 1 block that vanishes where they hold is handed to the
        // final check, which judges it as an equality (OnBoundary: `line` is the number of the block).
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
        // A block that does not depend on y just has to be positive semidefinite.  It is the matrix of
        // the eliminated variable divided by its normalisation, of which only the sign matters here:
        // the numbers are taken as the file has them, each with the rounding of its conversion.  (With
        // a normalisation that is not a unit vector, "does not depend on y" is decided on the numbers of
        // the file, in fractions, wherever the rounded substitution leaves a coefficient in doubt: see
        // exact_reduced.  The final check evaluates every block of the file at the y that is written,
        // this one included.)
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
  for (size_t i = 0; i < kept.size(); ++i)
    if (!kept[i].bounding) order.push_back((long)i);
  for (long oi = 0; oi < (long)order.size(); ++oi) {
    RedBlock& rb = kept[order[oi]];
    P.d.push_back(rb.d);
    P.orig.push_back(rb.orig);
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
  P.Q.resize((size_t)m * n);
  // the bounds on the entries and on the constants, block by block in the order of P (HiProblem::err_ent, c_err)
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

// ---- the change of variables, as the rest of the program sees it ---------------------------------
// The solver's variables are yt = Rp y (y: the free variables of the file).  precondition() holds
// Rp or its inverse Tp, never both (HiProblem::basis): each of the three maps below is a product
// with the one and a triangular solve with the other.  On both routes the error is of the order of
// 2^(depth - prec) relative to the result,
// depth being the cancellation depth of the basis:
// the same rounding in a different place.

// yt = Rp y: a product with Rp, or the solution of Tp yt = y by back substitution.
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
// y = Rp^-1 yt, the free variables of the file: the solution of Rp y = yt by back substitution,
// or a product with Tp.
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
// bt = Rp^-T b, an objective in the solver's variables (b.y = bt.yt): the solution of
// Rp^T bt = b by forward substitution, or a product with the transpose of Tp.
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
// A bound on the 2-norm of what rounding has done to bt = objective_to_solver(P, b), for the certificate of the
// driver.  With Tp, bt_k is a sum of at most n products T_lk b_l, each rounded to nearest, and so is every partial
// sum: off by at most (n + 2) 2^-prec times the sum of |T_lk| |b_l|.  With Rp, forward substitution: the computed bt
// solves (Rp + dR)^T bt = b exactly for some |dR| <= (n + 1) 2^-prec |Rp| (to first order), so it differs from the
// solution by at most that factor times |Rp^-T| |Rp^T| |bt|, which is at most || |R| |R^-1| ||_F |bt| in the 2-norm
// (the norm that precondition() has measured: HiProblem::tri_cond).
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
// What the bounds of a reader on the numbers of an objective (one per free variable: HiProblem::b_err) are in the
// solver's variables: bt = Tp^T b, so an error d in b_k moves bt by d times row k of Tp, at most d tau_k in the 2-norm.
inline Mp objective_input_error(const HiProblem& P, const std::vector<Mag>& b_err) {
  Mag acc;
  for (int k = 0; k < P.n && k < (int)b_err.size() && k < (int)P.tau.size(); ++k) acc = acc + b_err[k] * P.tau[k];
  return mag_mp(acc);
}
// The solver's variables are divided by 2^shift (a scale common to all constraints, see Scales):
// they are then (Rp / 2^shift) y, so Rp is divided by 2^shift and its inverse Tp multiplied by it.
// (Exact: a change of exponent.  The rows Q are multiplied by 2^shift by the caller.)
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

// ---- which route computes the change of variables (--ortho) -----------------------------------
// The fast routine (src/ortho_modular.hpp) returns rows of Q that are the product of the rows of
// the file with Tp to 2^-ROW_BITS of each row's norm (2^-261), whatever --prec is; Gram-Schmidt
// at --prec bits leaves about 2^-(prec - depth).  The y that is written is checked against the
// file at --prec bits in either case, so no verdict depends on this.  What does: the slacks and
// the residual of the multiplier equation that the iteration sees are those of the rows it
// holds, and they differ from those of the file by 2^-261 times the row, times the size of yt
// (of the multiplier).  A tolerance below that could be "reached" and mean nothing.  The rule:
// the fast routine is used only if 2^-261 is at least ORTHO_MARGIN_BITS = 40 bits below the
// tightest tolerance asked of the solve, the smaller of --gap and --feas, that is for
// tolerances down to 2^-221 = 3.0e-67 (--gap 1e-60 passes, 1e-75 does not).  The 40 bits are
// for the sizes of yt and of the multipliers, which the rule cannot know in advance.
// It is a rule on the tolerances and not on the precisions of --work: an entry that iterates
// at more bits than Q carries (mp512) works on well-defined numbers, the rows as they are held,
// and its extra digits serve only to reach the tolerance, which the rule has bounded.
constexpr int ORTHO_MARGIN_BITS = 40;
inline double ortho_tightest_tolerance() { return std::ldexp(1.0, -(ortho_modular::ROW_BITS - ORTHO_MARGIN_BITS)); }
inline bool ortho_fast_allowed(double tol) { return tol >= ortho_tightest_tolerance(); }   // (false for a NaN)
//
// A second rule, on the scales of the file.  The fast routine keeps Tp with 72 bits after the
// binary point of columns scaled to unit size, and its rows come out orthonormal to 2^-70
// (measured; what it checks before it returns is 2^-ORTH_BITS = 2^-41).  Seen from the variables
// of Gram-Schmidt, each of its variables carries a little of every other, with weights of that
// size: an entry of the triangular matrix that is exactly zero there is +-2^-72 here.  Take a
// constraint with rows of size r and constants of size c in the new variables, so that it bounds
// its own directions at c / r, and a variable that ranges over rho, which the constraint does
// not see: the mixing adds to the constraint a term of size r 2^-70 rho, that is 2^-70 times
// rho / (c / r) of its constants.  While all the scales of a file (the c / r of its constraints,
// the ranges they leave to the variables) lie within 2^Scales::FAST = 2^40 of each other, this
// term is at most 2^-30 of the constants of every constraint, and below them even at the 2^-41
// that the routine guarantees: a small part of the problem as the iteration holds it, which
// cancels nothing.  At 2^70 it is as large as the constraint, and every bit beyond that is a
// bit that double-double loses of its 106.  Measured on small files with one record written at
// another scale than the rest: the fast route solves them up to a factor 2^106 (1e32), and
// from 2^113 (1e34) on it ends "NOT converged" where Gram-Schmidt, whose zeros are exact,
// still solves (up to 1e45).
// The rule: after the fast routine has returned, the sizes that the iteration is going to see
// are measured, before any common scale is removed (Scales).  Each of them shows a scale: the
// ratio of the constants of a block to its rows (lo, hi), the scale that a block shows (scale),
// the range that the weakest column leaves to its direction (1 / weak), the range that the
// constraints with constants leave to the direction they bound least (1 / loose), the largest
// row (1 / strong); the unit of the new variables is one more.  If the largest and the smallest
// of these lie more than 2^40 apart (far_apart() below), the result is not used.
// precondition() returns rows_again, the driver reads the file once more (the routine has
// overwritten the rows, and a second copy of them would cost as much memory again), and
// Gram-Schmidt runs on the rows of the file, exactly as with --ortho gs.  --ortho fast keeps
// the result, and the report says that the scales are beyond what it is safe for.  On
// bootstrap files of one amplitude these scales were found between 2^-6 and 2^12: the
// smallest is the scale that a block shows, the largest the range of the direction that is
// bounded least (2^10 to 2^12, the larger for a file with its rows in their own units).
static_assert(Scales::FAST < ortho_modular::ORTH_BITS, "the scales allowed to the fast route must stay below what it guarantees of its rows");
static_assert(Scales::FAST < Scales::AGREE, "a file from which a common scale is removed is one that the fast route leaves to Gram-Schmidt");
inline Apart far_apart(const Scales& S) {
  using End = Apart::End;
  Apart a;
  const long F = Scales::FAST;
  const bool scaled = S.shown && S.scale != LONG_MIN, columns = S.weak_block >= 0;
  auto ratio = [](long bits, long block) { return bits >= 0 ? End{Apart::constants, bits, block} : End{Apart::rows, -bits, block}; };
  // One measure that is too far from the unit by itself: a scale of the whole file first, then
  // the record that stands apart by the ratio of its block, which does not depend on the axes
  // (and, for comparison, the block at the other end).  The columns come last: a weak column of
  // the fast route can be the mixing itself, and the block it names another one.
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

// [keep-beyond]
// ---- the larger limit: exact products kept beyond their first limit ------------------------------------------------
// Nothing below is used unless the driver calls precondition() with OrthoChoice::keep (an eligible run: src/main.cpp,
// "exact products kept beyond their first limit").
// The limit of 2^40 of the second rule (the first limit) is not a property of the files.  It is what the fast routine
// can show of its own result with a product in double precision: columns orthonormal to 2^-41, entry by entry.  The
// rule keeps the spread of the scales one bit below that, so that the mixing of the variables, of which 2^-41 is all
// that is known, stays below the constants of every constraint.  The same number bounds what the scales measured on
// these rows are worth: a column cannot look weaker than the mixing makes it, so a spread that is measured beyond the
// mixing can be the mixing itself, and the spread of the file anything above it.  Hence the limit cannot simply be
// raised: beyond the mixing that is KNOWN, nothing that is measured on these rows is the file's.
// What can be done is to know the mixing better.  The product of the rows with themselves is formed once more, in
// double-double, by the blocked product of the Schur complement (src/syrk_tiles.hpp), in slabs of rows.  Its error is
// bounded entry by entry, (1243 + 3 r / 32) 2^-106 sqrt(S_kk S_ll) for a slab of r rows, to which the rounding of the
// rows to double-double and the sums over the slabs add a few units of 2^-106: the measure sees a deviation down to
// about 2^-95.  Let E = Q^T Q - 1 and M the upper triangular matrix with M^T M = 1 + E, which takes the variables of
// these rows to variables in which the columns are orthonormal (those of Gram-Schmidt on the same file): M = 1 + F
// with F the upper triangle of E to first order, half its diagonal included.  A row q of a constraint is, in these
// variables, q M; what the mixing adds to its entry in column l is sum_k q_k F_kl, at most |q| times the 2-norm of
// column l of E.  So with
//     mix = the largest 2-norm of a column of E, the measure plus what it cannot see (RowMixing::col),
// a constraint with rows of size r and constants of size c gets, from a variable that ranges over rho, a term of at
// most r mix rho: mix rho / (c / r) of its constants, and at most mix 2^spread for the two ends of the scales that
// were measured.  The rule:
//     the exact products are kept beyond the first limit if   spread <= L = floor(-log2 mix) - ORTHO_KEEP_MARGIN
// (far_apart_within(S, L) finds nothing): the term is then at most 2^-ORTHO_KEEP_MARGIN of the constants of every
// constraint, and the weights that were measured are those of the file to that fraction of themselves.  The 3 bits are
// for the measures of Scales, which are read from exponents.  This is the first limit with 2^-41 replaced by what
// was measured for the file at hand.  A scale that the whole file shows (Apart::common) is still compared with 2^40.
// With 72 bits after the binary point of the triangular matrix the entries of E come out near 2^-70 and mix at 2^-66
// to 2^-72: a limit of 2^63 to 2^69.  Where that does not suffice and a limit of 2^87 to 2^91 would, the driver reads
// the file again and the fast routine computes with 120 bits there (ortho_modular::Call::t_digits = 5): another
// triangular matrix and other rows, verified by the routine in the same way; the mixing is then below what the
// double-double product sees, and the limit is that of a measure that sees nothing (row_mixing_floor).
// What stands behind this rule, and is not in this file: the result is kept beyond the first limit only if no entry of
// its triangular matrix that must be zero came out different from zero (keep_cost_ok); only in a run that asked for a
// gap of 1e-30 or larger under the rule of the certificate; and only in a first attempt behind which the program can
// start a second one, which keeps the exact products within the first limit alone (src/main.cpp).  The measure and the
// count decide the route and nothing else: the certificate takes from the exact products what it always took, the two
// numbers that the fast routine itself establishes of the result that is kept (ROW_BITS, ORTH_BITS).
constexpr long ORTHO_KEEP_MARGIN = 3;
constexpr int ORTHO_KEEP_WIDE_DIGITS = 5;   // the digits of 24 bits of the triangular matrix in a second computation: 120 bits

// The two ends of the scales of a file: the scale farthest above the unit of the new variables and the one farthest
// below it, each with the measure of Scales that shows it and its block, in bits (0, with no measure: nothing lies on
// that side of the unit).  Their sum is the spread of the scales, the number that the rule compares with its limit.
// (The statements are those of the last branch of far_apart().)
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
// far_apart() with the limit as an argument: how far apart, in bits, the scales may lie.  Its statements are those of
// far_apart() with the limit in the place of Scales::FAST in six tests; with limit = Scales::FAST it finds what
// far_apart() finds.  (precondition() calls it only with a limit that was measured, after far_apart() has found
// something: far_apart() itself stands where it always stood.)
// A scale that the whole file shows is compared with Scales::FAST whatever the limit: the larger limit is about scales
// that differ within a file, and a file from which a common scale is removed (beyond 2^Scales::AGREE) must stay with
// Gram-Schmidt, as the second assertion in front of far_apart() says.  What it finds at a limit it finds at every
// smaller one.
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
// The rows of a slab of the measure: at most 64 MB of double-double numbers (and 1024 rows at least); a function of m
// and n alone.
inline long row_mixing_slab(const long m, const int n) {
  return std::min<long>(m, std::max<long>(1024, (long)(((size_t)64 << 20) / ((size_t)16 * (size_t)n))));
}
// What the product cannot see of an entry, in units of sqrt(S_kk S_ll): the bound of the kernel for a slab (the sum
// over the slabs of sqrt(S_kk S_ll) is at most that of the whole, by Cauchy-Schwarz), 2 units for the rounding of the
// two rows to double-double, 4 for each sum of two slabs and for the 1 that is taken off the diagonal; and one per cent
// for the second order.  A function of m and n alone.
inline double row_mixing_unit(const long m, const int n) {
  const long per = row_mixing_slab(m, n), slabs = (m + per - 1) / per;
  return (1243.0 + 3.0 * (double)per / 32.0 + 2.0 + 4.0 * (double)slabs) * 0x1p-106 * 1.01;
}
// What the measure returns for rows whose columns are orthonormal beyond what it sees: sqrt(n) times that unit.
inline double row_mixing_floor(const long m, const int n) { return row_mixing_unit(m, n) * std::sqrt((double)n); }
// Q: m x n, column-major, the rows as the exact products have left them (before any block operation).  Q is read and
// not written; the function writes its own arrays and its result.  Without memory for the arrays (a slab of at most
// 64 MB, and about 48 n^2 bytes for the product and its accumulators), or with `fail` (a test of that case), the
// result is "no measure" (ok is false), as it is when a number of the rows or of the product is not finite.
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
// The limit that a bound `col` on the mixing gives: floor(-log2 col) - ORTHO_KEEP_MARGIN, the whole bits of the bound
// less 3.  (The floor from the exponent of col, not from a logarithm: col = f 2^e with 1/2 <= f < 1, so -log2 col lies
// in (-e, 1 - e], and is 1 - e only for f = 1/2.  col: positive and finite.)
inline long ortho_keep_limit(const double col) {
  int e = 0;
  const double f = std::frexp(col, &e);
  return (f == 0.5 ? 1 - (long)e : -(long)e) - ORTHO_KEEP_MARGIN;
}
// Whether the result of one computation of the exact products may be kept beyond the first limit for what it costs in
// the iteration: only if none of the entries of its triangular matrix that must be zero came out different from zero
// (ortho_modular::structural_zeros; a count that found no memory is -1, and is not zero).  Each such entry puts
// numbers into the rows where those of Gram-Schmidt hold exact zeros, and every stage of multiple precision then pays
// more per step: with a count of zero the rows hold no number in such a place.  The decision stands in this one
// function so that another rule can take its place.
inline bool keep_cost_ok(const ortho_modular::Result& res) { return res.zeros_lost == 0; }
// [keep-beyond]

// The numbers that precondition() can take.  It forms products of two of them: the sums of
// squares of the rows, the squares of the factors that bring a block to unit size, and the
// same once more after a common scale is removed.  The exponents of MPFR end at 2^+-(2^30),
// and a product that leaves that range is a zero or an infinity, which the tests below would
// take for something else: a disc written at 1e-300000000 ended with "no inequality constraint
// depends on it", one at 1e300000000 with "linearly dependent ... (raise --prec)", and with
// the exact products both ended in an internal error.  So a number beyond 2^+-REACH_BITS is
// refused, with its record.  2^+-REACH_BITS, about 1e+-150000000, is the square root of
// MPFR's range less a margin.  The native format documents a narrower range for the numbers
// of a file (README, "Input format"): this test stands behind it, for a matrix file, and
// for what a reader makes of two numbers of a file (a difference that cancels, a row divided
// by a radius).
constexpr long REACH_BITS = 500000000;
static_assert(2 * REACH_BITS + 64 < (1L << 30), "the square of a number within the reach, summed over the rows, must stay inside the exponent range of MPFR");

// What precondition() ends with.
enum class Preconditioned {
  done,          // the problem is ready for the iteration
  rows_again,    // the exact products were computed and are not to be used (P.ortho.apart says why): P is
                 // to be read again and preconditioned with Gram-Schmidt
  out_of_reach   // a number is beyond 2^+-REACH_BITS (P.reach_block, P.reach_exp); nothing was computed
  // [keep-beyond] (returned only to a caller that set OrthoChoice::keep)
  , rows_again_wider   // the exact products were computed with 72 bits and their limit does not reach the scales of the file,
                       // where that of 120 bits would (P.ortho.keep has the numbers): P is to be read again and
                       // preconditioned with OrthoChoice::wide
};
struct OrthoChoice {
  enum Mode { automatic, fast, gs };
  Mode mode = automatic;   // automatic: the fast routine where it applies and the rule allows it, Gram-Schmidt otherwise
                           // fast: the fast routine, or stop;  gs: Gram-Schmidt
  bool allowed = true;     // ortho_fast_allowed(the tightest of --gap and --feas)
  std::string why_not;     // if !allowed: the reason, for the report
  bool stages = false;     // the stage times of the fast routine on stderr (--verbose)
  // [keep-beyond]
  // keep: this is an eligible run (the driver sets it in one place, and only with mode == automatic): the exact products
  // may be kept beyond their first limit ("the larger limit" above).  With keep false, which is every other run, no
  // statement of precondition() that names keep, wide or fault does anything, and the function is what it always was.
  // wide: the second computation of an eligible run, with 120 bits after the binary point of the triangular matrix; its
  // result is kept beyond the first limit or the function returns rows_again.
  // fault: the developer setting SCONE_KEEP_FAULT (docs/DEVELOPING.md), for the tests: the count or the measure of the
  // first or of the second computation ends as it does without memory, or the second computation gives up, or the
  // program ends after it as it does where the change of variables stops.  (fault_exit acts in the driver.)
  enum Fault { no_fault, fault_exit, fault_count, fault_measure, fault_count2, fault_measure2, fault_giveup2, fault_exit2 };
  bool keep = false;
  bool wide = false;
  Fault fault = no_fault;
  // [keep-beyond]
};
// A residual within RANK_GUARD bits of the roundoff is noise: the column is dependent.
const long RANK_GUARD = 100;
// The precisions that --prec may ask for.  Below RANK_GUARD + 1 bits no column passes that rank
// test, whatever the problem: every run ended "rank deficient at ... bits (raise --prec)".  The
// upper end is set by the exponents: the tests of this file multiply two numbers within the reach
// by tolerances such as 2^-(2 prec), and the product must stay inside the exponent range of MPFR.
// 2^24 bits are five million digits; a disc with two linear rows has been solved at that
// precision.
constexpr long PREC_MIN = RANK_GUARD + 1, PREC_MAX = 1L << 24;
static_assert(2 * REACH_BITS + 4 * PREC_MAX + 64 < (1L << 30), "two numbers within the reach times four tolerances of 2^-prec must stay inside the exponent range of MPFR");

// For comparisons between builds, machines and thread counts (SCONE_ORTHO_HASH=1): a hash of the
// values of a vector.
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

// The fast routine reads nine environment variables at every call, knobs of its developer for tests
// and timings (the header of src/ortho_modular.hpp and docs/DEVELOPING.md
// describe them).  Three of them, ORTHO_ZETA, ORTHO_FY and ORTHO_SROWS, change the sketch or the
// digits of the refinement, and with them the bits of T and Q: another valid pair, verified like
// the first, but with other hashes than the reference ones that tests/run.py compares,
// where another hash is said to mean another build.  So a run in which any of the nine is
// set says so: this is the note, for standard error at the time of the call and for the report.
// Empty if none is set.
inline std::string ortho_developer_note() {
  static const char* const names[] = {"ORTHO_VERBOSE", "ORTHO_MB", "ORTHO_R0", "ORTHO_ZETA", "ORTHO_FY", "ORTHO_B1", "ORTHO_SROWS", "ORTHO_FALLBACK", "ORTHO_FAIL_LATE"};
  std::string set;
  bool bits = false;   // one of the three that change the bits is among them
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

// Modified Gram-Schmidt (right-looking so that the trailing columns update in
// parallel):  Abar = Q Rp, with Q in place of Abar and Rp in P.Rp.
//
// The inner product is taken over the rows of the BOUNDING blocks only (the
// first m_metric rows).  In their canonical frame those blocks have constant
// trace (unitarity: |S| <= 1), so in the new variables the whole feasible set
// lies in a ball of radius ~ sqrt(number of bounding blocks).  The other rows
// (a.y >= 0: positivity) carry no scale of their own; they are transformed
// along and then normalised block by block.  A direction the bounding blocks
// do not see at all falls back to the inner product over all rows (the
// feasible set is then unbounded along it).
// A column that is dependent on the previous ones at the working precision ends
// the run, with the variable named.
inline void gram_schmidt(HiProblem& P, bool verbose) {
  const long m = P.m;
  const int n = P.n;
  const long mu = P.m_metric > 0 ? P.m_metric : m;
  P.Rp.assign((size_t)n * n, Mp());
  // reference size of each original column: over the metric rows (so that the scale
  // of a non-metric row decides nothing), and over all rows for the fallback
  std::vector<Mp> orig(n), orig_all(n);
#pragma omp parallel for schedule(static)
  for (int k = 0; k < n; ++k) {
    orig[k] = dot_k(&P.Q[(size_t)k * m], &P.Q[(size_t)k * m], mu);
    orig_all[k] = dot_k(&P.Q[(size_t)k * m], &P.Q[(size_t)k * m], m);
  }
  double worst = 0;   // log2 of the largest norm reduction of a column
  // A residual within GUARD bits of the roundoff is noise: the column is dependent.
  const long GUARD = RANK_GUARD;
  Mp floor_ratio, null_ratio;
  mpfr_set_ui_2exp(floor_ratio.v, 1, -((long)Mp::prec - GUARD), MPFR_RNDN);
  mpfr_set_ui_2exp(null_ratio.v, 1, -(long)(3 * Mp::prec) / 2, MPFR_RNDN);   // norm^2 below 2^-(0.75 prec) of the column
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
      // Name the variable by its place in the file: after an elimination (equalities of a
      // native file, the normalisation of a matrix file) column k is another variable there.
      // (P.efree counts the variables of the file without the one that the normalisation of a matrix file fixes)
      const int free_k = P.n_full ? P.efree[k] : k, in_file = (free_k < P.inorm ? free_k : free_k + 1) + 1;
      const char* eq = P.n_full ? " once the equalities are imposed" : "";
      if (mpfr_zero_p(orig_all[k].v))   // a column of zeros: no precision will change that
        fprintf(stderr,
                "variable %d of the file (counting from 1): no inequality constraint depends on it%s. "
                "Every variable must appear in a constraint.\n", in_file, eq);
      else
        // (a column can be this small against the others because the file says so: the last sentence)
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
  P.cond_estimate = worst;   // bits of cancellation between the basis functions
}

// ---- two measurements for the certificate of the driver (HiProblem::frame, HiProblem::row_err) ----
// || |R| |R^-1| ||_F for the triangular matrix R that Gram-Schmidt has left (P.Rp), as a magnitude.  It is what
// the backward error of the orthogonalisation is multiplied by: the computed Q and R satisfy, entry by entry,
// |Abar - Q R| <= gamma |Q| |R| with gamma = (n + 1) 2^-prec to first order (each entry of Q is the end of a
// recurrence of at most n products, n differences and one division, all rounded to nearest), so the rows that are
// held differ from the rows of the file in the variables R y, which are Abar R^-1, by (Abar - Q R) R^-1: row i by
// at most gamma |q_i|^T |R| |R^-1| entry by entry, hence by gamma |q_i| || |R| |R^-1| ||_F in the 2-norm.  The
// product |R| |R^-1| does not change when the columns of Abar are rescaled.  R^-1 is computed here at the working
// precision, where it has the digits that the rank test has left (100 bits or more), and only its sizes are used.
// *tau (if asked for): the 2-norm of each row of R^-1, from the same magnitudes, with a margin for the digits
// that the computed inverse does not have (HiProblem::tau).  *rcol2: the squares of the 2-norms of the columns of R.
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
// The largest row sum of |Q^T Q - 1| over the first `rows` rows of the rows Q, from a product in double
// precision, with the rounding of that product (m terms each, and the two factors rounded to doubles): by
// Gershgorin's circles every eigenvalue of Q^T Q is within that of 1.  Infinite if an entry is no double.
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

// Change of variables  yt = Rp y,  Abar = Q Rp:  Q replaces the rows in P.Q, and the
// triangular matrix is kept as Rp or as its inverse (HiProblem::basis); then every block is
// brought to unit size in the new variables.
//
// Two routes.  When the inner product is over all rows (m_metric == m: the default for native
// files, --metric all) the exact modular products of src/ortho_modular.hpp are tried: they
// either return Q and Tp = Rp^-1 with all their checks passed, or report that they cannot
// certify the result, having written nothing.  In that case, and whenever the inner product is
// over a part of the rows, modified Gram-Schmidt runs as it always did; it alone has the rank
// test and the messages that name a variable.  P.cond_estimate is the same quantity on both
// routes: max_k log2(|a_k| / (Rp)_kk) = max_k log2(|a_k| (Tp)_kk), |a_k| the norm of column k
// of Abar over the rows of the inner product.
//
// The result of the exact products is kept only if the scales of the file allow it (the second
// rule of "which route computes the change of variables" above).  If they do not, and the route
// was not forced, the function returns rows_again: the rows in P.Q are then those of the fast
// route, of no use, and the caller reads the file again and calls with OrthoChoice::gs.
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
    // Numbers beyond the reach of the products that follow (REACH_BITS).  One pass over the
    // exponents; what is reported is the same at every run: the objective if it holds such a
    // number, otherwise the block that comes first in the input, and of it the number that is
    // farthest out.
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
  // The squares of the norms of the columns of the rows as they stand, over all rows (for HiProblem::kappa on the
  // route that does not keep Rp: with Abar = Q Rp and the columns of Q orthonormal to within dev, column k of Rp is
  // at most |column k of Abar| / sqrt(1 - dev) long).
  std::vector<Mag> acol2(n);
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
      // The routine applies the rank test of Gram-Schmidt before it writes anything: a depth
      // within RANK_GUARD bits of the precision of the data is left to Gram-Schmidt to judge
      // (one bit earlier, so that the two never disagree by rounding).
      ortho_modular::Call call;
      call.verbose = oc.stages;
      call.max_depth = (double)((long)Mp::prec - RANK_GUARD - 1);
      // [keep-beyond] (An eligible run: the fast routine also counts the entries of its triangular matrix that must be
      // zero and are not, which changes no bit of what it returns; in a second computation it keeps that matrix with 120
      // bits after the binary point, 72 otherwise.)
      if (oc.keep) {
        call.zeros = true;
        call.zeros_fail = oc.fault == (oc.wide ? OrthoChoice::fault_count2 : OrthoChoice::fault_count);
        if (oc.wide) call.t_digits = ORTHO_KEEP_WIDE_DIGITS;
      }
      // [keep-beyond]
      ortho_modular::Result res;
      P.Tp.assign((size_t)n * n, Mp());
      tried = true;
      P.ortho.developer = ortho_developer_note();
      if (!P.ortho.developer.empty()) fprintf(stderr, "  NOTE: %s\n", P.ortho.developer.c_str());
      P.ortho.fast = ortho_modular::orthonormalise(P.Q, m, n, P.Tp, call, res);
      // [keep-beyond] (a test: the second computation taken as one that could not certify its result)
      if (oc.keep && oc.wide && oc.fault == OrthoChoice::fault_giveup2 && P.ortho.fast) {
        P.ortho.fast = false;
        res.why = "SCONE_KEEP_FAULT=giveup2 is set (a test)";
      }
      // (a test: the program ends here, after the second computation, as it does at every exit(1) of this function)
      if (oc.keep && oc.wide && oc.fault == OrthoChoice::fault_exit2) {
        printf("NOTE: SCONE_KEEP_FAULT=exit2: this attempt ends here with exit status 1, in the change of variables, after its second computation of the exact "
               "products.\n");
        exit(1);
      }
      // [keep-beyond]
      P.ortho.fast_seconds = res.seconds;
      if (P.ortho.fast) {
        P.basis = HiProblem::Basis::T;
        P.n_null_dirs = 0;
        P.cond_estimate = res.depth > 0 ? res.depth : 0;   // (Gram-Schmidt starts its maximum at 0 as well)
        // [keep-beyond]
        if (oc.keep) {
          // What this computation found, for the decision after the scales are measured and for the report.  The count
          // came with the result.  The measure is taken now, on the rows as the exact products left them (the block
          // operations below change the rows), and only where the count allows the result to be kept at all
          // (keep_cost_ok): it reads the rows and writes its own arrays.  (Its time is counted with the change of
          // variables.)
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
        // [keep-beyond]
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
    // (said at once when the routine was tried and gave up: Gram-Schmidt may take minutes, or stop on a dependent column)
    if (verbose && tried && !P.ortho.fast) fprintf(stderr, "  %s: modified Gram-Schmidt at %ld bits instead\n", P.ortho.why_gs.c_str(), (long)Mp::prec);
  }
  // [keep-beyond] (A second computation that has no exact products to offer, because the fast routine could not certify
  // its result with 120 bits, is not followed by Gram-Schmidt on these rows: the driver goes on as it does when the
  // exact products of the first reading are discarded.  P.ortho.keep.gave_up says why there are none.)
  if (oc.keep && oc.wide && !P.ortho.fast) {
    P.ortho.keep.t_bits = 24 * ORTHO_KEEP_WIDE_DIGITS;
    P.ortho.keep.gave_up = P.ortho.why_gs;
    P.ortho.seconds = omp_get_wtime() - t_begin;
    return Preconditioned::rows_again;
  }
  // [keep-beyond]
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
  if (P.nblk_metric > 0 && P.n_null_dirs == 0) {
    double sd = 0;
    for (long j = 0; j < P.nblk_metric; ++j) sd += (double)P.d[j] * P.d[j];
    P.radius = 2.0 * std::sqrt(sd);
  }
  // ---- for the certificate of the driver: frame 0, and how far the rows are those of the file (see HiProblem) ----
  const long prec_now = (long)Mp::prec;
  Mp wmin_frame;        // the smallest eigenvalue of W_j over the blocks of the inner product (a lower bound)
  double wtrace = 0;    // the largest trace of a W_j (an upper bound on its largest eigenvalue)
  Mag frob_rows2, frob_ent2;   // the squares of the Frobenius norms of the bounds on the rows and on the entries, in frame 0
  bool frame0 = true;   // frame 0 exists
  {
    // (1) Q^T Q against the unit matrix, over the rows of the inner product.  The exact products have checked it
    //     entry by entry in a product of m terms in double precision (ORTH_BITS); after Gram-Schmidt it is
    //     measured here in the same way.  Where Gram-Schmidt met a direction that the metric rows do not see, its
    //     columns are orthonormal over two different sets of rows and no such statement holds: no frame 0 then,
    //     and the certificate takes its sigma from a factorisation of the rows as they are held (Ipm::rows_floor).
    if (P.ortho.fast) P.frame.dev = (double)n * (std::ldexp(1.0, -ortho_modular::ORTH_BITS) + 2.0 * (double)m * 0x1p-53);
    else if (P.n_null_dirs == 0) P.frame.dev = gram_deviation(P, mu);
    else { frame0 = false; P.frame.why = "the change of variables met directions that the rows of its inner product do not see"; }
    if (frame0 && !(P.frame.dev < 0.5)) {
      frame0 = false;
      P.frame.why = "the rows of the change of variables are not orthonormal to the accuracy that the certificate asks (Gershgorin)";
    }
    // (2) the first bound on the rows.  Two parts.  What the routine that made the change of variables leaves,
    //     relative to each row: the rows that are held against the rows that were handed to it, times the triangular
    //     matrix that is kept.  And what the reader handed on: the rows as it holds them against the rows of the file
    //     (HiProblem::err_row, err_ent).  An error d in the coefficient of variable k of a row is, in the new variables,
    //     d times row k of that triangular matrix (Tp, or the inverse of Rp): at most d tau_k in the 2-norm.  So row i
    //     is off by at most sum_k 2^err_row[i][k] tau_k, a bound and not a model: it counts every entry of Tp, where
    //     the "2^(depth - prec) of the row" that stood here knew its diagonal only, and it takes from the reader what
    //     a cancellation in the elimination of the equalities has left of a number.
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
      // kappa (HiProblem): y = Tp yt is computed with a rounding of at most 2 (n + 2) 2^-prec tau_k |yt| in its
      // component k (tau_k: the length of row k of Tp), and that moves the point of the solver's variables which y
      // stands for by Rp times it: at most sqrt(n) times the Frobenius norm of Rp with its columns scaled by tau_k.
      // (Column by column, and not ||Rp|| ||Tp||: with one row of a file written at 1e150 the first is of order one
      // and the second 1e150.)
      Mag t2;
      for (int k = 0; k < n; ++k) t2 = t2 + P.tau[k] * P.tau[k] * rcol2[k];
      P.kappa = mag_sqrt(t2) * std::sqrt((double)n);
    }
    if (P.err_row.size() != (size_t)m * n && P.err_ent.size() != (size_t)P.ptot * n) {
      // (no reader has said how far its numbers are from the file's: the model that stood here, for what it is worth)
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
      // What these bounds take from the floor under the rows (sigma, below): the Frobenius norm, in frame 0, of the
      // difference between the rows of the file and the rows that are held, over the blocks of the inner product.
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
            // A block of a native file: every entry of the matrix is one row, with the sign it has (B has one number
            // that is not zero in each of its rows), and the map G is a multiple of the unit matrix.  Then W_j is
            // diagonal, W_qq = g_q^2 sum_a wt_a B_aq^2: its eigenvalues are read off, and nothing of the size of r^3
            // is computed.  (The general way below is costly for a large dense block: for one of 32 x 32, r = 528, it
            // takes longer at 768 bits than all the rest of the preconditioning.)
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
  // the bounds on the rows, through a block operation rows <- M rows (M: r x r, entry (a, q) at Mrow(a, q)); the
  // products and sums of the new row a are rounded by less than (r + 2) 2^-prec times the sum of |M_aq| |row q|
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
    // The bounds on the distance between two feasible points (P.radius, P.native_diam) are bounds
    // on |Q (yt* - yt)| and take the columns of Q for orthonormal.  The fast routine has checked
    // Q^T Q = 1 to 2^-ORTH_BITS entry by entry, in a double-precision product of m terms: the
    // smallest eigenvalue of Q^T Q is at least 1 - dev, and the distance at most (1 + dev) times
    // the bound.  (With Gram-Schmidt the deviation is of the order of 2^-RANK_GUARD at worst, and is neglected.)
    const double dev = (double)n * (std::ldexp(1.0, -ortho_modular::ORTH_BITS) + 2.0 * (double)m * 0x1p-53);
    for (double* rad : {&P.radius, &P.native_diam}) *rad = dev < 0.25 ? *rad * (1.0 + dev) : 0.0;
  }
  // bounding blocks: metric rows -> the block's own rows
#pragma omp parallel for schedule(dynamic, 16)
  for (long j = 0; j < P.nblk_metric; ++j) {
    const int r = P.r[j];
    const Mp* Gi = &P.Ginv[P.offG[j]];
    std::vector<Mp> tmp(r);
    {   // (the bounds on these rows go through the same map; nothing changes, and nothing is rounded, where it is the unit matrix)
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
  // Re-equilibrate every block in the new variables.  A diagonal congruence
  // S -> D S D is an automorphism of the cone, so the problem is unchanged; D is
  // chosen so that each diagonal entry of the block, as a function of yt, has
  // size one (the larger of its constant and of the norm of its row).  For a
  // 1x1 block this is the normalisation of the row; for a unitarity block it
  // balances the "1 - ..." entry against the "Im f" entry, whatever their
  // relative size in the original basis.  Afterwards B is re-orthonormalised.
  auto equilibrate = [&]() {
    // [sdpb-out]
    P.dscale.resize(P.nblk);
    // [sdpb-out]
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
        P.frame.scale[P.frame.off[j] + i] *= dl[i];   // (for the certificate: the congruence S -> D S D of this block, see HiProblem::frame)
      }
      // [sdpb-out]
      if (P.dscale[j].empty()) P.dscale[j] = dl;
      else
        for (int i = 0; i < d; ++i) P.dscale[j][i] *= dl[i];
      // [sdpb-out]
      // What this step does to the bounds of the block (HiProblem::c_err, ent_err).  The congruence is the one of the
      // numbers dl as they are held, exactly: S -> D S D with D = diag(dl).  A constant and an entry of B are
      // multiplied by f = dl_i dl_k, with the rounding of f and of the product: three roundings of the result; the
      // bounds they came with are multiplied by |f|.  aBs: |B| after this step.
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
        // (not an error of the program: the rows of the block are independent only to the last digits of --prec)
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
        // The entries of the block are B times its rows, and in exact arithmetic B U^-1 times U rows is the same
        // product: the block is the same function of the variables whatever U is.  What rounding does to it: the
        // rows (rows_through, next), and B.  The B that is held satisfies B' U = Bs + dB with |dB| <= 2 (r + 2) u
        // |B'| |U| entry by entry (the backward error of the substitution), and Bs is the scaled B to three
        // roundings (above); so entry a of the block is off by at most
        //     sum_q (3 u |Bs|_aq + 2 (r + 2) u (|B'| |U|)_aq) (|row q| + its bound)
        // in the 2-norm, with the rows as they stood before this step.  That goes to the bound on the entry.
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
  // ---- the sizes that go to the iteration, and a scale common to all blocks (see Scales) ----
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
          Mp nn(0);   // the square of that size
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
    // The second rule of the route: these are the sizes that the fast route would hand to the
    // iteration.  (On return P.scales holds them, for the report.)
    P.ortho.apart = far_apart(S);
    // [keep-beyond]
    // An eligible run in which the first limit discards these exact products (or the second computation of such a run,
    // whatever the first limit finds on its rows).  They are kept all the same if the measure of these very rows gave
    // a bound (which it is asked for only where their count of lost zeros is zero: keep_cost_ok) and the scales lie
    // within the limit L that follows from it: then nothing stands apart for the statements below, and
    // P.ortho.beyond says with how many bits the result was computed.  Else, in a first computation: where a second
    // one, with 120 bits, would have a limit that reaches these scales with one bit to spare (the spread measured on
    // the 120-bit rows can be a bit or two above the one measured here), the driver is asked for it; in every other
    // case the next statement, which always stood here, discards the result.  A second computation that is not kept
    // is discarded here.
    if (oc.keep && P.ortho.keep.eligible && (oc.wide || P.ortho.apart.far.what != Apart::nothing)) {
      HiProblem::Ortho::Keep& K = P.ortho.keep;
      Apart::End above, below;
      scale_ends(S, above, below);
      K.judged = true;
      // (Neither end is negative.  A number of the rows that is not a number gives the end LONG_MAX (S.strong), for which
      // far_apart() returns before its own sum: the sum here is then that end, as far apart as can be.)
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
    // [keep-beyond]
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
      // (a bound on the distance between two feasible points shrinks with the variables)
      for (double* rad : {&P.radius, &P.native_diam}) {
        *rad = std::ldexp(*rad, (int)-shift);
        if (!std::isnormal(*rad)) *rad = 0;
      }
      for (long i = 0; i < m; ++i) {   // (the rows were multiplied by 2^shift, and with them every entry as a function of the variables)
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
      // sigma >= sqrt(wmin (1 - dev)) for the rows as they are held.  The rows of the file differ from them by at most
      // row_err, row by row (as it stood in frame 0: frob_rows2 is the sum of the squares), which the blocks see with
      // the root of their largest trace at most; and the entries by ent_err beyond that (frob_ent2).  The smallest
      // singular value moves by at most the Frobenius norm of the difference.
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
    }
    if (!P.frame.ok)   // (no frame 0: the multipliers are taken as the solver holds them, and sigma comes from Ipm::rows_floor)
      for (Mp& v : P.frame.scale) v = Mp(1);
  }
  P.bt = objective_to_solver(P, P.b);   // bt = Rp^{-T} b
  if (debug)
    fprintf(stderr, "  [debug] preconditioning: change of variables %.3f s (of which the exact products %.3f s), blocks to unit size and their scales %.3f s, "
            "the pass over the sizes of the numbers before them %.3f s\n", P.ortho.seconds, P.ortho.fast_seconds, omp_get_wtime() - t_basis, t_begin - t_reach);
  return Preconditioned::done;
}

// Independent check of a solution against the matrix file: the file is read
// again and every block  sum_k z_k M_jk  is evaluated from its own numbers at the
// current precision (z: the file's variables; y fills them except the one fixed
// by the normalisation).  Nothing derived by the solver is used.
//
// Every entry of a block carries a bound on its error (the rounding of the numbers of the
// file when they are read, and that of the sums), and the sign of the block is decided by
// block_sign: satisfied or violated only where the bound allows it, undecided otherwise.
// (Not the sign of sm::min_eig as a double: see block_sign.)
struct FileVerdict {
  long n_blocks = 0, n_violated = 0, n_undecided = 0;
  long first_violated = -1, first_undecided = -1;   // blocks by their number in the file, counting from 0
  // The 1 x 1 blocks that hold as an equality does (see verify): the two blocks of a pair of opposite blocks, and blocks
  // that repeat such an equality.  Their numbers in the file, increasing.
  std::vector<long> as_equalities;
  // the smallest slack of a block on its own scale (block_sign), as text: it can be far below the
  // range of a double; and its block
  std::string worst_text = "none";
  long worst_block = -1;
  Mp objective;
};

// [sdpb-out]
// What verify() evaluates, kept when the caller passes one of these, for the output folder in SDPB's layout
// (src/sdpb_out.hpp): z, the variables of the file, and for every block of the file, in the order of the
// file, its entries at z (packed, the values that the check then judges with the bounds on their error)
// and its keys other than "polynomials" with the text of their values.
struct Evaluated {
  std::vector<Mp> z;
  // Set by the caller before verify() is called, and left as it is: variables of the file, as indices of z, of which
  // the numbers of the file are kept as well, rounded to the working precision: for every block the coefficient of
  // each of them in each entry (Block::coef), and their coefficients in the objective (objective).  Empty: none.
  // (For the multipliers of the blocks that the reader read as equalities, src/sdpb_out.hpp.)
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
// [sdpb-out]

// y_rounded (for a y that was read from a text file): the components that were rounded on
// conversion; their rounding then enters the bounds like that of the numbers of the file.
//
// boundary: the 1 x 1 blocks that the reader found to vanish for every y that satisfies the equalities of the file,
// which a matrix file states as pairs of opposite 1 x 1 blocks (src/cone.hpp): the two blocks of such a pair, and blocks
// that repeat it.  `line` is the number of the block.  At a rounded y the value of such a block is rounding, of either
// sign, and the test above can only call it undecided or violated.  It is an equality, and is judged as one: it holds
// when its value is zero to 2^-(prec/2) of the size of its terms, the tolerance of the equalities of a native file.
// That is tested here, at y, and not taken on trust; a block that the plain test finds satisfied needs no such rule.
// [sdpb-out] (the last argument)
inline FileVerdict verify(const std::string& path, const std::vector<Mp>& y, int inorm, const std::vector<char>* y_rounded = nullptr,
                          const std::vector<OnBoundary>* boundary = nullptr, Evaluated* keep = nullptr) {
// [sdpb-out]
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
  Cur c{data, data + size, data};
  expect(c, '{');
  while (true) {
    Span k = str(c);
    expect(c, ':');
    if (key_is(k, "objective")) parse_num_array(c, objS);
    else if (key_is(k, "normalization")) parse_num_array(c, nrmS);
    else if (key_is(k, "PositiveMatrixWithPrefactorArray")) { ws(c); blocks_begin = c.p; skip(c); }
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
  // z, the variables of the file: y fills them, exactly, except the one that the normalisation
  // n.z = 1 fixes.  That one is computed, and carries the bound on its rounding.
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
  // [sdpb-out]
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
  // [sdpb-out]
  Mp t;
  for (int k = 0; k < nz; ++k) { set_span(t, objS[k], buf); V.objective += t * z[k].v; }
  const int BATCH = 512;
  std::vector<RawBlock> batch(BATCH);
  Cur bc{blocks_begin, data + size, data};
  expect(bc, '[');
  bool done = peek(bc, ']');
  long base = 0;
  Mp worst_all;
  while (!done) {
    int nb = 0;
    while (nb < BATCH && !done) {
      parse_block(bc, batch[nb++], nz);
      if (peek(bc, ',')) ++bc.p;
      else { expect(bc, ']'); done = true; }
    }
    // [sdpb-out]
    if (keep) keep->blocks.resize(base + nb);
    // [sdpb-out]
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
        // [sdpb-out]
        if (keep) keep->take(base + i, rb, mat, nz, lbuf);
        // [sdpb-out]
        // (a 1 x 1 block on the list of the reader: what its value and the bound on it can be at most, against the tolerance)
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
