// Primal-dual interior-point method (Nesterov-Todd scaling, Mehrotra predictor-corrector) for
//     maximize b.y  subject to  s = c + A y  in K,
// K a product of small positive-semidefinite cones, A = B Atilde (Atilde dense, m x n; B block diagonal); multiplier
// x in K, optimality A^T x + b = 0 and x.s = 0.  Generic in the scalar type R (double, dd, Mp).
#pragma once
#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <string>
#include <type_traits>
#include <map>
#include <vector>
#include "real.hpp"
#include "smallmat.hpp"
#include "syrk_tiles.hpp"
#include "chol_tiles.hpp"
#include "doubles.hpp"
#include "groups.hpp"
#include "qr_precond.hpp"
#include "qr_check.hpp"

template <class R> struct Work {
  int n = 0;
  long m = 0, nblk = 0, ptot = 0;
  std::vector<int> d, r;
  std::vector<long> offR, offS, offB;
  std::vector<R> At;   // m x n column-major
  std::vector<R> B;    // per block p x r (row-major), B^T G B = I
  std::vector<R> c;    // ptot
  std::vector<R> b;    // n
  // For the bound on rho in Ipm::run: per block the d scales (block j at offL[j]) of the frame in which the rows are
  // orthonormal (HiProblem::frame, src/pmp.hpp), and sig2, a floor under their squared singular values there.
  // sig2 = 0: no such frame, and the stage takes its own floor (Ipm::rows_floor).
  std::vector<R> scale;
  double sig2 = 0;
  bool weak = false;   // HiProblem::Frame::weak: the stage's own floor is taken where there is one, sig2 otherwise
  // Groups of unknowns that no row links (src/groups.hpp), found in the numbers of At; none: one group.  Set by build_work.
  Groups groups;
  // The order in which the rows of a block enter its factor U_j (Ipm::scaling): position a of block j is row offR[j] + ord[offR[j] + a].
  // As they are, but in a block whose rows lie in several groups: those of the largest group first, so that the rows of U_j
  // times the block, each a sum over the positions from its own on, touch as few unknowns as they can.
  std::vector<int> ord;
  // derived
  int dmax = 0, rmax = 0;
  long D = 0, sumd2 = 0, sumr2 = 0;
  std::vector<long> offD, offL, offU;
  void finalize() {
    offD.resize(nblk); offL.resize(nblk); offU.resize(nblk);
    D = sumd2 = sumr2 = 0; dmax = rmax = 0;
    for (long j = 0; j < nblk; ++j) {
      offD[j] = sumd2; offL[j] = D; offU[j] = sumr2;
      sumd2 += (long)d[j] * d[j]; D += d[j]; sumr2 += (long)r[j] * r[j];
      dmax = std::max(dmax, d[j]); rmax = std::max(rmax, r[j]);
    }
    ord.resize(m);
    for (long j = 0; j < nblk; ++j) {
      int* const o = &ord[offR[j]];
      for (int q = 0; q < r[j]; ++q) o[q] = q;
      if (groups.count > 1) {
        const int* const g = &groups.row[offR[j]];
        std::stable_sort(o, o + r[j], [&](int a, int b) {
          const long sa = g[a] < 0 ? 0 : (long)groups.cols[g[a]].size(), sb = g[b] < 0 ? 0 : (long)groups.cols[g[b]].size();
          return sa != sb ? sa > sb : g[a] < g[b];
        });
      }
    }
  }
};

// The numbers of one Newton iteration, for iterations.json of an output folder in SDPB's layout (src/sdpb_out.hpp).
struct IpmIteration {
  bool path;                       // an iteration of run(), along the path; false: of the centring (pd_newton)
  double mu;                       // run(): x.s / D at the iterate the step starts from; centring: the mu it aims at
  double pobj, dobj, gap;          // run() only: c.x, b.y and the gap as the log has them
  double perr, derr;               // largest |A^T x + b| and |c + A y - s| there
  double step_x, step_y;           // the lengths of the step that was taken, in x and in (y, s)
  double time;                     // omp_get_wtime() when the step was done
  std::string stage;               // IpmOptions::tag
};
// The default of --qr (true: "fast", false: "gs"), here and nowhere else: the driver takes the default of the
// option, its usage text and its report line from this constant.
constexpr bool QR_FAST_BY_DEFAULT = true;

struct IpmOptions {
  int maxit = 200;
  double gap_tol = 1e-12;     // relative duality gap, SDPB definition
  // --gap-rule distance only: the largest max_k |(A^T x + b)_k| (with |b| = 1) at which a point is accepted when no
  // radius is known (--feas).
  double feas_tol = 1e-15;
  double obj_scale = 1.0;     // true objective = obj_scale * solver objective + obj_const
  double obj_const = 0.0;
  bool verbose = true;
  const char* tag = "";
  double init_x = 1.0, init_s = 1.0;   // every block of the starting point is shifted to at least this times the identity
  // Hot start (--hot-start): in a centring from a given point, each block of
  // s whose smallest eigenvalue is below hot_floor is raised, by its own amount, to init_s (the floor of a cold start); the
  // others are left as they are.  0: none.
  double hot_floor = 0.0;
  bool single_step = false;            // same step length for (y, s) and x
  int stall_iters = 40;
  // Proximal weight (--rho): the path then satisfies A^T x + b = mu rho0 y in place of A^T x + b = 0, a term that
  // vanishes with mu and keeps the path bounded along directions that the constraints barely see.
  double rho0 = 0.0;
  // --gap-rule distance: a bound on the distance between two feasible points (0: unknown, and then estimated as twice
  // the distance from Ipm::yref, with the residual held below feas_tol as well).
  double radius = 0.0;
  // mixed precision: relative residual and iteration limit of the inner solves
  // (run() asks in addition for a hundredth of the residual of the multiplier equation)
  double lin_tol = 1e-24;
  int lin_maxit = 150;
  bool use_center = true;              // centre on the path before following it
  double kappa = 3.0;                  // phase 2 starts at mu = kappa * sqrt(b^T H^{-1} b)
  double center_tol = 0.1;             // Newton decrement at which the iterate counts as centred
  int center_maxit = 200;
  // --schur: in double-double, S = Ahat^T Ahat is formed by the blocked product of src/syrk_tiles.hpp (true) or by one
  // dot product per entry (false).
  bool schur_tiles = true;
  // Asked by pd_newton about blocks whose slacks shrink together: true if it is established, exactly and on the numbers
  // of the input, that they hold only with equality (no interior: no centring can succeed).  Empty: never asked.
  std::function<bool(const std::vector<long>&)> no_interior;
  // --gap-rule.  true, "metric": the residual r = A^T x + b counts as rho = sqrt(r^T M^-1 r), M = A^T (x (x) x) A,
  // and a point that passes is offered to the certificate of the driver, which decides; false, "distance": |r| times
  // a distance, an estimate.
  bool gap_metric = false;
  // "metric": the largest rho at which run() offers a point (its bound holds up to 1).  SCONE_GAP_RHO moves it; the
  // certificate keeps its own limit of 1/2.
  double rho_max = 0.5;
  // "metric": run() offers no point until x.s is below this (set by the driver after a refusal, so that the same point
  // is not offered twice).
  double offer_below = std::numeric_limits<double>::infinity();
  // "metric": how many points of the second kind (see run()) may still be offered, and the x.s below which the next one
  // may be: apart from offer_below, so that a refusal at a false optimum does not block the true one.
  int unsure_offers = 3;
  double unsure_below = std::numeric_limits<double>::infinity();
  std::vector<IpmIteration>* iterations = nullptr;   // where every Newton iteration leaves its numbers, if anywhere
  // --qr, in double-double and for the rows that qr_check::asked admits: true asks the routine of src/qr_precond.hpp
  // first (its factor checked, src/qr_check.hpp; the Gram-Schmidt loop where it gives none or is refused); false: the
  // loop always.
  bool qr_fast = QR_FAST_BY_DEFAULT;
  // SCONE_QR_FAULT, for tests: 1 the fast routine gives no factor; 2 or 3 one row of its factor is multiplied by
  // 1 + 2^-20 or by 2; 4 it is wrong at order one along a direction two fixed sign vectors miss (qr_check.hpp).
  int qr_fault = 0;
  // SCONE_DEBUG: one line on standard error per factorisation through QR.  The loop then also runs after an accepted
  // factor of the fast routine, for the comparison only: the factor used stays the routine's.
  bool qr_debug = false;
  // The watch (rule "metric" only; 0: none): N = watch iterates in a row with |c + A y - s| below WATCH_SLACK in every
  // entry, a finite rho above WATCH_RHO and both steps below WATCH_STEP.  It changes no number of the iteration: at the
  // N-th it records (watch_records: IpmResult::watch_seen) or ends the run (IpmResult::watch_left).
  int watch = 0;
  bool watch_records = false;
  // --save-start: run() keeps iterates of the path in Ipm::kept_points (those with rho at most START_RHO), each with x.s at
  // least keep_ratio times smaller than the one before it.  0: none.
  double keep_ratio = 0.0;
  // --hot-start: the iterate that run() is given comes from the path of an earlier problem.  With start_rho_max > 0 it goes
  // on from there only if rho of Ipm::start_residual, formed as rho of an iterate is, is at most start_rho_max and x.s / D
  // is within a factor of two of start_mu; otherwise it returns with status 3 before any step.  It also returns with status 3
  // (IpmResult::start_stuck) where two of its first START_LOOK iterations in a row have both steps below START_STEP.
  double start_rho_max = 0.0, start_mu = 0.0;
  // Above 0: run() returns with status 4 at an iterate whose multipliers may show that no y satisfies the constraints, for the
  // driver to prove it (no_solution in main.cpp) or to go on from there: x.(c + A y) is negative, by more than four times
  // |A^T x| |c + A y|, and |A^T x| is below none_below times the smallest eigenvalue of x, or below none_far times its largest
  // diagonal entry.  Where the constraints have no solution the multipliers of a path grow without bound in such a direction,
  // at least those of the constraints that contradict each other, and A^T x stays of the size of b.
  double none_below = 0.0, none_far = 0.0;
  int none_wait = 0;   // not before this many iterations of the run
  // How many corrections a step of the path may get from its factor (Ipm::corrections).
  int corrections = 0;
  // While rho is above 1 the target of a step is at least 1 - a_x times mu, a_x the step of x that the predictor allows: the
  // factor by which that step brings A^T x + b down.  mu then does not run ahead of the equation of the multipliers.  And where an
  // iterate has the gap while its y is not inside every constraint yet, mu stays as it is until y is: a smaller mu makes the slacks
  // smaller as fast as the steps bring c + A y to them.
  bool hold_mu = false;
  // While rho is above 1 and the step of x that all blocks can take together is short, each multiplier takes one of its own (Ipm::own_steps).
  bool own_steps = false;
  // The eigenvalues that limit a step are computed in double precision wherever that gives the step to six digits
  // (Ipm::max_step), instead of always in the arithmetic of the iteration.
  bool quick_steps = false;
  // The Cholesky factor of a Schur complement in double-double by blocks (src/chol_tiles.hpp), from TILED_MIN unknowns.
  bool tiled_factor = false;
  // The Schur product and its factor in machine numbers, as long as conjugate gradients in double-double arrive with them
  // (Ipm::factor_in_doubles), from DOUBLE_MIN unknowns.
  bool double_factor = false;
};
// rho up to which an iterate is taken for one near the central path (--save-start, --hot-start).  Measured on pairs of
// problems of which the second had a changed objective: up to about 20 the path goes on as if nothing had changed, at 30 it
// needs a few steps more, from 140 on it is slow or stuck.
constexpr double START_RHO = 25.0;
constexpr double KEEP_RATIO = 2.0;   // the driver's IpmOptions::keep_ratio
// --hot-start, measured on four pairs of files of a sequence with 2 to 195 constraints more than the file before.  A path goes
// on past the point where a constraint that it does not know is violated: soon after it, going on from there with that
// constraint is as good as from before it, or better; far behind it, where that slack no longer changes, the steps are stuck.  An
// iterate is a start if at least half of the blocks that the earlier file did not have and that are outside the cone there were
// inside at the iterate before, or were outside by an amount that has changed by START_MOVES of itself since.  Such a block is
// raised to START_RAISE times what it is outside (0.1 to 1 are about equal).  Two iterations in a row with both steps below
// START_STEP were seen in every path that was stuck, the second and the third, and in none that arrived in good time.
constexpr double START_MOVES = 0.25, START_RAISE = 0.3, START_STEP = 0.1;
constexpr int START_LOOK = 10;
// The corrections (Ipm::corrections), CORRECTIONS of them at most on the paths that the driver makes with them: the step looked
// at is min(1, CORR_FAR a + CORR_MORE), a the longest step along the direction; the products x o s are taken back to
// [CORR_LOW, CORR_HIGH] times their target; a correction is kept if it makes the product of the two steps CORR_WORTH times
// longer, where a step beyond LONG_STEP counts as LONG_STEP; none is made where both reach FULL_STEP.
constexpr int CORRECTIONS = 3;
constexpr double CORR_FAR = 1.5, CORR_MORE = 0.3, CORR_LOW = 0.1, CORR_HIGH = 10.0, CORR_WORTH = 1.05, LONG_STEP = 1.2, FULL_STEP = 1.1;
// Steps of their own for the multipliers (Ipm::own_steps): each goes OWN_PART of the way to its boundary, as long as the residual of
// A^T x + b stays below OWN_GROW times what it is; used where the common step of x is below OWN_BELOW, and rho between 1 and OWN_RHO (above it
// the arithmetic has lost the multipliers).  Iterations of the real problems, with the common step and with these: single scalar N = 14 and
// 20 (401 and 815 unknowns) 64 and 66 -> 50 and 49, pion-kaon (1412) 46 -> 40, SDPX.rs's case 24 to 32 -> 22 to 30.  OWN_PART from 0.8 to
// 0.95 and OWN_GROW from 10 to 1000 give the same to one or two per cent; 0.99 of the way is bad everywhere.
constexpr double OWN_PART = 0.9, OWN_BELOW = 0.9, OWN_RHO = 1e6, OWN_GROW = 10.0;
// The thresholds of the watch (IpmOptions::watch); the driver prints them in its NOTE.
constexpr double WATCH_SLACK = 1e-12, WATCH_RHO = 10.0, WATCH_STEP = 0.2;

// What Ipm::centre returns when the centring fails: FAILED, possibly for lack of digits (a higher precision may
// centre); NO_INTERIOR, opt.no_interior established that there is none (no precision centres); LIMIT, the iteration
// limit with every slack and Newton step resolved (more digits repeat it); NO_OBJECTIVE, b = 0.
const int CENTRE_FAILED = -1, CENTRE_NO_INTERIOR = -3, CENTRE_LIMIT = -4, CENTRE_NO_OBJECTIVE = -5;

// v 2^e in each of the three types (for a weight far below the range of a double)
inline double scale2(double v, long e) { return std::ldexp(v, (int)std::max<long>(std::min<long>(e, 4000), -4000)); }
inline dd scale2(const dd& v, long e) {
  const int k = (int)std::max<long>(std::min<long>(e, 4000), -4000);
  return dd(std::ldexp(v.hi, k), std::ldexp(v.lo, k));
}
inline Mp scale2(const Mp& v, long e) {
  Mp r(v);
  mpfr_mul_2si(r.v, r.v, e, MPFR_RNDN);
  return r;
}

// What Ipm::rows_floor found (see there): |Atilde u|^2 >= floor |u|^2 for the rows as the stage holds them.
struct RowsFloor {
  bool done = false;   // it was computed (ok or not)
  bool ok = false;     // a floor above zero was established
  double floor = 0;    // a lower bound on the smallest eigenvalue of Atilde^T Atilde
  double trace = 0;    // the trace of that matrix: the sum of the squares of all entries of the rows
  double unit = 0;     // the relative rounding of the arithmetic in which it was established (for the driver's allowance)
  double seconds = 0;
};
struct IpmResult {
  // 0 converged; 1 iteration limit; 2 no further progress at this precision; 3 the start was refused (IpmOptions::start_rho_max);
  // 4 the multipliers may show that there is no solution (IpmOptions::none_below)
  int status = 1;
  double start_rho = -1;   // with start_rho_max > 0: rho of Ipm::start_residual (infinite: it could not be computed)
  bool start_stuck = false;   // status 3 after the first steps from there, which hardly moved
  double none_eta = 0, none_size = 0;   // status 4: |A^T x| over the smallest eigenvalue of x, and over its largest diagonal entry
  int iters = 0;
  // >= 0: the run ended stuck and the iterate it gives back is not the last one but this one,
  // the best it has seen; the numbers below are then those of that iterate
  int kept = -1;
  double pobj = 0, dobj = 0, gap = 1, perr = 0, derr = 0, mu = 0;
  double comp = 0;    // x.s of the iterate that is given back
  // gap_metric, status 0: the point that is offered is the iterate moved by this fraction of the way towards the
  // anchor of the path, so that its slack is above the rounding of this arithmetic (0: the iterate itself; see run())
  double theta = 0;
  // gap_metric, status 0: the point that is offered is not an iterate but the one that a full step towards the centre
  // of the last iterate gives, at which s = c + A y holds (Ipm::restore_point), with the multipliers of that iterate
  bool restored = false;
  // gap_metric, status 0: the point is offered although rho is above its limit, because the complementarity alone is
  // within the gap asked and rho does not come down (see run()): the certificate may still hold for it
  bool unsure = false;
  // gap_metric: the bound on rho at the iterate that is given back (infinite: it could not be computed); -1 otherwise
  double rho = -1;
  double t_scal = 0, t_schur = 0, t_chol = 0, t_rest = 0;
  // Since the previous run() of this solver, centring included: the products Ahat^T Ahat formed, the seconds in them,
  // and the seconds of scaling the rows before them.
  long n_prod = 0;
  double t_prod = 0, t_rows = 0;
  int n_doubles = 0;    // factorisations in machine numbers (IpmOptions::double_factor), and what else that took: lin_iters
  long lin_iters = 0;   // inner (conjugate-gradient) iterations, mixed precision only
  bool used_qr = false; // the factor had to be computed through QR of the scaled rows
  // The factorisations through QR since Ipm::take_qr_counts: all (n_qr); where the fast routine is tried (qr_fast),
  // those by it, those where it gave no factor (of which n_qr_unasked without asking it, after qr_check::IN_VAIN_MAX
  // in a row) and those whose factor the check refused; the seconds of the routine, the check, the rows formed again
  // and the loop.  qr_why, where it is not tried: 1 --qr gs, 2 not double-double, 3 rows refused by qr_check::asked.
  bool qr_fast = false;
  int qr_why = 0;
  long n_qr = 0, n_qr_fast = 0, n_qr_false = 0, n_qr_rejected = 0, n_qr_unasked = 0;
  double t_qr_routine = 0, t_qr_check = 0, t_qr_rows = 0, t_qr_loop = 0;
  // The watch ended the run (IpmOptions::watch without watch_records): status 2, the last iterate given back.
  bool watch_left = false;
  // The watch recorded its condition and the run went on (IpmOptions::watch_records): at iteration watch_at, the last
  // of the N in a row, with the rho of that iterate.
  bool watch_seen = false;
  int watch_at = 0;
  double watch_rho = 0;
};
// What a solver keeps from one run to the next beside its iterate and work arrays (Ipm::history, Ipm::set_history):
// the driver puts it back before it makes a generic start again, so that the start is made as the first one was.
struct IpmHistory {
  bool schur_identity = false, use_qr = false, qr_loop_only = false;
  long n_qr = 0, n_qr_fast = 0, n_qr_false = 0, n_qr_rejected = 0, n_qr_unasked = 0;
  int qr_in_vain = 0;
  double t_qr_routine = 0, t_qr_check = 0, t_qr_rows = 0, t_qr_loop = 0;
  std::uint64_t qr_calls = 0;
  int refine_steps = 0, n_doubles = 0;
  double t_schur_last = 0, t_chol_last = 0, cen_lo = 0, cen_hi = 0;
  long n_prod = 0;
  double t_prod = 0, t_rows = 0;
  double rho = 0;
  long rho_exp = 0;
  RowsFloor floor;
  double lin_abs = std::numeric_limits<double>::infinity();
};

// R: the iterate, the residuals and all O(m n) work.  RF: the Schur complement and its factor.  With RF cheaper than
// R the Newton systems are solved in R by conjugate gradients preconditioned by the RF factor (solve()).
template <class R, class RF = R> class Ipm {
 public:
  const Work<R>& W;
  IpmOptions opt;
  std::vector<R> y, s, x;
  // The point from which run() counts the distance travelled: the centred point (set by
  // centre()), or what the driver passes on to a later stage.  Empty: the point where run() starts.
  std::vector<R> yref;
  // The anchor of the path under the rule of the certificate: the deepest strictly feasible point that run() has
  // found (see there).  The driver carries it from one entry of --work to the next; empty: none yet.
  std::vector<R> yanchor;
  std::vector<R> b;   // objective (settable: many objectives can share one constraint set)
  // --save-start (IpmOptions::keep_ratio): the iterates kept on the path that is being followed, which can take several
  // calls of run(), and the iterations of that path before the next call.
  struct KeptPoint { double mu; long step; std::vector<R> y, x, s; };   // s: empty where it is c + A y
  std::vector<KeptPoint> kept_points;
  long steps_before = 0;
  std::vector<R> start_residual;   // --hot-start: A^T x + b over the blocks whose multipliers were given (start_from)

  Ipm(const Work<R>& w, const IpmOptions& o) : W(w), opt(o) {
    n = W.n; m = W.m; nb = W.nblk; pt = W.ptot;
    b = W.b;
    y.assign(n, R(0)); s.assign(pt, R(0)); x.assign(pt, R(0));
    Rm.assign(W.sumd2, R(0)); Ri.assign(W.sumd2, R(0)); Pm.assign(W.sumd2, R(0));
    lam.assign(W.D, R(0)); Uf.assign(W.sumr2, R(0));
    Sc.assign((size_t)n * n, RF(0));
    if constexpr (std::is_same_v<R, RF>) {
      AtF = W.At.data();
    } else {
      AtFown.resize((size_t)m * n);
      const size_t tot = (size_t)m * n;
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < tot; ++i) cvt(AtFown[i], W.At[i]);
      AtF = AtFown.data();
    }
    us_.assign(m, R(0));
    u_.assign(m, R(0)); w_.assign(m, R(0));
    if (W.groups.count > 1) set_groups();
    wt.resize(W.dmax + 1);
    for (int d = 1; d <= W.dmax; ++d) {
      wt[d].resize(pdim(d));
      for (int i = 0; i < d; ++i)
        for (int j = 0; j <= i; ++j) wt[d][pk(i, j)] = (i == j) ? 1 : 2;
    }
  }

  // Least-squares start (as in CVXOPT's cone programs), shifted into the cone.
  bool initial_point() {
    yref.clear();   // (a centred point of an earlier objective is not a reference for this path)
    if (opt.quick_steps) use_qr_ = false;   // (an earlier path has ended with QR: this one begins far from there)
    if (!schur(true)) return false;
    std::vector<R> g(n), t(pt);
    applyAT(W.c, g);
    for (int k = 0; k < n; ++k) g[k] = -g[k];
    solve(g);
    y = g;
    applyA(y, s);
    for (long a = 0; a < pt; ++a) s[a] += W.c[a];
    if (!shift_interior(s, opt.init_s)) return false;
    g = b;
    solve(g);
    applyA(g, x);
    for (long a = 0; a < pt; ++a) x[a] = -x[a];
    return shift_interior(x, opt.init_x);
  }

  // s <- c + A y, if that is strictly inside the cone.  For a stage that continues from a lower precision: its s
  // carries the rounding of that arithmetic as a residual, which the steps of run() need not remove in time.
  bool restore_s() {
    std::vector<R> t(pt);
    applyA(y, t);
    for (long a = 0; a < pt; ++a) t[a] += W.c[a];
    const double me = min_eig_all(t);
    if (!(me > 0) || !std::isfinite(me)) return false;
    s = t;
    return true;
  }

  // out = block-wise inverse of v (v positive definite)
  void invert_blocks(const std::vector<R>& v, std::vector<R>& out) {
#pragma omp parallel
    {
      std::vector<R> scr((size_t)3 * W.dmax * W.dmax);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* L = scr.data(); R* Li = L + d * d; R* G = Li + d * d;
        sm::unpack<R>(d, &v[W.offS[j]], L);
        sm::chol<R>(d, L);
        sm::tri_inv<R>(d, L, Li);
        sm::tmul<R>(d, Li, Li, G);
        sm::pack<R>(d, G, &out[W.offS[j]]);
      }
    }
  }
  // t = c + A y, in this arithmetic
  void slack_of_y(std::vector<R>& t) { slack_at(y, t); }
  // --hot-start: the start at y.  The blocks of `given` have the multipliers that x holds and, with own_slacks, the slacks that
  // s holds, else c + A y.  The others get c + A y, raised where it is outside the cone (by START_RAISE times as much as it is
  // outside, beyond the boundary) or so close to it that mu s^-1 would exceed the largest multiplier given, and mu s^-1.
  // start_residual is that of the multipliers given.  Returns the number of blocks whose slack is not strictly inside the cone
  // then; if there is one, the start is not complete.
  long start_from(const std::vector<char>& given, bool own_slacks, double mu) {
    use_qr_ = false;   // (a later iterate, tried before this one, may have asked for QR)
    std::vector<R> t;
    slack_at(y, t);
    std::vector<double> e;
    block_min_eigs(t, e);
    double top = 0;   // the largest diagonal entry of a multiplier given
    for (long j = 0; j < nb; ++j)
      if (given[j]) for (int i = 0; i < W.d[j]; ++i) top = std::max(top, to_double(x[W.offS[j] + pk(i, i)]));
    const double least = top > 0 ? mu / top : 0.0;
    for (long j = 0; j < nb; ++j) {
      if (given[j] && own_slacks) continue;
      const double low = given[j] ? 0.0 : std::max(least, START_RAISE * std::max(0.0, -e[j]));
      const R up(e[j] < low ? low - e[j] : 0.0);
      for (long a = W.offS[j]; a < W.offS[j] + pdim(W.d[j]); ++a) s[a] = t[a];
      if (e[j] < low) for (int i = 0; i < W.d[j]; ++i) s[W.offS[j] + pk(i, i)] += up;
    }
    block_min_eigs(s, e);
    long outside = 0;
    for (long j = 0; j < nb; ++j) outside += !(e[j] > 0);
    if (outside) return outside;
    std::vector<R> inv(pt);
    invert_blocks(s, inv);
    for (long j = 0; j < nb; ++j)
      if (!given[j]) for (long a = W.offS[j]; a < W.offS[j] + pdim(W.d[j]); ++a) x[a] = R(0);
    start_residual.resize(n);
    applyAT(x, start_residual);
    for (int k = 0; k < n; ++k) start_residual[k] += b[k];
    const R f(mu);
    for (long j = 0; j < nb; ++j)
      if (!given[j]) for (long a = W.offS[j]; a < W.offS[j] + pdim(W.d[j]); ++a) x[a] = inv[a] * f;
    return 0;
  }
  // --hot-start: the smallest eigenvalue of c + A y in the blocks of `who`, whose rows alone are taken.
  void slacks_of(const std::vector<long>& who, std::vector<double>& e) {
    e.assign(who.size(), 0.0);
#pragma omp parallel
    {
      std::vector<R> u((size_t)W.rmax), v((size_t)pdim(W.dmax)), scr((size_t)2 * W.dmax * W.dmax + W.dmax);
#pragma omp for schedule(dynamic, 16)
      for (long i = 0; i < (long)who.size(); ++i) {
        const long j = who[i];
        const int p = pdim(W.d[j]), r = W.r[j];
        for (int q = 0; q < r; ++q) {
          const R* const a = &W.At[W.offR[j] + q];
          R acc(0);
          for (int k = 0; k < n; ++k) acc += a[(size_t)k * W.m] * y[k];
          u[q] = acc;
        }
        const R* const Bj = &W.B[W.offB[j]];
        for (int a = 0; a < p; ++a) {
          R acc(0);
          for (int q = 0; q < r; ++q) acc += Bj[a * r + q] * u[q];
          v[a] = acc + W.c[W.offS[j] + a];
        }
        e[i] = least_eig(W.d[j], v.data(), scr.data());
      }
    }
  }
  // --hot-start: the blocks that the last centring from a given point raised, and those outside the cone (or on its boundary) there
  long hot_raised() const { return hot_raised_; }
  long hot_outside() const { return hot_outside_; }
  // t = c + A yv
  void slack_at(const std::vector<R>& yv, std::vector<R>& t) {
    t.resize(pt);
    applyA(yv, t);
    for (long a = 0; a < pt; ++a) t[a] += W.c[a];
  }
  // The smallest eigenvalue of a block.  Jacobi can miss a negative eigenvalue of a badly scaled block, so a block that it
  // finds positive is also eliminated (Cholesky); if that fails, minus its largest diagonal entry is given for it.
  static double least_eig(int d, const R* v, R* scr) {
    const double e = to_double(sm::min_eig<R>(d, v, scr));
    if (e > 0 && d > 1) {
      sm::unpack<R>(d, v, scr);
      if (!sm::chol<R>(d, scr)) {
        double top = 0;
        for (int i = 0; i < d; ++i) top = std::max(top, std::fabs(to_double(v[pk(i, i)])));
        return top > 0 ? -top : -1.0;
      }
    }
    return e;
  }
  // Per block the smallest eigenvalue of v (least_eig); returns the least (minus infinity if one is not a number).
  double block_min_eigs(const std::vector<R>& v, std::vector<double>& out) {
    out.resize(nb);
    double mn = std::numeric_limits<double>::infinity();
#pragma omp parallel
    {
      std::vector<R> scr((size_t)2 * W.dmax * W.dmax + W.dmax);
      double loc = std::numeric_limits<double>::infinity();
#pragma omp for schedule(static) nowait
      for (long j = 0; j < nb; ++j) {
        const double e = least_eig(W.d[j], &v[W.offS[j]], scr.data());
        out[j] = e;
        if (!(e == e)) loc = -std::numeric_limits<double>::infinity();
        else loc = std::min(loc, e);
      }
#pragma omp critical
      mn = std::min(mn, loc);
    }
    return mn;
  }
  // Is every block of v above its floor: v_j - factor floor_j 1 positive definite, by elimination (Cholesky)?
  bool blocks_above(const std::vector<R>& v, const std::vector<double>& floor_j, double factor) {
    int nfail = 0;
#pragma omp parallel reduction(+ : nfail)
    {
      std::vector<R> scr((size_t)W.dmax * W.dmax);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        const R g(factor * floor_j[j]);
        if (d == 1) { if (!(v[W.offS[j]] - g > R(0))) ++nfail; continue; }
        sm::unpack<R>(d, &v[W.offS[j]], scr.data());
        for (int i = 0; i < d; ++i) scr[i * d + i] -= g;
        if (!sm::chol<R>(d, scr.data())) ++nfail;
      }
    }
    return nfail == 0;
  }
  // per block, the size of the terms of which its slack c + A y is the sum: the largest entry of |c| + |B| |Atilde| |y|
  void slack_terms(std::vector<double>& out) {
    out.resize(nb);
    std::vector<double> ay(n), row(m, 0.0);
    for (int k = 0; k < n; ++k) ay[k] = std::fabs(to_double(y[k]));
#pragma omp parallel for schedule(static)
    for (long i0 = 0; i0 < m; i0 += 512) {
      const long i1 = std::min(m, i0 + 512);
      for (int k = 0; k < n; ++k) {
        if (ay[k] == 0.0) continue;
        const R* col = &W.At[(size_t)k * m];
        for (long i = i0; i < i1; ++i) row[i] += std::fabs(to_double(col[i])) * ay[k];
      }
    }
#pragma omp parallel for schedule(static)
    for (long j = 0; j < nb; ++j) {
      const int d = W.d[j], p = pdim(d), r = W.r[j];
      const R* Bj = &W.B[W.offB[j]];
      double terms = 0;
      for (int a = 0; a < p; ++a) {
        double tt = std::fabs(to_double(W.c[W.offS[j] + a]));
        for (int q = 0; q < r; ++q) tt += std::fabs(to_double(Bj[a * r + q])) * row[W.offR[j] + q];
        terms = std::max(terms, tt);
      }
      out[j] = terms;
    }
  }

  // ---- a floor under the rows --------------------------------------------------------------------------
  // |Atilde u|^2 >= floor |u|^2 for every u, for the rows as this stage holds them (the driver's certificate and the
  // bound on rho in run()), by Cholesky of G - (tau + allow) 1, G = Atilde^T Atilde.  allow bounds the backward error
  // of that factorisation, (n + 2) u tr(G), and the rounding of G, (m + 2048) u tr(G), u = 2^6 unit roundoffs of RF.
  // Computed once; it overwrites Ah.
  const RowsFloor& rows_floor() {
    if (!floor_.done) floor_ = gram_floor(nullptr);
    return floor_;
  }
  // The same for the rows times weights wrow[i] in [0, 1] (nullptr: none), for the driver's certificate; the rounding
  // of applying a weight in RF is the caller's to count.
  RowsFloor gram_floor(const std::vector<double>* wrow) {
    RowsFloor floor_;
    floor_.done = true;
    const double t0 = omp_get_wtime();
    const size_t tot = (size_t)m * n;
    std::vector<RF> G((size_t)n * n, RF(0));
    // With IpmOptions::tiled_factor: the product by groups of unknowns, where the rows have them, and the factor by blocks.  The
    // allowance below covers them as it covers the product of all rows and the loop.  In units of 2^-106 sqrt(G_kk G_ll) an entry
    // of the product of r rows is off by at most 1243 + 3 r / 32 (src/syrk_tiles.hpp), whatever the group; the update of an entry of
    // the factor by a block of 64 columns by at most 1250, n / 64 times, and its solve by less than 100: 20 n + 100 in all.  The
    // allowance counts 64 (n + m + 2050).
    const bool by_blocks = std::is_same_v<RF, dd> && opt.tiled_factor;
    const bool by_groups = by_blocks && !panels_.empty();
    if (by_groups) gram_by_groups(wrow, G);
    else if (room_for_rows(); wrow) {
#pragma omp parallel for schedule(static)
      for (int k = 0; k < n; ++k)
        for (long i = 0; i < m; ++i) Ah[(size_t)k * m + i] = (*wrow)[i] == 0.0 ? RF(0) : AtF[(size_t)k * m + i] * RF((*wrow)[i]);
    } else {
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < tot; ++i) Ah[i] = AtF[i];
    }
    bool tiled = by_groups;
    if constexpr (std::is_same_v<RF, dd>) {
      if (opt.schur_tiles && !tiled) {
        syrk_tiles::syrk(Ah.data(), m, n, G.data());
        tiled = true;
      }
    }
    if (!tiled) {
#pragma omp parallel for schedule(dynamic, 1)
      for (int k = 0; k < n; ++k)
        for (int l = k; l < n; ++l) G[(size_t)l * n + k] = dot_k(&Ah[(size_t)k * m], &Ah[(size_t)l * m], m);
    }
    double tr = 0;
    for (int k = 0; k < n; ++k) tr += to_double(G[(size_t)k * n + k]);
    const double unit = std::ldexp(1.0, -(RealInfo<RF>::bits() - 6));
    floor_.trace = tr;
    floor_.unit = unit;
    if (!(tr > 0) || !std::isfinite(tr)) { floor_.seconds = omp_get_wtime() - t0; return floor_; }
    const double allow = ((double)n + 2.0 + (double)m + 2048.0) * unit * tr;
    // Cholesky factor of the lower triangle of C (row-major), in place; false if a pivot is not positive
    auto factor = [&](std::vector<RF>& C) {
      if constexpr (std::is_same_v<RF, dd>) {
        double lo = 0, hi = 0;
        if (by_blocks && n >= TILED_MIN) return chol_tiles::factor(C.data(), n, &lo, &hi);
      }
      std::vector<RF> col(n);
      for (int j = 0; j < n; ++j) {
        if (!(C[(size_t)j * n + j] > RF(0)) || !is_finite(C[(size_t)j * n + j])) return false;
        const RF l = sqrt(C[(size_t)j * n + j]);
        C[(size_t)j * n + j] = l;
        const RF inv = RF(1) / l;
        for (int i = j + 1; i < n; ++i) { C[(size_t)i * n + j] *= inv; col[i] = C[(size_t)i * n + j]; }
#pragma omp parallel for schedule(static) if (n - j > 96)
        for (int i = j + 1; i < n; ++i) {
          const RF f = -C[(size_t)i * n + j];
          axpy_k(f, &col[j + 1], &C[(size_t)i * n + j + 1], (long)(i - j));
        }
      }
      return true;
    };
    std::vector<RF> C = G;
    double est = 0;
    if (factor(C)) {
      // inverse iteration: for a unit vector v, 1 / |G^-1 v| is at least the smallest eigenvalue, and comes down to it
      std::vector<RF> v(n);
      for (int k = 0; k < n; ++k) v[k] = RF(1.0 + 0.37 * std::sin(1.0 + 2.0 * (double)k));
      for (int it = 0; it < 16; ++it) {
        double nv = 0;
        for (int k = 0; k < n; ++k) nv += to_double(v[k]) * to_double(v[k]);
        if (!(nv > 0) || !std::isfinite(nv)) { est = 0; break; }
        const RF inv(1.0 / std::sqrt(nv));
        for (int k = 0; k < n; ++k) v[k] *= inv;
        for (int i = 0; i < n; ++i) {
          if (i > 0) v[i] -= dot_k(&C[(size_t)i * n], v.data(), (long)i);
          v[i] /= C[(size_t)i * n + i];
        }
        for (int i = n - 1; i >= 0; --i) {
          v[i] /= C[(size_t)i * n + i];
          if (i > 0) { const RF f = -v[i]; axpy_k(f, &C[(size_t)i * n], v.data(), (long)i); }
        }
        double nw = 0;
        for (int k = 0; k < n; ++k) nw += to_double(v[k]) * to_double(v[k]);
        est = nw > 0 && std::isfinite(nw) ? 1.0 / std::sqrt(nw) : 0;
      }
    }
    for (int attempt = 0; attempt < 10 && est > 0 && std::isfinite(est); ++attempt) {
      const double tau = std::ldexp(est, -(attempt + 1));
      if (!(tau > 4.0 * allow)) break;   // (a floor within the rounding of this arithmetic is none)
      C = G;
      const RF shift(tau + allow);
      for (int k = 0; k < n; ++k) C[(size_t)k * n + k] -= shift;
      if (factor(C)) { floor_.ok = true; floor_.floor = tau; break; }
    }
    floor_.seconds = omp_get_wtime() - t0;
    if (getenv("SCONE_DEBUG"))
      fprintf(stderr, "%s [debug] floor under the rows: smallest eigenvalue of their Gram matrix about %.3e, established %s%.3e; trace %.3e; "
              "allowance of this arithmetic %.3e; %.3f s\n", opt.tag, est, floor_.ok ? ">= " : "not: ", floor_.floor, tr, allow, floor_.seconds);
    return floor_;
  }

  // Phase 1: centre on the central path of b at mu1 (s = c + A y, A^T x + b = 0, x o s = mu1 e) by Newton iterations,
  // from the least-squares start (cold) or from the current, strictly feasible (y, s).  mu1 <= 0 on entry: it is set to
  // kappa sqrt(b^T H^-1 b), H the barrier Hessian at the start.  Returns the iterations, or a CENTRE_ code (< 0).
  int centre(double& mu1, bool cold) {
    use_qr_ = false;
    doubles_off_ = in_doubles_ = false;
    yref.clear();   // set below, if the centring succeeds
    {   // (mu1 below would be zero, in any arithmetic)
      bool no_objective = true;
      for (int k = 0; k < n; ++k)
        if (!(b[k] == R(0))) { no_objective = false; break; }
      if (no_objective) return CENTRE_NO_OBJECTIVE;
    }
    hot_raised_ = 0;
    if (cold) {
      if (!schur(true)) return -1;
      std::vector<R> g(n);
      applyAT(W.c, g);
      for (int k = 0; k < n; ++k) g[k] = -g[k];
      solve(g);
      y = g;
      applyA(y, s);
      for (long a = 0; a < pt; ++a) s[a] += W.c[a];
      if (!shift_interior(s, opt.init_s)) return -1;
    } else if (opt.hot_floor > 0) {
      const long raised = raise_blocks(s, opt.hot_floor, std::max(opt.hot_floor, opt.init_s));
      if (raised < 0) return -1;
      hot_raised_ = raised;
    }
    invert_blocks(s, x);
    if (!(mu1 > 0)) {
      rho_ = opt.rho0;
      if (!scaling() || !schur(false)) return -1;
      std::vector<R> v = b;
      solve(v);
      R d2(0);
      for (int k = 0; k < n; ++k) d2 += b[k] * v[k];
      mu1 = opt.kappa * std::sqrt(std::max(0.0, to_double(d2)));
      if (!(mu1 > 0)) return -1;
    }
    R f(mu1);
    for (long a = 0; a < pt; ++a) x[a] *= f;
    const int itc = pd_newton(true, mu1, opt.center_maxit, "centring");
    if (itc >= 0) yref = y;
    return itc;
  }

  // diagnostic (SCONE_DUMP): per block its index, size, smallest eigenvalue of s, trace of s and trace of x
  void dump_blocks(const char* path) {
    FILE* f = fopen(path, "w");
    if (!f) return;
    std::vector<R> scr((size_t)2 * W.dmax * W.dmax + W.dmax);
    for (long j = 0; j < nb; ++j) {
      const int d = W.d[j];
      double mn = to_double(sm::min_eig<R>(d, &s[W.offS[j]], scr.data()));
      double tr = 0, trs = 0;
      for (int i = 0; i < d; ++i) { tr += to_double(x[W.offS[j] + pk(i, i)]); trs += to_double(s[W.offS[j] + pk(i, i)]); }
      fprintf(f, "%ld %d %.6e %.6e %.6e\n", j, d, mn, trs, tr);
    }
    fclose(f);
  }

  // Primal-dual Newton iterations towards  x o s = mu e  (no predictor).
  int pd_newton(bool use_b, double mu, int maxit, const char* label) {
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<R> rs(pt), rx(n), Hrs(pt), t(pt), wv(pt), rhs(n), dy(n), ds(pt), dx(pt), Hds(pt);
    const double t_start = omp_get_wtime();
    int cut_run = 0;                       // iterations in a row, up to the latest, whose step in s the boundary has cut
    int crawl = 0;                         // --hot-start: iterations in a row with both steps below a hundredth
    std::vector<double> slack0, slack1;    // per block, the smallest eigenvalue of s: when that run began, and now
    double yn_trail[16] = {0};             // |y| at the last sixteen iterations
    double ex_last = 0;                    // the residual of the multiplier equation at the latest iteration
    if (opt.verbose)
      printf("%s %s:  it   decrement   resid(s)   resid(x)  centrality          step-s step-x    |y|      time\n", opt.tag, label);
    for (int it = 0; it < maxit; ++it) {
      applyA(y, rs);
      for (long a = 0; a < pt; ++a) rs[a] = rs[a] + W.c[a] - s[a];
      applyAT(x, rx);
      if (use_b)
        for (int k = 0; k < n; ++k) rx[k] += b[k];
      rho_ = opt.rho0 * mu;
      if (rho_ > 0) {
        const R rr(rho_);
        for (int k = 0; k < n; ++k) rx[k] -= rr * y[k];
      }
      if (!scaling()) return -1;
      if (!schur(false)) return -1;
      double lo = inf, hi = 0;
      for (long a = 0; a < W.D; ++a) { double l2 = to_double(lam[a]); l2 = l2 * l2 / mu; lo = std::min(lo, l2); hi = std::max(hi, l2); }
      applyH(rs, Hrs);
      centering_rhs(mu, wv);
      for (long a = 0; a < pt; ++a) t[a] = wv[a] - Hrs[a];
      applyAT(t, rhs);
      for (int k = 0; k < n; ++k) rhs[k] += rx[k];
      dy = rhs;
      solve(dy);
      R dec2(0);
      for (int k = 0; k < n; ++k) dec2 += rhs[k] * dy[k];
      const double dec = std::sqrt(std::max(0.0, to_double(dec2)) / mu);
      double es = 0, ex = 0, yn = 0;
      for (long a = 0; a < pt; ++a) es = std::max(es, std::fabs(to_double(rs[a])));
      for (int k = 0; k < n; ++k) { ex = std::max(ex, std::fabs(to_double(rx[k]))); yn += to_double(y[k]) * to_double(y[k]); }
      applyA(dy, ds);
      for (long a = 0; a < pt; ++a) ds[a] += rs[a];
      applyH(ds, Hds);
      for (long a = 0; a < pt; ++a) dx[a] = wv[a] - Hds[a];
      const double as = max_step(ds, true, nullptr), ax = max_step(dx, false, nullptr);
      const double ap = (as > 1.2) ? 1.0 : std::min(1.0, 0.9 * as), ad = (ax > 1.2) ? 1.0 : std::min(1.0, 0.9 * ax);
      if (opt.verbose)
        printf("%s %s: %3d  %9.2e  %9.2e  %9.2e  [%.1e, %.1e]  %5.3f  %5.3f  %8.2e %6.1fs\n", opt.tag, label, it, dec, es, ex, lo,
               hi, ap, ad, std::sqrt(yn), omp_get_wtime() - t_start);
      if (dec < opt.center_tol && lo > 0.3 && hi < 3.0 && es < 1e-9) {
        if (es > 0) {   // remove the last trace of s - (c + A y)
          applyA(y, s);
          for (long a = 0; a < pt; ++a) s[a] += W.c[a];
          if (!(min_eig_all(s) > 0)) return -1;
        }
        return it;
      }
      if (!(ap > 0) || !(ad > 0) || !std::isfinite(dec)) return CENTRE_FAILED;
      // --hot-start: a point from which the centring does not move is given up at once (the centring from scratch follows).
      crawl = opt.hot_floor > 0 && ap < 0.01 && ad < 0.01 ? crawl + 1 : 0;
      if (crawl >= 10) return CENTRE_FAILED;
      // A feasible set without interior shows as slacks that shrink together while the boundary cuts every step, and so
      // does a thin one: at the counts of `due`, the blocks whose slack is down to 2^-(cut_run - 1) of what it was when
      // the cut steps began go to opt.no_interior, which decides exactly.
      if (ap < 1.0) {
        if (cut_run == 0 && opt.no_interior) block_slacks(slack0);
        ++cut_run;
        const int third = cut_run / 3;
        const bool due = cut_run >= 8 && ((cut_run & (cut_run - 1)) == 0 || (cut_run % 3 == 0 && (third & (third - 1)) == 0));   // 8, 12, 16, 24, 32, 48, ...
        if (opt.no_interior && due) {
          block_slacks(slack1);
          const double shrunk = std::ldexp(1.0, -(cut_run - 1));
          std::vector<long> blocks;
          for (long j = 0; j < nb; ++j)
            if (slack1[j] <= shrunk * slack0[j]) blocks.push_back(j);
          if (!blocks.empty() && opt.no_interior(blocks)) return CENTRE_NO_INTERIOR;
        }
      } else cut_run = 0;
      R apR(ap), adR(ad);
      for (int k = 0; k < n; ++k) y[k] += apR * dy[k];
      for (long a = 0; a < pt; ++a) { s[a] += apR * ds[a]; x[a] += adR * dx[a]; }
      if (ap == 1.0 && es > 0) {
        // s = c + A y holds up to rounding: recompute it exactly
        applyA(y, s);
        for (long a = 0; a < pt; ++a) s[a] += W.c[a];
        if (!(min_eig_all(s) > 0)) return CENTRE_FAILED;
      }
      yn_trail[it % 16] = std::sqrt(yn);
      ex_last = ex;
      if (opt.iterations) opt.iterations->push_back({false, mu, 0.0, 0.0, 0.0, ex, es, ad, ap, omp_get_wtime(), opt.tag});
    }
    // The iteration limit: CENTRE_LIMIT (more digits would repeat these iterations) only if the last Newton system, the
    // slacks and the residual of the multiplier equation are all well resolved by this arithmetic.
    if (maxit < 16) return CENTRE_FAILED;
    {
      std::vector<R> hd(n);
      apply_S(dy, hd);
      double lin = 0, top = 0;
      for (int k = 0; k < n; ++k) { lin = std::max(lin, std::fabs(to_double(hd[k] - rhs[k]))); top = std::max(top, std::fabs(to_double(rhs[k]))); }
      lin = top > 0 ? lin / top : inf;
      const double lost = digits_lost(), terms_x = multiplier_terms();
      const double ulp = std::ldexp(1.0, -(int)RealInfo<R>::bits());
      const double y_now = yn_trail[(maxit - 1) % 16], y_then = yn_trail[(maxit - 11) % 16];
      const bool sound = std::isfinite(lin) && lin <= 1e-8 && std::isfinite(lost) && lost * ulp <= 1e-6 && std::isfinite(terms_x) && terms_x * ulp <= 1e-6 * ex_last;
      if (getenv("SCONE_DEBUG"))
        fprintf(stderr, "%s [debug] %s: iteration limit; residual of the last Newton system %.2e of its right-hand side; the terms of a slack are up to "
                "%.2e times the slack; the residual of the multiplier equation is %.2e, its terms %.2e (the arithmetic resolves 2^-%d = %.1e); "
                "|y| %.6e ten iterations ago, %.6e now: %s\n",
                opt.tag, label, lin, lost, ex_last, terms_x, (int)RealInfo<R>::bits(), ulp, y_then, y_now, sound ? "not for lack of digits" : "possibly for lack of digits");
      return sound ? CENTRE_LIMIT : CENTRE_FAILED;
    }
  }

  // per block, the smallest eigenvalue of s (for the test of pd_newton for a feasible set without interior)
  void block_slacks(std::vector<double>& out) {
    out.resize(nb);
#pragma omp parallel
    {
      std::vector<R> scr((size_t)2 * W.dmax * W.dmax + W.dmax);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) out[j] = to_double(sm::min_eig<R>(W.d[j], &s[W.offS[j]], scr.data()));
    }
  }

  // The size of the terms of which A^T x is the sum: the largest, over the variables, of sum_i |A_ik| |x_i|.
  double multiplier_terms() {
    std::vector<double> wabs(m, 0.0);
#pragma omp parallel for schedule(static)
    for (long j = 0; j < nb; ++j) {
      const int d = W.d[j], p = pdim(d), r = W.r[j];
      const R* Bj = &W.B[W.offB[j]];
      for (int q = 0; q < r; ++q) {
        double acc = 0;
        for (int a = 0; a < p; ++a) acc += std::fabs(to_double(Bj[a * r + q])) * std::fabs(to_double(x[W.offS[j] + a])) * (double)wt[d][a];
        wabs[W.offR[j] + q] = acc;
      }
    }
    double worst = 0;
#pragma omp parallel for schedule(static) reduction(max : worst)
    for (int k = 0; k < n; ++k) {
      const R* col = &W.At[(size_t)k * m];
      double acc = 0;
      for (long i = 0; i < m; ++i) acc += std::fabs(to_double(col[i])) * wabs[i];
      worst = std::max(worst, acc);
    }
    return worst;
  }

  // The largest ratio, over the blocks, of the size of the terms of which the slack c + A y is the sum to the
  // smallest eigenvalue of s: the digits that the cancellation takes.  Infinite if a slack is not positive.
  double digits_lost() {
    std::vector<double> ay(n), row(m, 0.0);
    for (int k = 0; k < n; ++k) ay[k] = std::fabs(to_double(y[k]));
#pragma omp parallel for schedule(static)
    for (long i0 = 0; i0 < m; i0 += 512) {
      const long i1 = std::min(m, i0 + 512);
      for (int k = 0; k < n; ++k) {
        if (ay[k] == 0.0) continue;
        const R* col = &W.At[(size_t)k * m];
        for (long i = i0; i < i1; ++i) row[i] += std::fabs(to_double(col[i])) * ay[k];
      }
    }
    double worst = 0;
#pragma omp parallel
    {
      std::vector<R> scr((size_t)2 * W.dmax * W.dmax + W.dmax);
      double loc = 0;
#pragma omp for schedule(static) nowait
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j], p = pdim(d), r = W.r[j];
        const R* Bj = &W.B[W.offB[j]];
        double terms = 0;
        for (int a = 0; a < p; ++a) {
          double t = std::fabs(to_double(W.c[W.offS[j] + a]));
          for (int q = 0; q < r; ++q) t += std::fabs(to_double(Bj[a * r + q])) * row[W.offR[j] + q];
          terms = std::max(terms, t);
        }
        const double slack = to_double(sm::min_eig<R>(d, &s[W.offS[j]], scr.data()));
        const double ratio = slack > 0 ? terms / slack : std::numeric_limits<double>::infinity();
        loc = std::max(loc, ratio == ratio ? ratio : std::numeric_limits<double>::infinity());
      }
#pragma omp critical
      worst = std::max(worst, loc);
    }
    return worst;
  }

  IpmResult run() {
    IpmResult res;
    doubles_off_ = in_doubles_ = false;
    std::vector<R> rs(pt), rx(n), Hrs(pt), t(pt), wv(pt), rhs(n), dy(n), ds(pt), dx(pt), Hds(pt);
    std::vector<R> dsS(W.sumd2), dxS(W.sumd2);
    std::vector<double> S1, X1;   // ds and dx in the scaled space, as doubles (corrections)
    const double inf = std::numeric_limits<double>::infinity();
    double best_merit = inf, last_ap = 0, last_ad = 0, prev_rxn = 0, prev_mu = 0, merit = inf;
    int no_progress = 0, tiny_steps = 0, exhausted = 0;
    bool own = false;   // the last step of x was one of own_steps: last_ad is then the common step that it was not held to
    double mu_ring[6] = {0, 0, 0, 0, 0, 0};   // the complementarity of the last six iterations (see the end of the digits, below)
    long mu_count = 0;
    int watched = 0;   // iterates in a row of the kind that the watch counts (IpmOptions::watch)
    int travel_iters = 0, rebased = 0;
    bool travelled = false;
    // The best iterate so far among those that the scaling accepted (s and x inside the
    // cone), with its numbers: what the run gives back if it ends stuck (see the end).
    std::vector<R> yb, sb, xb;
    IpmResult kept;
    double kept_merit = inf;
    bool stuck = false;
    // (gap_metric) How two iterates compare, for progress and for the best iterate: class 0, rho within its limit,
    // beats class 1; in class 1 the smaller residuals win; in class 0 the smaller val, the larger of the residuals and
    // of the gap in units of the objective, obj_scale (1 + rho) x.s (the relative gap stays at 1 while the two
    // objectives have opposite signs).  Under "distance" every iterate is of class 0 and val is merit.
    int cls = 0, best_cls = opt.gap_metric ? 2 : 0, kept_cls = best_cls;
    double val = inf;
    // (gap_metric) An objective that does not depend on y: every feasible point is a solution, with zero multipliers,
    // and the first feasible iterate is accepted (on an unbounded feasible set rho would never come below 1).
    bool flat_objective = opt.gap_metric;
    for (int k = 0; k < n && flat_objective; ++k)
      if (!(b[k] == R(0))) flat_objective = false;
    // No reference point given: the distance is counted from where this run starts (not from the origin, which is no
    // point of the problem).
    if ((int)yref.size() != n) yref = y;
    std::vector<R> rm, zm, hz;   // (gap_metric) the residual of the multiplier equation on the scale of its largest entry, S^-1 of it, and S times that
    // (gap_metric) sigma^2 of the bound on rho below: the driver's (Work::sig2, with Work::scale) or the floor that
    // this stage establishes for its rows; zero if there is none, and rho_m then stays infinite.
    const bool own_floor = opt.gap_metric && W.sig2 > 0 && W.weak && rows_floor().ok;
    const double sigma2 = !opt.gap_metric ? 0.0 : own_floor ? rows_floor().floor : W.sig2 > 0 ? W.sig2 : (rows_floor().ok ? rows_floor().floor : 0.0);
    const bool scaled = opt.gap_metric && W.sig2 > 0 && !own_floor && (long)W.scale.size() == W.D;
    // (gap_metric) The anchor yanchor (see there), its slack ta and the smallest eigenvalue of each block of it, ma.
    std::vector<R> ta, ysave;
    std::vector<double> ma, mt, terms;
    double anchor_depth = -inf;
    if (opt.gap_metric && (int)yanchor.size() == n) {
      slack_at(yanchor, ta);
      anchor_depth = block_min_eigs(ta, ma);
      if (!(anchor_depth > 0) || !std::isfinite(anchor_depth)) { yanchor.clear(); anchor_depth = -inf; }
    } else yanchor.clear();
    int not_offered = 0;   // (gap_metric) iterations in a row that passed the test and could not be offered
    bool had_x = false;    // (IpmOptions::hold_mu) an iterate of this entry has had rho below 1 ...
    double had_perr = 0;   // ... the last of them with this largest |A^T x + b| ...
    int lost_x = 0;        // ... and so many after it were lost: see the test that counts them
    bool wait_for_y = false;   // (IpmOptions::hold_mu) this iterate has passed the test and its y is not inside every constraint yet
    double prev_derr = 0;  // (gap_metric) c + A y - s of the iterate before, for the same question about the slacks
    // (gap_metric) rho of the last three iterates, and the offers that are left of the second kind (see the acceptance)
    double rho_trail[3] = {inf, inf, inf};
    int unsure_left = opt.unsure_offers;
    auto head = [&]() {
      if (opt.verbose && opt.gap_metric)
        printf("%s  it      mu           c.x                   b.y          cert.gap     rho    A^Tx+b  c+Ay-s   step-y step-x    time\n", opt.tag);
      else if (opt.verbose)
        printf("%s  it      mu           c.x                   b.y          cert.gap  A^Tx+b  c+Ay-s   step-y step-x    time\n", opt.tag);
    };
    const bool judged = opt.start_rho_max > 0;   // --hot-start: the start is judged first
    int small_steps = 0;                         // and its first iterations: those in a row with both steps below START_STEP
    if (!judged) head();
    const double t_start = omp_get_wtime();
    for (int it = 0; it <= opt.maxit; ++it) {
      double t0 = omp_get_wtime();
      // ---- residuals and objectives ------------------------------------
      applyA(y, rs);
      for (long a = 0; a < pt; ++a) rs[a] = rs[a] + W.c[a] - s[a];
      applyAT(x, rx);
      for (int k = 0; k < n; ++k) rx[k] += b[k];
      R xs = ip_all(x, s), cx = ip_all(W.c, x), by(0);
      for (int k = 0; k < n; ++k) by += b[k] * y[k];
      const double mu = to_double(xs) / (double)W.D;
      rho_ = opt.rho0 * mu;
      if (rho_ > 0) {
        const R rr(rho_);
        for (int k = 0; k < n; ++k) rx[k] -= rr * y[k];
      }
      const double pobj = opt.obj_scale * to_double(cx) + opt.obj_const;
      const double dobj = opt.obj_scale * to_double(by) + opt.obj_const;
      double perr = 0, derr = 0, rx2 = 0;
      for (int k = 0; k < n; ++k) {
        const double v = to_double(rx[k]);
        perr = std::max(perr, std::fabs(v));
        rx2 += v * v;
      }
      // s = c + A y to the last bit?  Decided in R: as a double, a residual below the range of doubles would be zero.
      bool s_exact = true;
      for (long a = 0; a < pt; ++a) {
        derr = std::max(derr, std::fabs(to_double(rs[a])));
        if (!(rs[a] == R(0))) s_exact = false;
      }
      if (opt.none_below > 0 && it > opt.none_wait && derr > 0) {
        const double xc = to_double(xs + ip_all(x, rs));   // x.(c + A y)
        if (xc < 0) {
          double e2 = 0, size2 = 0;
          for (int k = 0; k < n; ++k) { const double v = to_double(rx[k] + R(rho_) * y[k] - b[k]); e2 += v * v; }
          for (long j = 0; j < nb; ++j) {
            const int d = W.d[j];
            const long o = W.offS[j];
            for (int i = 0; i < d; ++i)
              for (int k = 0; k <= i; ++k) { const double v = to_double(s[o + pk(i, k)] + rs[o + pk(i, k)]); size2 += (i == k ? 1.0 : 2.0) * v * v; }
          }
          const double e = std::sqrt(e2);
          if (xc + 4.0 * e * std::sqrt(size2) < 0) {
            const double least = min_eig_all(x);
            double top = 0;
            for (long j = 0; j < nb; ++j) for (int i = 0; i < W.d[j]; ++i) top = std::max(top, to_double(x[W.offS[j] + pk(i, i)]));
            if (least > 0 && std::isfinite(top) && (e <= opt.none_below * least || e <= opt.none_far * top)) {
              res.status = 4; res.iters = it; res.none_eta = e / least; res.none_size = e / top;
              res.pobj = pobj; res.dobj = dobj; res.perr = perr; res.derr = derr; res.mu = mu;
              break;
            }
          }
        }
      }
      // The inner solves (mixed precision) must leave less than a hundredth of the residual of A^T x + b: otherwise
      // they feed it, and the test for exhaustion below takes that noise for the end of the digits.
      lin_abs_ = perr > 0 ? 0.01 * perr : inf;
      // The gap of the rule "distance": b.y* <= b.y + x.s + |r| |y* - y| for every feasible y*, r = A^T x + b, with
      // |y* - y| at most opt.radius or, without one, ESTIMATED as twice the distance travelled from yref.
      const double comp = to_double(xs);
      double dist = opt.radius;
      if (!(dist > 0)) {
        double d2 = 0;
        for (int k = 0; k < n; ++k) { const double dk = to_double(y[k] - yref[k]); d2 += dk * dk; }
        dist = 2.0 * std::sqrt(d2);
      }
      // The norm of the residual: below 1e-150 the squares underflow as doubles, and it is formed on the scale of its
      // largest component.
      double rxn = std::sqrt(rx2);
      if (perr > 0 && perr < 1e-150) {
        double q2 = 0;
        for (int k = 0; k < n; ++k) { const double q = to_double(rx[k]) / perr; q2 += q * q; }
        rxn = perr * std::sqrt(q2);
      }
      // The gap of the rule "metric": b.y* <= b.y + (1 + rho) x.s for every feasible y* when y is feasible, x is in the
      // cone and rho = sqrt(r^T M^-1 r) <= 1, M = A^T (x (x) x) A.  rho_m bounds rho (rho0 = 0) from the factor of this
      // iterate, whatever solve() returns: rho^2 <= r^T S^-1 r / min lam^2, r^T S^-1 r = r.z + z.f + f^T S^-1 f for
      // f = r - S z, and f^T S^-1 f <= |f|^2 / (sigma p)^2.  r carries rounding: a point that passes is only offered.
      double rho_m = inf, t1 = 0, t2 = 0, t3 = 0;
      bool scal_ok = true;   // (gap_metric) the scaling and the factor of this iterate exist
      if (opt.gap_metric) {
        t1 = omp_get_wtime();
        scal_ok = scaling();
        t2 = omp_get_wtime();
        if (scal_ok) scal_ok = schur(false);
        t3 = omp_get_wtime();
        if (scal_ok) {
          res.t_scal += t2 - t1; res.t_schur += t_schur_last; res.t_chol += t_chol_last;
          rm = rx;   // r = A^T x + b itself: without the proximal term of the path
          if (rho_ > 0) {
            const R rr(rho_);
            for (int k = 0; k < n; ++k) rm[k] += rr * y[k];
          }
          // (everything in the arithmetic of the stage: as doubles, a residual of 1e-170 has no square, and lam^2 can be zero)
          R top(0), l2min = lam[0] * lam[0];
          for (int k = 0; k < n; ++k) { const R a = rabs(rm[k]); if (a > top) top = a; }
          for (long a = 1; a < W.D; ++a) { const R l2 = lam[a] * lam[a]; if (l2 < l2min) l2min = l2; }
          if (flat_objective || top == R(0)) rho_m = 0;   // (zero to the last digit of this arithmetic: for the certificate to judge)
          else if (is_finite(top) && l2min > R(0) && sigma2 > 0) {
            const R inv = R(1) / top;
            for (int k = 0; k < n; ++k) rm[k] *= inv;
            // 1 / (sigma p)^2 <= (largest trace of P_j^-1)^2 / sigma^2
            R rmax2(0);
            for (long j = 0; j < nb; ++j) {
              const int d = W.d[j];
              const R* Rj = &Rm[W.offD[j]];
              R f2(0);
              for (int i = 0; i < d; ++i) {
                R row2(0);
                for (int k = 0; k < d; ++k) row2 += Rj[i * d + k] * Rj[i * d + k];
                if (scaled) { const R& sc = W.scale[W.offL[j] + i]; row2 = row2 / (sc * sc); }
                f2 += row2;
              }
              if (f2 > rmax2 || !is_finite(f2)) rmax2 = f2;
            }
            const R weight = rmax2 * rmax2 / R(sigma2);
            R q(0), left(0);
            bool okq = is_finite(weight);
            hz.resize(n);
            for (int round = 0; round < 4 && okq; ++round) {
              zm = rm;
              const double before = in_doubles_ ? largest(rm) : 0;
              bear_ = 0.5 * before;     // (one round, whose outcome is looked at here)
              if (in_doubles_ && rate_ < 0) rate_ = 0;
              solve(zm);
              bear_ = 0;
              apply_S(zm, hz);
              R rz(0), zf(0), ff(0);
              for (int k = 0; k < n; ++k) {
                const R fk = rm[k] - hz[k];   // f = r - S z
                rz += rm[k] * zm[k];
                zf += zm[k] * fk;
                ff += fk * fk;
                rm[k] = fk;
              }
              if (in_doubles_) rate_ = std::max(rate_, largest(rm) / before);
              q += rz + zf;
              left = ff * weight;
              if (!is_finite(q) || !is_finite(left)) { okq = false; break; }
              if (!(left > q * R(1e-3))) break;   // what the solves leave no longer counts
            }
            q += left;
            if (okq && q > R(0) && is_finite(q)) {
              const double v = to_double(top * sqrt(q / l2min));
              if (v == v) rho_m = v;
            }
          }
        }
      }
      // (gap_metric: the residual term is rho times the complementarity, and takes the place of |r| times the distance)
      const double noise = opt.gap_metric ? (rho_m < inf && comp == comp ? comp * rho_m : inf) : rxn * dist;
      // (gap_metric: relative to |b.y + (1 + rho) x.s| + |b.y|, as the certificate measures it; not to |c.x| + |b.y|:
      // c.x differs from b.y + x.s by r.y, and is no bound while the multipliers miss their equation)
      auto rel_to_bound = [&](double claim, double by) {   // claim: the bound less b.y, in units of the objective
        if (!(claim == claim) || !std::isfinite(claim)) return inf;
        return claim / std::max(1.0, std::fabs(by + claim) + std::fabs(by));
      };
      const double gap = flat_objective ? 0.0
                         : opt.gap_metric ? rel_to_bound(opt.obj_scale * (comp + noise), dobj)
                                          : opt.obj_scale * (comp + noise) / std::max(1.0, std::fabs(pobj) + std::fabs(dobj));
      merit = std::max(gap, std::max(perr, derr));
      res.iters = it; res.pobj = pobj; res.dobj = dobj; res.gap = gap; res.perr = perr; res.derr = derr; res.mu = mu; res.comp = comp;
      if (opt.gap_metric) res.rho = rho_m;
      if (judged && it == 0) {
        res.start_rho = opt.gap_metric && scal_ok ? rho_of(start_residual) : inf;
        if (!(res.start_rho <= opt.start_rho_max) || !(mu < 2.0 * opt.start_mu && opt.start_mu < 2.0 * mu)) { res.status = 3; break; }
        head();
      }
      if (judged && it > 0 && it <= START_LOOK) {
        small_steps = std::max(last_ap, last_ad) < START_STEP ? small_steps + 1 : 0;
        if (small_steps == 2) { res.status = 3; res.start_stuck = true; break; }
      }
      if (opt.keep_ratio > 0 && scal_ok && rho_m <= START_RHO && mu > 0 && std::isfinite(mu) &&
          (kept_points.empty() || mu * opt.keep_ratio <= kept_points.back().mu)) {
        // the slacks go with it unless they are c + A y, to WATCH_SLACK, and that is inside every constraint
        bool own_slacks = !(derr < WATCH_SLACK);
        if (!own_slacks && !s_exact) {
          for (long a = 0; a < pt; ++a) t[a] = rs[a] + s[a];
          own_slacks = !(min_eig_all(t) > 0);
        }
        kept_points.push_back({mu, steps_before + it, y, x, own_slacks ? s : std::vector<R>()});
      }
      if (opt.verbose && opt.gap_metric)
        printf("%s %3d  %9.2e  %20.13e  %20.13e  %8.1e  %8.1e  %8.1e %8.1e   %5.3f  %5.3f  %6.1fs\n", opt.tag, it, mu, pobj, dobj, gap, rho_m,
               perr, derr, last_ap, last_ad, omp_get_wtime() - t_start);
      else if (opt.verbose)
        printf("%s %3d  %9.2e  %20.13e  %20.13e  %8.1e  %8.1e %8.1e   %5.3f  %5.3f  %6.1fs\n", opt.tag, it, mu, pobj, dobj, gap, perr,
               derr, last_ap, last_ad, omp_get_wtime() - t_start);
      // Rule "distance" without a radius: the estimated distance is zero where the path starts, so the residual must
      // also be below feas_tol.  (Rule "metric": rho_m within its limit.)
      const bool resid_ok = opt.gap_metric ? rho_m <= opt.rho_max : (opt.radius > 0 || perr <= opt.feas_tol);
      // (the class and the value of this iterate, for the comparisons described above: set before any way out of the loop)
      cls = opt.gap_metric && !resid_ok ? 1 : 0;
      val = cls ? std::max(perr, derr)
                : opt.gap_metric ? std::max(flat_objective ? 0.0 : opt.obj_scale * (comp + noise), std::max(perr, derr)) : merit;
      if (opt.gap_metric) {
        // ---- the rule of the certificate: the point is offered ----
        // The true slack of this iterate, c + A y (s is carried separately and differs from it by rs).
        for (long a = 0; a < pt; ++a) t[a] = rs[a] + s[a];
        // (The smallest eigenvalue of every block of it, mt: for the anchor while the path has none, and for an iterate
        // that passes the test.)
        bool have_mt = false;
        if (!(anchor_depth > 0)) {
          const double depth = block_min_eigs(t, mt);
          have_mt = true;
          if (depth > anchor_depth && std::isfinite(depth)) { yanchor = y; ta = t; ma = mt; anchor_depth = depth; }
        }
        // A path without an anchor (its iterates keep c + A y outside the cone by a fraction of the slacks, see
        // restore_point) tries at every iterate the point of a full step towards the centre.
        if (!(anchor_depth > 0) && scal_ok && !s_exact) {
          std::vector<R> yc, tc;
          std::vector<double> mc;
          if (restore_point(rs, rx, mu, yc, tc)) {
            const double depth_c = block_min_eigs(tc, mc);
            if (depth_c > 0 && std::isfinite(depth_c)) { yanchor = yc; ta = tc; ma = mc; anchor_depth = depth_c; }
          }
        }
        bool passed = gap < opt.gap_tol && resid_ok && comp <= opt.offer_below;
        // A second kind of offer: x.s alone within the gap, and rho not halved in three iterations (off a centred path
        // rho can stay above 1, while the certificate, which moves the multipliers, may hold).  Nothing is claimed of
        // such a point, and a refusal changes nothing in what follows.
        bool unsure = false;
        if (!passed && scal_ok && !resid_ok && unsure_left > 0 && comp <= opt.unsure_below && it >= 3 && !flat_objective) {
          const double gap_c = rel_to_bound(opt.obj_scale * comp, dobj);
          if (gap_c < opt.gap_tol && !(rho_m < 0.5 * rho_trail[it % 3])) unsure = passed = true;
        }
        rho_trail[it % 3] = rho_m;
        if (passed && !have_mt) block_min_eigs(t, mt);
        if (passed) {
          // A point is offered only if every block of c + A y is above `guard` times the size of its terms (beyond the
          // rounding of this arithmetic).  If one is not, y moves towards the anchor, y <- y + theta (y_anchor - y), by
          // twice the smallest theta that lifts every block (the smallest eigenvalue of a sum is at least the sum of
          // the smallest eigenvalues); x is not touched, and the gap is taken again with x.(c + A y).
          slack_terms(terms);
          const double guard = 64.0 * ((double)n + 8.0) * std::ldexp(1.0, -(RealInfo<R>::bits() - 2));
          double theta = 0;
          bool possible = true;
          bool outside = false;    // a block of c + A y is outside the cone by more than rounding: the iterate itself has not arrived
          bool far_lift = false;   // ... or the anchor would have to carry a quarter of the point
          bool on_its_way = false; // (IpmOptions::hold_mu) such a block, whether or not the anchor would lift it
          bool no_anchor = false;  // a slack is within rounding of zero and there is no anchor deep enough to lift it
          bool short_gap = false;  // lifted above the rounding of this arithmetic, the point misses the gap that the iterate itself meets
          for (long j = 0; j < nb; ++j) {
            const double g = guard * terms[j];
            if (mt[j] >= g) continue;
            if (opt.hold_mu && mt[j] < -64.0 * g) on_its_way = true;
            // (also for a block outside the cone: (1 - theta) mt + theta ma bounds its smallest eigenvalue whatever the
            // sign of mt; a theta above a quarter is refused below)
            if (anchor_depth > 0 && ma[j] > 4.0 * g && ma[j] > mt[j]) theta = std::max(theta, (g - mt[j]) / (ma[j] - mt[j]));
            else if (!(mt[j] >= -64.0 * g)) { possible = false; outside = true; }
            else { possible = false; no_anchor = true; }
          }
          theta *= 2.0;
          if (possible && theta > 0.25) { possible = false; far_lift = true; }
          for (long j = 0; j < nb; ++j) terms[j] *= guard;   // (from here on: the floor of each block)
          // (the eigenvalues above are estimates; what counts is the elimination of every block less its floor)
          if (possible && theta == 0 && !blocks_above(t, terms, 1.0)) possible = false;
          double dobj_y = dobj;
          R xt(0);
          // the gap of the iterate with its own true slack, before anything is moved
          const double gap_own = flat_objective ? 0.0 : rel_to_bound(opt.obj_scale * to_double(ip_all(x, t)) * (unsure ? 1.0 : 1.0 + rho_m), dobj);
          if (possible && theta > 0) {
            ysave = y;
            const R th(theta);
            for (int k = 0; k < n; ++k) y[k] += th * (yanchor[k] - y[k]);
            slack_at(y, t);
            if (!blocks_above(t, terms, 0.5)) possible = false;
            R by2(0);
            for (int k = 0; k < n; ++k) by2 += b[k] * y[k];
            dobj_y = opt.obj_scale * to_double(by2) + opt.obj_const;
          }
          if (possible) {
            xt = ip_all(x, t);
            const double gap_y = flat_objective ? 0.0 : rel_to_bound(opt.obj_scale * to_double(xt) * (unsure ? 1.0 : 1.0 + rho_m), dobj_y);
            if (gap_y < opt.gap_tol) {
              s = t;
              res.derr = 0; res.dobj = dobj_y; res.gap = gap_y; res.theta = theta; res.comp = to_double(xt);
              res.unsure = unsure;
              res.status = 0;
              break;
            }
            possible = false;
            // (the lift costs more complementarity than the gap leaves: more iterations do not change that, unless the iterate still
            // comes nearer to the cone)
            if (theta > 0 && gap_own < opt.gap_tol && !on_its_way) short_gap = true;
            else outside = true;   // (with its true slack the point is not within the gap asked yet: on its way)
          }
          if (!ysave.empty()) { y = ysave; ysave.clear(); }   // (not offered: the iterate stays as it was)
          // The iterate is outside, or no anchor lifts it: try the full step towards the centre (restore_point), which
          // reaches s = c + A y.  Its point, inside the cone beyond rounding and within the gap, is offered with the
          // multipliers of the iterate; inside but short of the gap, it becomes the anchor if it is deeper.
          if ((outside || far_lift || no_anchor) && scal_ok) {
            std::vector<R> yc, tc;
            std::vector<double> mc, floors;
            if (restore_point(rs, rx, mu, yc, tc)) {
              const double depth_c = block_min_eigs(tc, mc);
              if (depth_c > 0 && std::isfinite(depth_c)) {
                // the floors of the blocks at the new point (the size of the terms follows y)
                ysave = y;
                y = yc;
                slack_terms(floors);
                y = ysave;
                ysave.clear();
                for (long j = 0; j < nb; ++j) floors[j] *= guard;
                if (blocks_above(tc, floors, 1.0)) {
                  R by2(0);
                  for (int k = 0; k < n; ++k) by2 += b[k] * yc[k];
                  const double dobj_c = opt.obj_scale * to_double(by2) + opt.obj_const;
                  const R xc = ip_all(x, tc);
                  const double gap_c = flat_objective ? 0.0 : rel_to_bound(opt.obj_scale * to_double(xc) * (unsure ? 1.0 : 1.0 + rho_m), dobj_c);
                  if (gap_c < opt.gap_tol) {
                    y = yc;
                    s = tc;
                    res.derr = 0; res.dobj = dobj_c; res.gap = gap_c; res.theta = 0; res.comp = to_double(xc);
                    res.unsure = unsure;
                    res.restored = true;
                    res.status = 0;
                    break;
                  }
                  if (depth_c > anchor_depth) { yanchor = yc; ta = tc; ma = mc; anchor_depth = depth_c; }
                }
              }
            }
          }
          // Passed but not offered.  While the iterate is still on its way to s = c + A y (outside, with that residual
          // shrinking as the steps say) the entry goes on; otherwise it ends after three such iterates in a row, and
          // the next entry of --work takes over.
          const bool slack_fed = it > 0 && derr > 4.0 * (1.0 - last_ap) * prev_derr && derr > 0.25 * prev_derr;
          if ((outside || far_lift) && !short_gap && !slack_fed) { not_offered = 0; wait_for_y = opt.hold_mu && !flat_objective; }
          else if (++not_offered >= 3) { res.status = 2; break; }
        } else not_offered = 0;
      } else if (gap < opt.gap_tol && resid_ok) {
        // The rule "distance": a solution only if c + A y itself is inside the cone and the gap, taken again with
        // x.(c + A y), is still below the target; then s is replaced by c + A y.
        bool feasible = s_exact;
        double gap_y = gap;
        if (!feasible) {
          for (long a = 0; a < pt; ++a) t[a] = rs[a] + s[a];
          const double me = min_eig_all(t);
          if (me > 0 && std::isfinite(me)) {
            gap_y = opt.obj_scale * (to_double(ip_all(x, t)) + noise) / std::max(1.0, std::fabs(pobj) + std::fabs(dobj));
            if (gap_y < opt.gap_tol) { s = t; feasible = true; res.derr = 0; }
          }
        }
        if (feasible) { res.gap = gap_y; res.status = 0; break; }
      }
      prev_derr = derr;
      if (it == opt.maxit) { res.status = 1; break; }
      if (!(mu > 0) || !std::isfinite(mu)) { res.status = 2; stuck = true; break; }
      // (gap_metric: an iterate that the scaling refuses ends the run as it does below under the other rule)
      if (opt.gap_metric && !scal_ok) { res.status = 2; stuck = true; break; }
      // Three steps in a row below 1e-7, in (y, s) or in x, that left x.s within a factor two: the iterate is against
      // the boundary to the last digit.  (A short step alone is no sign of it: x may wait while y travels.)
      if (it > 0 && !own && std::min(last_ap, last_ad) < 1e-7 && mu < 2.0 * prev_mu && prev_mu < 2.0 * mu) { if (++tiny_steps >= 3) { res.status = 2; stuck = true; break; } }
      else tiny_steps = 0;
      prev_mu = mu;
      // (hold_mu) The multipliers have satisfied their equation, and now they miss it by far, for the third time: this arithmetic has lost
      // them, and what follows would be noise at the full price of an iteration (more: the conjugate gradients of an entry X/Y do not
      // converge then).  Two kinds of iterates do not count.  One whose A^T x + b is no larger than where rho was last below 1: rho_m is a
      // bound, and rounding alone can make it large (near the end of the digits, or with constraints of very different sizes) on a path that
      // arrives.  And one whose y still comes nearer, while no point inside every constraint has been seen: the multipliers of an earlier
      // iterate, which the entry gives back, have their certificate as soon as there is such a point (yanchor).
      if (opt.hold_mu && rho_m < 1) { had_x = true; had_perr = perr; }
      if (had_x && !(rho_m < OWN_RHO) && !(perr <= had_perr) && (anchor_depth > 0 || !(last_ap > 0.5)) && ++lost_x >= 3) { res.status = 2; stuck = true; break; }
      // A step of length a in x should leave (1 - a) of the residual of A^T x + b, and more is rounding.  Fed so
      // twice in a row, with the residual term above x.s or with the gap reached and the residual alone too large,
      // the arithmetic has no more digits to give.
      {
        const bool fed = it > 0 && !own && rxn > 4.0 * (1.0 - last_ad) * prev_rxn && rxn > 0.25 * prev_rxn;
        // (gap_metric: the entry then gives back its best iterate; there noise > comp means rho > 1, and rounding may
        // have spoilt the multipliers of the last one)
        if (fed && (noise > comp || (gap < opt.gap_tol && !resid_ok))) { if (++exhausted >= 2) { res.status = 2; stuck = opt.gap_metric; break; } }
        else exhausted = 0;
        prev_rxn = rxn;
      }
      // (gap_metric) A path that travels, its x.s grown more than fourfold in six iterations, is not counted as without
      // progress (for 3 stall_iters such iterations at most); where it stops travelling, progress is measured anew from
      // there (three times at most).
      const double mu_then = mu_count >= 6 ? mu_ring[mu_count % 6] : 0.0;
      mu_ring[mu_count % 6] = (double)mu;
      ++mu_count;
      const bool standing = !(mu_then > 0) || ((double)mu < 4.0 * mu_then && mu_then < 4.0 * (double)mu);
      const bool growing = opt.gap_metric && mu_then > 0 && (double)mu > 4.0 * mu_then;
      if (growing && travel_iters < 3 * opt.stall_iters) { ++travel_iters; travelled = true; }
      else {
        if (travelled && rebased < 3) { best_cls = cls; best_merit = val; no_progress = 0; ++rebased; }
        else if (cls < best_cls || (cls == best_cls && val < 0.5 * best_merit)) { best_cls = cls; best_merit = val; no_progress = 0; }
        else if (++no_progress >= opt.stall_iters) { res.status = 2; stuck = true; break; }
        travelled = false;
      }
      // (gap_metric) The end of the digits: six iterations without progress, x.s standing still, and a slack within
      // 2^16 roundings of the size of the terms it is the sum of (digits_lost).
      if (opt.gap_metric && no_progress >= 6 && standing && mu_then > 0 && !(digits_lost() < std::ldexp(1.0, RealInfo<R>::bits() - 16))) { res.status = 2; stuck = true; break; }

      // The watch (IpmOptions::watch).  It stands after every test that ends the run on the numbers of this iterate (the
      // test of the step, below, comes after it), and reads the numbers of the iteration without changing one.
      if (opt.watch > 0 && opt.gap_metric) {
        if (it > 0 && derr < WATCH_SLACK && rho_m > WATCH_RHO && std::isfinite(rho_m) && std::max(last_ap, last_ad) < WATCH_STEP) ++watched;
        else watched = 0;
        if (watched >= opt.watch) {
          if (!opt.watch_records) { res.status = 2; res.watch_left = true; break; }
          if (!res.watch_seen) { res.watch_seen = true; res.watch_at = it; res.watch_rho = rho_m; }
        }
      }

      // ---- scaling and Schur complement ---------------------------------
      // (gap_metric: both were computed for the test of this iterate, above)
      if (!opt.gap_metric) {
        t1 = omp_get_wtime();
        if (!scaling()) { res.status = 2; stuck = true; break; }
        t2 = omp_get_wtime();
        if (!schur(false)) { res.status = 2; stuck = true; break; }
        t3 = omp_get_wtime();
        res.t_scal += t2 - t1;
      }
      if (cls < kept_cls || (cls == kept_cls && val < kept_merit)) { yb = y; sb = s; xb = x; kept = res; kept_cls = cls; kept_merit = val; }
      {   // centrality of the current iterate: range of lam_i^2 / mu
        double lo = inf, hi = 0;
        for (long a = 0; a < W.D; ++a) { double l2 = to_double(lam[a]); l2 = l2 * l2 / mu; lo = std::min(lo, l2); hi = std::max(hi, l2); }
        cen_lo = lo; cen_hi = hi;
      }
      applyH(rs, Hrs);

      // ---- predictor (affine scaling) direction -------------------------
      for (long a = 0; a < pt; ++a) t[a] = -x[a] - Hrs[a];
      applyAT(t, rhs);
      for (int k = 0; k < n; ++k) rhs[k] += rx[k];
      if (in_doubles_) bear_ = DOUBLE_ROUGH * largest(rhs);
      solve(rhs);
      bear_ = in_doubles_ ? DOUBLE_LEFT * mu : 0.0;   // (for the corrector and the corrections)
      applyA(rhs, ds);
      for (long a = 0; a < pt; ++a) ds[a] += rs[a];
      applyH(ds, Hds);
      for (long a = 0; a < pt; ++a) dx[a] = -x[a] - Hds[a];
      double as = std::min(1.0, max_step(ds, true, &dsS));
      double ax = std::min(1.0, max_step(dx, false, &dxS));
      // mu after the affine step:  (x + ax dx).(s + as ds) / D
      R xds = ip_all(x, ds), dxs = ip_all(dx, s), dxds = ip_all(dx, ds);
      double mu_aff = (to_double(xs) + as * to_double(xds) + ax * to_double(dxs) + as * ax * to_double(dxds)) / (double)W.D;
      double sigma = mu_aff / mu;
      sigma = sigma * sigma * sigma;
      if (!(sigma >= 0)) sigma = 0;
      if (sigma > 1) sigma = 1;
      if (opt.hold_mu && rho_m > 1 && rho_m < inf) sigma = std::max(sigma, 1.0 - ax);
      if (wait_for_y) sigma = 1;
      wait_for_y = false;

      // ---- corrector + centering ----------------------------------------
      combined_rhs(sigma * mu, dsS, dxS, wv);
      for (long a = 0; a < pt; ++a) t[a] = wv[a] - Hrs[a];
      applyAT(t, rhs);
      for (int k = 0; k < n; ++k) rhs[k] += rx[k];
      solve(rhs);
      dy = rhs;
      applyA(dy, ds);
      for (long a = 0; a < pt; ++a) ds[a] += rs[a];
      applyH(ds, Hds);
      for (long a = 0; a < pt; ++a) dx[a] = wv[a] - Hds[a];
      bool plain = opt.corrections > 0;
      as = max_step(ds, true, nullptr, plain ? &S1 : nullptr, &plain);
      ax = max_step(dx, false, nullptr, plain ? &X1 : nullptr, &plain);
      if (plain) corrections(sigma * mu, opt.corrections, dy, ds, dx, S1, X1, as, ax);
      bear_ = 0;
      double gam = 0.9 + 0.09 * std::min(1.0, std::min(as, ax));
      double ap = std::min(1.0, gam * as), ad = std::min(1.0, gam * ax);
      if (opt.single_step) ap = ad = std::min(ap, ad);
      if (!std::isfinite(ap) || !std::isfinite(ad) || ap <= 0 || ad <= 0) { res.status = 2; stuck = true; break; }
      // (x.(c + A y) = x.s + x.rs)
      own = opt.own_steps && plain && !opt.single_step && rho_m > 1 && rho_m < OWN_RHO && ad < OWN_BELOW && xs + ip_all(x, rs) > R(0);
      R apR(ap), adR(ad);
      for (int k = 0; k < n; ++k) y[k] += apR * dy[k];
      for (long a = 0; a < pt; ++a) s[a] += apR * ds[a];
      if (own) own_steps(ad, X1, dx, rx);
      else for (long a = 0; a < pt; ++a) x[a] += adR * dx[a];
      double t4 = omp_get_wtime();
      if (!opt.gap_metric) { res.t_schur += t_schur_last; res.t_chol += t_chol_last; }
      res.t_rest += (t4 - t0) - (t2 - t1) - (t3 - t2);
      last_ap = ap; last_ad = ad;
      if (opt.iterations) opt.iterations->push_back({true, mu, pobj, dobj, gap, perr, derr, ad, ap, omp_get_wtime(), opt.tag});
    }
    // A run that ends stuck gives back the best iterate it has seen, not its last, whose steps may have lost digits or
    // taken the multiplier out of the cone.  (At every exit that sets stuck, y, s, x are the iterate of cls and val.)
    if (stuck && kept_merit < inf && !((cls < kept_cls || (cls == kept_cls && val <= kept_merit)) && min_eig_all(s) > 0 && min_eig_all(x) > 0)) {
      y = yb; s = sb; x = xb;
      res.kept = kept.iters;
      res.pobj = kept.pobj; res.dobj = kept.dobj; res.gap = kept.gap; res.perr = kept.perr; res.derr = kept.derr; res.mu = kept.mu;
      res.rho = kept.rho; res.comp = kept.comp;
    }
    lin_abs_ = inf;
    steps_before += res.iters;
    res.used_qr = use_qr_;
    res.lin_iters = refine_steps_;
    refine_steps_ = 0;
    res.n_prod = n_prod_; res.t_prod = t_prod_; res.t_rows = t_rows_;
    n_prod_ = 0; t_prod_ = t_rows_ = 0;
    res.n_doubles = n_doubles_;
    n_doubles_ = 0;
    take_qr_counts(res);
    return res;
  }

  // (gap_metric) The full Newton step towards the centre of this iterate (x o s = mu e, with the residuals rs and rx
  // taken out): s + ds = c + A (y + dy) exactly, which no shorter step gives.  Uses the scaling and the factor of the
  // iterate; yc = y + dy, tc = c + A yc in this arithmetic.  false if a number came out that is none.
  bool restore_point(const std::vector<R>& rs, const std::vector<R>& rx, double mu, std::vector<R>& yc, std::vector<R>& tc) {
    std::vector<R> wv(pt), Hrs(pt), tt(pt), rhs(n);
    applyH(rs, Hrs);
    centering_rhs(mu, wv);
    for (long a = 0; a < pt; ++a) tt[a] = wv[a] - Hrs[a];
    applyAT(tt, rhs);
    for (int k = 0; k < n; ++k) rhs[k] += rx[k];
    solve(rhs);
    yc = y;
    for (int k = 0; k < n; ++k) {
      if (!is_finite(rhs[k])) return false;
      yc[k] += rhs[k];
    }
    slack_at(yc, tc);
    return true;
  }

  // rho as run() bounds it, without the term for what the solve leaves, of a residual r that is not that of x.  Uses the
  // scaling and the factor of the iterate; infinite if a number came out that is none.
  double rho_of(const std::vector<R>& r) {
    std::vector<R> z(r);
    solve(z);
    R q(0), l2min = lam[0] * lam[0];
    for (int k = 0; k < n; ++k) q += r[k] * z[k];
    for (long a = 1; a < W.D; ++a) { const R l2 = lam[a] * lam[a]; if (l2 < l2min) l2min = l2; }
    const double v = to_double(q / l2min);
    if (!(v > -1.0)) return std::numeric_limits<double>::infinity();   // (a square of the size of a rounding can come out below zero)
    return v > 0 ? std::sqrt(v) : 0.0;
  }

  // For the driver's certificate under the rule "metric": the factor of M = A^T (xv (x) xv) A = Atilde^T K Atilde,
  // K_j = B_j^T (x_j (x) x_j) B_j, xv strictly inside the cone, by the routines of the Schur complement without the
  // proximal term.  It overwrites the block factors and the factor of S, which run(), centre() and initial_point()
  // compute anew.  false: a block of xv is not positive definite, or the factorisation fails.  qr: through QR, else as
  // the iteration last factorised; SCONE_GAP_FACTOR=cholesky or qr decides instead, for every call.
  bool metric_factor(const std::vector<R>& xv, bool qr) {
    int nfail = 0;
#pragma omp parallel reduction(+ : nfail)
    {
      const int dm = W.dmax, pm = pdim(W.dmax), rmx = W.rmax;
      std::vector<R> scr((size_t)3 * dm * dm), bq(pm), gq((size_t)pm * rmx);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j], p = pdim(d), r = W.r[j];
        R* L = scr.data(); R* F = L + d * d; R* T = F + d * d;
        sm::unpack<R>(d, &xv[W.offS[j]], L);
        if (!sm::chol<R>(d, L)) { ++nfail; continue; }
        const R* Bj = &W.B[W.offB[j]];
        const int* const ord = &W.ord[W.offR[j]];
        for (int q = 0; q < r; ++q) {
          for (int a = 0; a < p; ++a) bq[a] = Bj[a * r + ord[q]];
          sm::unpack<R>(d, bq.data(), F);
          sm::tmul<R>(d, L, F, T);
          sm::mul<R>(d, T, L, F);                    // L^T B_q L
          sm::pack<R>(d, F, &gq[(size_t)q * p]);
        }
        R* Uj = &Uf[W.offU[j]];   // stored as the lower triangle, as scaling() stores it
        for (int a = 0; a < r * r; ++a) Uj[a] = R(0);
        bool okb = true;
        for (int q = 0; q < r && okb; ++q) {
          R* cq = &gq[(size_t)q * p];
          for (int q2 = 0; q2 < q; ++q2) {
            const R* e2 = &gq[(size_t)q2 * p];
            R acc(0);
            for (int a = 0; a < p; ++a) {
              R tt = e2[a] * cq[a];
              acc += tt;
              if (wt[d][a] == 2) acc += tt;
            }
            Uj[q * r + q2] = acc;
            for (int a = 0; a < p; ++a) cq[a] -= acc * e2[a];
          }
          R nn(0);
          for (int a = 0; a < p; ++a) {
            R tt = cq[a] * cq[a];
            nn += tt;
            if (wt[d][a] == 2) nn += tt;
          }
          if (!(nn > R(0)) || !is_finite(nn)) { okb = false; break; }
          const R nrm = sqrt(nn), inv = R(1) / nrm;
          Uj[q * r + q] = nrm;
          for (int a = 0; a < p; ++a) cq[a] *= inv;
        }
        if (!okb) ++nfail;
      }
    }
    if (nfail) return false;
    // (the counters of the products, the proximal weight and the choice between Cholesky and QR belong to the iteration)
    const double rho_saved = rho_, t_prod_saved = t_prod_, t_rows_saved = t_rows_;
    const long n_prod_saved = n_prod_;
    const bool qr_saved = use_qr_;
    rho_ = 0;
    const char* how = getenv("SCONE_GAP_FACTOR");
    // (IpmOptions::quick_steps) Cholesky first, also where the iteration ended with QR, and the fast routine for QR: the driver asks for QR
    // where a factor does not serve it, and what it proves does not rest on the factor.
    const bool quick = opt.quick_steps;
    const IpmHistory before = history();
    if (how && std::string(how) == "cholesky") use_qr_ = false;
    else if (qr || (how && std::string(how) == "qr")) use_qr_ = true;
    else if (quick) use_qr_ = false;
    // The certificate's factor: through QR always by the Gram-Schmidt loop, whatever --qr says, outside the counts of
    // the iteration, and without using up a draw of the vectors of the check.
    const long n_qr_saved = n_qr_;
    const double t_qr_loop_saved = t_qr_loop_;
    const std::uint64_t qr_calls_saved = qr_calls_;
    qr_loop_only_ = !quick;
    const bool doubles_saved = doubles_off_;
    doubles_off_ = true;
    const bool ok = schur(false);
    doubles_off_ = doubles_saved;
    qr_loop_only_ = false;
    n_qr_ = n_qr_saved; t_qr_loop_ = t_qr_loop_saved; qr_calls_ = qr_calls_saved;
    if (quick) set_history(before);   // (every count of the QR route)
    rho_ = rho_saved; t_prod_ = t_prod_saved; t_rows_ = t_rows_saved; n_prod_ = n_prod_saved; use_qr_ = qr_saved;
    return ok;
  }
  // v <- M^-1 v with the factor that metric_factor() left, in the factorisation type and to the accuracy of that factor
  void metric_apply(std::vector<RF>& v) { chol_solve(v); }

 private:
  int n; long m, nb, pt;
  std::vector<R> Rm, Ri, Pm, lam, Uf, u_, w_, us_;
  std::vector<RF> Ah, Sc, AtFown;
  const RF* AtF = nullptr;   // Atilde in the factorisation type
  bool schur_identity_ = false;
  bool use_qr_ = false;     // factor the Schur complement through QR of the scaled rows (see schur())
  // The QR route since the counts were last taken (see IpmResult): factorisations, by whom, and the seconds of each part.
  long n_qr_ = 0, n_qr_fast_ = 0, n_qr_false_ = 0, n_qr_rejected_ = 0, n_qr_unasked_ = 0;
  int qr_in_vain_ = 0;   // calls of the fast routine in a row, in this run, without a factor that was taken (qr_check::IN_VAIN_MAX)
  double t_qr_routine_ = 0, t_qr_check_ = 0, t_qr_rows_ = 0, t_qr_loop_ = 0;
  // The factorisations through QR of the iteration over the life of this solver (set_history sets it back): the check
  // of a factor draws its vectors by this number, so that every factorisation is checked with vectors of its own.
  std::uint64_t qr_calls_ = 0;
  // true while metric_factor() has its factor computed: route (b) of schur() then takes the Gram-Schmidt loop without
  // asking the fast routine, and prints no line of SCONE_DEBUG (that line is for the factorisations of the iteration)
  bool qr_loop_only_ = false;
  int refine_steps_ = 0;
  std::vector<std::vector<int>> wt;
  double t_schur_last = 0, t_chol_last = 0, cen_lo = 0, cen_hi = 0;
  long n_prod_ = 0;                  // products Ahat^T Ahat since the last run(), ...
  double t_prod_ = 0, t_rows_ = 0;   // ... the time in them and in scaling the rows (see IpmResult)
  double rho_ = 0;   // current proximal weight (rho0 * mu), added to the Schur complement
  long rho_exp_ = 0;   // ... times 2^rho_exp_ (zero: no weight below the range of a double is used)
  RowsFloor floor_;    // see rows_floor()
  // Mixed precision: what an inner solve may leave undone, in absolute terms (see run()); infinite outside run().
  double lin_abs_ = std::numeric_limits<double>::infinity();

  R ip_all(const std::vector<R>& a, const std::vector<R>& b) {
    R acc(0);
    for (long j = 0; j < nb; ++j) acc += sm::ip<R>(W.d[j], &a[W.offS[j]], &b[W.offS[j]]);
    return acc;
  }

  // dot_k and axpy_k, for double-double by the kernels of src/chol_tiles.hpp where IpmOptions::quick_steps allows other last digits
  template <class T> T dot_of(const T* a, const T* b, long len) const {
    if constexpr (std::is_same_v<T, dd>) if (opt.quick_steps) return chol_tiles::dot(a, b, len);
    return dot_k(a, b, len);
  }
  template <class T> void add_to(const T& al, const T* x, T* y, long len) const {
    if constexpr (std::is_same_v<T, dd>) if (opt.quick_steps) { chol_tiles::axpy(al, x, y, len); return; }
    axpy_k(al, x, y, len);
  }

  // uo = Atilde yv
  void gemv(const std::vector<R>& yv, std::vector<R>& uo) {
    const long CH = 512;
    if (!share_.empty()) {
#pragma omp parallel for schedule(dynamic, 1)
      for (long c = 0; c < (long)pieces_.size(); ++c) {
        const Share& G = share_[pieces_[c].first];
        const std::vector<int>& cols = W.groups.cols[pieces_[c].first];
        const long mg = (long)G.rows.size(), i0 = pieces_[c].second, len = std::min(PIECE, mg - i0);
        std::vector<R> part((size_t)len, R(0));
        for (size_t a = 0; a < cols.size(); ++a) add_to(yv[cols[a]], &G.A[a * mg + i0], part.data(), len);
        for (long i = 0; i < len; ++i) uo[G.rows[i0 + i]] = part[i];
      }
      for (const long i : empty_) set_zero(uo[i]);
      return;
    }
#pragma omp parallel for schedule(static)
    for (long i0 = 0; i0 < m; i0 += CH) {
      long len = std::min(CH, m - i0);
      for (long i = i0; i < i0 + len; ++i) set_zero(uo[i]);
      for (int k = 0; k < n; ++k) add_to(yv[k], &W.At[(size_t)k * m + i0], &uo[i0], len);
    }
  }
  // g = Atilde^T wi
  void gemvT(const std::vector<R>& wi, std::vector<R>& g) {
    if (!share_.empty()) {
      for (Share& G : share_) for (size_t i = 0; i < G.rows.size(); ++i) G.w[i] = wi[G.rows[i]];
#pragma omp parallel for schedule(dynamic, 8)
      for (int k = 0; k < n; ++k) {
        const Share& G = share_[W.groups.of[k]];
        g[k] = dot_of(&G.A[(size_t)place_[k] * G.rows.size()], G.w.data(), (long)G.rows.size());
      }
      return;
    }
#pragma omp parallel for schedule(static)
    for (int k = 0; k < n; ++k) g[k] = dot_of(&W.At[(size_t)k * m], wi.data(), m);
  }
  // so = A yv = B (Atilde yv)
  void applyA(const std::vector<R>& yv, std::vector<R>& so) {
    gemv(yv, u_);
#pragma omp parallel for schedule(static)
    for (long j = 0; j < nb; ++j) {
      const int p = pdim(W.d[j]), r = W.r[j];
      const R* Bj = &W.B[W.offB[j]];
      for (int a = 0; a < p; ++a) {
        R acc(0);
        for (int q = 0; q < r; ++q) acc += Bj[a * r + q] * u_[W.offR[j] + q];
        so[W.offS[j] + a] = acc;
      }
    }
  }
  // g = A^T sv = Atilde^T (B^T G sv)
  void applyAT(const std::vector<R>& sv, std::vector<R>& g) {
#pragma omp parallel for schedule(static)
    for (long j = 0; j < nb; ++j) {
      const int d = W.d[j], p = pdim(d), r = W.r[j];
      const R* Bj = &W.B[W.offB[j]];
      for (int q = 0; q < r; ++q) {
        R acc(0);
        for (int a = 0; a < p; ++a) {
          R tt = Bj[a * r + q] * sv[W.offS[j] + a];
          acc += tt;
          if (wt[d][a] == 2) acc += tt;
        }
        w_[W.offR[j] + q] = acc;
      }
    }
    gemvT(w_, g);
  }
  // so = H sv,  H = (W^T W)^{-1}:  U -> P U P  per block
  void applyH(const std::vector<R>& sv, std::vector<R>& so) {
#pragma omp parallel
    {
      std::vector<R> scr((size_t)3 * W.dmax * W.dmax);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* F = scr.data(); R* T = F + d * d; R* G = T + d * d;
        const R* P = &Pm[W.offD[j]];
        sm::unpack<R>(d, &sv[W.offS[j]], F);
        sm::mul<R>(d, P, F, T);
        sm::mul<R>(d, T, P, G);
        sm::pack<R>(d, G, &so[W.offS[j]]);
      }
    }
  }

  // smallest eigenvalue over all blocks
  double min_eig_all(const std::vector<R>& v) {
    double mn = std::numeric_limits<double>::infinity();
#pragma omp parallel
    {
      std::vector<R> scr((size_t)2 * W.dmax * W.dmax + W.dmax);
      double loc = std::numeric_limits<double>::infinity();
#pragma omp for schedule(static) nowait
      for (long j = 0; j < nb; ++j) {
        const double e = to_double(sm::min_eig<R>(W.d[j], &v[W.offS[j]], scr.data()));
        if (!(e == e)) loc = -std::numeric_limits<double>::infinity();   // not a number: failure
        else loc = std::min(loc, e);
      }
#pragma omp critical
      mn = std::min(mn, loc);
    }
    return mn;
  }
  // eigenvalues of S^{-1/2} dS S^{-1/2} for every block (current scaling)
  void scaled_eigs(const std::vector<R>& dv, std::vector<double>& ev) {
#pragma omp parallel
    {
      const int dm = W.dmax;
      std::vector<R> scr((size_t)4 * dm * dm), w(dm), isq(dm);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* F = scr.data(); R* T = F + d * d; R* G = T + d * d; R* M = G + d * d;
        const R* Rij = &Ri[W.offD[j]]; const R* lj = &lam[W.offL[j]];
        sm::unpack<R>(d, &dv[W.offS[j]], F);
        sm::mul<R>(d, Rij, F, T);
        sm::mult<R>(d, T, Rij, G);
        for (int i = 0; i < d; ++i) isq[i] = R(1) / sqrt(lj[i]);
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            R vv = G[i * d + k] * isq[i] * isq[k];
            M[i * d + k] = vv;
            M[k * d + i] = vv;
          }
        sm::jacobi<R>(d, M, w.data(), nullptr);
        for (int i = 0; i < d; ++i) ev[W.offL[j] + i] = to_double(w[i]);
      }
    }
  }
  // minimiser of  phi(a) = -a*lin - sum_i log(1 + a e_i)  over a > 0 (phi is convex).
  // Returns 0 if a = 0 is already optimal, +inf if phi is unbounded below.
  static double line_search(const std::vector<double>& e, double lin) {
    const double inf = std::numeric_limits<double>::infinity();
    double emin = 0;
    for (double v : e) emin = std::min(emin, v);
    const double amax = emin < 0 ? -1.0 / emin : inf;
    auto d1 = [&](double a) { double sacc = -lin; for (double v : e) sacc -= v / (1.0 + a * v); return sacc; };
    auto d2 = [&](double a) { double sacc = 0; for (double v : e) { double q = v / (1.0 + a * v); sacc += q * q; } return sacc; };
    if (!(d1(0.0) < 0)) return 0.0;
    double lo = 0, hi;
    if (amax < inf) hi = amax;
    else { hi = 1; while (d1(hi) < 0) { hi *= 4; if (hi > 1e15) return inf; } }
    double a = std::min(1.0, 0.5 * (lo + hi));
    for (int it = 0; it < 200; ++it) {
      const double f = d1(a);
      if (f > 0) hi = a; else lo = a;
      double an = a - f / d2(a);
      if (!(an > lo && an < hi)) an = 0.5 * (lo + hi);
      if (std::fabs(an - a) <= 1e-9 * a) { a = an; break; }
      a = an;
    }
    return a;
  }
  // wv = W^{-1} ( lam <>\ ( target e - lam o lam ) ):  Newton target x o s = target e
  void centering_rhs(double target, std::vector<R>& wv) {
    const R tg(target);
#pragma omp parallel
    {
      std::vector<R> scr((size_t)3 * W.dmax * W.dmax);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* T = scr.data(); R* V = T + d * d; R* G = V + d * d;
        const R* Rij = &Ri[W.offD[j]]; const R* lj = &lam[W.offL[j]];
        for (int a = 0; a < d * d; ++a) V[a] = R(0);
        for (int i = 0; i < d; ++i) V[i * d + i] = (tg - lj[i] * lj[i]) / lj[i];
        sm::tmul<R>(d, Rij, V, T);
        sm::mul<R>(d, T, Rij, G);
        sm::pack<R>(d, G, &wv[W.offS[j]]);
      }
    }
  }

  // Hot start: raise every block of v whose smallest eigenvalue is below `floor` to at least `target` times the identity, each by
  // its own amount (shift_interior below raises every block by one amount).  The smallest eigenvalue that block_min_eigs gives
  // can be an estimate (minus the largest diagonal entry, where elimination fails): the raise is checked and repeated.  Returns
  // the number of blocks raised, or -1 if a block is not a number or stays below.
  long hot_raised_ = 0;   // blocks raised by the last centring from a given point
  long hot_outside_ = 0;  // of those, the blocks outside the cone or on its boundary at the given point
  long raise_blocks(std::vector<R>& v, double floor, double target) {
    std::vector<double> e;
    std::vector<char> raised(nb, 0);
    for (int round = 0; round < 4; ++round) {
      block_min_eigs(v, e);
      if (round == 0) {
        hot_outside_ = 0;
        for (long j = 0; j < nb; ++j) hot_outside_ += !(e[j] > 0);
      }
      long below = 0;
      for (long j = 0; j < nb; ++j) {
        if (!(e[j] == e[j]) || std::isinf(e[j])) return -1;
        if (e[j] >= floor * (1 - 1e-12)) continue;
        ++below;
        raised[j] = 1;
        const R sh((target - e[j]) * (round == 0 ? 1.0 : 2.0));
        for (int i = 0; i < W.d[j]; ++i) v[W.offS[j] + pk(i, i)] += sh;
      }
      if (below == 0) {
        long k = 0;
        for (long j = 0; j < nb; ++j) k += raised[j];
        return k;
      }
    }
    return -1;
  }
  // make every block of v at least `floor` times the identity
  bool shift_interior(std::vector<R>& v, double floor) {
    const double mn = min_eig_all(v);
    if (!std::isfinite(mn)) return false;
    if (mn < floor) {
      R sh(floor - mn);
      for (long j = 0; j < nb; ++j)
        for (int i = 0; i < W.d[j]; ++i) v[W.offS[j] + pk(i, i)] += sh;
    }
    return true;
  }

  // Nesterov-Todd scaling of every block from (s, x):
  //   Rm^{-1} S Rm^{-T} = Rm^T X Rm = diag(lam),  Ri = Rm^{-1},  P = Ri^T Ri  (P S P = X),
  // and the Cholesky factor of K_j = B_j^T (P (x) P) B_j.
  bool scaling() {
    int nfail = 0;
#pragma omp parallel reduction(+ : nfail)
    {
      const int dm = W.dmax, pm = pdim(W.dmax), rm = W.rmax;
      std::vector<R> scr((size_t)6 * dm * dm), bq(pm), gq((size_t)pm * rm), K((size_t)rm * rm);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j], p = pdim(d), r = W.r[j];
        R* X = scr.data(); R* Ls = X + d * d; R* M = Ls + d * d; R* V = M + d * d; R* T = V + d * d; R* F = T + d * d;
        R* Rj = &Rm[W.offD[j]]; R* Rij = &Ri[W.offD[j]]; R* Pj = &Pm[W.offD[j]]; R* lj = &lam[W.offL[j]];
        sm::unpack<R>(d, &s[W.offS[j]], Ls);
        if (!sm::chol<R>(d, Ls)) { ++nfail; continue; }
        sm::unpack<R>(d, &x[W.offS[j]], X);
        sm::tmul<R>(d, Ls, X, T);
        sm::mul<R>(d, T, Ls, M);
        for (int i = 0; i < d; ++i)
          for (int k = 0; k < i; ++k) M[k * d + i] = M[i * d + k];
        sm::jacobi<R>(d, M, lj, V);
        bool pos = true;
        for (int i = 0; i < d; ++i)
          if (!(lj[i] > R(0)) || !is_finite(lj[i])) pos = false;
        if (!pos) { ++nfail; continue; }
        sm::mul<R>(d, Ls, V, Rj);
        sm::tri_inv<R>(d, Ls, T);
        sm::tmul<R>(d, V, T, Rij);
        for (int i = 0; i < d; ++i) {
          lj[i] = sqrt(lj[i]);
          R sq = sqrt(lj[i]);
          R isq = R(1) / sq;
          for (int a = 0; a < d; ++a) { Rj[a * d + i] *= isq; Rij[i * d + a] *= sq; }
        }
        sm::tmul<R>(d, Rij, Rij, Pj);
        // K = B^T (P (x) P) B
        const R* Bj = &W.B[W.offB[j]];
        const int* const ord = &W.ord[W.offR[j]];
        for (int q = 0; q < r; ++q) {
          for (int a = 0; a < p; ++a) bq[a] = Bj[a * r + ord[q]];
          sm::unpack<R>(d, bq.data(), F);
          sm::mul<R>(d, Rij, F, T);
          sm::mult<R>(d, T, Rij, F);               // Ri B_q Ri^T
          sm::pack<R>(d, F, &gq[(size_t)q * p]);
        }
        // U_j (K_j = U_j^T U_j) from Gram-Schmidt on the columns svec(Ri B_q Ri^T) in the trace inner product, not from
        // Cholesky of K_j: the error then goes with the condition of those columns, not with its square.
        R* Uj = &Uf[W.offU[j]];   // stored as the lower triangle L = U^T
        for (int a = 0; a < r * r; ++a) Uj[a] = R(0);
        bool okb = true;
        for (int q = 0; q < r && okb; ++q) {
          R* cq = &gq[(size_t)q * p];
          for (int q2 = 0; q2 < q; ++q2) {
            const R* e2 = &gq[(size_t)q2 * p];
            R acc(0);
            for (int a = 0; a < p; ++a) {
              R tt = e2[a] * cq[a];
              acc += tt;
              if (wt[d][a] == 2) acc += tt;
            }
            Uj[q * r + q2] = acc;                         // U[q2][q]
            for (int a = 0; a < p; ++a) cq[a] -= acc * e2[a];
          }
          R nn(0);
          for (int a = 0; a < p; ++a) {
            R tt = cq[a] * cq[a];
            nn += tt;
            if (wt[d][a] == 2) nn += tt;
          }
          if (!(nn > R(0)) || !is_finite(nn)) { okb = false; break; }
          const R nrm = sqrt(nn), inv = R(1) / nrm;
          Uj[q * r + q] = nrm;
          for (int a = 0; a < p; ++a) cq[a] *= inv;
        }
        if (!okb) { ++nfail; continue; }
      }
    }
    return nfail == 0;
  }

  // ---- rows in groups (Work::groups) ----------------------------------------------------------------------
  // Per group the numbers of its rows at its unknowns, close together, for the products with a vector.
  struct Share { std::vector<long> rows; std::vector<R> A, w; };   // A: rows x unknowns, column-major; w: work
  static constexpr long PIECE = 512;
  static constexpr int TILED_MIN = 192;
  std::vector<Share> share_;
  std::vector<std::pair<int, long>> pieces_;   // (group, first of PIECE rows)
  std::vector<int> place_;                     // per unknown its place in its group
  std::vector<long> empty_;                    // the rows of zeros, which no group has
  // The rows of Ahat by the groups that they touch: position a of block j touches those of the positions from a on (Work::ord).
  struct Position { long block, row; int at, mixed; };   // row: offR; mixed: the place of the block in span_, or -1
  struct Panel { std::vector<int> groups, cols; std::vector<Position> rows; };
  std::vector<Panel> panels_;
  std::vector<std::pair<int, int>> span_;      // per mixed block and group: the positions of the rows of the group
  std::vector<RF> pack_, part_;
  void set_groups() {
    const Groups& G = W.groups;
    if constexpr (!std::is_same_v<R, Mp>) {   // (a second copy of multiprecision rows would cost more memory than it saves time)
      share_.resize(G.count);
      place_.resize(n);
      for (int g = 0; g < G.count; ++g) {
        share_[g].rows.reserve(G.rows[g]);
        for (size_t a = 0; a < G.cols[g].size(); ++a) place_[G.cols[g][a]] = (int)a;
      }
      for (long i = 0; i < m; ++i) if (G.row[i] >= 0) share_[G.row[i]].rows.push_back(i); else empty_.push_back(i);
      for (int g = 0; g < G.count; ++g) {
        Share& S = share_[g];
        const long mg = (long)S.rows.size();
        S.w.assign(mg, R(0));
        S.A.resize((size_t)mg * G.cols[g].size());
#pragma omp parallel for schedule(static)
        for (size_t a = 0; a < G.cols[g].size(); ++a)
          for (long i = 0; i < mg; ++i) S.A[a * mg + i] = W.At[(size_t)G.cols[g][a] * m + S.rows[i]];
        for (long i0 = 0; i0 < mg; i0 += PIECE) pieces_.push_back({g, i0});
      }
    }
    if constexpr (!std::is_same_v<RF, dd>) return;
    std::map<std::vector<int>, int> known;
    int mixed = 0;
    for (long j = 0; j < nb; ++j) {
      const long i0 = W.offR[j];
      const int r = W.r[j];
      const int* const g = &G.row[i0];
      const int* const ord = &W.ord[i0];
      bool several = false;
      for (int q = 1; q < r; ++q) if (g[q] != g[0]) several = true;
      if (several) {
        const size_t base = span_.size();
        span_.resize(base + G.count, {0, 0});
        for (int a = 0; a < r; ++a) {
          if (g[ord[a]] < 0) continue;
          std::pair<int, int>& s = span_[base + g[ord[a]]];
          if (s.second == 0) s.first = a;
          s.second = a + 1;
        }
      }
      for (int a = 0; a < r; ++a) {
        std::vector<int> touched;
        for (int q = a; q < r; ++q) if (g[ord[q]] >= 0) touched.push_back(g[ord[q]]);
        std::sort(touched.begin(), touched.end());
        touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
        if (touched.empty()) continue;
        const auto at = known.emplace(touched, (int)panels_.size());
        if (at.second) {
          panels_.emplace_back();
          Panel& P = panels_.back();
          P.groups = touched;
          for (const int h : touched) P.cols.insert(P.cols.end(), G.cols[h].begin(), G.cols[h].end());
          std::sort(P.cols.begin(), P.cols.end());
        }
        panels_[at.first->second].rows.push_back({j, i0, a, several ? mixed : -1});
      }
      if (several) ++mixed;
    }
  }
  // Where the unknowns fall into many small groups and the blocks touch several, there are thousands of panels, many of a single row.  A panel
  // below these sizes is done by one thread: starting the others would take longer.
  static constexpr double PANEL_WORK = 2e4;
  static constexpr int PANEL_COLS = 200;
  // S = Ahat^T Ahat, lower triangle of Sc, from the rows of one panel after the other: the blocked product of src/syrk_tiles.hpp for each.
  void product_by_groups(bool identity) {
    for (int l = 0; l < n; ++l) std::fill(&Sc[(size_t)l * n], &Sc[(size_t)l * n] + l + 1, RF(0));
    for (const Panel& P : panels_) {
      const long mp = (long)P.rows.size();
      const int np = (int)P.cols.size();
      const double t0 = omp_get_wtime();
      if (pack_.size() < (size_t)mp * np) pack_.resize((size_t)mp * np);
      if (part_.size() < (size_t)np * np) part_.resize((size_t)np * np);
#pragma omp parallel for schedule(static) if ((double)mp * np > PANEL_WORK)
      for (int c = 0; c < np; ++c) {
        const int k = P.cols[c], g = W.groups.of[k];
        const RF* const col = &AtF[(size_t)k * m];
        RF* const out = &pack_[(size_t)c * mp];
        RF l;
        for (long i = 0; i < mp; ++i) {
          const Position& p = P.rows[i];
          const int r = W.r[p.block];
          const int* const ord = &W.ord[p.row];
          int from = p.at, to = r;
          if (p.mixed >= 0) {
            const std::pair<int, int>& s = span_[(size_t)p.mixed * W.groups.count + g];
            from = std::max(from, s.first);
            to = s.second;
          }
          if (identity) { out[i] = from == p.at && from < to ? col[p.row + ord[from]] : RF(0); continue; }
          const R* const L = &Uf[W.offU[p.block]];
          RF acc(0);
          if (from < to) { cvt(l, L[from * r + p.at]); acc = l * col[p.row + ord[from]]; }
          for (int q = from + 1; q < to; ++q) { cvt(l, L[q * r + p.at]); acc += l * col[p.row + ord[q]]; }
          out[i] = acc;
        }
      }
      const double t1 = omp_get_wtime();
      if constexpr (std::is_same_v<RF, dd>) syrk_tiles::syrk(pack_.data(), mp, np, part_.data());
#pragma omp parallel for schedule(dynamic, 16) if (np > PANEL_COLS)
      for (int b2 = 0; b2 < np; ++b2) {
        RF* const row = &Sc[(size_t)P.cols[b2] * n];
        const RF* const add = &part_[(size_t)b2 * np];
        for (int a = 0; a <= b2; ++a) row[P.cols[a]] += add[a];
      }
      t_rows_ += t1 - t0;
      t_prod_ += omp_get_wtime() - t1;
    }
    ++n_prod_;
  }
  // G = the lower triangle of the Gram matrix of the rows, each times its number of wrow (nullptr: as they are): one block per group.
  void gram_by_groups(const std::vector<double>* wrow, std::vector<RF>& G) {
    for (int g = 0; g < W.groups.count; ++g) {
      const std::vector<int>& cols = W.groups.cols[g];
      const int ng = (int)cols.size();
      std::vector<long> own;
      for (long i = 0; i < m; ++i) if (W.groups.row[i] == g && (!wrow || (*wrow)[i] != 0.0)) own.push_back(i);
      const long mg = (long)own.size();
      if (mg == 0) continue;
      if (pack_.size() < (size_t)mg * ng) pack_.resize((size_t)mg * ng);
      if (part_.size() < (size_t)ng * ng) part_.resize((size_t)ng * ng);
#pragma omp parallel for schedule(static) if ((double)mg * ng > PANEL_WORK)
      for (int a = 0; a < ng; ++a) {
        const RF* const col = &AtF[(size_t)cols[a] * m];
        for (long i = 0; i < mg; ++i) pack_[(size_t)a * mg + i] = wrow ? col[own[i]] * RF((*wrow)[own[i]]) : col[own[i]];
      }
      if constexpr (std::is_same_v<RF, dd>) syrk_tiles::syrk(pack_.data(), mg, ng, part_.data());
#pragma omp parallel for schedule(dynamic, 16) if (ng > PANEL_COLS)
      for (int b2 = 0; b2 < ng; ++b2)
        for (int a = 0; a <= b2; ++a) G[(size_t)cols[b2] * n + cols[a]] = part_[(size_t)b2 * ng + a];
    }
  }
  // ---- the factor in machine numbers (IpmOptions::double_factor) -----------------------------------------------------
  // The product of the rows is most of the work of an iteration of a large problem.  In doubles it costs a sixth of what it costs in
  // double-double (src/doubles.hpp).  Its factor is good to about cond(S) 2^-53: a solve with it leaves a small part of the residual
  // (rate_, the largest part that any round with this factor has left), and rounds of conjugate gradients in double-double, on S applied
  // through the rows (apply_S), take that down to what the caller can bear (bear_).  A round costs two products of the rows with a vector.  A
  // last round whose outcome is known from the ones before is not looked at.  Where the factorisation fails, or a solve does not arrive,
  // the path goes on with the factor in double-double.
  static constexpr int DOUBLE_MIN = 192, DOUBLE_ROUNDS = 24;
  static constexpr double DOUBLE_SPREAD = 0x1p23, DOUBLE_TOL = 1e-18;
  // What run() can bear: DOUBLE_LEFT mu in A^T x + b, which then counts as little against the multipliers, of size mu at least where the
  // slacks are of size one; DOUBLE_ROUGH of the right side for a direction that is only looked at (the predictor).
  static constexpr double DOUBLE_LEFT = 1e-4, DOUBLE_ROUGH = 1e-4;
  bool doubles_off_ = false, in_doubles_ = false;
  double bear_ = 0;    // the residual, largest component, that the next solve may leave (0: DOUBLE_TOL of the right side)
  double rate_ = -1;   // (negative: not known yet)
  int n_doubles_ = 0;
  std::vector<double> Sd_, packd_, partd_, kernel_;
  std::vector<Panel> whole_;                    // without groups: one panel with every row and unknown
  bool factor_in_doubles() {
    const double t0 = omp_get_wtime();
    if (panels_.empty() && whole_.empty()) {
      whole_.emplace_back();
      Panel& P = whole_.back();
      P.cols.resize(n);
      for (int k = 0; k < n; ++k) P.cols[k] = k;
      P.rows.reserve(m);
      for (long j = 0; j < nb; ++j) for (int a = 0; a < W.r[j]; ++a) P.rows.push_back({j, W.offR[j], a, -1});
    }
    Sd_.resize((size_t)n * n);
#pragma omp parallel for schedule(static)
    for (int l = 0; l < n; ++l) std::fill(&Sd_[(size_t)l * n], &Sd_[(size_t)l * n] + l + 1, 0.0);
    for (const Panel& P : panels_.empty() ? whole_ : panels_) {
      const long mp = (long)P.rows.size();
      const int np = (int)P.cols.size();
      const double t1 = omp_get_wtime();
      if (packd_.size() < (size_t)mp * np) packd_.resize((size_t)mp * np);
#pragma omp parallel for schedule(static) if ((double)mp * np > PANEL_WORK)
      for (int c = 0; c < np; ++c) {
        const int k = P.cols[c], g = W.groups.count > 1 ? W.groups.of[k] : 0;
        const RF* const col = &AtF[(size_t)k * m];
        double* const out = &packd_[(size_t)c * mp];
        for (long i = 0; i < mp; ++i) {
          const Position& p = P.rows[i];
          const int r = W.r[p.block];
          const int* const ord = &W.ord[p.row];
          const R* const L = &Uf[W.offU[p.block]];
          int from = p.at, to = r;
          if (p.mixed >= 0) {
            const std::pair<int, int>& s = span_[(size_t)p.mixed * W.groups.count + g];
            from = std::max(from, s.first);
            to = s.second;
          }
          double acc = 0;
          for (int q = from; q < to; ++q) acc += to_double(L[q * r + p.at]) * to_double(col[p.row + ord[q]]);
          out[i] = acc;
        }
      }
      const double t2 = omp_get_wtime();
      if (np == n) doubles::syrk_add(packd_.data(), mp, n, 1.0, Sd_.data(), n, kernel_);
      else {
        partd_.assign((size_t)np * np, 0.0);
        doubles::syrk_add(packd_.data(), mp, np, 1.0, partd_.data(), np, kernel_);
#pragma omp parallel for schedule(dynamic, 16) if (np > PANEL_COLS)
        for (int b2 = 0; b2 < np; ++b2) {
          double* const row = &Sd_[(size_t)P.cols[b2] * n];
          const double* const add = &partd_[(size_t)b2 * np];
          for (int a = 0; a <= b2; ++a) row[P.cols[a]] += add[a];
        }
      }
      t_rows_ += t2 - t1;
      t_prod_ += omp_get_wtime() - t2;
    }
    ++n_prod_;
    if (rho_ > 0) {
      const double rr = to_double(scale2(RF(rho_), rho_exp_));
      for (int k = 0; k < n; ++k) Sd_[(size_t)k * n + k] += rr;
    }
    const double t3 = omp_get_wtime();
    double lo = 0, hi = 0;
    const bool ok = doubles::factor(Sd_.data(), n, &lo, &hi) && hi <= DOUBLE_SPREAD * lo;
    t_schur_last = t3 - t0;
    t_chol_last = omp_get_wtime() - t3;
    rate_ = -1;
    in_doubles_ = ok;
    if (ok) ++n_doubles_;
    return ok;
  }
  double largest(const std::vector<R>& u) const {   // (not a number if one of them is not)
    double top = 0;
    for (int k = 0; k < n; ++k) { const double a = std::fabs(to_double(u[k])); if (a != a) return a; top = std::max(top, a); }
    return top;
  }
  // v <- S^-1 v with a residual of bear_ at most; false: not in DOUBLE_ROUNDS rounds, or too slowly
  bool solve_in_doubles(std::vector<R>& v) {
    double size = largest(v);
    const double target = bear_ > 0 ? std::max(bear_, size * 1e-26) : size * DOUBLE_TOL;
    if (size == 0) return true;
    std::vector<R> r = v, sol(n, R(0)), z(n), Sz(n);
    std::vector<std::vector<R>> along, image;   // p and S p of the rounds of this solve
    std::vector<R> curve;                       // p.S p
    std::vector<double> d(n);
    int slow = 0;
    for (int round = 0; size > target; ++round) {
      if (round == DOUBLE_ROUNDS || !std::isfinite(size)) return false;
      for (int k = 0; k < n; ++k) d[k] = to_double(r[k]);
      doubles::solve(Sd_.data(), n, d.data());
      if (rate_ >= 0 && rate_ < 1e-2 && 10 * rate_ * size <= target) {   // (the last one, and its outcome is known)
        for (int k = 0; k < n; ++k) sol[k] += R(d[k]);
        break;
      }
      for (int k = 0; k < n; ++k) z[k] = R(d[k]);
      for (size_t i = 0; i < along.size(); ++i) {
        const R b2 = dot_of(image[i].data(), z.data(), (long)n) / curve[i];
        add_to(-b2, along[i].data(), z.data(), (long)n);
      }
      apply_S(z, Sz);
      ++refine_steps_;
      const R c = dot_of(z.data(), Sz.data(), (long)n);
      if (!(c > R(0)) || !is_finite(c)) return false;
      const R a = dot_of(z.data(), r.data(), (long)n) / c;
      add_to(a, z.data(), sol.data(), (long)n);
      add_to(-a, Sz.data(), r.data(), (long)n);
      along.push_back(z);
      image.push_back(Sz);
      curve.push_back(c);
      const double now = largest(r);
      rate_ = std::max(rate_, now / size);
      if (!(now < 0.25 * size) && now > target && ++slow >= 4) return false;
      size = now;
    }
    v.swap(sol);
    return true;
  }
  void room_for_rows() { if (Ah.empty()) Ah.assign((size_t)m * n, RF(0)); }

  // The scaled rows Ahat into Ah: the rows as they are (identity), or each block times U_j (K_j = U_j^T U_j).  schur()
  // forms them again when the Gram-Schmidt loop follows the fast routine, so that the loop finds them as they were.
  void scaled_rows(bool identity) {
    room_for_rows();
    if (identity) {
      const size_t tot = (size_t)m * n;
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < tot; ++i) Ah[i] = AtF[i];
    } else {
#pragma omp parallel for schedule(static)
      for (int k = 0; k < n; ++k) {
        const RF* col = &AtF[(size_t)k * m];
        RF* out = &Ah[(size_t)k * m];
        RF l0, l1;
        for (long j = 0; j < nb; ++j) {
          const int r = W.r[j];
          const long i0 = W.offR[j];
          const R* L = &Uf[W.offU[j]];
          if (r == 1) { cvt(l0, L[0]); out[i0] = l0 * col[i0]; continue; }
          const int* const ord = &W.ord[i0];
          for (int a = 0; a < r; ++a) {
            cvt(l0, L[a * r + a]);
            RF acc = l0 * col[i0 + ord[a]];
            for (int q = a + 1; q < r; ++q) { cvt(l1, L[q * r + a]); acc += l1 * col[i0 + ord[q]]; }
            out[i0 + a] = acc;
          }
        }
      }
    }
  }

  // ---- the check of a factor of the QR route (schur(), route (b)) ----------------------------------------
  // The product that src/qr_check.hpp needs, out = (Ahat^T Ahat + rho I) v in RF, formed from Atilde and the U_j as
  // scaled_rows() forms Ahat, not from Ah, the array the fast routine was given.  t: m entries of scratch.
  void qr_apply_S(const std::vector<RF>& v, std::vector<RF>& out, std::vector<RF>& t, bool identity, double rho) {
    qr_check::rows_times(AtF, m, n, v, t);
    if (!identity) {
#pragma omp parallel for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int r = W.r[j];
        const long i0 = W.offR[j];
        const R* L = &Uf[W.offU[j]];   // U = L^T: row a of Ahat is the sum over q >= a of L[q][a] times row q of Atilde
        RF l;
        if (r == 1) { cvt(l, L[0]); t[i0] = l * (l * t[i0]); continue; }
        const int* const ord = &W.ord[i0];    // (position a of the block is its row ord[a])
        for (int a = 0; a < r; ++a) {         // t <- U t  (entry a needs the entries from a on: in place, upwards)
          cvt(l, L[a * r + a]);
          RF acc = l * t[i0 + ord[a]];
          for (int q = a + 1; q < r; ++q) { cvt(l, L[q * r + a]); acc += l * t[i0 + ord[q]]; }
          t[i0 + ord[a]] = acc;
        }
        for (int q = r - 1; q >= 0; --q) {    // t <- U^T t  (entry q needs the entries up to q: in place, downwards)
          cvt(l, L[q * r + q]);
          RF acc = l * t[i0 + ord[q]];
          for (int a = 0; a < q; ++a) { cvt(l, L[q * r + a]); acc += l * t[i0 + ord[a]]; }
          t[i0 + ord[q]] = acc;
        }
      }
    }
    qr_check::rows_transposed_times(AtF, m, n, t, out);
    if (rho > 0) {
      const RF rr(rho);
      for (int k = 0; k < n; ++k) out[k] += rr * v[k];
    }
  }
  // The number of the check for the factor in Sc, and the condition estimate that goes with it (qr_check.hpp).
  // draw: which vectors, the number of the factorisation (qr_calls_).
  double qr_number(bool identity, double rho, std::uint64_t draw, double* cond) {
    std::vector<RF> t(m);
    return qr_check::residual(Sc.data(), n, draw, [&](const std::vector<RF>& u, std::vector<RF>& out) { qr_apply_S(u, out, t, identity, rho); }, cond);
  }

 public:
  // The counts and seconds of the QR route since they were last taken, into res, and from zero again.  run() ends
  // with it; the driver calls it after a centring or start that failed, whose factorisations then count with it.
  void take_qr_counts(IpmResult& res) {
    res.qr_fast = std::is_same_v<RF, dd> && opt.qr_fast && qr_check::asked(m, n);
    res.qr_why = res.qr_fast ? 0 : !opt.qr_fast ? 1 : !std::is_same_v<RF, dd> ? 2 : 3;
    res.n_qr = n_qr_; res.n_qr_fast = n_qr_fast_; res.n_qr_false = n_qr_false_; res.n_qr_rejected = n_qr_rejected_; res.n_qr_unasked = n_qr_unasked_;
    res.t_qr_routine = t_qr_routine_; res.t_qr_check = t_qr_check_; res.t_qr_rows = t_qr_rows_; res.t_qr_loop = t_qr_loop_;
    n_qr_ = n_qr_fast_ = n_qr_false_ = n_qr_rejected_ = n_qr_unasked_ = 0;
    t_qr_routine_ = t_qr_check_ = t_qr_rows_ = t_qr_loop_ = 0;
    qr_in_vain_ = 0;   // (the next run asks the routine again)
  }
  // What this solver keeps from one run to the next (IpmHistory): every member that is not the iterate, a work array
  // or a constant of the problem.  set_history also sets back qr_calls_: a start made again draws the same vectors.
  IpmHistory history() const {
    IpmHistory h;
    h.schur_identity = schur_identity_; h.use_qr = use_qr_; h.qr_loop_only = qr_loop_only_;
    h.n_qr = n_qr_; h.n_qr_fast = n_qr_fast_; h.n_qr_false = n_qr_false_; h.n_qr_rejected = n_qr_rejected_; h.n_qr_unasked = n_qr_unasked_;
    h.qr_in_vain = qr_in_vain_;
    h.t_qr_routine = t_qr_routine_; h.t_qr_check = t_qr_check_; h.t_qr_rows = t_qr_rows_; h.t_qr_loop = t_qr_loop_;
    h.qr_calls = qr_calls_;
    h.refine_steps = refine_steps_; h.n_doubles = n_doubles_;
    h.t_schur_last = t_schur_last; h.t_chol_last = t_chol_last; h.cen_lo = cen_lo; h.cen_hi = cen_hi;
    h.n_prod = n_prod_; h.t_prod = t_prod_; h.t_rows = t_rows_;
    h.rho = rho_; h.rho_exp = rho_exp_;
    h.floor = floor_;
    h.lin_abs = lin_abs_;
    return h;
  }
  void set_history(const IpmHistory& h) {
    schur_identity_ = h.schur_identity; use_qr_ = h.use_qr; qr_loop_only_ = h.qr_loop_only;
    n_qr_ = h.n_qr; n_qr_fast_ = h.n_qr_fast; n_qr_false_ = h.n_qr_false; n_qr_rejected_ = h.n_qr_rejected; n_qr_unasked_ = h.n_qr_unasked;
    qr_in_vain_ = h.qr_in_vain;
    t_qr_routine_ = h.t_qr_routine; t_qr_check_ = h.t_qr_check; t_qr_rows_ = h.t_qr_rows; t_qr_loop_ = h.t_qr_loop;
    qr_calls_ = h.qr_calls;
    refine_steps_ = h.refine_steps; n_doubles_ = h.n_doubles;
    t_schur_last = h.t_schur_last; t_chol_last = h.t_chol_last; cen_lo = h.cen_lo; cen_hi = h.cen_hi;
    n_prod_ = h.n_prod; t_prod_ = h.t_prod; t_rows_ = h.t_rows;
    rho_ = h.rho; rho_exp_ = h.rho_exp;
    floor_ = h.floor;
    lin_abs_ = h.lin_abs;
  }

 private:

  // Factor of the Schur complement S = Atilde^T K Atilde (+ rho I) in RF: a lower-triangular L, L L^T = S, in Sc.
  // (a) Cholesky of S, until its pivots spread beyond what RF resolves; then (b), until centre() sets it back, the QR
  // factorisation of the scaled rows, Ahat = Q R, L = R^T, whose error goes with cond(Ahat) = sqrt(cond(S)).  In
  // double-double (b) asks the fast routine first (qr_fast; the Gram-Schmidt loop where it gives no factor or the
  // check refuses it); metric_factor() always takes the loop.
  bool schur(bool identity) {
    double t0 = omp_get_wtime();
    schur_identity_ = identity;
    in_doubles_ = false;
    if constexpr (std::is_same_v<RF, dd> && std::is_same_v<R, dd>) {
      if (opt.double_factor && n >= DOUBLE_MIN && opt.schur_tiles && !doubles_off_ && !identity && !use_qr_) {
        if (factor_in_doubles()) return true;
        doubles_off_ = true;
        t0 = omp_get_wtime();
      }
    }
    const bool grouped = !panels_.empty() && opt.schur_tiles;
    if (use_qr_ || !grouped) scaled_rows(identity);
    const RF* A = Ah.data();
    const double rho = identity ? 0.0 : rho_;
    bool ok = false;
    double t1 = t0;
    if (!use_qr_) {
      // S = Ahat^T Ahat, lower triangle of Sc (row-major): the blocked product of src/syrk_tiles.hpp in double-double,
      // one dot product per entry otherwise or under --schur dot.
      const double tp0 = omp_get_wtime();
      bool tiled = false;
      if constexpr (std::is_same_v<RF, dd>) {
        if (grouped) {
          product_by_groups(identity);
          tiled = true;
        } else if (opt.schur_tiles) {
          syrk_tiles::syrk(A, m, n, Sc.data());
          tiled = true;
        }
      }
      if (!tiled) {
#pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < n; ++k)
          for (int l = k; l < n; ++l) Sc[(size_t)l * n + k] = dot_k(&A[(size_t)k * m], &A[(size_t)l * m], m);
      }
      if (!grouped) { t_rows_ += tp0 - t0; t_prod_ += omp_get_wtime() - tp0; ++n_prod_; }
      if (rho > 0) {
        const RF rr = scale2(RF(rho), rho_exp_);
        for (int k = 0; k < n; ++k) Sc[(size_t)k * n + k] += rr;
      }
      t1 = omp_get_wtime();
      // right-looking Cholesky, lower triangle, row-major
      std::vector<RF> col(n);
      ok = true;
      double dmin = std::numeric_limits<double>::infinity(), dmax = 0;
      bool blocked = false;
      if constexpr (std::is_same_v<RF, dd>) {
        if (opt.tiled_factor && n >= TILED_MIN) {
          ok = chol_tiles::factor(Sc.data(), n, &dmin, &dmax);
          blocked = true;
        }
      }
      for (int j = 0; j < n && ok && !blocked; ++j) {
        if (!(Sc[(size_t)j * n + j] > RF(0)) || !is_finite(Sc[(size_t)j * n + j])) { ok = false; break; }
        RF l = sqrt(Sc[(size_t)j * n + j]);
        Sc[(size_t)j * n + j] = l;
        dmin = std::min(dmin, to_double(l)); dmax = std::max(dmax, to_double(l));
        RF inv = RF(1) / l;
        for (int i = j + 1; i < n; ++i) { Sc[(size_t)i * n + j] *= inv; col[i] = Sc[(size_t)i * n + j]; }
#pragma omp parallel for schedule(static) if (n - j > 96)
        for (int i = j + 1; i < n; ++i) {
          RF f = -Sc[(size_t)i * n + j];
          axpy_k(f, &col[j + 1], &Sc[(size_t)i * n + j + 1], (long)(i - j));
        }
      }
      // spread of the pivots ~ sqrt(cond S): beyond eps^-0.3 the factor of S is no
      // longer trustworthy in RF (cond S ~ eps^-0.6): switch to the QR route (until centre() sets it back)
      const double spread_max = std::pow(2.0, 0.3 * (double)RealInfo<RF>::bits());
      if (!ok || dmax > spread_max * dmin) { use_qr_ = true; ok = false; if (grouped) scaled_rows(identity); }
    }
    if (!ok && use_qr_) {
      ++n_qr_;
      const std::uint64_t draw = qr_calls_++;   // the vectors of the check are those of this factorisation
      (void)draw;                               // (used where the factorisation is in double-double)
      const double tq0 = omp_get_wtime();
      bool fast = false;          // Sc holds the factor of the fast routine, and the check has accepted it
      bool tried = false;         // the fast routine was called
      std::vector<RF> kept;       // (SCONE_DEBUG: that factor, while the loop runs on the same rows for the comparison)
      double chk_fast = -1, cond_fast = -1, dbg[4] = {0, 0, 0, 0};   // (negative: not computed)
      const char* outcome = "not tried";
      if constexpr (std::is_same_v<RF, dd>) {
        if (opt.qr_fast && qr_check::asked(m, n) && !qr_loop_only_ && qr_in_vain_ >= qr_check::IN_VAIN_MAX) {
          // (qr_check::IN_VAIN_MAX calls in a row without a factor that was taken: not asked again in this run)
          ++n_qr_false_; ++n_qr_unasked_;
          outcome = "not asked again";
        } else if (opt.qr_fast && qr_check::asked(m, n) && !qr_loop_only_) {
          tried = true;
          bool got = qr_precond::qr(Ah.data(), m, n, rho, Sc.data());
          const double tq1 = omp_get_wtime();
          // (the faults of the tests: the routine's word is not taken, or its factor is spoilt before the check sees it)
          if (opt.qr_fault == 1) got = false;
          if (got && (opt.qr_fault == 2 || opt.qr_fault == 3)) {
            const RF f(opt.qr_fault == 2 ? 1.0 + 0x1p-20 : 2.0);
            const int i = n / 2;
            for (int k = 0; k <= i; ++k) Sc[(size_t)i * n + k] *= f;
          }
          if (got && opt.qr_fault == 4) {
            int i = 0, j = 0;
            double s = 0;
            if (qr_check::unseen_pair(n, i, j, s)) qr_check::spoil_along_pair(Sc.data(), n, i, j, s);
          }
          if (got) {
            chk_fast = qr_number(identity, rho, draw, &cond_fast);
            fast = qr_check::accepted(chk_fast, cond_fast);
          }
          const double tq2 = omp_get_wtime();
          t_qr_routine_ += tq1 - tq0; t_qr_check_ += tq2 - tq1;
          dbg[0] = tq1 - tq0; dbg[1] = tq2 - tq1;
          if (fast) { ++n_qr_fast_; ok = true; outcome = "accepted"; qr_in_vain_ = 0; }
          else if (got) { ++n_qr_rejected_; outcome = "REFUSED by the check"; ++qr_in_vain_; }
          else { ++n_qr_false_; outcome = "no factor"; ++qr_in_vain_; }
          if (!fast || opt.qr_debug) {
            if (fast) kept = Sc;
            scaled_rows(identity);   // the rows as they were, for the loop
            if (!fast) t_qr_rows_ += omp_get_wtime() - tq2;
            dbg[2] = omp_get_wtime() - tq2;
          }
        }
      }
      const bool compare = fast && opt.qr_debug;   // the loop runs for its number only
      if (!fast || compare) {
      const double tl0 = omp_get_wtime();
      // modified Gram-Schmidt on the columns of [Ahat; sqrt(rho) I], right-looking
      std::vector<RF> reg;
      if (rho > 0) {
        reg.assign((size_t)n * n, RF(0));
        const RF sr = sqrt(scale2(RF(rho), rho_exp_));
        for (int k = 0; k < n; ++k) reg[(size_t)k * n + k] = sr;
      }
      t1 = omp_get_wtime();
      ok = true;
      for (int k = 0; k < n; ++k) {
        RF* ck = &Ah[(size_t)k * m];
        RF* gk = rho > 0 ? &reg[(size_t)k * n] : nullptr;
        RF nr2 = dot_k(ck, ck, m);
        if (gk) nr2 += dot_k(gk, gk, (long)n);
        if (!(nr2 > RF(0)) || !is_finite(nr2)) { ok = false; break; }
        const RF rkk = sqrt(nr2), inv = RF(1) / rkk;
        Sc[(size_t)k * n + k] = rkk;
#pragma omp parallel for schedule(static)
        for (long i0 = 0; i0 < m; i0 += 4096) {
          const long i1 = std::min(m, i0 + 4096);
          for (long i = i0; i < i1; ++i) ck[i] *= inv;
        }
        if (gk)
          for (int i = 0; i < n; ++i) gk[i] *= inv;
#pragma omp parallel for schedule(static)
        for (int j2 = k + 1; j2 < n; ++j2) {
          RF* cj = &Ah[(size_t)j2 * m];
          RF rkj = dot_k(ck, cj, m);
          if (gk) rkj += dot_k(gk, &reg[(size_t)j2 * n], (long)n);
          const RF f = -rkj;
          axpy_k(f, ck, cj, m);
          if (gk) axpy_k(f, gk, &reg[(size_t)j2 * n], (long)n);
          Sc[(size_t)j2 * n + k] = rkj;   // L = R^T
        }
      }
      for (int i = 0; i < n; ++i)
        for (int k = i + 1; k < n; ++k) Sc[(size_t)i * n + k] = RF(0);
      dbg[3] = omp_get_wtime() - tl0;
      if (!compare) t_qr_loop_ += dbg[3];
      }
      if (tried) t1 = tq0;   // the routine, the check and what follows them count as the factorisation
      if constexpr (std::is_same_v<RF, dd>) {
        if (opt.qr_debug && !qr_loop_only_) {
          double chk_loop = -1, cond_loop = -1;
          if (ok) chk_loop = qr_number(identity, rho, draw, &cond_loop);   // (the same vectors as for the factor of the routine)
          char b[6][32];
          fprintf(stderr, "%s [debug] QR %ld x %d, rho %.3e: fast routine %s, check %s, allowed %s, condition %s; loop %s, check %s, allowed %s, condition %s; "
                  "seconds: routine %.4f, check %.4f, rows again %.4f, loop %.4f (vectors of factorisation %llu of this stage)\n", opt.tag, m, n, rho, outcome,
                  qr_check::power_of_two(chk_fast, b[0], sizeof b[0]), qr_check::power_of_two(cond_fast < 0 ? -1.0 : qr_check::threshold(cond_fast), b[1], sizeof b[1]),
                  qr_check::power_of_two(cond_fast, b[2], sizeof b[2]), ok ? "gave a factor" : "gave no factor",
                  qr_check::power_of_two(chk_loop, b[3], sizeof b[3]), qr_check::power_of_two(cond_loop < 0 ? -1.0 : qr_check::threshold(cond_loop), b[4], sizeof b[4]),
                  qr_check::power_of_two(cond_loop, b[5], sizeof b[5]), dbg[0], dbg[1], dbg[2], dbg[3], (unsigned long long)draw);
        }
      }
      if (compare) { Sc = kept; ok = true; }
    }
    double t2 = omp_get_wtime();
    t_schur_last = t1 - t0; t_chol_last = t2 - t1;
    return ok;
  }

  // v <- (L L^T)^{-1} v with the Cholesky factor, in the factorisation type
  void chol_solve(std::vector<RF>& v) {
    if constexpr (std::is_same_v<RF, dd>) if (opt.quick_steps) { chol_tiles::solve(Sc.data(), n, v.data()); return; }
    for (int i = 0; i < n; ++i) {
      if (i > 0) v[i] -= dot_k(&Sc[(size_t)i * n], v.data(), (long)i);
      v[i] /= Sc[(size_t)i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
      v[i] /= Sc[(size_t)i * n + i];
      if (i > 0) { RF f = -v[i]; axpy_k(f, &Sc[(size_t)i * n], v.data(), (long)i); }
    }
  }

  // out = S v, evaluated in R without forming S:  Atilde^T K (Atilde v) + rho v
  void apply_S(const std::vector<R>& v, std::vector<R>& out) {
    gemv(v, us_);
    if (!schur_identity_) {
#pragma omp parallel for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int r = W.r[j];
        const long i0 = W.offR[j];
        const R* L = &Uf[W.offU[j]];   // K = U^T U, U = L^T
        if (r == 1) { us_[i0] = L[0] * L[0] * us_[i0]; continue; }
        R t[8];
        std::vector<R> tv;
        R* tp = t;
        if (r > 8) { tv.assign(r, R(0)); tp = tv.data(); }
        const int* const ord = &W.ord[i0];
        for (int a = 0; a < r; ++a) {   // t = U u
          R acc = L[a * r + a] * us_[i0 + ord[a]];
          for (int q = a + 1; q < r; ++q) acc += L[q * r + a] * us_[i0 + ord[q]];
          tp[a] = acc;
        }
        for (int q = 0; q < r; ++q) {   // u = U^T t
          R acc = L[q * r + q] * tp[q];
          for (int a = 0; a < q; ++a) acc += L[q * r + a] * tp[a];
          us_[i0 + ord[q]] = acc;
        }
      }
    }
    gemvT(us_, out);
    if (!schur_identity_ && rho_ > 0) {
      const R rr = scale2(R(rho_), rho_exp_);
      for (int k = 0; k < n; ++k) out[k] += rr * v[k];
    }
  }

  // v <- S^-1 v: one Cholesky solve, or (mixed) conjugate gradients in R on the operator apply_S, preconditioned by the
  // RF factor, so that the solution has the accuracy of R, not of RF.
  void solve(std::vector<R>& v) {
    if constexpr (std::is_same_v<R, RF>) {
      if constexpr (std::is_same_v<RF, dd>) {
        if (in_doubles_) {
          if (solve_in_doubles(v)) return;
          // (doubles do not do any more: the factor of this iterate again, in double-double, and so for the rest of the path)
          doubles_off_ = true;
          const double spent = t_schur_last + t_chol_last;
          schur(false);
          t_schur_last += spent;
        }
      }
      chol_solve(v);
    } else {
      std::vector<R> xacc(n, R(0)), r = v, z(n), pdir(n), Ap(n);
      std::vector<RF> d(n);
      double vmax = 0;
      for (int k = 0; k < n; ++k) vmax = std::max(vmax, std::fabs(to_double(v[k])));
      if (!(vmax > 0)) return;
      const double target = std::max(vmax * std::pow(2.0, -0.9 * (double)RealInfo<R>::bits()), std::min(vmax * opt.lin_tol, lin_abs_));
      auto precond = [&](const std::vector<R>& in, std::vector<R>& out) {
        for (int k = 0; k < n; ++k) cvt(d[k], in[k]);
        chol_solve(d);
        for (int k = 0; k < n; ++k) cvt(out[k], d[k]);
      };
      precond(r, z);
      pdir = z;
      R rz(0);
      for (int k = 0; k < n; ++k) rz += r[k] * z[k];
      for (int it = 0; it < opt.lin_maxit; ++it) {
        apply_S(pdir, Ap);
        R pAp(0);
        for (int k = 0; k < n; ++k) pAp += pdir[k] * Ap[k];
        if (!is_finite(pAp)) {
          // (the RF factor has overflowed: hand back a v that is not finite, which the callers detect)
          for (int k = 0; k < n; ++k) v[k] = pAp;
          return;
        }
        if (!(pAp > R(0))) break;
        const R alpha = rz / pAp;
        double rmax = 0;
        for (int k = 0; k < n; ++k) {
          xacc[k] += alpha * pdir[k];
          r[k] -= alpha * Ap[k];
          rmax = std::max(rmax, std::fabs(to_double(r[k])));
        }
        ++refine_steps_;
        if (rmax <= target) break;
        precond(r, z);
        R rz2(0);
        for (int k = 0; k < n; ++k) rz2 += r[k] * z[k];
        const R beta = rz2 / rz;
        for (int k = 0; k < n; ++k) pdir[k] = z[k] + beta * pdir[k];
        rz = rz2;
      }
      v = xacc;
    }
  }

  // The direction dv of s (isS) or of x in the scaled space of the iterate: G = W^{-T} ds W^{-1} or W dx W^T, in R, for block j.
  void scaled_block(long j, const std::vector<R>& dv, bool isS, R* F, R* T, R* G) const {
    const int d = W.d[j];
    const R* Rj = &Rm[W.offD[j]]; const R* Rij = &Ri[W.offD[j]];
    sm::unpack<R>(d, &dv[W.offS[j]], F);
    if (isS) { sm::mul<R>(d, Rij, F, T); sm::mult<R>(d, T, Rij, G); }   // Ri dS Ri^T
    else { sm::tmul<R>(d, Rj, F, T); sm::mul<R>(d, T, Rj, G); }          // R^T dX R
  }

  // Largest alpha with (v + alpha dv) in K, where v = s (isS) or x: 1 / -(smallest eigenvalue of M = lam^-1/2 G lam^-1/2).
  // store: G, for the corrector.  scaled: M as doubles, for the corrections; *plain is made false if a block has entries so
  // large that doubles do not give its step.
  // A step needs few digits: with IpmOptions::quick_steps the eigenvalues are those of M as doubles, unless its size makes
  // their error count (it must stay below 1e-6 of 1 / alpha, or of a half where the step is longer than two).
  double max_step(const std::vector<R>& dv, bool isS, std::vector<R>* store, std::vector<double>* scaled = nullptr, bool* plain = nullptr) {
    double amin = std::numeric_limits<double>::infinity();
    std::vector<double>& least = isS ? least_s_ : least_x_;
    if (scaled) { scaled->resize(W.sumd2); least.resize(nb); }
    bool all_plain = true;
#pragma omp parallel
    {
      const int dm = W.dmax;
      std::vector<R> scr((size_t)4 * dm * dm), ev(dm), isq(dm);
      std::vector<double> A((size_t)dm * dm), w(dm);
      double loc = std::numeric_limits<double>::infinity();
      bool doubles = true;
#pragma omp for schedule(static) nowait
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* F = scr.data(); R* T = F + d * d; R* G = T + d * d; R* M = G + d * d;
        const R* lj = &lam[W.offL[j]];
        scaled_block(j, dv, isS, F, T, G);
        if (store)
          for (int a = 0; a < d * d; ++a) (*store)[W.offD[j] + a] = G[a];
        for (int i = 0; i < d; ++i) isq[i] = R(1) / sqrt(lj[i]);
        double size = 0;
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            R vv = G[i * d + k] * isq[i] * isq[k];
            M[i * d + k] = vv;
            M[k * d + i] = vv;
            const double v = to_double(vv);
            A[i * d + k] = v;
            A[k * d + i] = v;
            size = std::max(size, std::fabs(v));
            if (!(v == v)) size = v;
          }
        if (scaled) std::copy_n(A.data(), d * d, &(*scaled)[W.offD[j]]);
        double mn = 0;
        bool few = opt.quick_steps;
        if (few) {
          mn = sm::min_eig_double(d, A.data(), w.data());
          few = 1e-14 * d * size <= 1e-6 * std::max(0.5, -mn);
        }
        if (!few) {
          doubles = false;
          sm::jacobi<R>(d, M, ev.data(), nullptr);
          mn = to_double(ev[0]);
          bool fin = true;
          for (int i = 0; i < d; ++i) { const double e = to_double(ev[i]); if (!std::isfinite(e)) fin = false; mn = std::min(mn, e); }
          if (!fin) { loc = 0.0; continue; }       // a block whose eigenvalues failed allows no step at all
        }
        if (scaled) least[j] = mn;
        if (mn < 0) loc = std::min(loc, -1.0 / mn);
      }
#pragma omp critical
      {
        amin = std::min(amin, loc);
        all_plain = all_plain && doubles;
      }
    }
    if (plain && !all_plain) *plain = false;
    return amin;
  }

  // ---- a step of its own for each multiplier ----------------------------------------------------------------------
  // Far from the path a few blocks hold back all the others.  Take a linear row that the solution satisfies by a wide margin: its
  // slack has to grow from 1 to 1e5, the direction makes it larger by a multiple of itself, and then makes its multiplier, which
  // should fall by the same factor, negative.  The step that keeps every multiplier inside the cone is then short, for the
  // multipliers too that A^T x + b = 0 needs, and the path crawls.  So each block of x goes OWN_PART of the way to its own boundary,
  // a_j, or the whole step.  After a common step ad the residual of A^T x + b = 0 is 1 - ad of what it was (rx); the longer steps leave
  // a part besides, which the next direction takes up.  It may be larger than rx for a while, but not without a limit: each block
  // takes ad + q (a_j - ad), with the largest q in [0, 1] that keeps the residual below OWN_GROW |rx|.
  // Not where x.(c + A y) is negative (run): the multipliers then speak against a solution, and where there is none they grow without
  // bound in a direction in which their parts of A^T x cancel, which is what proves it (IpmOptions::none_below).  Steps of their
  // own would undo the cancelling.  y and s always take their common step: c + A y - s then only falls.
  // X1 is dx in the scaled space, as corrections() left it.
  void own_steps(double ad, const std::vector<double>& X1, const std::vector<R>& dx, const std::vector<R>& rx) {
    std::vector<double> own(nb);   // a_j - ad
#pragma omp parallel
    {
      std::vector<double> A((size_t)W.dmax * W.dmax), w(W.dmax);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        std::copy_n(&X1[W.offD[j]], (size_t)d * d, A.data());
        const double e = sm::min_eig_double(d, A.data(), w.data());
        own[j] = std::max(ad, e < 0 ? std::min(1.0, -OWN_PART / e) : 1.0) - ad;
      }
    }
    std::vector<R> more(pt), left(n);
    for (long j = 0; j < nb; ++j)
      for (long a = W.offS[j]; a < W.offS[j] + pdim(W.d[j]); ++a) more[a] = R(own[j]) * dx[a];
    applyAT(more, left);
    // |u + q v|^2 <= limit, with u = (1 - ad) rx and v = A^T of what the steps are longer by: uu < limit, so there is such a q
    double uu = 0, uv = 0, vv = 0;
    for (int k = 0; k < n; ++k) {
      const double u = (1 - ad) * to_double(rx[k]), v = to_double(left[k]);
      uu += u * u;
      uv += u * v;
      vv += v * v;
    }
    const double limit = OWN_GROW * OWN_GROW * uu / ((1 - ad) * (1 - ad));
    double q = 1;
    if (!(uu + 2 * uv + vv <= limit)) {
      q = (-uv + std::sqrt(uv * uv + vv * (limit - uu))) / vv;
      if (!(q > 0)) q = 0;   // (also if one of the numbers is not finite)
      if (q > 1) q = 1;
    }
    for (long j = 0; j < nb; ++j) {
      const R a1(ad + q * own[j]);
      for (long a = W.offS[j]; a < W.offS[j] + pdim(W.d[j]); ++a) x[a] += a1 * dx[a];
    }
  }

  // ---- corrections with the factor of the iterate -----------------------------------------------------------------
  // The direction (dy, ds, dx) of predictor and corrector aims at x o s = target e, and is often blocked after a short step by
  // few blocks, whose product x o s leaves the others behind.  A correction (the centrality correctors of Gondzio) looks at the
  // products after a step longer than the direction allows, takes those outside [CORR_LOW, CORR_HIGH] target back to that
  // interval, and adds the direction that does it: one more solve with the factor that is there, where the next step costs a new
  // one.  It enters with a weight in [0, 1], one for (y, s) and one for x, that makes the step as long as it can be.  At most
  // `most` of them; S1 and X1 are ds and dx in the scaled space (max_step), as and ax their longest steps.
  std::vector<double> least_s_, least_x_;   // under the smallest eigenvalue of each block of ds and dx in the scaled space (max_step, longest_with)
  void corrections(double target, int most, std::vector<R>& dy, std::vector<R>& ds, std::vector<R>& dx, std::vector<double>& S1, std::vector<double>& X1,
                   double& as, double& ax) {
    std::vector<R> dy2(n), ds2(pt), dx2(pt), w2(pt), H2(pt);
    std::vector<double> S2(W.sumd2), X2(W.sumd2);
    for (int c = 0; c < most && !(as >= FULL_STEP && ax >= FULL_STEP) && as > 0 && ax > 0; ++c) {
      if (!products_back(target, std::min(1.0, CORR_FAR * as + CORR_MORE), std::min(1.0, CORR_FAR * ax + CORR_MORE), S1, X1, w2)) break;
      applyAT(w2, dy2);
      solve(dy2);
      applyA(dy2, ds2);
      applyH(ds2, H2);
      for (long a = 0; a < pt; ++a) dx2[a] = w2[a] - H2[a];
      if (!scaled_doubles(ds2, true, S2) || !scaled_doubles(dx2, false, X2)) break;
      double ws = 1, wx = 1;
      const double as2 = longest_with(S1, S2, as, ws, least_s_), ax2 = longest_with(X1, X2, ax, wx, least_x_);
      if (!(std::min(as2, LONG_STEP) * std::min(ax2, LONG_STEP) >= CORR_WORTH * std::min(as, LONG_STEP) * std::min(ax, LONG_STEP))) break;
      const R wsR(ws), wxR(wx);
      for (int k = 0; k < n; ++k) dy[k] += wsR * dy2[k];
#pragma omp parallel for schedule(static)
      for (long a = 0; a < pt; ++a) { ds[a] += wsR * ds2[a]; dx[a] += wxR * dx2[a]; }
#pragma omp parallel for schedule(static)
      for (long a = 0; a < (long)W.sumd2; ++a) { S1[a] += ws * S2[a]; X1[a] += wx * X2[a]; }
      as = as2; ax = ax2;
    }
  }
  // wv = W^{-1} ( lam <>\ T ), T the change that takes the products (x + ax dx) o (s + as ds) back to [CORR_LOW, CORR_HIGH] target, by at
  // most CORR_HIGH target each: false if none is outside.
  bool products_back(double target, double as, double ax, const std::vector<double>& S1, const std::vector<double>& X1, std::vector<R>& wv) {
    long outside = 0;
    const R tg(target);
    const double unit = 1.0 / std::sqrt(target);
#pragma omp parallel reduction(+ : outside)
    {
      const int dm = W.dmax;
      std::vector<double> buf((size_t)4 * dm * dm + 3 * dm);
      std::vector<R> scr((size_t)3 * dm * dm);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        const R* lj = &lam[W.offL[j]];
        double* A = buf.data(); double* B = A + d * d; double* V = B + d * d; double* Q = V + d * d; double* u = Q + d * d; double* v = u + d; double* t = v + d;
        const double* S = &S1[W.offD[j]]; const double* X = &X1[W.offD[j]];
        // in units of target:  A = u u^T o (1 + ax X), B = u u^T o (1 + as S), u_i^2 = lam_i / sqrt(target)
        for (int i = 0; i < d; ++i) u[i] = std::sqrt(to_double(lj[i]) * unit);
        for (int i = 0; i < d; ++i)
          for (int k = 0; k < d; ++k) {
            const double uu = u[i] * u[k], one = i == k ? 1.0 : 0.0;
            A[i * d + k] = uu * (one + ax * X[i * d + k]);
            B[i * d + k] = uu * (one + as * S[i * d + k]);
          }
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            double p = 0;
            for (int l = 0; l < d; ++l) p += A[i * d + l] * B[l * d + k] + B[i * d + l] * A[l * d + k];
            V[i * d + k] = V[k * d + i] = 0.5 * p;
          }
        // (every eigenvalue lies within the sum of the entries off the diagonal of a row of the entry on it)
        bool inside = true;
        for (int i = 0; i < d && inside; ++i) {
          double off = 0;
          for (int k = 0; k < d; ++k) if (k != i) off += std::fabs(V[i * d + k]);
          inside = V[i * d + i] - off >= CORR_LOW && V[i * d + i] + off <= CORR_HIGH;
        }
        if (inside) {
          for (long a = W.offS[j]; a < W.offS[j] + pdim(d); ++a) wv[a] = R(0);
          continue;
        }
        if (d == 1) { v[0] = V[0]; Q[0] = 1; }
        else sm::jacobi<double>(d, V, v, Q);
        bool any = false;
        for (int i = 0; i < d; ++i) {
          t[i] = v[i] < CORR_LOW ? std::min(CORR_LOW - v[i], CORR_HIGH) : v[i] > CORR_HIGH ? std::max(CORR_HIGH - v[i], -CORR_HIGH) : 0.0;
          if (t[i] != 0) any = true;
        }
        if (!any) {
          for (long a = W.offS[j]; a < W.offS[j] + pdim(d); ++a) wv[a] = R(0);
          continue;
        }
        ++outside;
        R* Y = scr.data(); R* Z = Y + d * d; R* G = Z + d * d;
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            double p = 0;
            for (int l = 0; l < d; ++l) p += Q[i * d + l] * t[l] * Q[k * d + l];
            const R c = R(p) * tg;
            Y[i * d + k] = Y[k * d + i] = (c + c) / (lj[i] + lj[k]);
          }
        const R* Rij = &Ri[W.offD[j]];
        sm::tmul<R>(d, Rij, Y, Z);
        sm::mul<R>(d, Z, Rij, G);
        sm::pack<R>(d, G, &wv[W.offS[j]]);
      }
    }
    return outside > 0;
  }
  // M of max_step alone, as doubles; false if an entry is too large for them, or none.
  bool scaled_doubles(const std::vector<R>& dv, bool isS, std::vector<double>& M) {
    long wild = 0;
#pragma omp parallel reduction(+ : wild)
    {
      const int dm = W.dmax;
      std::vector<R> scr((size_t)3 * dm * dm), isq(dm);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* F = scr.data(); R* T = F + d * d; R* G = T + d * d;
        const R* lj = &lam[W.offL[j]];
        scaled_block(j, dv, isS, F, T, G);
        for (int i = 0; i < d; ++i) isq[i] = R(1) / sqrt(lj[i]);
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            const double v = to_double(G[i * d + k] * isq[i] * isq[k]);
            if (!(std::fabs(v) < 1e7)) ++wild;
            M[W.offD[j] + i * d + k] = v;
            M[W.offD[j] + k * d + i] = v;
          }
      }
    }
    return wild == 0;
  }
  // The weight w in {0, 0.1, ..., 1} with the longest step along A + w B (directions in the scaled space), and that step (`alone`: the step
  // along A); of two weights with the same step the larger, a step beyond LONG_STEP counting as one of LONG_STEP.
  // The smallest eigenvalue of a block of A + w B is a concave function of w: at least (1 - w) times its value at 0 plus w times
  // that at 1, or numbers below these.  `least`: such numbers for A, and on return for A + w B.  So few eigenvalues are
  // computed: those of the blocks that are lowest by this bound, at every weight, for a value that no weight can exceed; then, for the
  // weight that looks best, those of the blocks whose bound does not exclude them, which makes its value exact.
  double longest_with(const std::vector<double>& A, const std::vector<double>& B, double alone, double& w, std::vector<double>& least) {
    constexpr int GRID = 10;
    auto weight = [](int k) { return k == GRID ? 1.0 : 0.1 * k; };
    const double enough = -1.0 / LONG_STEP;
    auto value = [&](long j, double wt, double* M, double* ev) {
      const int d = W.d[j];
      const double* a = &A[W.offD[j]]; const double* b = &B[W.offD[j]];
      for (int i = 0; i < d * d; ++i) M[i] = a[i] + wt * b[i];
      const double v = sm::min_eig_double(d, M, ev);
      return v == v ? v : -1e300;
    };
    // (a hair below each bound, for the rounding of the eigenvalues that it is made of)
    auto below = [&](long j, double wt, const std::vector<double>& one) { const double v = (1.0 - wt) * least[j] + wt * one[j]; return v - 1e-13 * (std::fabs(least[j]) + std::fabs(one[j])); };
    std::vector<double> one((size_t)nb);
    long lowest[GRID + 1];
    for (long& j : lowest) j = -1;
#pragma omp parallel
    {
      std::vector<double> M((size_t)W.dmax * W.dmax), ev(W.dmax);
      long mine[GRID + 1];
      for (long& j : mine) j = -1;
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        if (d <= 2) one[j] = value(j, 1.0, M.data(), ev.data());
        else {
          const double* a = &A[W.offD[j]]; const double* b = &B[W.offD[j]];
          double f = 0;
          for (int i = 0; i < d * d; ++i) f += (a[i] + b[i]) * (a[i] + b[i]);
          one[j] = -std::sqrt(f);
          if (!(f == f)) one[j] = -1e300;
        }
        for (int k = 1; k <= GRID; ++k) if (mine[k] < 0 || below(j, weight(k), one) < below(mine[k], weight(k), one)) mine[k] = j;
      }
#pragma omp critical
      for (int k = 1; k <= GRID; ++k) {
        if (mine[k] < 0) continue;
        const double v = below(mine[k], weight(k), one), u = lowest[k] < 0 ? 0 : below(lowest[k], weight(k), one);
        if (lowest[k] < 0 || v < u || (v == u && mine[k] < lowest[k])) lowest[k] = mine[k];
      }
    }
    double up[GRID + 1];         // above the smallest eigenvalue over all blocks at each weight (never above zero); exact where `known`
    bool known[GRID + 1] = {true};
    up[0] = std::isfinite(alone) ? -1.0 / alone : 0.0;
    std::vector<double> M((size_t)W.dmax * W.dmax), ev(W.dmax);
    auto look_at = [&](long j) { for (int k = 1; k <= GRID; ++k) if (!known[k]) up[k] = std::min(up[k], value(j, weight(k), M.data(), ev.data())); };
    for (int k = 1; k <= GRID; ++k) up[k] = 0;
    for (int k = 1; k <= GRID; ++k) {
      bool seen = lowest[k] < 0;
      for (int q = 1; q < k; ++q) if (lowest[q] == lowest[k]) seen = true;
      if (!seen) look_at(lowest[k]);
    }
    int best = GRID;
    for (;;) {
      best = GRID;
      for (int k = GRID - 1; k >= 0; --k) if (std::min(up[k], enough) > std::min(up[best], enough)) best = k;
      if (known[best]) break;
      double found = up[best];
      long who = -1;
      const double wt = weight(best), level = up[best];
#pragma omp parallel
      {
        std::vector<double> Mt((size_t)W.dmax * W.dmax), et(W.dmax);
        double low = level;
        long at = -1;
#pragma omp for schedule(static)
        for (long j = 0; j < nb; ++j) {
          if (!(below(j, wt, one) < level)) continue;
          const double v = value(j, wt, Mt.data(), et.data());
          if (v < low) { low = v; at = j; }
        }
#pragma omp critical
        if (at >= 0 && (low < found || (low == found && (who < 0 || at < who)))) { found = low; who = at; }
      }
      up[best] = found;
      known[best] = true;
      if (who >= 0) look_at(who);
    }
    w = weight(best);
    for (long j = 0; j < nb; ++j) least[j] = below(j, w, one);
    return up[best] < 0 ? -1.0 / up[best] : std::numeric_limits<double>::infinity();
  }

  // wv = W^{-1} ( lam <>\ ( sigma mu e - lam o lam - dsS o dxS ) )
  void combined_rhs(double smu, const std::vector<R>& dsS, const std::vector<R>& dxS, std::vector<R>& wv) {
    const R smuR(smu);
#pragma omp parallel
    {
      const int dm = W.dmax;
      std::vector<R> scr((size_t)3 * dm * dm);
#pragma omp for schedule(static)
      for (long j = 0; j < nb; ++j) {
        const int d = W.d[j];
        R* T = scr.data(); R* V = T + d * d; R* G = V + d * d;
        const R* DS = &dsS[W.offD[j]]; const R* DX = &dxS[W.offD[j]];
        const R* Rij = &Ri[W.offD[j]]; const R* lj = &lam[W.offL[j]];
        sm::mul<R>(d, DS, DX, T);
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            R dc = -(T[i * d + k] + T[k * d + i]) * R(0.5);
            if (i == k) dc += smuR - lj[i] * lj[i];
            R vv = (dc + dc) / (lj[i] + lj[k]);
            V[i * d + k] = vv;
            V[k * d + i] = vv;
          }
        sm::tmul<R>(d, Rij, V, T);     // Ri^T V
        sm::mul<R>(d, T, Rij, G);      // Ri^T V Ri
        sm::pack<R>(d, G, &wv[W.offS[j]]);
      }
    }
  }
};
