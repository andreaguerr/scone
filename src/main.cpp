// scone: interior-point solver for S-matrix bootstrap cone problems.
//
//   scone --cone problem.cone [--out DIR] [--objectives FILE] [--gap 1e-12] ...
//
// The problem is given as it is in the bootstrap (src/cone.hpp): unitarity as the
// cone inequality |1 + i g.y| <= 1 on complex amplitude rows, everything else as
// linear inequalities.  (An SDPB matrix file of degree zero is also accepted, for
// comparisons: --pmp.)  The rows are orthogonalised once, by exact integer products
// modulo primes or by Gram-Schmidt at --prec bits (--ortho; src/pmp.hpp); the
// iterations then run in the working precision(s) of --work, a ladder such as
// "dd,mp192/dd" in which each entry takes over when the previous one runs out of
// digits.  The final y is checked against the input file itself at --prec bits.
#include <fcntl.h>
#if defined(__GLIBC__)
#include <malloc.h>        // [keep-beyond] malloc_trim: memory given back to the system in front of a second computation of the exact products
#endif
#include <omp.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#include <cerrno>
#include <climits>
#include <csignal>
#include <cstdarg>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#if defined(__APPLE__)
#include <mach-o/dyld.h>   // _NSGetExecutablePath: the executable of this process, for the second attempt on a matrix file
#endif
#if defined(__linux__)
#include <sched.h>         // sched_getaffinity, sched_setaffinity: the processors of this process, for the second attempt on a matrix file
#endif
#include "ipm.hpp"
#include "pmp.hpp"
#include "cone.hpp"
// [sdpb-out]
#include "sdpb_out.hpp"
// [sdpb-out]

// The version that --version prints and that the first line of every report names.  It is written in one place,
// the file VERSION at the top of the source tree (one line, as in 0.1.0): the Makefile reads it and hands it to
// the compiler.  A build that does not go through the Makefile has no version to name, and says so.
#ifndef SCONE_VERSION
#define SCONE_VERSION "unreleased"
#endif

// The precision ladder when --work is not given: this one where --prec allows its second entry (the bits of that
// entry, and those of double-double, the first one); below that it follows --prec, where the ladder is read in main().
const char* const DEFAULT_WORK = "dd,mp192/dd";
const long DEFAULT_WORK_BITS = 192, DD_BITS = 106;

struct Args {
  std::string pmp, cone, metric = "all", out, work = DEFAULT_WORK, objectives, eval_y, dump_rows, schur = "tiles", ortho = "auto";
  std::string gap_rule = "metric";   // --gap-rule: metric, the certificate of the multipliers (the default; also named certificate) | distance, an estimate
  std::string qr = QR_FAST_BY_DEFAULT ? "fast" : "gs";   // --qr (the default is the constant of src/ipm.hpp)
  long prec = 768;
  double gap = 1e-12, feas = 1e-15, kappa = 3.0, rho = 0.0;
  int threads = 0, maxit = 200;
  bool verbose = true, center = true;
  bool work_given = false;   // --work was given: the ladder is the user's, and the driver does not add to it
  bool stages = false;   // --verbose: the stage times of the change of variables
  // [sdpb-out]
  sdpb_out::Folder sdpb;   // --outDir, --writeSolution: the output folder in SDPB's layout, and what the run leaves for it
  // [sdpb-out]
};

// The largest values of two counts of the command line: more threads than any machine has, and more
// iterations than any stage takes.  (The range of --prec is with the rank test, in src/pmp.hpp.)
const long THREADS_MAX = 4096, MAXIT_MAX = 1000000;

// printf into a string of the length that the text needs
#if defined(__GNUC__)
__attribute__((format(printf, 1, 2)))
#endif
static std::string text_of(const char* format, ...) {
  va_list args, again;
  va_start(args, format);
  va_copy(again, args);
  const int len = vsnprintf(nullptr, 0, format, args);
  va_end(args);
  std::string text(len > 0 ? (size_t)len : 0, '\0');
  if (len > 0) vsnprintf(&text[0], (size_t)len + 1, format, again);
  va_end(again);
  return text;
}

// (every option that main() accepts is listed here: an option that takes a value as "  --name VALUE", one that takes
// none as "  --name" followed by two blanks or more; listed_option() reads the text for the message about --name=VALUE)
static std::string usage_text() {
  return text_of(
          "usage: scone --cone FILE [options]      native cone problem (the recommended input)\n"
          "       scone --pmp FILE [options]       SDPB matrix file of degree zero (for comparisons)\n"
          "The value of an option is the next word of the command line: --gap 1e-15, not --gap=1e-15 (the two options that\n"
          "scone shares with SDPB, --outDir and --writeSolution, are also read in SDPB's form, --outDir=DIR).\n"
          "  --help             print this text and exit (also -h)\n"
          "  --version          print the version of the program and exit (this one prints \"scone %s\")\n"
          "  --metric WHICH     rows that define the change of variables for --cone: all | unitarity  [all]\n"
          "  --out DIR          write out.txt and y.txt (SDPB layout) into DIR.  DIR is made, and tested for writing, before\n"
          "                     any work: a folder that cannot be written ends the run at once, with exit status 5\n"
          "  --outDir DIR       (also -o DIR; SDPB's option) for --pmp: write into DIR the output folder that SDPB writes for the\n"
          "                     file, numbers in SDPB's notation: out.txt, iterations.json, c_minus_By/c_minus_By.json (every block\n"
          "                     of the file at the solution: the upper triangle, column by column) and the files of\n"
          "                     --writeSolution.  As with SDPB, DIR is made and its out.txt emptied when the run starts, and\n"
          "                     out.txt is written last: an empty out.txt is that of a run that did not finish.  DIR is tested\n"
          "                     for writing before any work, as that of --out is (exit status 5).  With --objectives: one\n"
          "                     such folder per objective, DIR/<label>/.  With --eval-y: y.txt, z.txt and c_minus_By of the\n"
          "                     given y.  Another directory than that of --out; accepted with --cone, where it writes nothing.\n"
          "  --writeSolution LIST   (SDPB's option) which of x, y, z, X, Y go into the DIR of --outDir, separated by commas:\n"
          "                     y.txt, z.txt (all the variables of the file), x_<j>.txt (the multiplier of block j),\n"
          "                     X_matrix_<2j>.txt, Y_matrix_<2j>.txt; an empty LIST for none of them.  y and z cost nothing; each\n"
          "                     of x, X and Y is one file for every block of the file, which on a network file system can take\n"
          "                     longer than the solve (README, \"Using scone in place of SDPB\")  [x,y]\n"
          "  --objectives FILE  solve for several objectives over the same constraints.  One objective per\n"
          "                     line: [label:] followed by the numbers of an objective as the input file has them\n"
          "                     (--cone: the n coefficients, then the constant; --pmp: one number for each variable\n"
          "                     of the file), separated by blanks or tabs.  Results go to DIR/<label>/; no two\n"
          "                     labels may be the same.\n"
          "  --eval-y FILE      do not solve: check the y of FILE against the problem and show it in the solver's\n"
          "                     variables.  FILE has the layout of y.txt: a line \"<n> 1\", then the n numbers,\n"
          "                     separated by blanks, tabs or line ends.  Exit status 0 if this y satisfies every\n"
          "                     constraint of the file; 1 if a constraint is violated, or --prec bits do not decide it.\n"
          "  --prec BITS        precision, in bits, of the data and of the final checks, and of the change of variables\n"
          "                     when Gram-Schmidt computes it (--ortho); between %ld and %ld  [768]\n"
          "  --work LIST        precision ladder, comma separated: double | dd | dd/double | mp<BITS> | mp<BITS>/dd |\n"
          "                     mp<BITS>/double, BITS between 64 and --prec (X/Y: iterate in X, factorise in Y with\n"
          "                     iterative refinement).  To the default ladder the driver adds one entry, mp<BITS>, when\n"
          "                     the last one comes to the end of its digits at a point where the certificate holds and\n"
          "                     its bound is short of --gap; a ladder that is given is left as it is\n"
          "                     [dd,mp192/dd; with --prec below 192: dd,mp<--prec>/dd; with --prec below 107: dd]\n"
          "  --gap X            relative duality gap to reach (SDPB's dualityGapThreshold), above 0 and below 1  [1e-12]\n"
          "  --feas X           only with --gap-rule distance: the residual of the multiplier equation to reach there,\n"
          "                     max |A^T x + b| / |b|, above 0 and below 1.  The default rule does not use it: it is read,\n"
          "                     checked, and has no effect on the solve or on the verdict  [1e-15]\n"
          "  --gap-rule WHICH   what decides that a run ends as solved:\n"
          "                     metric (the default): a certificate at --prec bits.  Multipliers inside the cone are\n"
          "                     exhibited, and three numbers bound what they miss of their equation A^T x + b = 0 in\n"
          "                     their own metric: eta = |e| / (sigma lam), which must be at most 1/2.  The upper bound\n"
          "                     then holds against every point that satisfies the constraints; no distance to the\n"
          "                     optimum and no size of the feasible set is estimated.\n"
          "                     distance: a rule without a certificate, kept so that the two can be compared:\n"
          "                     the residual times a distance to the optimum (the diameter of the feasible set where the\n"
          "                     constraints give one; otherwise twice the way travelled, an ESTIMATE, with --feas).  Its\n"
          "                     result is then an estimate and not a certificate, and the report says so.  It applies to\n"
          "                     a path from a centred point only: a path from the generic start (--no-center, or after a\n"
          "                     centring that failed) has no such estimate, and the certificate decides there under\n"
          "                     either rule.  certificate is accepted as a second name of metric  [metric]\n"
          "  --threads N        OpenMP threads, 1 to %ld  [all]\n"
          "  --maxit N          iteration limit of one run of an entry of --work, 1 to %ld.  An entry that goes on after\n"
          "                     the certificate has refused a point that it offered counts from zero again (ten times at\n"
          "                     most on one path)  [200]\n"
          "  --no-center        generic infeasible start instead of centring on the central path first\n"
          "  --kappa X          the central path is entered at mu = X * sqrt(b^T H^-1 b); above 0, at most 1e6  [3]\n"
          "  --rho X            proximal weight of the path (0 = exact central path); 0 to 1e6  [0]\n"
          "  --schur WHICH      how the Schur complement is formed where the factorisation is in double-double:\n"
          "                     tiles (the blocked product of src/syrk_tiles.hpp) | dot (one dot product per entry,\n"
          "                     the slower way, kept for tests)  [tiles]\n"
          "  --qr WHICH         how the triangular factor is computed where an ill-conditioned Schur complement is\n"
          "                     factorised through QR of the scaled rows, in double-double: fast (the routine of\n"
          "                     src/qr_precond.hpp; the solver checks its factor and takes the Gram-Schmidt loop where\n"
          "                     the routine gives none or the check refuses it) | gs (the Gram-Schmidt loop always,\n"
          "                     slower in that step)  [%s]\n"
          "                     (below %d unknowns, or %ld rows for each, the loop computes the factor with either)\n"
          "  --ortho WHICH      how the change of variables is computed: fast (exact integer products modulo primes,\n"
          "                     src/ortho_modular.hpp: each new row is the row of the file times the triangular matrix\n"
          "                     that is kept, to 2^-261 of its size, and is then held at --prec bits; only for the inner\n"
          "                     product over all rows; stops if it cannot be used or cannot certify its result) |\n"
          "                     gs (modified Gram-Schmidt at --prec bits, the slower way) |\n"
          "                     auto (fast where it applies, --gap is not below 3e-67 (nor --feas, under --gap-rule\n"
          "                     distance) and the constraints of the file are written at scales within 2^40 of each\n"
          "                     other; gs otherwise, and whenever fast cannot certify its result)  [auto]\n"
          "  --verbose          also the stage times of the change of variables (on stderr)\n"
          "  --quiet            no iteration log\n"
          "  --dump-rows FILE   for development: write the constraint rows as they are read, before the change of\n"
          "                     variables, to FILE (MPFR's binary format), and stop\n",
          SCONE_VERSION, pmp::PREC_MIN, pmp::PREC_MAX, THREADS_MAX, MAXIT_MAX, QR_FAST_BY_DEFAULT ? "fast" : "gs", qr_check::MIN_N, qr_check::MIN_ROWS);
}
// The usage text goes to the standard output when it was asked for (--help), to the standard error after a
// command line that cannot be read.
static void usage(FILE* to) { fputs(usage_text().c_str(), to); }
// An option of SDPB that is not an option of scone: what stands for it here, for the message about an unknown option.
// Empty for any other word.
static std::string sdpb_counterpart(const std::string& name) {
  static const struct { const char* sdpb; const char* here; } table[] = {
    {"--precision", "SDPB's --precision has no counterpart, scone chooses the digits of its iterations itself (--prec BITS is the precision of "
                    "the data and of the final checks)"},
    {"--dualityGapThreshold", "SDPB's --dualityGapThreshold is --gap X here"},
    {"--maxIterations", "SDPB's --maxIterations is nearest to --maxit N here, the limit of one run of an entry of --work"},
    {"-s", "SDPB's -s has no counterpart, scone reads the matrix file itself: --pmp FILE"},
    {"--sdpDir", "SDPB's --sdpDir has no counterpart, scone reads the matrix file itself: --pmp FILE"},
    {"--primalErrorThreshold", "SDPB's --primalErrorThreshold has no counterpart, a run ends as solved on its certificate"},
    {"--dualErrorThreshold", "SDPB's --dualErrorThreshold has no counterpart, a run ends as solved on its certificate"},
    {"--checkpointDir", "SDPB's --checkpointDir has no counterpart, scone neither writes nor reads a checkpoint"},
    {"-c", "SDPB's -c has no counterpart, scone neither writes nor reads a checkpoint"},
    {"--checkpointInterval", "SDPB's --checkpointInterval has no counterpart, scone neither writes nor reads a checkpoint"},
    {"--noFinalCheckpoint", "SDPB's --noFinalCheckpoint has no counterpart, scone neither writes nor reads a checkpoint"},
    {"--procsPerNode", "SDPB's --procsPerNode has no counterpart, scone is one process: --threads N"},
    {"--verbosity", "SDPB's --verbosity has no counterpart: --quiet, --verbose"},
  };
  for (const auto& row : table)
    if (name == row.sdpb) return row.here;
  return "";
}
// Is `name` (as in "--gap") an option of the usage text?  0: no; 1: yes, and it takes a value; 2: yes, and it takes none.
static int listed_option(const std::string& name) {
  const std::string text = usage_text();
  for (const char* before : {"\n  ", " scone "}) {
    const size_t at = text.find(before + name + " ");
    if (at == std::string::npos) continue;
    const size_t next = at + strlen(before) + name.size() + 1;
    return next < text.size() && text[next] != ' ' ? 1 : 2;
  }
  return 0;
}

// ---- the numbers of the command line ------------------------------------------------------------------
// Each is read in full and must lie in the range in which its option means something.  A word, a number
// followed by other text, "inf" or a value out of range ends the run with exit status 2 and one line that
// names the option and the value.  (Not through atof, atol and atoi, which take "abc" for 0
// and "768abc" for 768: --gap abc would ask for a gap of zero, --gap inf would accept the first iterate with exit
// status 0, and --prec 0 would reach MPFR, which aborts the program.)
[[noreturn]] static void bad_value(const char* option, const char* value, const std::string& meaning) {
  fprintf(stderr, "bad value '%s' of %s: %s\n", value, option, meaning.c_str());
  exit(2);
}
// The whole of s as a number written with digits only, between lo and hi; false otherwise.
static bool whole_number(const char* s, long lo, long hi, long* out) {
  const size_t len = strlen(s);
  if (len == 0 || len > 18) return false;   // (18 digits fit in a long)
  for (const char* p = s; *p; ++p)
    if (*p < '0' || *p > '9') return false;
  char* end;
  const long v = strtol(s, &end, 10);
  if (*end != '\0' || v < lo || v > hi) return false;
  *out = v;
  return true;
}
// The whole of s as a number in the grammar of the problem file (an optional sign, digits with an optional
// point, an optional exponent) that a double holds; false otherwise.  *note: something to add to the
// message when the text is a number and the double is not it.
static bool real_number(const char* s, double* out, std::string* note) {
  bool nonzero = false;
  if (!cone::decimal_p(s, s + strlen(s), &nonzero)) return false;
  char* end;
  const double v = strtod(s, &end);
  if (*end != '\0') return false;
  if (!std::isfinite(v)) { *note = " (the largest number the program can hold here is 1.8e308)"; return false; }
  if (v == 0.0 && nonzero) { *note = " (as the program holds it this number is zero: the smallest it can hold here is 4.9e-324)"; return false; }
  *out = v;
  return true;
}

// One entry of --work: double | dd | dd/double | mp<BITS> | mp<BITS>/dd | mp<BITS>/double.
struct Rung {
  long bits = 0;        // the bits of the type in which it iterates: 53 for double, 106 for double-double, BITS for mp<BITS>
  bool mp = false;      // it iterates in MPFR
  std::string factor;   // the type in which it factorises, if that is another one: "dd" or "double"
};
// false if w is not such an entry.  BITS is a whole number between 64 and prec.  ("mp192abc" is not
// taken for mp192: the number does not go through atol.)
static bool parse_rung(const std::string& w, long prec, Rung* r) {
  *r = Rung();
  if (w == "double") { r->bits = 53; return true; }
  if (w == "dd") { r->bits = 106; return true; }
  if (w == "dd/double") { r->bits = 106; r->factor = "double"; return true; }
  if (w.rfind("mp", 0) != 0) return false;
  const size_t slash = w.find('/');
  r->mp = true;
  r->factor = slash == std::string::npos ? "" : w.substr(slash + 1);
  if (slash != std::string::npos && r->factor != "dd" && r->factor != "double") return false;
  return whole_number(w.substr(2, slash == std::string::npos ? std::string::npos : slash - 2).c_str(), 64, prec, &r->bits);
}

// A state of the iteration at --prec bits.  anchor: the deepest strictly feasible point that the path has seen
// (Ipm::yanchor), which the entries of --work hand to each other; empty: none.
struct StateHi { std::vector<Mp> y, s, x, anchor; };

template <class R> Work<R> build_work(const HiProblem& P) {
  Work<R> W;
  W.n = P.n; W.m = P.m; W.nblk = P.nblk; W.ptot = P.ptot;
  W.d = P.d; W.r = P.r; W.offR = P.offR; W.offS = P.offS; W.offB = P.offB;
  const size_t tot = (size_t)P.m * P.n;
  W.At.resize(tot);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < tot; ++i) from_mp(W.At[i], P.Q[i]);
  W.B.resize(P.B.size());
  for (size_t i = 0; i < P.B.size(); ++i) from_mp(W.B[i], P.B[i]);
  W.c.resize(P.c.size());
  for (size_t i = 0; i < P.c.size(); ++i) from_mp(W.c[i], P.c[i]);
  W.b.assign(P.n, R(0));
  W.finalize();
  // The frame in which the rows are orthonormal, for the bound on rho of Ipm::run (HiProblem::frame): the scales of
  // the blocks and the floor under the rows that goes with them.  Left out (sig2 = 0) if there is no such frame, or
  // if a scale is not a number of this type: the stage then establishes a floor for the rows as it holds them.
  if (P.frame.ok) {
    W.scale.resize(P.frame.scale.size());
    bool fine = (long)P.frame.scale.size() == W.D;
    for (size_t i = 0; i < P.frame.scale.size(); ++i) {
      from_mp(W.scale[i], P.frame.scale[i]);
      const double v = to_double(W.scale[i]);
      if (!(v > 0) || !std::isfinite(v) || !std::isfinite(1.0 / (v * v))) fine = false;
    }
    const double s2 = mpfr_get_d(P.frame.sig2.v, MPFR_RNDD);
    if (fine && s2 > 0 && std::isfinite(s2)) W.sig2 = s2;
    else W.scale.clear();
  }
  return W;
}

static void debug_memory(const char* where);

// One rung of the precision ladder: the problem cast to a scalar type, plus a
// solver instance.  Type-erased so that the driver can mix double / dd / MPFR.
struct StageBase {
  std::string name;
  double gap_floor = 0, feas_floor = 0;
  virtual ~StageBase() {}
  // mode 0: centre on the central path of this objective, then follow it.  The centring starts
  //         from st.{y,s} if that is non-empty (a strictly feasible point: the centred point of a
  //         previous objective), from scratch otherwise.  The centred point is copied to *centred.
  //         If the centring fails (it_centre < 0) nothing else is done: the driver decides what next.
  // mode 1: continue from st.{y,s,x};   mode 2: generic infeasible start.
  // st.x stays empty if the stage could not produce an iterate.
  // ref: the point from which the stopping test counts the distance travelled (Ipm::yref).  The
  //      stage that starts the path writes it (the centred point, or the generic start), the
  //      stages that continue the path read it.
  virtual IpmResult solve(const std::vector<Mp>& b_scaled, StateHi& st, int mode, const IpmOptions& opt, double& mu1,
                          int& it_centre, StateHi* centred, std::vector<Mp>& ref) = 0;
  // For the certificate of the driver.  rows_floor: a floor under the Gram matrix of the rows as this entry holds
  // them (Ipm::rows_floor), with the rounding of their cast from the numbers of --prec bits.  metric_factor: form and factorise, in the arithmetic of this
  // entry, the matrix M = A^T (x (x) x) A of the multipliers x given at high precision (Ipm::metric_factor);
  // false if that fails; qr: through the QR route, whose factor is accurate to more digits and costs more (see
  // there).  metric_apply: dv = M^-1 e for a vector e given at high precision, to the accuracy of that
  // factor: one step of the refinement that the driver runs at --prec bits.  dv comes back in numbers of the
  // factorisation type (two machine words for double-double), so that a product of all rows with it is cheap.
  virtual RowsFloor rows_floor() = 0;
  // the same with a weight from 0 to 1 on every row (Ipm::gram_floor)
  virtual RowsFloor weighted_floor(const std::vector<double>& wrow) = 0;
  virtual bool metric_factor(const std::vector<Mp>& x, bool qr) = 0;
  virtual void metric_apply(const std::vector<Mp>& e, std::vector<Mp>& dv) = 0;
  // [larger-starts] what the solver of this entry keeps from one run to the next (IpmHistory, src/ipm.hpp)
  virtual IpmHistory history() const = 0;
  virtual void set_history(const IpmHistory& h) = 0;
};

template <class R, class RF = R> struct Stage : StageBase {
  long bits, hi;   // bits > 0: MPFR working precision
  const HiProblem& P;
  std::unique_ptr<Work<R>> W;
  std::unique_ptr<Ipm<R, RF>> ipm;
  Stage(const HiProblem& p, long work_bits, long hi_bits) : bits(work_bits), hi(hi_bits), P(p) {
    if (bits) Mp::prec = bits;
    W.reset(new Work<R>(build_work<R>(P)));
    ipm.reset(new Ipm<R, RF>(*W, IpmOptions()));
    Mp::prec = hi;
  }
  ~Stage() override {
    if (bits) Mp::prec = bits;
    ipm.reset();
    W.reset();
    Mp::prec = hi;
  }
  void store(StateHi& st, bool with_x) {   // call at hi precision
    st.y.resize(P.n); st.s.resize(P.ptot);
    for (int k = 0; k < P.n; ++k) st.y[k] = to_mp(ipm->y[k]);
    for (long a = 0; a < P.ptot; ++a) st.s[a] = to_mp(ipm->s[a]);
    if (with_x) {
      st.x.resize(P.ptot);
      for (long a = 0; a < P.ptot; ++a) st.x[a] = to_mp(ipm->x[a]);
    }
  }
  IpmResult solve(const std::vector<Mp>& bsc, StateHi& st, int mode, const IpmOptions& opt, double& mu1, int& it_centre,
                  StateHi* centred, std::vector<Mp>& ref) override {
    if (bits) Mp::prec = bits;
    ipm->opt = opt;
    for (int k = 0; k < P.n; ++k) from_mp(ipm->b[k], bsc[k]);
    bool ok = true;
    it_centre = 0;
    if (mode != 2) {
      const bool cold = (mode == 0 && st.y.empty());
      if (!cold) {
        for (int k = 0; k < P.n; ++k) from_mp(ipm->y[k], st.y[k]);
        for (long a = 0; a < P.ptot; ++a) from_mp(ipm->s[a], st.s[a]);
      }
      if (mode == 1) {
        for (long a = 0; a < P.ptot; ++a) from_mp(ipm->x[a], st.x[a]);
        ipm->restore_s();   // the s of a lower precision is c + A y only to that precision
        if ((int)ref.size() == P.n) {
          ipm->yref.resize(P.n);
          for (int k = 0; k < P.n; ++k) from_mp(ipm->yref[k], ref[k]);
        } else ipm->yref.clear();
      } else {
        mu1 = -1;
        debug_memory("an entry: before its centring");
        it_centre = ipm->centre(mu1, cold);
        debug_memory("an entry: after its centring");
        if (getenv("SCONE_DUMP")) {
          ipm->dump_blocks(getenv("SCONE_DUMP"));
          std::string op = std::string(getenv("SCONE_DUMP")) + ".orig";
          FILE* fo = fopen(op.c_str(), "w");
          for (long j = 0; j < P.nblk; ++j) fprintf(fo, "%ld %ld %d\n", j, P.orig[j], j < P.nblk_metric ? 1 : 0);
          fclose(fo);
          printf("%s dumped per-block slack/multiplier after centring (mu1 = %.3e, iterations %d); stopping\n", opt.tag, mu1, it_centre);
          exit(0);
        }
        if (it_centre >= 0 && centred) {
          Mp::prec = hi;
          store(*centred, false);
          if (bits) Mp::prec = bits;
        }
        if (it_centre == -2) printf("%s the objective grows without bound along a direction of the feasible set\n", opt.tag);
        ok = it_centre >= 0;
      }
    } else ok = ipm->initial_point();
    if (ok && mode != 1) {   // the path starts here
      Mp::prec = hi;
      ref.resize(P.n);
      for (int k = 0; k < P.n; ++k) ref[k] = to_mp(ipm->y[k]);
      if (bits) Mp::prec = bits;
    }
    // The anchor that the driver hands on: a strictly feasible point of the constraints, whichever path, entry or
    // objective found it (feasibility does not depend on the objective, nor on the way to the point).  The entry
    // keeps it only if its own arithmetic finds it strictly inside the cone (Ipm::run), and replaces it by a deeper
    // point of its own path if it meets one.
    if ((int)st.anchor.size() == P.n) {
      ipm->yanchor.resize(P.n);
      for (int k = 0; k < P.n; ++k) from_mp(ipm->yanchor[k], st.anchor[k]);
    } else ipm->yanchor.clear();
    IpmResult res;
    if (ok) res = ipm->run();
    else res.status = 2;
    if (!ok) ipm->take_qr_counts(res);   // (a centring or a start that failed: its factorisations through QR are reported with it)
    Mp::prec = hi;
    if (ok) {
      store(st, true);
      // (an entry whose arithmetic does not resolve the anchor has dropped it for itself: the driver's stays as it was,
      // for the entries after this one and for the move at --prec bits)
      if ((int)ipm->yanchor.size() == P.n) {
        st.anchor.resize(P.n);
        for (int k = 0; k < P.n; ++k) st.anchor[k] = to_mp(ipm->yanchor[k]);
      }
    }
    return res;
  }
  RowsFloor rows_floor() override {
    if (bits) Mp::prec = bits;
    RowsFloor f = ipm->rows_floor();
    // (the rows of this entry are those of --prec bits rounded to the type of its iterate, and once more to the type of
    // its factorisation if that is another one: each entry to half a unit in the last place)
    f.unit = std::ldexp(1.0, -(std::min((int)RealInfo<R>::bits(), (int)RealInfo<RF>::bits()) - 2));
    Mp::prec = hi;
    return f;
  }
  RowsFloor weighted_floor(const std::vector<double>& wrow) override {
    if (bits) Mp::prec = bits;
    RowsFloor f = ipm->gram_floor(&wrow);
    f.unit = std::ldexp(1.0, -(std::min((int)RealInfo<R>::bits(), (int)RealInfo<RF>::bits()) - 2));
    Mp::prec = hi;
    return f;
  }
  // (the multipliers are brought to unit size by a power of two, and so is the vector: the factorisation type
  // may carry the exponents of a double, and M is of the size of x squared)
  long metric_shift = 0;
  bool metric_factor(const std::vector<Mp>& x, bool qr) override {
    long top = LONG_MIN;
    for (const Mp& a : x)
      if (mpfr_regular_p(a.v) && (long)mpfr_get_exp(a.v) > top) top = (long)mpfr_get_exp(a.v);
    if (top == LONG_MIN) return false;
    metric_shift = top;
    std::vector<R> xr(P.ptot);
    {
      Mp t;   // (at the high precision: the shift is exact)
      if (bits) Mp::prec = bits;
      for (long a = 0; a < P.ptot; ++a) {
        mpfr_mul_2si(t.v, x[a].v, -top, MPFR_RNDN);
        from_mp(xr[a], t);
      }
    }
    const bool ok = ipm->metric_factor(xr, qr);
    Mp::prec = hi;
    return ok;
  }
  void metric_apply(const std::vector<Mp>& e, std::vector<Mp>& dv) override {
    long top = LONG_MIN;
    for (const Mp& a : e)
      if (mpfr_regular_p(a.v) && (long)mpfr_get_exp(a.v) > top) top = (long)mpfr_get_exp(a.v);
    // the bits of a number of the factorisation type, in whole machine words
    const long word = std::is_same_v<RF, Mp> ? 64 * ((bits + 63) / 64) : 128;
    Mp::prec = word;
    dv.assign(P.n, Mp());
    Mp::prec = hi;
    if (top == LONG_MIN) return;   // (e is zero, or not a number: no correction)
    Mp t;
    if (bits) Mp::prec = bits;
    std::vector<RF> w(P.n);
    for (int k = 0; k < P.n; ++k) {
      mpfr_mul_2si(t.v, e[k].v, -top, MPFR_RNDN);
      cvt(w[k], t);
    }
    ipm->metric_apply(w);
    Mp::prec = hi;
    for (int k = 0; k < P.n; ++k) {
      cvt(dv[k], w[k]);
      mpfr_mul_2si(dv[k].v, dv[k].v, top - 2 * metric_shift, MPFR_RNDN);
    }
  }
  // [larger-starts] (of this struct itself nothing is kept between two calls of solve(): metric_shift is written by
  // metric_factor() before metric_apply() reads it)
  IpmHistory history() const override { return ipm->history(); }
  void set_history(const IpmHistory& h) override { ipm->set_history(h); }
};

static std::unique_ptr<StageBase> make_stage(const std::string& w, const Rung& r, const HiProblem& P, long hi) {
  std::unique_ptr<StageBase> st;
  if (r.mp) {
    if (r.factor.empty()) st.reset(new Stage<Mp>(P, r.bits, hi));
    else if (r.factor == "dd") st.reset(new Stage<Mp, dd>(P, r.bits, hi));
    else st.reset(new Stage<Mp, double>(P, r.bits, hi));
    st->gap_floor = st->feas_floor = std::pow(2.0, -0.45 * (double)r.bits);
  } else if (r.bits == 53) { st.reset(new Stage<double>(P, 0, hi)); st->gap_floor = 1e-9; st->feas_floor = 1e-11; }
  else {
    if (r.factor.empty()) st.reset(new Stage<dd>(P, 0, hi));
    else st.reset(new Stage<dd, double>(P, 0, hi));
    st->gap_floor = 1e-25; st->feas_floor = 1e-24;
  }
  st->name = w;
  return st;
}

struct Objective {
  std::string label;
  std::vector<Mp> b;   // original free variables (n)
  Mp cst;
  // what each of these numbers can differ by from what its file says, once the normalisation and the equalities are
  // substituted (HiProblem::b_err): for the certificate
  std::vector<Mag> b_err;
  Mag cst_err;
};

// ---- the two small text files of the command line: objectives (--objectives) and a point (--eval-y) ----
// Their numbers follow the rules of the problem file: decimal numbers, separated by blanks and tabs only.  A
// line may end with a carriage return (CR LF files); any other control character is refused, with the line.
// (These files are not read with `>>` on a stream, for which a form feed or a carriage return in the
// middle of a line separates numbers as well.)  Lines are counted from 1.
static std::string checked_line(const std::string& path, long line, std::string text) {
  if (!text.empty() && text.back() == '\r') text.pop_back();
  for (const unsigned char ch : text)
    if ((ch < 0x20 && ch != '\t') || ch == 0x7f) {
      fprintf(stderr, "%s, line %ld: a control character (code %d) in this line; numbers are separated by blanks and tabs only\n", path.c_str(), line, (int)ch);
      exit(1);
    }
  return text;
}
static std::vector<std::string> blank_separated(const std::string& text) {
  std::vector<std::string> tokens;
  for (size_t a = 0; a < text.size();) {
    if (text[a] == ' ' || text[a] == '\t') { ++a; continue; }
    size_t b = a;
    while (b < text.size() && text[b] != ' ' && text[b] != '\t') ++b;
    tokens.push_back(text.substr(a, b - a));
    a = b;
  }
  return tokens;
}

// Objectives file: one objective per line, "[label:] v_1 ... v_nz", the numbers of an objective as the input
// file has them (native: the n coefficients, then the constant).  Empty lines, lines of blanks and lines whose
// first character other than a blank is # are skipped.
// The results of an objective go to the directory DIR/<label>/, so no two objectives may have one label: the
// second result would be written over the first, without a word.  Such a file is refused, with both lines
// (exit status 2); so is one with two labels that differ only in the case of their letters, which are one
// directory on a file system that ignores case (macOS by default).
// kept: the solved form of the equalities in fractions, where the reader of the problem left it.  With it a line is
// reduced to the free variables as the objective of the problem file is (cone::reduce_objective): a coefficient that
// the rounded numbers do not hold is computed from the decimal numbers of the line.
static std::vector<Objective> read_objectives(const std::string& path, const HiProblem& P, const std::vector<Mp>& nrm, bool native,
                                              const cone::KeptForm& kept) {
  std::vector<Objective> out;
  std::vector<long> where;       // the line of each objective
  std::vector<char> automatic;   // its label is the one given to a line without a label
  auto lower = [](std::string t) {
    for (char& ch : t)
      if (ch >= 'A' && ch <= 'Z') ch = (char)(ch - 'A' + 'a');
    return t;
  };
  std::ifstream f(path);
  if (!f) { perror(path.c_str()); exit(1); }
  std::string raw;
  for (long ln = 1; std::getline(f, raw); ++ln) {
    const std::string line = checked_line(path, ln, raw);
    const size_t a = line.find_first_not_of(" \t");
    if (a == std::string::npos || line[a] == '#') continue;
    Objective o;
    const size_t colon = line.find(':');
    if (colon != std::string::npos) {
      o.label = line.substr(a, colon - a);
      while (!o.label.empty() && (o.label.back() == ' ' || o.label.back() == '\t')) o.label.pop_back();
    }
    // (a line without a label, or with an empty one, is named after its place among the objectives)
    const bool unnamed = o.label.empty();
    if (unnamed) o.label = "obj" + std::to_string(out.size());
    if (o.label.find('/') != std::string::npos || o.label == "." || o.label == "..") {
      fprintf(stderr, "%s, line %ld: the label '%s' cannot name a directory for the results of this objective: no '/', and neither '.' nor '..'\n",
              path.c_str(), ln, o.label.c_str());
      exit(1);
    }
    for (size_t i = 0; i < out.size(); ++i) {
      const bool same = out[i].label == o.label;
      if (!same && lower(out[i].label) != lower(o.label)) continue;
      const char* how = unnamed ? " (the name of an objective without a label: obj and its place in the file, counting from 0)"
                                : automatic[i] ? " (the name that the objective of that line, which has no label, was given)" : "";
      if (same)
        fprintf(stderr, "%s, line %ld: the label '%s' is that of line %ld already%s. The results of an objective go to the directory of its label, "
                "where the second would be written over the first: every label must be different.\n", path.c_str(), ln, o.label.c_str(), where[i], how);
      else
        fprintf(stderr, "%s, line %ld: the label '%s' differs from '%s' of line %ld only in the case of its letters. On a file system that ignores "
                "case (macOS by default) the two are one directory, where the second result would be written over the first: labels must differ in "
                "more than case.\n", path.c_str(), ln, o.label.c_str(), out[i].label.c_str(), where[i]);
      exit(2);
    }
    std::vector<Mp> full;
    const std::vector<std::string> toks = blank_separated(colon == std::string::npos ? line : line.substr(colon + 1));
    for (const std::string& tok : toks) {
      full.emplace_back();
      if (!cone::set_number(full.back(), tok.data(), tok.data() + tok.size())) {   // the grammar of the problem file
        fprintf(stderr, "%s, line %ld: '%s' is not a number (objective '%s')\n", path.c_str(), ln, tok.c_str(), o.label.c_str());
        exit(1);
      }
    }
    if ((int)full.size() != P.nz) {
      fprintf(stderr, "%s, line %ld: objective '%s' has %zu numbers; it needs %d: %s\n", path.c_str(), ln, o.label.c_str(), full.size(), P.nz,
              native ? "one coefficient for each variable of the problem file, then the constant" : "one for each variable of the matrix file");
      exit(1);
    }
    // The normalisation is substituted as the reader of the matrix file substitutes it in the entries of a block, with
    // the same bounds (pmp::reduce_block): a number of the line is within one rounding of what the line says; with a
    // normalisation that is not a unit vector the constant is a quotient of two such numbers, and a coefficient is what
    // is left after a product was taken off, which the bound remembers.
    {
      const Mag u = cone::rounding_unit();
      o.cst = full[P.inorm] / nrm[P.inorm];
      const Mag cmag = mag_up(o.cst);
      o.cst_err = cmag * u * (P.unit_norm ? 1.0 : 3.1);
      for (int k = 0; k < P.nz; ++k) {
        if (k == P.inorm) continue;
        o.b.push_back(full[k] - nrm[k] * o.cst);
        Mag bound = mag_up(full[k]) * u;
        if (!P.unit_norm && mpfr_zero_p(nrm[k].v) == 0) bound = bound + mag_up(o.b.back()) * u + mag_up(nrm[k]) * cmag * u * 5.3;
        o.b_err.push_back(bound);
      }
    }
    if (P.n_full) {   // equalities were eliminated: to the free variables
      std::vector<cone::Rat> bx((size_t)P.n_full + 1);
      bool exact = kept.have;
      for (int k = 0; k < P.nz && exact; ++k) {
        const cone::Line t{toks[k].data(), toks[k].data() + toks[k].size()};
        exact = cone::rat_of(t, bx[k == P.inorm ? P.n_full : (k < P.inorm ? k : k - 1)]);
      }
      const std::string at = path + ", line " + std::to_string(ln);
      cone::reduce_objective(P, o.b, o.cst, o.b_err, o.cst_err, exact ? &kept.X : nullptr, exact ? &bx : nullptr, &at);
    }
    out.push_back(std::move(o));
    where.push_back(ln);
    automatic.push_back(unnamed);
  }
  return out;
}

// what pmp::verify found, for the final report and for --eval-y
static void print_matrix_check(const pmp::FileVerdict& fm, long prec) {
  // (the sign of a block is decided by its pivots, each block on its own scale: see pmp::block_sign)
  printf("  feasibility of y, re-evaluated from the input file at %ld bits: %ld of %ld blocks violated\n"
         "    (smallest pivot of a block, relative to its largest diagonal entry: %s, in block %ld, counting from 0)\n",
         prec, fm.n_violated, fm.n_blocks, fm.worst_text.c_str(), fm.worst_block);
  if (fm.n_violated) printf("    the first violated block is block %ld\n", fm.first_violated);
  if (fm.n_undecided)
    printf("    %ld undecided (the first is block %ld): the slack is smaller than what %ld bits resolve, so the block\n"
           "    is neither known to hold nor known to fail.  Raise --prec.  (No precision decides a slack that is exactly zero.)\n",
           fm.n_undecided, fm.first_undecided, prec);
  if (!fm.as_equalities.empty()) {
    // 1 x 1 blocks that state an equality, two by two, or repeat one (see pmp::verify)
    const bool one = fm.as_equalities.size() == 1;
    printf("    %zu of these %s that the reader read as an equality (two opposite blocks state one), and %s as an equality does:\n"
           "    zero to 2^-%ld of the size of %s terms.  Block%s, counting from 0: ", fm.as_equalities.size(), one ? "is a 1 x 1 block" : "are 1 x 1 blocks",
           one ? "holds" : "hold", prec / 2, one ? "its" : "their", one ? "" : "s");
    for (size_t i = 0; i < fm.as_equalities.size() && i < 12; ++i) printf("%s%ld", i ? ", " : "", fm.as_equalities[i]);
    printf("%s\n", fm.as_equalities.size() > 12 ? ", ..." : "");
  }
}

// While the input file is read a second time (after the exact products of the change of variables were
// discarded: see "precondition" in main), nothing may be printed that the first reading has printed: the
// readers report what they find as they go.  The same file gives the same messages, so for the time of
// the reading standard output and standard error point to a scratch file, which is then dropped.  If the
// reader ends the program in there (the file was changed in the meantime, or is gone), what it said is
// shown after all.
struct Hush {
  static inline Hush* at_work = nullptr;
  // [keep-beyond] 1: the reading that is hushed is the second one, in front of a second computation of the exact products; 2: it is
  // the third one, for Gram-Schmidt after that computation was discarded too; 0: the second and last one, as it always was
  static inline int wider = 0;
  int out, err;   // the two streams as they were
  FILE* said;     // what is printed meanwhile
  Hush() {
    fflush(stdout);
    fflush(stderr);
    out = dup(STDOUT_FILENO);
    err = dup(STDERR_FILENO);
    said = tmpfile();
    const int to = said ? fileno(said) : open("/dev/null", O_WRONLY);
    dup2(to, STDOUT_FILENO);
    dup2(to, STDERR_FILENO);
    if (!said) close(to);
    static bool registered = false;
    if (!registered) atexit([] { if (at_work) at_work->end(true); });
    registered = true;
    at_work = this;
  }
  ~Hush() { end(false); }
  void end(bool show) {
    at_work = nullptr;
    fflush(stdout);
    fflush(stderr);
    dup2(out, STDOUT_FILENO);
    dup2(err, STDERR_FILENO);
    close(out);
    close(err);
    if (show) {
      // [keep-beyond] (the readings of a run that computes the exact products a second time: see "precondition" in attempt())
      if (wider == 1) fprintf(stderr, "the input file could not be read a second time, as a second computation of the exact products of the change of variables needs:\n");
      else if (wider == 2) fprintf(stderr, "the input file could not be read a third time, as the change of variables by Gram-Schmidt needs after two computations of the exact products:\n");
      else
      fprintf(stderr, "the input file could not be read a second time, as the change of variables by Gram-Schmidt needs:\n");
      char line[512];
      if (said) rewind(said);
      while (said && fgets(line, sizeof line, said)) fputs(line, stderr);
    }
    if (said) fclose(said);
  }
};

// what cone::verify found, for the final report and for --eval-y
static void print_file_check(const cone::Verdict& fv, long prec) {
  printf("  feasibility of y, re-evaluated from the input file at %ld bits: %ld of %ld constraints violated\n"
         "    (%ld discs, %ld linear", prec, fv.n_violated, fv.n_disc + fv.n_lin + fv.n_soc + fv.n_mat, fv.n_disc, fv.n_lin);
  if (fv.n_soc) printf(", %ld cones", fv.n_soc);
  if (fv.n_mat) printf(", %ld matrix blocks", fv.n_mat);
  if (fv.worst_line >= 0) printf("; %ld saturated; smallest relative slack %s at line %ld)\n", fv.n_saturated, fv.worst_text.c_str(), fv.worst_line + 1);
  else printf(")\n");
  if (fv.n_violated) printf("    the first violated constraint is at line %ld\n", fv.violated.front() + 1);
  if (fv.n_undecided)
    printf("    %ld undecided (the first at line %ld): the slack is smaller than what %ld bits resolve, so the constraint\n"
           "    is neither known to hold nor known to fail.  Raise --prec.  (No precision decides a slack that is exactly zero.)\n",
           fv.n_undecided, fv.undecided.front() + 1, prec);
  if (!fv.on_boundary.empty()) {
    // records that are equalities in disguise (see cone::verify); the list is in the form tools/check_cone.py takes
    const bool one = fv.on_boundary.size() == 1;
    printf("    %zu of these %s on the boundary of %s for every y, as the reader found, and %s as an equality does:\n"
           "    zero there to 2^-%ld of the terms, and satisfied on the rest.  Line%s (for check_cone.py: --boundary) ",
           fv.on_boundary.size(), one ? "lies" : "lie", one ? "its cone" : "their cones", one ? "holds" : "hold", prec / 2, one ? "" : "s");
    printf("%s\n", cone::lines_text(fv.on_boundary).c_str());   // (the whole list, never cut short: the checker needs every line of it)
  }
  if (fv.n_eq)
    printf("    %ld equalities: %ld not satisfied; largest residual relative to its terms %s\n", fv.n_eq, fv.n_eq_violated, fv.worst_eq_text.c_str());
}

// (SCONE_DEBUG) the largest resident size of the process so far, in megabytes, for the lines that say where the memory goes
static double peak_mb() {
  struct rusage u;
  if (getrusage(RUSAGE_SELF, &u) != 0) return 0;
#ifdef __APPLE__
  return (double)u.ru_maxrss / (1024.0 * 1024.0);
#else
  return (double)u.ru_maxrss / 1024.0;
#endif
}
static void debug_memory(const char* where) {
  if (getenv("SCONE_DEBUG")) fprintf(stderr, "  [debug] peak memory %.0f MB (%s)\n", peak_mb(), where);
}

// A number that an evaluation at --prec bits gives to within `err`: the digits that the bound leaves, `most` of them at
// most, and the bound itself where it takes digits away (a sum whose terms cancel is known to the rounding of its
// terms, not to the digits of its own size).
static std::string known_text(const Mp& value, const Mp& err, int most, long prec) {
  if (!mpfr_number_p(value.v) || !mpfr_regular_p(err.v) || mpfr_sgn(err.v) <= 0) return mp_str(value, most);
  long digits = 1;
  if (mpfr_regular_p(value.v)) digits = (long)std::floor(((double)mpfr_get_exp(value.v) - (double)mpfr_get_exp(err.v)) * 0.30103);
  if (digits >= most) return mp_str(value, most);
  return mp_str(value, (int)std::max(digits, 1L)) + "   (known to within " + mp_str(err, 2) + " only: its terms cancel, and --prec " + std::to_string(prec) +
         " bits leave no more of it)";
}

// --out DIR, before any work: DIR is made if it is not there, and tested for writing as the results will be
// written.  An out.txt that is there from another run is opened for writing (it is emptied right after this
// test, by sdpb_out::forget_earlier_out); a file is created in DIR and removed again.  A folder that cannot be
// written ends the run at its start, with exit status 5: found only when the results are written, a mistyped
// folder costs the whole solve.  0, or that exit status with its line printed: the caller ends the run when it
// has prepared the other output place as well.
static int output_folder(const std::string& dir) {
  const std::string path = dir + "/out.txt";
  int why = 0;
  bool there = false;
  if (mkdir(dir.c_str(), 0755) != 0 && errno != EEXIST) why = errno;
  if (!why) {
    const int fd = open(path.c_str(), O_WRONLY);
    if (fd >= 0) { close(fd); there = true; }
    else if (errno != ENOENT) why = errno;
  }
  if (!why) {
    const std::string probe = dir + "/.scone_write_test_" + std::to_string((long)getpid());
    const int fd = open(probe.c_str(), O_WRONLY | O_CREAT, 0644);
    if (fd >= 0) { close(fd); unlink(probe.c_str()); }
    else if (there) { fprintf(stderr, "cannot write a new file in %s: %s\n", dir.c_str(), strerror(errno)); return 5; }
    else why = errno;
  }
  if (why) { fprintf(stderr, "cannot write %s: %s\n", path.c_str(), strerror(why)); return 5; }
  return 0;
}

// ---- one attempt (the developer setting SCONE_ONE_ATTEMPT) ----------------------------------------------------------
// Two things were added to the program for a run that fails: the second attempt on a matrix file (next) and the
// larger starts (in attempt(), "THE LARGER STARTS").  With SCONE_ONE_ATTEMPT in the environment, with any value that
// is not empty, neither exists: the program then executes the statements that it had before the two, on every
// input and however the run ends, and one printf more, the line at the head of the report that says so.
// The setting is read in one place, the first statement of main().  What that statement leaves here (the value;
// nullptr without the setting, or with an empty value) is read in three:
//   second::start       returns at once: nothing is remembered, no handler is registered, and the variable of the
//                       second attempt is not read (so the reader takes blocks for bounding as it always did);
//                       second::command_line, which looks at the input files for a run that has a handler, then
//                       returns at once as well (it reads what start has left, not the setting);
//   the head of the report, in attempt(): the line;
//   the driver of one objective, in attempt(): no path is watched (`watching` is false), so nothing is kept,
//                       nothing recorded, and no larger start made.
// Without the setting the pointer is null: the first returns nothing early, the second prints nothing, and the third
// is the condition that it is without these words.
// [keep-beyond] A third thing was added after those two: the exact products of the change of variables kept beyond
// their first limit, with a second attempt of its own behind it ("exact products kept beyond their first limit",
// after the second attempt on a matrix file).  With SCONE_ONE_ATTEMPT it does not exist either, and it needs no fourth
// place: second::start, which returns at once, does not set the flag second::armed, without which no run is eligible
// for it, and in a run that is not eligible no statement of it is executed (the one that finds the run not eligible
// apart).  The line at the head of the report names all three.
static const char* one_attempt = nullptr;

// ---- the second attempt on a matrix file ---------------------------------------------------------------------------
// The reader of a matrix file takes a block for bounding (a block that keeps the unknowns within a bounded set, as a
// unitarity disc does) by a test on the numbers of the block (pmp::reduce_block), and the change of variables then
// takes its inner product from the rows of the bounding blocks.  A block can pass that test and bound nothing: a
// 2 x 2 block of a conformal problem whose normalisation is a quadratic form of that block passed it by the rounding
// of its file in the 80th digit, and its two rows saw 2 of the 274 directions (independent combinations) of the
// unknowns.  A run on such a reading stops in the change of variables with the advice to raise --prec, or does not
// arrive.  The test is not changed for it.  To decide while the file is read which blocks to rely on was tried in two
// forms, and each lost a certificate on hand-made files that the program had always solved.  What is done instead
// cannot take a result away:
//
//   The first attempt is the program as it was: the function attempt() below, which was main().  It ends as it
//   always did.  Only when it ends without a certificate, on a matrix file whose bounding blocks leave directions of
//   the unknowns unseen, is the file solved a second time, with no block taken for bounding: the inner product is
//   then over all rows, as it is for a matrix file without bounding blocks.
//
// So a run that ends with a certificate is the run that it always was; and whatever the second attempt gives, it is
// the certificate and the check against the file, both unchanged, that decide exit status 0.
//
// The second attempt is a new process image: the program starts its own executable again (execve) on the same command
// line, with one environment variable more.  attempt() is one function of 3300 lines whose state is the whole run,
// and none of that state may reach the second attempt; a process image that starts from nothing has none.  The
// process stays the same one (its number, its streams, its limits and a pending alarm are kept): its standard output
// then holds the first report, a NOTE, and the second report, and its exit status is that of the second attempt.
//
// WHAT THE FIRST ATTEMPT REMEMBERS (the structure First; nothing else is added to its way):
//   (a) what its reader took for bounding and what those rows see (Seen), read off the problem when the change of
//       variables has run; and, while the change of variables runs, where the problem is, because that step can end
//       the program by itself (the message "lost rank; raise --prec" is one of its ends);
//   (b) how the run ended: the exit status with which attempt() returned; how many objectives there were and how many
//       of them ended with an upper bound established; whether --eval-y has given its verdict;
//   (c) of the command line, when it has been read and before the run reads anything (the structure Named): the files
//       that it names as input (the matrix file, the file of --objectives, the file of --eval-y), each with what
//       tells it from another file at the same path, and whether the rule of the gap is --gap-rule distance.  (The
//       record is kept for a native file as well: the other second attempt, below, asks the same of its input.)
//
// WHEN THE SECOND ATTEMPT IS MADE (at_exit, which runs when the program ends, however it ends).  When all of this holds:
//   1. the input is a matrix file, its reader took at least one block for bounding, the rows of the bounding blocks
//      are a part of the rows, and they leave a direction unseen: they are fewer than the unknowns (rows see no more
//      directions than there are rows), or Gram-Schmidt, run over them, has counted a direction as unseen;
//   2. the run ends with exit status 1, in one of two ways: attempt() returns 1 after the change of variables, or the
//      program ends inside the change of variables (every exit() in there has the status 1: see at_exit);
//   3. no objective has ended with an upper bound established (a certificate within the gap asked or short of it:
//      such a bound stands, and a second attempt, which is the whole command line again, would solve that objective
//      again and could lose it), and --eval-y has not given its verdict (a verdict on a given y is made on the file
//      itself, whatever the reader took for bounding);
//   4. the rule of the gap is that of the certificate, not --gap-rule distance.  Under that rule a run can end with
//      exit status 0 on an estimate, which is no certificate, and a second attempt must never be the reason for an
//      exit status 0 that is not a certificate: under it nothing of what is described here is done;
//   5. this run is not itself a second attempt, the variable is not set by hand, and the developer setting
//      SCONE_ONE_ATTEMPT is not in the environment (see "one attempt" above);
//   6. every file that the command line names as input can be read a second time as the first attempt read it: it is
//      a regular file; it is still the file that was there when the command line had been read (the same device,
//      inode, size and time of change: the test that is made of the executable); and a reader that opens it now
//      begins at its beginning.  So objectives, or the y of --eval-y, that come through a named pipe or on the
//      standard input, and a file that was replaced or written again while the run was at work, leave the run as it
//      always was: a second attempt would wait at the pipe for a writer that does not come, find nothing left to
//      read, or solve another problem than the one whose report stands above;
//   7. the executable is found and is still the file that was started.
// Where 1 to 6 hold and the executable cannot be started, one line on the standard error says so, and the run ends as
// it always did.  Where one of 1 to 6 does not hold, nothing is said and nothing is done (but for the NOTE of several
// objectives, next paragraph): the run is the run that it always was.
//
// SEVERAL OBJECTIVES (--objectives).  By 3 the second attempt is made only when no objective ended with an upper
// bound.  Where some did and others did not (and 1, 2, 4, 5 and 6 hold), the run ends as it always did, and one NOTE
// after the report says what the reader took for bounding and that the other objectives can be given in a run of
// their own.
//
// THE OUTPUT PLACES.  The second attempt prepares the directory of --out and the folder of --outDir as every run
// does when it starts: they may exist, and every out.txt that the first attempt wrote into them is emptied before
// anything is read (output_folder, sdpb_out::forget_earlier_out, sdpb_out::Folder::start).  What the second attempt
// then writes has the names of what the first one wrote.  So after it an out.txt with text is that of the second
// attempt, and a second attempt that ends before it writes leaves every out.txt empty, which is what an out.txt
// says of a run that did not get that far.
//
// THE VARIABLE.  SCONE_NO_BOUNDING.  The program sets it to the number of its own process followed by what the first
// attempt remembered; a process that finds that value with its own number in it is the second attempt (execve keeps
// the number): it prints the NOTE, and says at the head of its report that it is the second attempt.  With any other
// value the variable is a developer setting (docs/DEVELOPING.md): one attempt in which no block is taken for
// bounding, which says so at the head of its report.  Under the variable no handler is registered: a second attempt
// never starts a third.
//
// THE PROCESSORS (Linux).  The new image begins with the processors on which the thread that starts it may run.
// Where threads are bound to processors (OMP_PROC_BIND, OMP_PLACES, GOMP_CPU_AFFINITY) that thread may be held to one
// of them, and the second attempt would then run all its threads there.  So the processors on which the thread of
// main() may run are read at the first statement of the program that does anything (start, below), and that set is
// put back immediately before the new image is started, joined with the processors of the places of the OpenMP
// runtime.  The joining is for a runtime that binds the thread of main() before main() begins, as GNU's does when
// it is loaded: the set read at the start is then that one place already, and the places are what is left to say
// where the first attempt ran.  Both sets are within what the process was allowed when it started, so the second
// attempt is never given a processor that the first could not use.  If the set cannot be read or put back, one line
// says so and the second attempt is started all the same.  On macOS the system has no such binding, and nothing of
// this exists.
//
// [keep-beyond]
// ---- exact products kept beyond their first limit, and the second attempt behind them ------------------------------
// The change of variables has a fast route, the exact products modulo primes, and --ortho auto discards their result
// where the scales of the file lie more than 2^40 apart (the first limit: pmp::far_apart), reads the file again and
// runs Gram-Schmidt.  The first limit is what the fast routine can show of its own result.  A product of its rows with
// themselves in double-double shows more, and the exact products can then be kept up to a larger limit, measured for
// the file at hand (src/pmp.hpp, "the larger limit"): with 72 bits after the binary point of their triangular matrix
// or, where that does not suffice, with 120 bits, in a second computation after a second reading of the file.
// Keeping them can cost a certificate that Gram-Schmidt gives (seen at gaps below about 1e-36, at larger gaps where the
// objective is that much larger than its optimum, and at the last bits of a ladder).  So it is done only in a safe way:
//
//   A run is ELIGIBLE if it is run with --ortho auto, under the rule of the certificate, without --eval-y, for a gap
//   of 1e-30 or larger, and is a first attempt behind which a second one can be started (second::can_start).  Only an
//   eligible run keeps exact products beyond the first limit.  If it has kept them and ends with exit status 1, or
//   ends inside its second computation of them, the program starts itself again on the same command line, with the
//   handler and the exec of the second attempt on a matrix file, and with the variable SCONE_ORTHO_LIMIT40 in the
//   environment.  Under that variable no run is eligible: the second attempt keeps the exact products within the first
//   limit alone, as the program always did, and no further attempt is made.
//
// So whatever is kept, it is the certificate and the check against the file, both unchanged, that decide exit status
// 0; and a run that kept the exact products beyond the first limit and does not end with exit status 0 is followed by
// the run that the program makes without any of this.  An upper bound that the first attempt has established does not
// stop the second: it is the whole command line again, and what it reports and writes replaces what the first
// reported and wrote (THE OUTPUT PLACES, above).  Exit statuses of the first attempt that start nothing: 3 (a file that
// exact arithmetic shows to be infeasible) and 5 (an output place that cannot be written), which no route of the
// change of variables turns into a certificate; and an exit() after the change of variables (the input cannot be read
// for the final check; the stop of SCONE_DUMP).  Not covered: a process that is ended by abort() or by a signal, for
// which the handler does not run.  (Of these one is answered, with glibc: the abort() of the routine of the exact
// products where it is refused memory in its second computation.  The handler is then called first: second::refused.)
//
// WHAT THE FIRST ATTEMPT REMEMBERS (First, (d)): with how many bits the exact products that it kept beyond the first
// limit were computed, how far apart the scales of the file lie on their rows and the limit of that computation, for
// the NOTE; and whether the second call of pmp::precondition is under way, and was refused memory.  (The input file
// and the file of --objectives are in Named, (c) above, for either second attempt.)
// THE VARIABLE.  SCONE_ORTHO_LIMIT40.  The program sets it to the number of its process followed by that record; a
// process that finds its own number there is the second attempt: it prints the NOTE between the two reports, and says
// at the head of its report what it is.  With any other value the variable is a developer setting
// (docs/DEVELOPING.md): one attempt in which no limit beyond the first is measured, which says so at the head of its
// report.  Under the variable no handler is registered, and so no run is eligible: a second attempt never starts a
// third.  The two conditions for a second attempt do not hold together in a first attempt: the one above needs
// bounding blocks whose rows are a part of the rows, and the exact products are then not computed at all.
// [keep-beyond]
extern char** environ;

namespace second {

const char* const VARIABLE = "SCONE_NO_BOUNDING";
const char* const LIMIT40 = "SCONE_ORTHO_LIMIT40";   // [keep-beyond] the variable of the second attempt after exact products kept beyond their first limit

static bool no_bounding = false;   // the variable is set: the reader takes no block for bounding, and no second attempt is made
static bool is_second = false;     // it was set by the first attempt of this very process: this is the second attempt
// [keep-beyond]
static bool armed = false;         // the handler at_exit is registered: this is a first attempt that can start a second one
static bool limit40 = false;       // the variable LIMIT40 is set: no limit beyond the first is measured, and no second attempt is made
static bool limit40_second = false;   // it was set by the first attempt of this very process: this is the second attempt
// [keep-beyond]

// (a) What the reader of a matrix file took for bounding, and what the rows of those blocks see.
struct Seen {
  long blocks = 0, rows = 0;   // the bounding blocks and their rows (HiProblem::nblk_metric, m_metric)
  long all_rows = 0;           // the constraint rows of the problem
  long unknowns = 0;           // the unknowns of the solver: as many directions (independent combinations of the unknowns)
  long counted = 0;            // directions that Gram-Schmidt, run over those rows, counted as unseen (HiProblem::n_null_dirs)
  long prec = 0;               // --prec, at which it counted
  void take(const HiProblem& P) {
    blocks = P.nblk_metric; rows = P.m_metric; all_rows = P.m; unknowns = P.n; counted = P.n_null_dirs; prec = (long)Mp::prec;
  }
  // At least one block was taken for bounding, the rows of the bounding blocks are a part of the rows (the inner
  // product is then over that part), and they leave a direction unseen.  Two findings say so.  They are fewer than
  // the unknowns: rows see no more directions than there are rows.  Or Gram-Schmidt has counted a direction as
  // unseen by them (pmp::gram_schmidt: what those rows keep of its column, once the columns before it are taken out,
  // is no more than 2^-(3 prec / 4) of the column, or the column is zero over them).  The second is a count at a
  // threshold, and no bound on what the rows see in exact arithmetic.
  bool unseen() const { return blocks > 0 && rows > 0 && rows < all_rows && (rows < unknowns || counted > 0); }
  // What was found, in words that say no more than that: a number of unseen directions that is proved by counting the
  // rows ("at least"), or else what Gram-Schmidt counted, as a count, with its threshold.
  std::string text() const {
    std::string t = blocks == 1 ? "the reader took 1 block of this file for a bounding block (one that bounds the unknowns, as a unitarity disc does); it has "
                                : text_of("the reader took %ld blocks of this file for bounding blocks (blocks that bound the unknowns, as a unitarity disc does); "
                                          "they have ", blocks);
    const char* const s = rows == 1 ? "" : "s";
    if (rows < unknowns)
      t += text_of("%ld row%s, which leave%s at least %ld of the %ld directions (independent combinations of the unknowns) unseen: %ld row%s see%s %ld "
                   "direction%s at most", rows, s, rows == 1 ? "s" : "", unknowns - rows, unknowns, rows, s, rows == 1 ? "s" : "", rows, s);
    else
      t += text_of("%ld row%s, and Gram-Schmidt at %ld bits, run over these rows, counted %ld of the %ld directions (independent combinations of the unknowns) "
                   "as unseen by them (of such a direction these rows keep no more than 2^-%ld of its size once the directions before it are taken out)",
                   rows, s, prec, counted, unknowns, (3 * prec) / 4);
    return t;
  }
};

// What the first attempt remembers: (a) and (b) of the comment above.  ((c) is the structure Named, below; (d), of
// the exact products kept beyond their first limit, is described in the comment of that name.)
struct First {
  // (a)
  const HiProblem* in_change = nullptr;   // the problem, while the first change of variables runs on a matrix file
  Seen seen;                              // what the reader took for bounding, once that change of variables has run
  // (b)
  int status = -1;        // the exit status with which attempt() returned; -1: it has not returned
  long objectives = 0;    // the objectives of the run, once every one of them has been through its solve
  long bounded = 0;       // objectives that ended with an upper bound established (sdpb_out::Outcome::upper)
  bool verdict = false;   // --eval-y has given its verdict
  void enter(const HiProblem* P) { in_change = P; }
  void leave() {
    if (in_change) seen.take(*in_change);
    in_change = nullptr;
  }
  // [keep-beyond] (d) Exact products kept beyond their first limit (set in an eligible run only).
  int kept = 0;             // 72 or 120: the bits of the triangular matrix of the exact products that this attempt kept beyond
                            // the first limit; 0: it kept none there
  long spread = 0;          // the scales of the file lie 2^spread apart on the rows of that computation, ...
  long limit = 0;           // ... and 2^limit is its limit.  (While in_wider: those of the first computation, with 72 bits.)
  bool in_wider = false;    // the second call of pmp::precondition, on exact products with 120 bits, is under way
  bool refused = false;     // in that call the routine of the exact products was refused memory (second::refused)
  // [keep-beyond]
};
// (Never destroyed, and so are `executable` and `named` below: at_exit reads the three, and nothing that ends the
// program, in whichever thread, can then have destroyed what it reads.  To destroy them would be to free the memory
// of four strings, and nothing else.)
static First& first = *new First;

// A file by what tells it from another one at the same path.
struct FileId {
  bool known = false;
  dev_t dev = 0;
  ino_t ino = 0;
  off_t size = 0;
  time_t changed = 0;
  static FileId of(const std::string& path) {
    FileId f;
    struct stat st;
    if (!path.empty() && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode)) {
      f.known = true; f.dev = st.st_dev; f.ino = st.st_ino; f.size = st.st_size; f.changed = st.st_mtime;
    }
    return f;
  }
  bool same(const FileId& o) const { return known && o.known && dev == o.dev && ino == o.ino && size == o.size && changed == o.changed; }
};

static char** args = nullptr;    // the command line, as main() received it
static std::string& executable = *new std::string;   // the executable of this process as a real path; empty: not found (never destroyed: see `first`)
static FileId executable_id;     // that file when the program started
static sigset_t signals;         // the signals that were blocked when the program started
static bool signals_known = false;

// What the first attempt remembers of its command line: (c) of the comment above.
struct Named {
  // A file that the command line names as input, as it is when the command line has been read and before the run
  // reads anything.
  struct Input {
    std::string path;   // empty: the command line names no such file
    FileId id;          // the file at that path then (not known: no regular file was there)
    void take(const std::string& name) { path = name; id = FileId::of(name); }
    // Can a second attempt read this file as the first attempt read it?  Three things must hold.  It is a regular
    // file: a second attempt that opens a named pipe waits for a writer, and the writer of the first attempt has
    // gone.  It is the file that was there then: one that was replaced or written again since is not the problem of
    // the report above.  And a reader that opens it now begins at its beginning: a path that leads to a descriptor
    // of this process (/dev/stdin, /dev/fd/3) is a regular file by stat() when the descriptor is one, and where
    // such a path opens the descriptor itself, as it does on macOS, the next reader goes on where the reader before
    // it stopped, and finds nothing.  (The file is opened only when stat() has called it a regular file, so nothing
    // waits here; O_NONBLOCK is for a path that becomes a named pipe between the two calls.)
    // [keep-beyond] (With the_same_file = false the second of the three is not asked: a regular file now, whichever
    // file it is, that a reader opens at its beginning.  Named::not_read_again, below, says where that is the question.)
    bool as_it_was(bool the_same_file = true) const {
      if (path.empty()) return true;
      if (!(the_same_file ? id.same(FileId::of(path)) : FileId::of(path).known)) return false;   // (no regular file then, or none now, or another one)
      const int fd = open(path.c_str(), O_RDONLY | O_NONBLOCK | O_CLOEXEC);
      if (fd < 0) return false;
      const bool at_its_beginning = lseek(fd, 0, SEEK_CUR) == 0;
      close(fd);
      return at_its_beginning;
    }
  };
  Input input, objectives, eval_y;   // the input file (--cone or --pmp), the file of --objectives, the file of --eval-y
  bool estimate_rule = false;         // --gap-rule distance: the rule of the gap that can end a run on an estimate
  bool inputs_as_they_were() const { return input.as_it_was() && objectives.as_it_was() && eval_y.as_it_was(); }
  // [keep-beyond] What is asked at the END of a first attempt that kept exact products beyond their first limit and
  // needs its second attempt (at_exit): can that attempt read every file at all?  Each must be a regular file that a
  // reader opens at its beginning.  Whether it is still the file that was there when the command line had been read
  // is asked where the run is found eligible (can_start, the full test: a run on a file that is not is the run that
  // the program always made), and not again here: the run that would be left without the second attempt is the
  // attempt on the kept products, not the run that the program always made, and a file that was touched, written
  // again or replaced meanwhile is read by the second attempt as the program has always read its input a second time
  // in one run (for Gram-Schmidt, for the final check), without asking whether it is the same file.
  // The first of the files that cannot be read so; nullptr: every one can.
  const Input* not_read_again() const {
    for (const Input* file : {&input, &objectives, &eval_y})
      if (!file->as_it_was(false)) return file;
    return nullptr;
  }
};
// (Never destroyed: see `first`.)
static Named& named = *new Named;

// What attempt() hands over when it has read the command line and has read nothing else yet.  Only a run that has
// registered at_exit keeps it (not one under the developer setting SCONE_ONE_ATTEMPT, nor one under either variable:
// there start() has returned before `args` is set, or has set `no_bounding` or `limit40`): elsewhere nobody would read
// it, and nothing is done.  The three calls of stat() change nothing of the files; errno is left as it was found.
static void command_line(const std::string& input, const std::string& objectives, const std::string& eval_y, bool estimate_rule) {
  if (!args || no_bounding || limit40) return;
  const int errno_before = errno;
  named.input.take(input);
  named.objectives.take(objectives);
  named.eval_y.take(eval_y);
  named.estimate_rule = estimate_rule;
  errno = errno_before;
}

#if defined(__linux__)
// THE PROCESSORS (see the comment above).
static cpu_set_t* cpus = nullptr;   // the processors on which the thread of main() may run when start() is called; nullptr: not known
static size_t cpus_count = 0;       // how many processors that set has room for ...
static size_t cpus_bytes = 0;       // ... and its size in bytes

// Reads that set.  (The kernel refuses, with EINVAL, a set that has room for fewer processors than it knows: the
// room is doubled until the set is taken.)
static void keep_processors() {
  for (size_t count = 1024; count <= ((size_t)1 << 20); count *= 2) {
    cpu_set_t* set = CPU_ALLOC(count);
    if (!set) return;
    const size_t bytes = CPU_ALLOC_SIZE(count);
    if (sched_getaffinity(0, bytes, set) == 0) { cpus = set; cpus_count = count; cpus_bytes = bytes; return; }
    const int why = errno;
    CPU_FREE(set);
    if (why != EINVAL) return;
  }
}

// The processors of this run: those of `cpus`, joined with those of the places of the OpenMP runtime (none without
// a binding of threads).  nullptr if `cpus` is not known or there is no memory for the set.  *places: how many places
// the runtime has.
static cpu_set_t* processors_of_the_run(int* places) {
  *places = 0;
  if (!cpus) return nullptr;
  cpu_set_t* set = CPU_ALLOC(cpus_count);
  if (!set) return nullptr;
  memcpy(set, cpus, cpus_bytes);
  *places = omp_get_num_places();
  std::vector<int> ids;
  for (int p = 0; p < *places; ++p) {
    const int n = omp_get_place_num_procs(p);
    if (n <= 0) continue;
    ids.assign((size_t)n, -1);
    omp_get_place_proc_ids(p, ids.data());
    for (const int id : ids)
      if (id >= 0 && (size_t)id < cpus_count) CPU_SET_S((size_t)id, cpus_bytes, set);
  }
  return set;
}

// (SCONE_DEBUG) One line on the standard error when the program starts, for a test of the second attempt under a
// binding of threads: on how many processors this process may run once the places of the OpenMP runtime are counted
// in (the number that the line gives first: it must be the same in the two attempts), and on how many the thread of
// main() may run by itself.
static void say_processors() {
  int places = 0;
  cpu_set_t* set = processors_of_the_run(&places);
  if (!set) { fprintf(stderr, "  [debug] processors: the set on which this process may run could not be read\n"); return; }
  fprintf(stderr, "  [debug] processors: this process may run on %d (the thread of main() on %d when the program starts; the OpenMP runtime has %d places)\n",
          CPU_COUNT_S(cpus_bytes, set), CPU_COUNT_S(cpus_bytes, cpus), places);
  CPU_FREE(set);
}
#endif

// The executable of this process as a real path; empty if it cannot be found.  Linux: the link /proc/self/exe.
// macOS: _NSGetExecutablePath, the path by which the program was started, which may be relative to the directory in
// which it was started (the program never changes its directory) and may lead through links.  Not argv[0], which is
// what the caller chose to write there.
static std::string own_executable() {
#if defined(__APPLE__)
  std::vector<char> raw(PATH_MAX);
  uint32_t size = (uint32_t)raw.size();
  if (_NSGetExecutablePath(raw.data(), &size) != 0) {   // (the path is longer: `size` is now what it takes)
    raw.assign((size_t)size + 1, '\0');
    if (_NSGetExecutablePath(raw.data(), &size) != 0) return "";
  }
  char real[PATH_MAX];
  return realpath(raw.data(), real) ? std::string(real) : std::string();
#elif defined(__linux__)
  char real[PATH_MAX];
  return realpath("/proc/self/exe", real) ? std::string(real) : std::string();
#else
  return "";
#endif
}

// The line at the head of a report in which no block of a matrix file is taken for bounding.
static std::string head() {
  if (is_second)
    return "this is the second attempt on this file. The first attempt, whose report stands above, did not end with a certificate after its reader had taken "
           "blocks for bounding (the NOTE before this report says which, and what they see). In this attempt no block is taken for bounding, and the inner "
           "product of the change of variables is over all rows";
  const char* value = getenv(VARIABLE);
  return text_of("the developer setting %s is in force (environment: %s=%s): no block of the file is taken for bounding, the inner product of the change of "
                 "variables is over all rows, and no second attempt is made: this run is not the solver as the README describes it", VARIABLE, VARIABLE,
                 value ? value : "");
}

// [keep-beyond]
// The line at the head of a report under the variable LIMIT40: the second attempt after exact products kept beyond
// their first limit, or the developer setting.  (The second attempt has the command line of a first attempt that was
// eligible, hence --ortho auto, under which the exact products are kept only within the first limit.  The words of the
// developer setting hold with every --ortho.)
static std::string head_limit40() {
  if (limit40_second)
    return "this is the second attempt on this file. In this attempt the exact products of the change of variables are kept only while the scales of the file lie "
           "within 2^40, and no further attempt is made";
  const char* value = getenv(LIMIT40);
  return text_of("the developer setting %s is in force (environment: %s=%s): no limit beyond the first one of 2^40 is measured for the exact products of the change "
                 "of variables, and no second attempt is made: this run is not the solver as the README describes it", LIMIT40, LIMIT40, value ? value : "");
}
// Whether this is a first attempt behind which a second one can be started, as far as that is known while it runs:
// the handler is registered (armed: neither variable is set, nor the developer setting SCONE_ONE_ATTEMPT), the
// executable was found, and every file that the command line names as input can be read a second time as this
// attempt has read it (Named::inputs_as_they_were, the test of the second attempt on a matrix file: a regular file,
// still the file that was there when the command line had been read, and read from its beginning by a reader that
// opens it now; so not a pipe, and the standard input only where the system opens the file behind it anew).  (When
// the program ends, the handler tests the executable again, and asks of the input files what a second attempt needs
// to read them at all: Named::not_read_again.)
static bool can_start() { return armed && !executable.empty() && named.inputs_as_they_were(); }
// [keep-beyond]

// When the program ends.  start() registers this function before anything else is done, so it runs after every other
// handler of the program, and before the streams are closed.
// Every way in which the program can end by itself between enter() and leave(), that is inside the first call of
// pmp::precondition, is an exit(1).  That function reaches no code outside src/pmp.hpp and the headers that it
// includes; of these only src/pmp.hpp calls exit(), always with the status 1 (in that step: a forced --ortho fast
// that cannot be used, a column that Gram-Schmidt finds without any row or dependent on those before it, a block that
// loses rank when it is brought to unit size).  src/modmat.hpp and src/ortho_modular.hpp call abort() on an
// internal error, which ends the program without this function.
// The function can run in a thread of a parallel loop (a block that loses rank is found in one).  execve ends the
// other threads.  Two threads are never inside exit() at the same moment: every exit() that several threads of a
// parallel region can reach is a call of end_now (src/mp.hpp; four places of src/pmp.hpp, each with the status 1),
// which lets one thread end the program and holds every thread that comes after it until the process has ended; so
// this function runs once, and no other thread ends the process through exit() meanwhile.  The new image begins
// with what the thread that starts it has: the signals that the program had blocked when it started are put back
// first (a thread of the OpenMP runtime may block others), and on Linux the processors on which the program may run
// (THE PROCESSORS, above).
static void at_exit() {
  Seen seen = first.seen;
  char how = 'e';                                               // attempt() returned 1: the run ended without a certificate
  // [keep-beyond]
  // Exact products kept beyond their first limit (see the comment of that name above): this attempt kept them and
  // attempt() returned 1, or the program ends inside the second call of pmp::precondition, the one on exact products
  // with 120 bits (every exit() in that function has the status 1, as said above of its first call, and what an
  // eligible run reaches there in addition, src/syrk_tiles.hpp, has no exit(); and the routine of the exact products,
  // where it is refused memory in that call, comes here through `refused`, below).  Then the second attempt is started
  // by the statements below, as it is for a matrix file: the test of the executable, the environment, the signals,
  // the processors, the exec.  Its conditions on the reader, on --eval-y and on the upper
  // bounds of the objectives are those of the other second attempt, and are not asked here: a first attempt that
  // kept the exact products beyond the first limit is followed by the whole run with the first limit alone, whatever
  // it has established.  (The two do not hold together: see THE VARIABLE of the comment above.)
  const bool route = (first.kept != 0 && first.status == 1) || first.in_wider;
  if (route) {
    how = first.refused ? 'm' : first.in_wider ? 'c' : 'e';
    // (Whether the second attempt can read the files that the command line names as input is asked behind the label,
    // where the words for a second attempt that cannot be started are: Named::not_read_again.  The full test of the
    // other second attempt, which found this run eligible, is not made once more: a file that was only touched or
    // written again since must not cost the attempt behind which the certificate of the program as it always was
    // stands.)
    goto the_executable;
  }
  // [keep-beyond]
  if (first.in_change) { seen.take(*first.in_change); how = 'c'; }   // the program ends inside the change of variables
  else if (first.status != 1) return;
  if (!seen.unseen() || first.verdict) return;
  // (--gap-rule distance) Under that rule a run can end with exit status 0 on an estimate, which is no certificate, and a
  // second attempt must never be the reason for such an exit status: no second attempt, and nothing is said.
  if (named.estimate_rule) return;
  // Every file that the command line names as input must be there to be read a second time as the first attempt read
  // it (Named::Input::as_it_was): otherwise no second attempt, and nothing is said.
  if (!named.inputs_as_they_were()) return;
  if (first.bounded > 0) {
    // (--objectives) An upper bound stands for some objectives: no second attempt.  Where others ended without one,
    // the report gets one NOTE more.
    if (first.bounded < first.objectives)
      printf("NOTE: %s. An objective above that ended without an upper bound may have ended so because of that reading: what is advised there (to raise "
             "--prec, for one) need not apply. The file is not solved a second time in this run, because %ld of its %ld objectives ended with an upper bound "
             "established, which stands as it is reported. In a run on the other objectives alone the file is solved a second time, with no block taken "
             "for bounding and the inner product of the change of variables over all rows, if none of them ends with an upper bound established there.\n",
             seen.text().c_str(), first.bounded, first.objectives);
    return;
  }
the_executable:   // [keep-beyond] (from here on the statements serve either second attempt)
  // [keep-beyond] (the words for the second attempt that is concerned: the first for the one after exact products kept
  // beyond their first limit, which on the same file computes the change of variables as --ortho gs does)
  const char* const could_not = route ? "a second attempt on this file, with the exact products of the change of variables kept only within their first limit (the same "
                                        "command line with --ortho gs computes the change of variables as that attempt would), could not be started" :
                                "a second attempt on this file, with no block taken for bounding, could not be started";
  // [keep-beyond] (After exact products kept beyond their first limit: a file that the command line names as input and
  // that a second attempt could not read, because it is no regular file now or a reader that opens it does not begin
  // at its beginning.  The run that is left is the attempt on the kept products, so the line is said.)
  if (route)
    if (const Named::Input* file = named.not_read_again()) {
      fprintf(stderr, "NOTE: %s: %s is not found as a regular file that a reader opens at its beginning. The run ends as it stands above.\n", could_not,
              file->path.c_str());
      return;
    }
  if (executable.empty()) {
    fprintf(stderr, "NOTE: %s: the program did not find its own executable. The run ends as it stands above.\n", could_not);
    return;
  }
  // (The test compares the device, the inode, the size and the time of change with those of the start, and asks for a
  // regular file: the words say that, and no more.  A file that was only touched is still the file that was started.)
  if (!executable_id.same(FileId::of(executable))) {
    fprintf(stderr, "NOTE: %s: %s is not found as it was when the program was started (a regular file with the same device, inode, size and time of change). "
            "The run ends as it stands above.\n", could_not, executable.c_str());
    return;
  }
  // The environment of the second attempt: that of this process and the variable.  (A list of its own: the
  // environment of this process is left alone, other threads may be reading it.)
  std::string entry = text_of("%s=%ld:%c:%ld:%ld:%ld:%ld:%ld:%ld", VARIABLE, (long)getpid(), how, seen.blocks, seen.rows, seen.all_rows, seen.unknowns,
                              seen.counted, seen.prec);
  // [keep-beyond] (the variable of that second attempt, with its record: the bits of the computation concerned, the
  // spread and the limit.  Neither variable is in the environment of a process that has registered this handler.)
  if (route) entry = text_of("%s=%ld:%c:%d:%ld:%ld", LIMIT40, (long)getpid(), how, first.in_wider ? 120 : first.kept, first.spread, first.limit);
  std::vector<char*> env;
  const size_t name = strlen(VARIABLE);
  for (char** e = environ; e && *e; ++e)
    if (!(strncmp(*e, VARIABLE, name) == 0 && (*e)[name] == '=')) env.push_back(*e);
  env.push_back(&entry[0]);
  env.push_back(nullptr);
  // What this process has written and not yet written out, before its image is replaced: the standard output, by its
  // name.  Not every stream (fflush(nullptr)): that takes the lock of each, the standard error among them, which is
  // not buffered and has nothing to write out, and whose lock a thread holds while it waits in a write on a pipe that
  // is full; the program without this function ends there, because exit() takes no lock of a stream.  No other
  // stream of the program is open with text of its own here: each file that it writes is opened, written and closed
  // inside one function (sdpb_out::put, and the dumps that a developer asks for), none of which is at work in the
  // change of variables or after attempt() has returned; and the scratch file of Hush is written through the two
  // standard descriptors, and is closed before the change of variables runs again.
  fflush(stdout);
  if (signals_known) pthread_sigmask(SIG_SETMASK, &signals, nullptr);
#if defined(__linux__)
  {
    // (the processors: the last thing before the new image.  Nothing is set where the thread that starts the new
    // image may already run on exactly these processors, which is so wherever threads are not bound.  The line is
    // said only where a second attempt is being started and the set could not be put back; the standard error is
    // not buffered.)
    int places = 0;
    cpu_set_t* set = processors_of_the_run(&places);
    cpu_set_t* now = set ? CPU_ALLOC(cpus_count) : nullptr;
    const bool as_it_is = now && sched_getaffinity(0, cpus_bytes, now) == 0 && CPU_EQUAL_S(cpus_bytes, now, set);
    if (!set || (!as_it_is && sched_setaffinity(0, cpus_bytes, set) != 0)) {
      const std::string why = !cpus ? "the set could not be read when the program started" : !set ? "no memory for the set" : strerror(errno);
      fprintf(stderr, "NOTE: the processors on which this program may run could not be put back before its second attempt on this file (%s): "
              "that attempt is started all the same, and may run on fewer processors than the run above.\n", why.c_str());
    }
  }
#endif
  execve(executable.c_str(), args, env.data());
  const int why = errno;
  fprintf(stderr, "NOTE: %s: %s: %s. The run ends as it stands above.\n", could_not, executable.c_str(), strerror(why));
}

// [keep-beyond]
// WHERE THE SECOND COMPUTATION OF THE EXACT PRODUCTS IS REFUSED MEMORY.  The routine of the exact products ends the
// process with abort() where the allocator refuses one of its blocks (modmat::pool_take, "ortho_modular: out of
// memory"), and after abort() nothing follows.  In its first computation the release does the same on the same file.
// The second computation, with 120 bits, needs more memory than the release's whole change of variables, so there the
// refusal can end a run that the release solves.  The driver therefore hands this function to the routine for the
// time of the second call of pmp::precondition (modmat::pool_refused, set where First::in_wider is set, and nowhere
// else): pool_take calls it in front of its message and its abort(), in whichever thread was refused, which can be a
// thread of a parallel region of the routine.  It starts the second attempt, by a call of at_exit, as an exit(1) at
// that place would; if the second attempt cannot be started it returns, and the message and the abort() of the
// release follow.
// at_exit is called here, and not reached through exit(1), because of the functions that were registered after
// at_exit, which exit() calls first, in this thread: the destructors of two static objects of the routine itself (the
// tables of the Chinese remainders, modmat::crt_ctx, and the list of the pool, modmat::pool_items), made when the
// routine first ran.  The other threads of the region are still computing with those tables at that moment: a table
// that is freed under them gives them wrong numbers, which the routine's own checks answer with "internal error" and
// abort(), in the milliseconds that at_exit needs.  What else exit() would call before at_exit is not needed by a new
// image: the function of Hush finds the two streams back (no reading is hushed while the change of variables runs).
// That is so with glibc and GNU's OpenMP runtime, which registers nothing for the end of the program.  Elsewhere
// (macOS: the OpenMP runtime registers a function of its own, which must have run before a new image starts under the
// same process number) this function does nothing, and the abort() of the release ends the run: there the system does
// not refuse memory within a limit that a user can set.
// The call stands behind the gate of end_now (end_gate, src/mp.hpp).  Of several threads that are refused memory at
// the same moment one passes the gate, sets the mark and calls at_exit; the others stay in the gate until the process
// has ended, and so does a thread that comes to end_now meanwhile.  So at_exit runs once here as well, and no thread
// is inside exit() while it runs.  If at_exit returns, the thread that passed prints the message and calls abort().
// at_exit calls exit() nowhere and waits for no thread, here as when exit() calls it: this function adds no statement
// to it.
static void refused() {
#if defined(__GLIBC__) && defined(__GNUC__) && !defined(__clang__)
  end_gate();             // (one thread passes; a thread that comes later waits here for the end of the process)
  first.refused = true;
  at_exit();              // (starts the second attempt and does not return; or returns)
#endif
}
// [keep-beyond]

// The first thing that main() does once it has read the developer setting SCONE_ONE_ATTEMPT, before the command line
// is read and before the OpenMP runtime is asked for anything by the run.
static void start(char** argv) {
  if (one_attempt) return;   // (one attempt: nothing of what follows exists, the variable included)
#if defined(__linux__)
  keep_processors();
  if (getenv("SCONE_DEBUG")) say_processors();
#endif
  args = argv;
  // [keep-beyond]
  // The variable of the second attempt after exact products kept beyond their first limit.  Set: no limit beyond the
  // first is measured in this run (no run under it is eligible, because the handler is not registered below).  Is this
  // that second attempt?  Then the value begins with the number of this process and holds what the first attempt
  // remembered: the NOTE between the two reports, printed here, by the attempt that it announces, as the other one is.
  if (const char* value = getenv(LIMIT40)) {
    limit40 = true;
    long process = 0, spread = 0, limit = 0;
    char how = 0;
    int kept = 0, end = 0;
    if (sscanf(value, "%ld:%c:%d:%ld:%ld%n", &process, &how, &kept, &spread, &limit, &end) == 5 && value[end] == '\0' && process == (long)getpid() &&
        ((how == 'e' && (kept == 72 || kept == 120)) || ((how == 'c' || how == 'm') && kept == 120))) {
      limit40_second = true;
      // (the last sentence says where the lines of that attempt end: a second attempt registers no handler)
      if (how == 'm')
        printf("NOTE: the run above began a second computation of the exact products of the change of variables, with 120 bits after the binary point of their "
               "triangular matrix (on the rows of its first computation the scales of the file lay 2^%ld apart, beyond the limit of 2^%ld that it measured "
               "for them), and it stopped inside that computation, which was refused memory. A second attempt follows: the same command line from the start, "
               "with the exact products kept only while the scales of the file lie within 2^40. Everything below this NOTE, to the end of the output of this "
               "run, is the report of that second attempt.\n", spread, limit);
      else if (how == 'e')
        printf("NOTE: the run above kept the exact products of the change of variables beyond their first limit of 2^40 (they were computed with %d bits after "
               "the binary point of their triangular matrix; on their rows the scales of the file lie 2^%ld apart, and the limit of that run was 2^%ld), and it "
               "ended with exit status 1. A second attempt follows: the same command line from the start, with the exact products kept only while the scales "
               "of the file lie within 2^40. Everything below this NOTE, to the end of the output of this run, is the report of that second attempt.\n",
               kept, spread, limit);
      else
        printf("NOTE: the run above computed the exact products of the change of variables a second time, with 120 bits after the binary point of their "
               "triangular matrix (on the rows of its first computation the scales of the file lay 2^%ld apart, beyond the limit of 2^%ld that it measured "
               "for them), and it stopped in the change of variables that it made with them. A second attempt follows: the same command line from the start, "
               "with the exact products kept only while the scales of the file lie within 2^40. Everything below this NOTE, to the end of the output of this "
               "run, is the report of that second attempt.\n", spread, limit);
      fflush(stdout);   // (the NOTE reaches the output at once: see the same statement below)
    }
  }
  // [keep-beyond]
  if (const char* value = getenv(VARIABLE)) {
    no_bounding = true;
    // Is this the second attempt?  Then the value begins with the number of this process, and holds what the first
    // attempt remembered: the NOTE that stands between the two reports.  (It is printed here, by the attempt that it
    // announces: a first attempt that could not start a second one has not said that the file is solved again.)
    Seen seen;
    long process = 0;
    char how = 0;
    int end = 0;
    if (sscanf(value, "%ld:%c:%ld:%ld:%ld:%ld:%ld:%ld%n", &process, &how, &seen.blocks, &seen.rows, &seen.all_rows, &seen.unknowns, &seen.counted, &seen.prec,
               &end) == 8 &&
        value[end] == '\0' && process == (long)getpid() && (how == 'c' || how == 'e') && seen.unseen() && seen.counted >= 0 && seen.prec > 0) {
      is_second = true;
      // (the last sentence says where the lines of that attempt end: nothing is printed after its report, because a
      // second attempt registers no handler)
      printf("NOTE: %s. The run above relied on that reading and %s, possibly because of it: what it advises (to raise --prec, for one) need not apply. "
             "A second attempt follows: the same command line from the start, with no block taken for bounding and the inner product of the change of "
             "variables over all rows. Everything below this NOTE, to the end of the output of this run, is the report of that second attempt.\n",
             seen.text().c_str(), how == 'c' ? "stopped in its change of variables" : "ended without a certificate");
      // The NOTE reaches the output at once.  Into a file or a pipe the standard output is buffered, and the NOTE would
      // wait in the buffer for the next thing that writes it out (seen: about six seconds on a large matrix file): a run
      // that is ended from outside in between would leave the first report alone, with no word that a second attempt
      // was at work.
      fflush(stdout);
    }
    return;
  }
  if (limit40) return;   // [keep-beyond] (as under the other variable: no handler, so no further attempt)
  executable = own_executable();
  executable_id = FileId::of(executable);
  if (!executable_id.known) executable.clear();   // (a path that names no regular file is no executable to start again)
  signals_known = pthread_sigmask(SIG_SETMASK, nullptr, &signals) == 0;
  armed = atexit(at_exit) == 0;   // [keep-beyond] (the flag: the handler is registered)
}

}  // namespace second

// One attempt on the problem: the whole run, as it was when this function was main().  (See "the second attempt" above
// for the few statements that remember something for it.)
static int attempt(int argc, char** argv) {
  Args A;
  for (int i = 1; i < argc; ++i) {
    std::string k = argv[i];
    auto val = [&]() -> const char* {
      if (i + 1 >= argc) { fprintf(stderr, "the option %s needs a value\n\n", k.c_str()); usage(stderr); exit(2); }
      return argv[++i];
    };
    // the value of a numeric option: a whole number between lo and hi, or a number that `allowed` accepts
    auto whole = [&](const char* what, long lo, long hi) {
      const char* s = val();
      long v = 0;
      if (!whole_number(s, lo, hi, &v))
        bad_value(k.c_str(), s, std::string(what) + " is a whole number between " + std::to_string(lo) + " and " + std::to_string(hi));
      return v;
    };
    auto real = [&](const char* what, bool (*allowed)(double)) {
      const char* s = val();
      double v = 0;
      std::string note;
      if (!real_number(s, &v, &note) || !allowed(v)) bad_value(k.c_str(), s, what + note);
      return v;
    };
    if (k == "--help" || k == "-h") { usage(stdout); return 0; }
    else if (k == "--version") { printf("scone %s\n", SCONE_VERSION); return 0; }
    else if (k == "--pmp") A.pmp = val();
    else if (k == "--cone") A.cone = val();
    else if (k == "--metric") A.metric = val();
    else if (k == "--out") A.out = val();
    // [sdpb-out]
    else if (k == "--outDir" || k == "-o") { A.sdpb.dir = val(); A.sdpb.dir_given = true; }
    else if (k.rfind("--outDir=", 0) == 0) { A.sdpb.dir = k.substr(9); A.sdpb.dir_given = true; }
    else if (k == "--writeSolution") { A.sdpb.list = val(); A.sdpb.list_given = true; }
    else if (k.rfind("--writeSolution=", 0) == 0) { A.sdpb.list = k.substr(16); A.sdpb.list_given = true; }
    // [sdpb-out]
    else if (k == "--objectives") A.objectives = val();
    else if (k == "--eval-y") A.eval_y = val();
    else if (k == "--dump-rows") A.dump_rows = val();
    else if (k == "--work") { A.work = val(); A.work_given = true; }
    else if (k == "--prec") A.prec = whole("the precision in bits of the data and of the final checks (768 if the option is not given)", pmp::PREC_MIN, pmp::PREC_MAX);
    // (a gap of 1 or more is reached by every point; so is a residual of the size of the objective vector, with
    // which --feas no longer says that the multipliers satisfy their equation at all)
    else if (k == "--gap")
      A.gap = real("the relative duality gap to reach is a number above 0 and below 1, such as 1e-12", [](double v) { return v > 0 && v < 1; });
    else if (k == "--feas")
      A.feas = real("the residual of the multiplier equation to reach, max |A^T x + b| / |b|, is a number above 0 and below 1, such as 1e-15",
                    [](double v) { return v > 0 && v < 1; });
    else if (k == "--kappa")
      A.kappa = real("the factor of the value of mu at which the central path is entered is a number above 0 and at most 1e6, such as 3",
                     [](double v) { return v > 0 && v <= 1e6; });
    else if (k == "--rho") A.rho = real("the proximal weight of the path is a number from 0 to 1e6", [](double v) { return v >= 0 && v <= 1e6; });
    else if (k == "--schur") A.schur = val();
    else if (k == "--gap-rule") A.gap_rule = val();
    else if (k == "--qr") A.qr = val();
    else if (k == "--ortho") A.ortho = val();
    else if (k == "--verbose") A.stages = true;
    else if (k == "--threads") A.threads = (int)whole("the number of OpenMP threads", 1, THREADS_MAX);
    else if (k == "--maxit") A.maxit = (int)whole("the limit on the iterations of one stage", 1, MAXIT_MAX);
    else if (k == "--no-center") A.center = false;
    else if (k == "--quiet") A.verbose = false;
    else {
      // A word that is no option: one line.  Written as --name=VALUE, it gets the line that says how a value is given:
      // whether --name is an option, and whether it takes a value, is read off the usage text (listed_option).
      const size_t eq = k.rfind("--", 0) == 0 ? k.find('=') : std::string::npos;   // (any other word is a word like the others, with or without '=')
      const std::string name = k.substr(0, eq), value = eq == std::string::npos ? "" : k.substr(eq + 1);
      const int listed = eq == std::string::npos ? 0 : listed_option(name);
      if (listed == 1)
        fprintf(stderr, "unknown option '%s': the value of an option is the next word, as in %s %s\n", k.c_str(), name.c_str(), value.empty() ? "VALUE" : value.c_str());
      else if (listed == 2) fprintf(stderr, "unknown option '%s': %s takes no value\n", k.c_str(), name.c_str());
      else if (eq != std::string::npos) {
        const std::string sdpb = sdpb_counterpart(name);
        fprintf(stderr, "unknown option '%s': there is no option %s (scone --help lists the options), and the value of an option is the next word, "
                "not what follows '='%s%s\n", k.c_str(), name.c_str(), sdpb.empty() ? "" : ". ", sdpb.c_str());
      } else {
        // One line, and not the usage text after it: that text is long, and the line that says what is wrong would
        // scroll away.  An option of SDPB gets its counterpart.
        const std::string sdpb = sdpb_counterpart(k);
        fprintf(stderr, "unknown option '%s'%s%s (scone --help lists the options)\n", k.c_str(), sdpb.empty() ? "" : ": ", sdpb.c_str());
      }
      return 2;
    }
  }
  if (A.pmp.empty() && A.cone.empty()) { usage(stderr); return 2; }
  if (!A.pmp.empty() && !A.cone.empty()) {
    fprintf(stderr, "--cone and --pmp are both given ('%s' and '%s'): a run reads one problem file. Give one of the two.\n", A.cone.c_str(), A.pmp.c_str());
    return 2;
  }
  // (any other word is refused and not taken for "unitarity": a misspelt "all" would change the solve without a message)
  if (A.metric != "all" && A.metric != "unitarity") { fprintf(stderr, "bad value '%s' of --metric (all | unitarity)\n", A.metric.c_str()); return 2; }
  if (A.schur != "tiles" && A.schur != "dot") { fprintf(stderr, "bad value '%s' of --schur (tiles | dot)\n", A.schur.c_str()); return 2; }
  if (A.gap_rule == "certificate") A.gap_rule = "metric";   // (a second name of the default rule: the one by which the documents call it)
  if (A.gap_rule != "distance" && A.gap_rule != "metric") {
    fprintf(stderr, "bad value '%s' of --gap-rule (metric, which is also named certificate | distance)\n", A.gap_rule.c_str());
    return 2;
  }
  const bool metric_rule = A.gap_rule == "metric";
  if (A.qr != "fast" && A.qr != "gs") { fprintf(stderr, "bad value '%s' of --qr (fast | gs)\n", A.qr.c_str()); return 2; }
  // The developer setting of the tests of the QR route (docs/DEVELOPING.md): which fault is put into
  // every call of the fast routine.  A word that is none of the three ends the run: a test that asks for a fault
  // and gets none would pass for the wrong reason.
  int qr_fault = 0;
  if (const char* fault = getenv("SCONE_QR_FAULT")) {
    qr_fault = !strcmp(fault, "false") ? 1 : !strcmp(fault, "row") ? 2 : !strcmp(fault, "gross") ? 3 : !strcmp(fault, "blind") ? 4 : 0;
    if (!qr_fault) { fprintf(stderr, "bad value '%s' of the developer setting SCONE_QR_FAULT (false | row | gross | blind)\n", fault); return 2; }
  }
  if (A.ortho != "auto" && A.ortho != "fast" && A.ortho != "gs") { fprintf(stderr, "bad value '%s' of --ortho (auto | fast | gs)\n", A.ortho.c_str()); return 2; }
  // [sdpb-out]
  if (const int status = A.sdpb.check(A.out, A.cone.empty())) return status;
  // (the folder of --outDir is written for a matrix file only: with a native file the option is accepted, and says so)
  if (!A.cone.empty() && A.sdpb.dir_given)
    fprintf(stderr, "NOTE: --outDir is for a matrix file (--pmp): nothing is written to '%s' for a native file. Use --out DIR, which writes "
            "out.txt and y.txt.\n", A.sdpb.dir.c_str());
  // [sdpb-out]
  // Which route may compute the change of variables: the rule on the tolerances is with OrthoChoice in src/pmp.hpp.
  pmp::OrthoChoice ortho;
  ortho.mode = A.ortho == "fast" ? pmp::OrthoChoice::fast : A.ortho == "gs" ? pmp::OrthoChoice::gs : pmp::OrthoChoice::automatic;
  ortho.stages = A.stages;
  {
    const bool by_gap = metric_rule || !(A.gap >= A.feas);   // which of the two is the tightest (a gap that is not a number counts; --feas only where it is used)
    const double tol = by_gap ? A.gap : A.feas;
    ortho.allowed = pmp::ortho_fast_allowed(tol);
    if (!ortho.allowed) {
      // the tolerance and the limit, with as many digits as it takes to tell them apart (with two, a tolerance of
      // 2.96e-67 and the limit, 2.97e-67, both read 3.0e-67)
      char asked[40], limit[40];
      for (int digits = 1; digits <= 17; ++digits) {
        snprintf(asked, sizeof asked, "%.*e", digits, tol);
        snprintf(limit, sizeof limit, "%.*e", digits, pmp::ortho_tightest_tolerance());
        if (strcmp(asked, limit) != 0) break;
      }
      char buf[400];
      snprintf(buf, sizeof buf, "%s %s is below %s (2^-%d): the exact products modulo primes give the rows to 2^-%d, and the rule keeps "
               "the tolerances %d bits above that", by_gap ? "--gap" : "--feas", asked, limit,
               (int)ortho_modular::ROW_BITS - pmp::ORTHO_MARGIN_BITS, (int)ortho_modular::ROW_BITS, pmp::ORTHO_MARGIN_BITS);
      ortho.why_not = buf;
      if (ortho.mode == pmp::OrthoChoice::fast) {
        fprintf(stderr, "--ortho fast: %s. Use --ortho gs, or --ortho auto, which chooses it in this case.\n", buf);
        return 2;
      }
    }
  }
  // The default ladder follows --prec.  An entry cannot have more bits than --prec, at which the data are held and
  // the final checks are made, so where --prec is below the 192 bits of the second entry of the default ladder that
  // entry iterates at --prec bits; and where --prec is not above the 106 bits of double-double, the first entry
  // has every bit there is, and the ladder is that entry alone.  (A ladder given with --work is taken as it is, and
  // an entry of more bits than --prec is refused below, with the range.)
  const bool ladder_follows_prec = !A.work_given && A.prec < DEFAULT_WORK_BITS;
  if (ladder_follows_prec) A.work = A.prec > DD_BITS ? "dd,mp" + std::to_string(A.prec) + "/dd" : "dd";
  // the precision ladder: the entries of --work, in their order
  std::vector<std::string> ladder;
  std::vector<Rung> rungs;
  // (the ladder as --work would name it: its entries in their order, those that the driver adds on the way included)
  auto ladder_text = [&]() {
    std::string text;
    for (const std::string& entry : ladder) text += (text.empty() ? "" : ",") + entry;
    return text;
  };
  {
    size_t a = 0;
    while (a <= A.work.size()) {
      size_t b = A.work.find(',', a);
      if (b == std::string::npos) b = A.work.size();
      const std::string w = A.work.substr(a, b - a);
      Rung rung;
      if (!parse_rung(w, A.prec, &rung)) {
        fprintf(stderr, "bad entry '%s' in --work (double | dd | dd/double | mp<BITS>[/dd|/double], BITS a whole number between 64 and --prec, which is %ld)\n",
                w.c_str(), A.prec);
        return 2;
      }
      ladder.push_back(w);
      rungs.push_back(rung);
      a = b + 1;
    }
  }
  // (remembered for a second attempt, before the run reads anything: the files that the command line names as input, as
  // they are now, and the rule of the gap.  See "the second attempt", (c).)
  second::command_line(A.cone.empty() ? A.pmp : A.cone, A.objectives, A.eval_y, !metric_rule);
  // The command line is read and in order.  Before anything else is read the folders of the results are made and tested
  // for writing (a folder that cannot be written ends the run here, with exit status 5), and an out.txt that an earlier
  // run left in them is emptied: this run writes its own when it has a result, and one that ends before that (a file
  // that is refused or found infeasible while it is read, a run that is stopped) must not leave the words of the
  // earlier run behind.  Every step is taken for both places before the run ends for either: a place that cannot be
  // prepared must not leave the out.txt of the other place with the words of an earlier run.  --dump-rows writes into
  // neither folder and leaves both alone; --eval-y writes nothing into the folder of --out and leaves that one alone.
  if (A.dump_rows.empty()) {
    const bool files_of_out = !A.out.empty() && A.eval_y.empty();
    const bool out_said = files_of_out && output_folder(A.out) != 0;   // (the directory of --out cannot be used, and its line is printed)
    int status = out_said ? 5 : 0;
    if (A.sdpb.start(A.eval_y.empty(), A.objectives)) status = 5;
    if (files_of_out && sdpb_out::forget_earlier_out(A.out, A.objectives, out_said)) status = 5;
    if (status) return status;
  }
  if (A.threads > 0) omp_set_num_threads(A.threads);
  const int nthreads = omp_get_max_threads();
  Mp::prec = A.prec;
  const double T0 = omp_get_wtime();

  // ---- read + reduce -----------------------------------------------------------
  HiProblem P;
  std::vector<Mp> nrm;
  // (which way the change of variables is computed, and at what precision, is on the line "preconditioning" below)
  // (the first line names the version, so that a report says which program wrote it)
  printf("scone %s: %s\n  threads %d; --prec %ld bits: the precision of the data and of the final checks (and of Gram-Schmidt, if it computes the change of variables)\n",
         SCONE_VERSION, A.cone.empty() ? A.pmp.c_str() : A.cone.c_str(), nthreads, A.prec);
  // (a run in which no block of a matrix file is taken for bounding says so at its head: the second attempt, or the developer setting)
  if (second::no_bounding && A.cone.empty()) printf("  NOTE: %s\n", second::head().c_str());
  // [keep-beyond] (so does a run in which no limit beyond the first is measured for the exact products of the change of variables:
  // the second attempt after a run that kept them beyond it, or the developer setting; for either kind of file)
  if (second::limit40) printf("  NOTE: %s\n", second::head_limit40().c_str());
  // (so does a run under the developer setting that takes away the second attempt and the larger starts: see "one attempt".  The words
  // in brackets stand only where the variable of the second attempt is in the environment as well: it is not read in such a run.)
  // [keep-beyond] (The line names the third thing that the setting takes away, the exact products kept beyond their first limit, and
  // the brackets name the variable of that second attempt too where it is in the environment.)
  if (one_attempt) {
    const bool nb = getenv(second::VARIABLE) != nullptr, l40 = getenv(second::LIMIT40) != nullptr;
    const std::string unread = nb && l40 ? text_of(" (%s and %s, which are in the environment too, are not read)", second::VARIABLE, second::LIMIT40)
                               : nb || l40 ? text_of(" (%s, which is in the environment too, is not read)", nb ? second::VARIABLE : second::LIMIT40) : std::string();
    printf("  NOTE: the developer setting SCONE_ONE_ATTEMPT is in force (environment: SCONE_ONE_ATTEMPT=%s): nothing is tried a second time in this run. "
           "A matrix file whose run ends without a certificate is not solved a second time, a generic start whose path does not arrive is not "
           "made again with larger slacks at its first point, and no limit beyond the first one of 2^40 is measured for the exact products of the "
           "change of variables%s: this run is not the solver as the README describes it\n", one_attempt, unread.c_str());
  }
  if (ladder_follows_prec)
    printf("  --work is not given and --prec is below %ld: the precision ladder is %s (the default, %s, has an entry of more bits than --prec)\n",
           DEFAULT_WORK_BITS, A.work.c_str(), DEFAULT_WORK);
  if (A.schur == "dot") printf("  --schur dot: the Schur complement in double-double is formed by one dot product per entry, not by the blocked product\n");
  if (!metric_rule)
    printf("  --gap-rule distance: a rule without a certificate.  Without a diameter of the feasible set its gap rests on an estimated\n"
           "    distance to the optimum: a result of this run is then an estimate, not a certificate.  (A path that does not start from a\n"
           "    centred point has no such estimate: there the certificate decides, as under the default rule.)\n");
  // (the route of the option --qr is said when it is not the default one, whichever the default is: QR_FAST_BY_DEFAULT)
  if ((A.qr == "fast") != QR_FAST_BY_DEFAULT)
    printf(A.qr == "gs" ? "  --qr gs: where the factorisation goes through QR, the triangular factor is computed by the Gram-Schmidt loop, not by the fast routine\n"
                        : "  --qr fast: where the factorisation goes through QR in double-double, the triangular factor is asked of the fast routine first, and of the "
                          "Gram-Schmidt loop where that routine gives none or the solver's check refuses it\n");
  {
    // Environment variables of the developer that change what is computed (docs/DEVELOPING.md): a run
    // that uses one says so.  (Those of the change of variables have their own note, where it is computed.)
    std::string set;
    for (const char* name : {"SCONE_RANKBITS", "SCONE_INIT_S", "SCONE_SINGLE", "SCONE_STALL", "SCONE_DUMP", "SCONE_GAP_RHO", "SCONE_GAP_FACTOR", "SCONE_EXACT_WORK"})
      if (const char* value = getenv(name)) set += (set.empty() ? "" : ", ") + std::string(name) + "=" + value;
    if (const char* value = getenv("SCONE_QR_FAULT")) set += (set.empty() ? "" : ", ") + std::string("SCONE_QR_FAULT=") + value;
    if (!set.empty()) printf("  NOTE: developer settings are in force (environment: %s): this run is not the solver as the README describes it\n", set.c_str());
  }

  // --eval-y, a diagnostic: a given y (variables of the file, SDPB y.txt layout) is checked
  // against a native file as it is given, then seen in the preconditioned variables.  The first
  // part needs nothing from the solver and comes before the file is read for solving: the reader
  // and the change of variables can refuse a file, or find it infeasible.
  std::vector<Mp> eval_yfile;
  std::vector<char> eval_rounded;   // the decimal number is not exactly the binary one
  bool eval_moved = false;          // the solver's view below is that of another point
  // The file has the layout of y.txt: a first line "<n> 1", then the n numbers, separated by blanks, tabs or
  // line ends.  nfile < 0: as many entries as the file announces (cone::verify compares the count with the problem)
  auto read_eval_y = [&](int nfile) {
    std::ifstream f(A.eval_y);
    if (!f) { perror(A.eval_y.c_str()); exit(1); }
    std::string raw;
    long ny = 0;
    const bool first = (bool)std::getline(f, raw);
    const std::vector<std::string> head = first ? blank_separated(checked_line(A.eval_y, 1, raw)) : std::vector<std::string>();
    if (head.size() != 2 || !whole_number(head[0].c_str(), 1, INT_MAX, &ny) || head[1] != "1" || (nfile >= 0 && ny != nfile)) {
      if (nfile >= 0) fprintf(stderr, "--eval-y: %s, line 1, must be \"%d 1\": the problem has %d variables\n", A.eval_y.c_str(), nfile, nfile);
      else fprintf(stderr, "--eval-y: %s, line 1, must be \"<number of variables> 1\"\n", A.eval_y.c_str());
      exit(1);
    }
    eval_yfile.clear();
    eval_rounded.clear();
    for (long ln = 2; std::getline(f, raw); ++ln)
      for (const std::string& tok : blank_separated(checked_line(A.eval_y, ln, raw))) {
        if ((long)eval_yfile.size() == ny) {
          fprintf(stderr, "--eval-y: %s, line %ld: a number after the %ld that line 1 announces\n", A.eval_y.c_str(), ln, ny);
          exit(1);
        }
        eval_yfile.emplace_back();
        eval_rounded.push_back(0);
        if (!cone::set_number(eval_yfile.back(), tok.data(), tok.data() + tok.size(), &eval_rounded.back())) {
          fprintf(stderr, "--eval-y: %s, line %ld: '%s' is not a number\n", A.eval_y.c_str(), ln, tok.c_str());
          exit(1);
        }
      }
    if ((long)eval_yfile.size() != ny) {
      fprintf(stderr, "--eval-y: %s holds %zu numbers after its first line, which announces %ld\n", A.eval_y.c_str(), eval_yfile.size(), ny);
      exit(1);
    }
    printf("--eval-y %s\n", A.eval_y.c_str());
  };
  long eval_eq_violated = 0;
  // What --eval-y ends with: exit status 0 if the y satisfies every constraint of the file, 1 if a constraint is
  // violated or the precision does not decide it.  The check that counts is the one that the solver applies to its
  // own y: with the records that the reader found on the boundary of their cone for every y judged as equalities,
  // where there are any (the second check below), so that the y.txt of a run that ended as solved passes.
  bool eval_holds = true;
  bool eval_as_equalities = false;   // the check that counts is the second one
  auto eval_verdict = [&]() {
    second::first.verdict = true;   // (remembered: a verdict on a given y does not depend on what the reader took for bounding)
    printf("  --eval-y: %s\n", !eval_holds ? "this y is NOT shown to satisfy every constraint of the file: see the check above (exit status 1)"
                               : eval_as_equalities ? "this y satisfies every constraint of the file, with those that the reader read as equalities judged as "
                                                      "equalities (exit status 0)"
                                                    : "this y satisfies every constraint of the file (exit status 0)");
    return eval_holds ? 0 : 1;
  };
  if (!A.eval_y.empty() && !A.cone.empty()) {
    read_eval_y(-1);
    const cone::Verdict fv = cone::verify(A.cone, eval_yfile, &eval_rounded);
    printf("  objective of the file at this y: %s\n", known_text(fv.objective, fv.objective_err, 25, A.prec).c_str());
    print_file_check(fv, A.prec);
    eval_eq_violated = fv.n_eq_violated;
    eval_holds = fv.n_violated == 0 && fv.n_undecided == 0 && fv.n_eq_violated == 0;
    fflush(stdout);
  }

  // The input file into P.  again: a second reading of the same file, for the rows that the exact products of
  // the change of variables have overwritten (see "precondition" below); it prints nothing.
  cone::KeptForm kept_form;   // the solved form of the equalities in fractions, if the reader solved them that way (for --objectives)
  auto read_problem = [&](bool again) {
    if (!A.cone.empty()) {
      cone::read(A.cone, P, A.metric == "all", A.verbose && !again, &kept_form);
      nrm.assign(P.nz, Mp(0));
      nrm[P.inorm] = Mp(1);
    } else {
      // (developer knob: SCONE_RANKBITS overrides the threshold that decides which entries of a block are independent)
      // (the last argument: blocks may be taken for bounding, unless this is the second attempt on the file or the developer setting)
      pmp::read(A.pmp, P, getenv("SCONE_RANKBITS") ? atol(getenv("SCONE_RANKBITS")) : std::min<long>(256, (3 * A.prec) / 4), A.verbose, &nrm, again,
                &kept_form, !second::no_bounding);
    }
  };
  read_problem(false);
  debug_memory("the file is read");
  if (!A.cone.empty())
    printf("  native cone problem; metric from %s\n", A.metric == "all" ? "all constraint rows, in the units of the file" : "the rows of the norm-bounded blocks only");
  {   // (a matrix file has equalities too, when two opposite 1 x 1 blocks state one, and the notes of its reader)
    if (P.n_full)
      printf("  %ld equalities eliminated %d of the %d variables%s\n", P.n_eq, P.n_full - P.n, P.n_full,
             P.n_eq_dependent ? " (some equalities follow from the others)" : "");
    // what the reader dropped, removed or neglected
    for (size_t i = 0; i < P.notes.size() && i < 12; ++i) printf("  %s\n", P.notes[i].c_str());
    if (P.notes.size() > 12) printf("  ... and %zu more notes of this kind\n", P.notes.size() - 12);
  }
  const double T1 = omp_get_wtime();
  long nd1 = 0, nd2 = 0, ndx = 0;
  for (long j = 0; j < P.nblk; ++j) { if (P.d[j] == 1) ++nd1; else if (P.d[j] == 2) ++nd2; else ++ndx; }
  printf("  variables %d; blocks %ld (1x1: %ld, 2x2: %ld, larger: %ld); constraint rows %ld\n", P.n, P.nblk, nd1, nd2,
         ndx, P.m);
  printf("  block reduction: %ld blocks depend on fewer amplitudes than matrix entries (%ld rows saved of %ld)\n",
         P.n_reduced, P.rows_saved, P.m + P.rows_saved);
  if (A.cone.empty() && P.red_block >= 0 && P.red_bits > -(A.prec - 128))
    // (the reduction takes an entry for dependent on the others when what is left of its direction is below 2^-tolbits;
    // what is left is then not in the block that the solver holds, and is counted by the certificate: HiProblem::err_ent)
    printf("  NOTE: the reduction of block %ld (counting from 0) leaves 2^%ld of one of its entries out of the block that the solver holds: an entry\n"
           "    that is a multiple of another to that accuracy, and not exactly, is taken for dependent on it.  The certificate counts what is\n"
           "    left out; where that is too much for it the run ends without a solution.  The native format (--cone) keeps every row.\n",
           P.red_block, P.red_bits);
  if (P.n_const_blocks) {
    printf("  %ld constant blocks dropped (%ld of them NOT positive semidefinite%s", P.n_const_blocks,
           P.n_const_violated, P.n_const_violated ? ": the problem is infeasible" : "");
    if (P.n_const_undecided) printf("; %ld bits do not decide the sign of %ld", A.prec, P.n_const_undecided);
    printf(")\n");
  }
  if (P.n_const_violated) {
    fprintf(stderr, "%s, block %ld (counting from 0): this block does not depend on the variables%s, and it is not positive semidefinite: "
            "the problem is infeasible\n", A.pmp.c_str(), P.const_violated,
            P.const_violated_by_equalities ? " once the equalities of the opposite blocks are imposed" : "");
    return 3;
  }
  if (P.n_const_undecided) {
    // (neither dropped as satisfied nor reported as infeasible: the sign is that of rounding)
    fprintf(stderr, "%s, block %ld (counting from 0): this block does not depend on the variables, and %ld bits do not decide whether it is "
            "positive semidefinite%s. Raise --prec. (If the block is singular exactly as the file gives it, no precision decides it.)\n",
            A.pmp.c_str(), P.const_undecided, A.prec, P.n_const_undecided > 1 ? "; nor do they for other constant blocks of the file" : "");
    return 1;
  }
  printf("  read + reduce: %.1f s\n", T1 - T0);

  std::vector<Objective> objs;
  if (A.objectives.empty()) {
    Objective o;
    o.label = "";
    o.b = P.b;
    o.cst = P.obj_const;
    o.b_err = P.b_err;
    o.cst_err = P.obj_const_err;
    objs.push_back(std::move(o));
  } else {
    objs = read_objectives(A.objectives, P, nrm, !A.cone.empty(), kept_form);
    // nothing to solve is an error: exit code 0 means "solved and verified"
    if (objs.empty()) { fprintf(stderr, "%s: no objective in this file\n", A.objectives.c_str()); return 1; }
    printf("  %zu objectives from %s\n", objs.size(), A.objectives.c_str());
  }

  if (!A.dump_rows.empty()) {
    // developer option: write the constraint rows as read (before the change of variables), for kernel benchmarks.
    // Header line "scone-rows 1 <m> <n> <m_metric> <prec>", then m*n numbers, column-major, MPFR portable binary.
    FILE* f = fopen(A.dump_rows.c_str(), "wb");
    if (!f) { perror(A.dump_rows.c_str()); return 5; }
    fprintf(f, "scone-rows 1 %ld %d %ld %ld\n", P.m, P.n, P.m_metric, (long)A.prec);
    for (size_t i = 0; i < P.Q.size(); ++i)
      if (mpfr_fpif_export(f, P.Q[i].v) != 0) { fprintf(stderr, "write error\n"); return 5; }
    fclose(f);
    printf("  wrote %ld x %d rows to %s\n", P.m, P.n, A.dump_rows.c_str());
    return 0;
  }

  if (!A.eval_y.empty()) {
    if (A.cone.empty()) {
      // a matrix file: the y of the file's variables but the one that the normalisation fixes, checked against the file
      read_eval_y(P.n_full ? P.n_full : P.n);
      // (the last argument: where the check leaves what it evaluates, for the folder of --outDir)
      const pmp::FileVerdict fm = pmp::verify(A.pmp, eval_yfile, P.inorm, &eval_rounded, nullptr, A.sdpb.keep());
      print_matrix_check(fm, A.prec);
      eval_holds = fm.n_violated == 0 && fm.n_undecided == 0;
      if (!P.boundary.empty()) {
        // the same check with the 1 x 1 blocks that the reader read as equalities (pmp::verify)
        printf("  with the blocks that the reader read as equalities:\n");
        const pmp::FileVerdict fb = pmp::verify(A.pmp, eval_yfile, P.inorm, &eval_rounded, &P.boundary);
        print_matrix_check(fb, A.prec);
        eval_holds = fb.n_violated == 0 && fb.n_undecided == 0;
        eval_as_equalities = true;
      }
      if (const int status = A.sdpb.write_point(A.pmp, A.prec, eval_yfile)) return status;
      // [sdpb-out]
    } else {
      if (!P.boundary.empty()) {
        // the same check with what the reader found of the records on the boundary for every y (cone::verify)
        const cone::Verdict fv = cone::verify(A.cone, eval_yfile, &eval_rounded, &P.boundary);
        printf("  with the records that the reader found on the boundary of their cone for every y:\n");
        print_file_check(fv, A.prec);
        eval_holds = fv.n_violated == 0 && fv.n_undecided == 0 && fv.n_eq_violated == 0;
        eval_as_equalities = true;
      }
      if (eval_eq_violated) {
        // The solver's variables describe only points that satisfy the equalities: the components
        // of the eliminated variables are not used below, and what follows is about another point.
        std::vector<Mp> yo(P.n);
        for (int k = 0; k < P.n; ++k) yo[k] = eval_yfile[P.efree[k]];
        const std::vector<Mp> ye = cone::expand(P, yo);
        // (formed and printed in MPFR: at a high --prec an equality can be missed by less than a double holds,
        // and as a double the change would be printed as zero)
        Mp change(0);
        for (size_t k = 0; k < ye.size(); ++k) {
          const Mp moved = abs(ye[k] - eval_yfile[k]);
          if (moved > change) change = moved;
        }
        printf("  NOTE: this y does not satisfy the equalities.  The lines below describe another point: the one where\n"
               "    the eliminated variables are recomputed from the others (largest change of a component of y: %s)\n", mp_str(change, 4).c_str());
        eval_moved = true;
      }
    }
    fflush(stdout);
  }

  // y.txt and out.txt in SDPB's layout, into the directory of objective oi; false, with a line that names the file and
  // the reason, if one of them cannot be written whole.  y.txt is written first and out.txt last, as in the folder of
  // --outDir: a script reads the first line of out.txt to learn how the run ended, so the words of a result may stand
  // there only when y.txt is there too, and an out.txt that is cut short is emptied again (sdpb_out::put_last).
  // outcome: the words of terminateReason, and whether the run has an upper bound to give: without one, primalObjective
  // and dualityGap are written as "inf" (sdpb_out::Outcome; the folder of --outDir says the same in its own out.txt).
  auto write_out = [&](size_t oi, const std::string& label, const sdpb_out::Outcome& outcome, const Mp& pobj, const Mp& dobj, const Mp& gap, const Mp& perr,
                       double derr, double seconds, const std::vector<Mp>& yfile) {
    std::string dir = A.out;
    if (objs.size() > 1 || !label.empty()) { dir += "/" + (label.empty() ? "obj" + std::to_string(oi) : label); mkdir(dir.c_str(), 0755); }
    const int digs = (int)(A.prec * 0.30103);
    std::string t = std::to_string(yfile.size()) + " 1\n";
    for (size_t k = 0; k < yfile.size(); ++k) t += mp_str(yfile[k], digs) + "\n";
    if (!sdpb_out::put(dir + "/y.txt", t)) return false;
    char doubles[160];
    snprintf(doubles, sizeof doubles, "dualError       = %.6e;\nSolver runtime  = %.3f;\n", derr, seconds);
    t = std::string("terminateReason = \"") + outcome.reason + "\";\n";
    // (the last digit of the upper bound is rounded upwards, that of the bound from below downwards)
    t += "primalObjective = " + (outcome.upper ? mp_str_up(pobj, digs) : std::string("inf")) + ";\n";
    t += "dualObjective   = " + mp_str_down(dobj, digs) + ";\n";
    t += "dualityGap      = " + (outcome.upper ? mp_str_up(gap, 30) : std::string("inf")) + ";\n";
    t += "primalError     = " + mp_str(perr, 10) + ";\n";
    t += doubles;
    if (!sdpb_out::put_last(dir + "/out.txt", t)) return false;
    printf("  wrote %s/out.txt and y.txt\n", dir.c_str());
    return true;
  };

  // ---- the equalities fix every variable ----------------------------------------
  // Nothing is left to optimise: the answer is the one point there is.  The reader has
  // evaluated every constraint there already (one that fails ends the run there, as
  // infeasible); here the point goes through the same final check as a solution.
  if (!A.cone.empty() && P.n == 0) {
    if (!A.eval_y.empty()) {
      printf("  the equalities fix every variable: there is no solver's view of this problem\n");
      return eval_verdict();
    }
    const std::vector<Mp> yfile = cone::expand(P, std::vector<Mp>());
    const cone::Verdict fv = cone::verify(A.cone, yfile, nullptr, &P.boundary);
    const bool holds = fv.n_violated == 0 && fv.n_undecided == 0 && fv.n_eq_violated == 0;
    if (!A.out.empty()) mkdir(A.out.c_str(), 0755);
    bool all_known = true;
    for (size_t oi = 0; oi < objs.size(); ++oi) {
      const Objective& ob = objs[oi];
      // The value of the objective at that point is its constant once the equalities are substituted: a sum that can
      // cancel.  It is the answer only if it is known to within the gap asked (with the equalities solved in fractions
      // it is the exact number rounded once; in rounded numbers it carries the bound of the substitution, and
      // 1e300 y1 + (1e300 + 1e60) y2 at y1 = -1, y2 = 1, which is 1e60, can come out as 0 at 768 bits).
      Mp room = abs(ob.cst) + abs(ob.cst);
      if (room < Mp(1)) room = Mp(1);
      room *= Mp(A.gap);
      const Mp known_to = mag_mp(ob.cst_err);
      const bool value_known = known_to <= room;
      if (!value_known) all_known = false;
      if (objs.size() > 1 || !ob.label.empty()) printf("\n=== objective %zu/%zu  %s\n", oi + 1, objs.size(), ob.label.c_str());
      printf("result: %s\n", !holds ? "the equalities fix every variable, but the high-precision checks of that point FAILED"
                             : value_known ? "the equalities fix every variable, and that point satisfies every constraint: it is the optimum"
                                           : "the equalities fix every variable, and that point satisfies every constraint; the objective there is NOT known "
                                             "to the gap asked (raise --prec)");
      // The value is known to lie between the constant less its bound and the constant plus its bound: these two are
      // what is printed and written, the lower one with its last digit rounded downwards and the upper one upwards.
      Mp upper = ob.cst, lower = ob.cst, between(0);
      mpfr_add(upper.v, ob.cst.v, known_to.v, MPFR_RNDU);
      mpfr_sub(lower.v, ob.cst.v, known_to.v, MPFR_RNDD);
      printf("  bound: b.y                         = %s\n", mp_str_down(lower, 40).c_str());
      if (holds) printf("  upper bound on the optimum         = %s\n", mp_str_up(upper, 40).c_str());
      if (!value_known)
        printf("    known to within %s only: the terms of the objective cancel once the equalities are substituted, and the equalities were\n"
               "    eliminated in rounded numbers (or a number of the objective is beyond the reach of the fractions).  The gap asked leaves\n"
               "    room for %s.  A higher --prec holds more of it.\n", mp_str(known_to, 3).c_str(), mp_str(room, 3).c_str());
      print_file_check(fv, A.prec);
      // out.txt.  SDPB's words for an optimum only if the point satisfies every constraint and the value is known to the
      // gap asked.  The two objectives are the ends of the interval in which the value is known (one number where it is
      // known exactly); a point that fails the check has no upper bound.
      sdpb_out::Outcome outcome{sdpb_out::reason::optimal, true};
      if (!holds) outcome = sdpb_out::Outcome{sdpb_out::reason::not_feasible, false};
      else {
        if (!value_known) outcome = sdpb_out::Outcome{sdpb_out::reason::short_of_gap, true};
        Mp den = abs(upper) + abs(lower);
        if (den < Mp(1)) den = Mp(1);
        mpfr_sub(between.v, upper.v, lower.v, MPFR_RNDU);
        mpfr_div(between.v, between.v, den.v, MPFR_RNDU);
      }
      if (!A.out.empty() && !write_out(oi, ob.label, outcome, upper, lower, between, Mp(0), 0.0, omp_get_wtime() - T0, yfile)) return 5;
    }
    return holds && all_known ? 0 : 1;
  }

  // ---- precondition -------------------------------------------------------------
  const std::string input = A.cone.empty() ? A.pmp : A.cone;
  // a block by its place in the input: the line of its record in a native file, its number in a matrix file
  auto place = [&](long j) { return A.cone.empty() ? "block " + std::to_string(P.orig[j]) : "line " + std::to_string(P.orig[j] + 4); };
  // The scales of the file lie too far apart for the exact products of the change of variables (pmp::far_apart).  In
  // words: what stands apart ("line 6 stands too far from the other constraints"), and how far, as the solver sees it.
  // [keep-beyond] (against_unit: the words of the two measures that are sizes of entries of the rows as the iteration
  // gets them, Scales::strong and Scales::weak, say that they are taken against the unit of the solver's variables.
  // The words that always stood here give them as times the size of the constants of the block, which is that unit
  // where the constants of a block are its larger part.  The first limit looks at a scale of the whole file first, so
  // those words were printed only on files that have no such scale; the spread of an eligible run (keep_spread,
  // below) names its two ends on every file, also on one whose constants lie far below its rows everywhere, and asks
  // for the words that hold there too.  Without the argument the words are the ones that always stood here.)
  auto apart_text = [&](const Apart& a, const bool against_unit = false) -> std::pair<std::string, std::string> {
    auto phrase = [&](const Apart::End& e, bool own) -> std::string {
      const std::string who = place(e.block), bits = "2^" + std::to_string(labs(e.bits));
      if (against_unit && e.what == Apart::row)
        return (own ? "one of its rows is " : "one row of " + who + " is ") + bits + ", measured against the unit of those variables";
      if (against_unit && e.what == Apart::weak)
        return (own ? "its rows are 2^-" : "the rows of " + who + " are 2^-") + std::to_string(e.bits) +
               " along one direction, measured against the unit of those variables, and no other constraint sees that direction at a larger size";
      switch (e.what) {
        case Apart::constants: return (own ? "its constants are " : "the constants of " + who + " are ") + bits + " times the size of its rows";
        case Apart::rows: return (own ? "its rows are " : "the rows of " + who + " are ") + bits + " times the size of its constants";
        case Apart::common:
          return (e.bits > 0 ? "the constants of every constraint are at least " + bits + " times the size of the rows next to them"
                             : "the rows of every constraint are at least " + bits + " times the size of its constants") + " (" + who + " comes nearest to one)";
        case Apart::narrow: return (own ? "its rows outgrow" : "the rows of " + who + " outgrow") + " its constants as soon as the variables exceed 2^-" + std::to_string(e.bits);
        case Apart::row: return (own ? "one of its rows is " : "one row of " + who + " is ") + bits + " times the size of its constants";
        case Apart::weak:
          return (own ? "its rows are 2^-" : "the rows of " + who + " are 2^-") + std::to_string(e.bits) +
                 " times the size of its constants, and no other constraint sees their direction at a larger size";
        case Apart::loose:
          return (own ? "its rows are 2^-" : "the rows of " + who + " are 2^-") + std::to_string(e.bits) +
                 " times the size of its constants along one direction, and no other constraint that has constants bounds that direction more closely";
        default: return "";
      }
    };
    const bool whole = a.far.what == Apart::common, pair = a.other.what != Apart::nothing;
    return {whole ? "the file as a whole is written too far from scale one" : place(a.far.block) + (pair ? " stands too far from the other constraints" : " stands too far from scale one"),
            "in the variables of the solver " + phrase(a.far, !whole) + (pair ? ", while " + phrase(a.other, false) : "")};
  };
  auto debug_scales = [&](const char* of_what) {
    const Scales& sc = P.scales;
    if (!getenv("SCONE_DEBUG") || !sc.have) return;
    fprintf(stderr, "  [debug] %sconstants against rows, per block: 2^%ld (%s) to 2^%ld (%s); common scale 2^%ld; weakest column 2^%ld (%s), largest row 2^%ld (%s)",
            of_what, sc.lo, place(sc.lo_block).c_str(), sc.hi, place(sc.hi_block).c_str(), sc.shift, sc.weak, place(sc.weak_block).c_str(),
            sc.strong, place(sc.strong_block).c_str());
    if (sc.shown && sc.scale != LONG_MIN) fprintf(stderr, "; smallest scale that a block shows 2^%ld (%s)", sc.scale, place(sc.scale_block).c_str());
    if (sc.loose_block >= 0) fprintf(stderr, "; the direction that the constants bound least 2^%ld (%s)", sc.loose, place(sc.loose_block).c_str());
    fprintf(stderr, "\n");
  };
  // [keep-beyond]
  // ---- exact products kept beyond their first limit: is this run eligible? ----
  // (The comment of that name in front of the namespace second.)  This is the one place where ortho.keep is set, and
  // every other statement of that change stands behind it or behind what only a call with it leaves: in a run that
  // is not eligible it is false, the statement that finds that out is the only one of the change that is executed
  // (with tests of the variable that are false, and members that keep their initial values), and the run is the run
  // without the change.  Eligible:
  //   E1  --ortho auto;
  //   E2  a first attempt behind which a second one can be started (second::can_start: not under SCONE_ONE_ATTEMPT,
  //       not under either variable of a second attempt, the executable found, and the input and the file of
  //       --objectives files that a second attempt reads again as this one read them: regular files, not replaced or
  //       written again since the command line was read, and read from their beginning by a reader that opens them
  //       now, so not a pipe);
  //   E3  the rule of the certificate, and no --eval-y;
  //   E4  --gap of 1e-30 or larger (under E3 the gap is the tolerance of the solve).  Below it the rounds of an entry
  //       of --work at a gap that it cannot improve take the multiplier of a constraint that is not active far below
  //       the central path, and the certificate can then fail on rows that are known to 2^-261 only where it holds on
  //       those of Gram-Schmidt: seen from 1e-38 down, not at 1e-36 or above.
  // In an eligible run the fast routine counts the entries of its triangular matrix that must be zero and are not, and
  // where that count is zero the rows are measured (src/pmp.hpp, "the larger limit"): both read and do not write.
  // Where --ortho auto keeps the exact products anyway (the scales within the first limit) nothing else happens.
  ortho.keep = ortho.mode == pmp::OrthoChoice::automatic && metric_rule && A.eval_y.empty() && A.gap >= 1e-30 && second::can_start();
  // The developer setting of the tests of this change (docs/DEVELOPING.md), read in an eligible run only.  1: an
  // attempt that has kept the exact products beyond their first limit returns exit status 1 where it would return 0
  // (below, at the end of attempt()), so that the second attempt can be tested on files that are solved.  count,
  // measure: the count, or the measure, of the first computation ends as it does without memory; count2, measure2: the
  // same in the second computation; giveup2: the second computation is taken as one that could not certify its result;
  // exit2: the program ends with exit status 1 right after the second computation, inside the change of variables, so
  // that the second attempt behind a first one that ends there can be tested.
  // Any other word ends the run: a test that asks for a fault and gets none would pass for the wrong reason.
  if (ortho.keep)
    if (const char* fault = getenv("SCONE_KEEP_FAULT")) {
      using Fault = pmp::OrthoChoice::Fault;
      ortho.fault = !strcmp(fault, "1") ? Fault::fault_exit : !strcmp(fault, "count") ? Fault::fault_count : !strcmp(fault, "measure") ? Fault::fault_measure
                    : !strcmp(fault, "count2") ? Fault::fault_count2 : !strcmp(fault, "measure2") ? Fault::fault_measure2
                    : !strcmp(fault, "giveup2") ? Fault::fault_giveup2 : !strcmp(fault, "exit2") ? Fault::fault_exit2 : Fault::no_fault;
      if (ortho.fault == Fault::no_fault) {
        fprintf(stderr, "bad value '%s' of the developer setting SCONE_KEEP_FAULT (1 | count | measure | count2 | measure2 | giveup2 | exit2)\n", fault);
        return 2;
      }
    }
  // [keep-beyond]
  // (remembered for a second attempt, before and after: what the reader of a matrix file took for bounding.  See "the second attempt".)
  second::first.enter(A.cone.empty() ? &P : nullptr);
  pmp::Preconditioned pre = pmp::precondition(P, A.verbose, ortho);   // [keep-beyond] (not const: a second computation, below, gives it another value)
  second::first.leave();
  // [keep-beyond]
  // ---- a second computation of the exact products, with 120 bits (an eligible run only) ----
  // The exact products of the first reading, with 72 bits after the binary point of their triangular matrix, lose no
  // zero and were measured, and the limit that follows does not reach the scales of the file, where the limit that a
  // measure gives at best does (pmp::precondition returned rows_again_wider, which it does only with ortho.keep).  The
  // exact products have overwritten the rows, so the file is read again, as the block below reads it for
  // Gram-Schmidt, and the change of variables is made again with 120 bits there.  Either those exact products are kept
  // beyond the first limit (their own count zero, the scales within the limit that their own measure gives), or the
  // function returns rows_again and the block below, which always followed a discarded result, takes over: a third
  // reading, and Gram-Schmidt.  What the first computation found is kept for the report (keep72, ...).
  HiProblem::Ortho::Keep keep72;                   // the first computation, with 72 bits, of a run that made a second one
  bool keep_twice = false;                         // this run made a second computation
  double keep72_seconds = 0, keep_read2 = 0;       // the seconds of the first change of variables, and of the second reading
  if (pre == pmp::Preconditioned::rows_again_wider) {
    keep_twice = true;
    keep72 = P.ortho.keep;
    keep72_seconds = P.ortho.seconds;
    const Apart apart72 = P.ortho.apart;   // (what the first limit finds on the rows of the first computation)
    const Scales scales72 = P.scales;      // (the scales of those rows: for the debug line of the block below, see there)
    debug_scales("exact products with 72 bits, before a second computation: ");
    // (said at once, as the block below says what it does)
    if (A.verbose)
      fprintf(stderr, "  on the rows of the exact products the scales of the file lie 2^%ld apart, beyond the limit of 2^%ld that was measured for them; "
              "reading the file again, for exact products with 120 bits after the binary point of their triangular matrix\n", keep72.spread, keep72.limit);
    const double t_again = omp_get_wtime();
    const long shape[] = {P.n, P.m, P.nblk, P.ptot, P.n_full};
    P = HiProblem();
    Hush::wider = 1;
    {
      Hush hush;
      read_problem(true);
    }
    Hush::wider = 0;
    if (P.n != shape[0] || P.m != shape[1] || P.nblk != shape[2] || P.ptot != shape[3] || P.n_full != shape[4]) {
      fprintf(stderr, "%s: the file is not what it was when it was first read\n", input.c_str());
      return 1;
    }
    keep_read2 = omp_get_wtime() - t_again;
    pmp::OrthoChoice wide = ortho;
    wide.wide = true;
    // (What the first computation and the two readings have freed goes back to the system in front of the second
    // computation, during which the memory of the whole run has its peak on the files that need one: the allocator of
    // glibc keeps freed memory otherwise.  Measured on a two-particle file with 64 threads: 80 MB of 4,504, in no
    // measurable time.  What remains of that peak is what the second computation itself holds.)
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
    // (remembered for the second attempt, while that call runs: a program that ends in there is followed by one)
    second::first.spread = keep72.spread;
    second::first.limit = keep72.limit;
    second::first.in_wider = true;
    modmat::pool_refused = second::refused;   // (where the routine of the exact products is refused memory in that call: see second::refused)
    pre = pmp::precondition(P, A.verbose, wide);
    modmat::pool_refused = nullptr;
    second::first.in_wider = false;
    if (pre == pmp::Preconditioned::rows_again) {
      // (Not kept.  The block below, which always followed a discarded result, names what stood apart on the rows of
      // the first computation, as it does in a run without a second one: its line of the report is then the line of
      // such a run but for the parenthesis.  Its reading is the third.)
      P.ortho.apart = apart72;
      P.scales = scales72;   // (and so does its line under SCONE_DEBUG, "exact products, discarded": the scales of the rows of the first computation)
      Hush::wider = 2;
    }
  }
  // What the computation found whose result the block below discards (an eligible run), for the report: the block
  // makes the problem anew.
  HiProblem::Ortho::Keep keep_last;
  if (ortho.keep && pre == pmp::Preconditioned::rows_again) keep_last = P.ortho.keep;
  // The texts of the report (each is printed only in the case that it describes).
  // B as it is printed: the bits of the bound of a measure, rounded down to one decimal, so that 2^-B is no smaller than
  // the bound; and kept between L + 3 and L + 3.9, L being the limit, which is the whole bits of the bound less 3 as
  // they were taken from its exponent (the logarithm behind mix_bits can be off in its last bits).
  auto keep_bits = [](const HiProblem::Ortho::Keep& K) {
    const double whole = (double)(K.limit + pmp::ORTHO_KEEP_MARGIN);
    return std::max(whole, std::min(whole + 0.9, std::floor((K.mix_bits - 1e-9) * 10.0) / 10.0));
  };
  // The record that the first limit names and what it found there, in the words of apart_text() without its verdict.
  // (The words of apart_text(a, true): a size of the rows that is taken against the unit of the solver's variables is
  // called that, on every file.)
  auto keep_who = [&](const Apart& a) {
    return (a.far.what == Apart::common ? std::string("the file as a whole") : place(a.far.block)) + ": " + apart_text(a, true).second;
  };
  // The spread of the scales on the rows of one computation, with the two measures that give it: the scale farthest on
  // each side of the unit of the solver's variables (pmp::scale_ends), the farther one first, each in the words that
  // apart_text() has for its measure.  The spread is the sum of the two exponents, which the sentence gives and which
  // those words name: a reader can add them up.  (Not what the first limit found on these rows, which can be one
  // measure alone, or two others: the first limit looks at single measures before it looks at the two ends.)
  auto keep_spread = [&](const HiProblem::Ortho::Keep& K) -> std::string {
    Apart a;
    const bool up = K.above.bits >= K.below.bits;
    a.far = up ? K.above : K.below;
    a.other = up ? K.below : K.above;
    if (a.far.what == Apart::nothing) return "2^" + std::to_string(K.spread) + " apart (no measure of the scales lies off the unit of the solver's variables)";
    return "2^" + std::to_string(K.spread) + " apart, 2^" + std::to_string(a.far.bits) + " on one side of the unit of the solver's variables and " +
           (a.other.what == Apart::nothing ? std::string("nothing") : "2^" + std::to_string(a.other.bits)) + " on the other (" + keep_who(a) + ")";
  };
  // The line under "preconditioning" of a run that keeps exact products beyond their first limit.
  auto keep_kept = [&]() -> std::string {
    const HiProblem::Ortho::Keep& K = P.ortho.keep;
    char buf[3200];
    if (!keep_twice)
      snprintf(buf, sizeof buf, "exact products kept beyond their first limit of 2^%ld: on their rows the scales of this file lie %s. A product of "
               "these rows with themselves in double-double (%.2f s) bounds how far their columns are from orthonormal by 2^-%.1f, which gives this run the "
               "limit 2^%ld (whole bits, less %ld).", Scales::FAST, keep_spread(K).c_str(), K.seconds, keep_bits(K), K.limit,
               pmp::ORTHO_KEEP_MARGIN);
    else
      snprintf(buf, sizeof buf, "exact products kept beyond their first limit of 2^%ld, from a second computation with %d bits after the binary point of their "
               "triangular matrix. With %d bits a product of their rows with themselves in double-double (%.2f s) bounded how far their columns are from "
               "orthonormal by 2^-%.1f, which gave the limit 2^%ld (whole bits, less %ld), and on those rows the scales of this file lay %s: "
               "that result, computed in %.2f s, was discarded and the file read a second time, in %.1f s. With %d bits the product (%.2f s) gives the bound "
               "2^-%.1f and the limit 2^%ld, and on these rows the scales lie %s.%s", Scales::FAST, K.t_bits, keep72.t_bits, keep72.seconds,
               keep_bits(keep72), keep72.limit, pmp::ORTHO_KEEP_MARGIN, keep_spread(keep72).c_str(), keep72_seconds, keep_read2, K.t_bits,
               K.seconds, keep_bits(K), K.limit, keep_spread(K).c_str(),
               // (The first limit of this line is the one that the rows of the first computation exceed: a second
               // computation is made only where they do, and its result is kept whatever the first limit finds on its
               // own rows (src/pmp.hpp).  Where it finds nothing there, the line says on which rows "beyond" holds.)
               K.by_default.far.what == Apart::nothing
                   ? " (It is on the rows of the first computation that the scales lie beyond the first limit; on those of the second they lie within it.)" : "");
    return buf;
  };
  // The parenthesis of the line "Gram-Schmidt because ..." in an eligible run whose exact products are discarded, in
  // the place of the one that always stood there; empty where that one says all that is true of the run (the count
  // found no memory, the measure gave no bound, or the bound gives no limit beyond the first).
  auto keep_discarded = [&](const double t_discarded, const double t_read) -> std::string {
    const HiProblem::Ortho::Keep& K = keep_last;
    char buf[3600];
    if (!keep_twice) {
      if (!K.eligible) return "";
      if (K.zeros_lost > 0) {
        snprintf(buf, sizeof buf, ". (The exact products are kept while the scales of a file lie within 2^%ld of each other. A larger limit is not measured for "
                 "this file: %ld of the %ld entries of their triangular matrix that the zeros of the rows of the file alone show to be zero in exact arithmetic "
                 "came out different from zero (counted in %.3f s), and each of them adds numbers to the rows in places where those of Gram-Schmidt hold exact "
                 "zeros, which costs time in the stages of multiple precision. Their result, computed in %.2f s, was discarded and the file read a second time, "
                 "in %.1f s.)", Scales::FAST,
                 K.zeros_lost, K.zeros_must, K.zeros_seconds, t_discarded, t_read);
        return buf;
      }
      if (!K.measured || K.limit <= Scales::FAST) return "";
      // (Why no second computation was made: a scale that the whole file shows stands apart, which is compared with the
      // first limit whatever was measured; or the scales lie beyond what a second computation could reach.)
      const std::string no_second = K.by_default.far.what == Apart::common
          ? "A scale that the whole file shows is compared with 2^40 whatever that limit is, and for that reason no second computation of the exact products, with " +
            std::to_string(24 * pmp::ORTHO_KEEP_WIDE_DIGITS) + " bits after the binary point of their triangular matrix, is made."
          : "A second computation of the exact products, with " + std::to_string(24 * pmp::ORTHO_KEEP_WIDE_DIGITS) + " bits after the binary point of their triangular "
            "matrix, is made only while the scales lie within 2^" + std::to_string(K.wide_limit - 1) + ".";
      snprintf(buf, sizeof buf, ". (In this run the exact products are kept while the scales of a file lie within 2^%ld: whole bits, less %ld, of the bound "
               "2^-%.1f that a product of their rows with themselves in double-double gave in %.2f s. On these rows the scales lie %s. %s Their result, "
               "computed in %.2f s, was discarded and the file read a second time, in %.1f s.)", K.limit, pmp::ORTHO_KEEP_MARGIN,
               keep_bits(K), K.seconds, keep_spread(K).c_str(), no_second.c_str(), t_discarded, t_read);
      return buf;
    }
    std::string second;
    if (!K.eligible) second = "they gave no result: " + K.gave_up + ".";
    else if (K.zeros_lost > 0)
      second = std::to_string(K.zeros_lost) + " of the " + std::to_string(K.zeros_must) + " entries of that matrix that the zeros of the rows of the file alone show to be "
               "zero in exact arithmetic came out different from zero, and no limit is measured for such a result.";
    else if (K.zeros_lost < 0)
      second = "there was no memory to count the entries of that matrix that the zeros of the rows of the file alone show to be zero in exact arithmetic, and no limit "
               "is measured without that count.";
    else if (!K.measured) second = "the product of their rows with themselves in double-double gave no bound, and with it no limit.";
    else
      second = "the limit is 2^" + std::to_string(K.limit) + " and the scales lie " + keep_spread(K) + "." +
               (K.by_default.far.what == Apart::common ? " A scale that the whole file shows is compared with 2^40 whatever that limit is." : "");
    snprintf(buf, sizeof buf, ". (In this run the exact products were computed twice. With %d bits after the binary point of their triangular matrix (%.2f s) the "
             "limit was 2^%ld and on their rows the scales lay %s. With %d bits (%.2f s, after a second reading of the file in %.1f s) %s Neither "
             "computation is used: the file was read a third time, in %.1f s.)", keep72.t_bits, keep72_seconds, keep72.limit, keep_spread(keep72).c_str(),
             24 * pmp::ORTHO_KEEP_WIDE_DIGITS, t_discarded, keep_read2, second.c_str(), t_read);
    return buf;
  };
  // [keep-beyond]
  if (pre == pmp::Preconditioned::out_of_reach) {
    // (The second line of defence, behind the range that the native format documents for the numbers of a file, and
    // the only one for a matrix file and for what a reader makes of two numbers.  The message says what this test
    // found, and leaves the range of the format to the reader and to the README.)
    const bool objective = P.reach_block < 0;
    fprintf(stderr, "%s, %s: a number of %s%s has the size 2^%ld (about 1e%+.0f), beyond 2^+-%ld (about 1e+-150000000): the solver forms "
            "products of two numbers of a file, and these must stay inside the range of its arithmetic. Write the file in other units.\n",
            input.c_str(), objective ? (A.cone.empty() ? "objective" : "line 3") : place(P.reach_block).c_str(),
            objective ? "the objective" : A.cone.empty() ? "this block" : "this record", P.n_full ? ", once the equalities are imposed," : "",
            P.reach_exp, ((double)P.reach_exp + 0.5) * 0.30102999566398120, pmp::REACH_BITS);
    return 1;
  }
  if (pre == pmp::Preconditioned::rows_again) {
    // The exact products were computed, and the scales of the file turn out to be beyond what they are safe for (the
    // second rule of the route, src/pmp.hpp): Gram-Schmidt takes over, on the rows of the file.  The exact products
    // have overwritten those, and no second copy was kept (it would be 1.8 GB more at the peak of the largest
    // instance), so the file is read again: the same file, hence the same problem, and nothing is said twice.
    const std::pair<std::string, std::string> apart = apart_text(P.ortho.apart);
    const std::string why = apart.first + " for the exact products modulo primes: " + apart.second;
    const double t_discarded = P.ortho.seconds, t_again = omp_get_wtime();
    const std::string developer = P.ortho.developer;   // (the settings under which the discarded products ran: the report still names them)
    debug_scales("exact products, discarded: ");
    // (said at once: Gram-Schmidt may take minutes)
    if (A.verbose) fprintf(stderr, "  %s; reading the file again, for modified Gram-Schmidt at %ld bits\n", why.c_str(), A.prec);
    const long shape[] = {P.n, P.m, P.nblk, P.ptot, P.n_full};
    P = HiProblem();
    {
      Hush hush;
      read_problem(true);
    }
    if (P.n != shape[0] || P.m != shape[1] || P.nblk != shape[2] || P.ptot != shape[3] || P.n_full != shape[4]) {
      fprintf(stderr, "%s: the file is not what it was when it was first read\n", input.c_str());
      return 1;
    }
    const double t_read = omp_get_wtime() - t_again;
    pmp::OrthoChoice gs = ortho;
    gs.mode = pmp::OrthoChoice::gs;
    if (pmp::precondition(P, A.verbose, gs) != pmp::Preconditioned::done) {
      fprintf(stderr, "%s: the file is not what it was when it was first read\n", input.c_str());
      return 1;
    }
    char buf[320];
    snprintf(buf, sizeof buf, ". (The exact products are kept while the scales of a file lie within 2^%ld of each other; their result, computed "
             "in %.2f s, was discarded and the file read a second time, in %.1f s.)", Scales::FAST, t_discarded, t_read);
    P.ortho.why_gs = why + buf;
    // [keep-beyond] (An eligible run: the parenthesis says what was counted and measured on the exact products that
    // were discarded, where that is more than the words above say; after a second computation it speaks of both, and
    // of the three readings.)
    if (ortho.keep) {
      const std::string said = keep_discarded(t_discarded, t_read);
      if (!said.empty()) P.ortho.why_gs = why + said;
    }
    // [keep-beyond]
    P.ortho.developer = developer;
  }
  // [keep-beyond] (Remembered for the second attempt: this attempt goes on with exact products that it has kept beyond
  // their first limit.  P.ortho.beyond is set in an eligible run only.)
  if (P.ortho.beyond) {
    second::first.kept = P.ortho.beyond;
    second::first.spread = P.ortho.keep.spread;
    second::first.limit = P.ortho.keep.limit;
  }
  if (keep_twice) Hush::wider = 0;
  // [keep-beyond]
  // Constraints written at scales too far apart for one common factor (see Scales in src/pmp.hpp):
  // what is wrong and where, for a refusal (beyond the range of the iteration) or as the likely
  // reason of a failure (within it; `margin` is how far apart counts).  Empty if there is nothing to say.
  auto scale_trouble = [&](long margin) -> std::string {
    const Scales& sc = P.scales;
    const bool small = sc.weak_block >= 0 && sc.weak < -margin, large = sc.weak_block >= 0 && sc.strong > margin;
    const bool loose = sc.loose_block >= 0 && sc.loose < -margin;   // (a direction that only rows through the origin see at a larger size)
    if (!small && !large && !loose) return "";
    std::string t = small || large ? place(small ? sc.weak_block : sc.strong_block) + ": in the variables of the solver the rows of this constraint are 2^" +
                                     std::to_string(small ? sc.weak : sc.strong) + " times the size of its constants" +
                                     (small ? ", and no other constraint sees their direction at a larger size." : ".")
                                   : place(sc.loose_block) + ": in the variables of the solver the rows of this constraint are 2^" + std::to_string(sc.loose) +
                                     " times the size of its constants along one direction, and no other constraint that has constants bounds that "
                                     "direction more closely: a row through the origin sees it, and does not say where it ends.";
    if (sc.have && sc.lo_block != sc.hi_block)
      t += " The constants of the constraints of this file stand to their rows in ratios from 2^" + std::to_string(sc.lo) + " (" +
           place(sc.lo_block) + ") to 2^" + std::to_string(sc.hi) + " (" + place(sc.hi_block) + "): no factor common to all variables removes that.";
    return t;
  };
  {
    const Scales& sc = P.scales;
    if (sc.shift)
      printf("  a scale common to all constraints is removed: the solver's variables are divided by 2^%ld (1e%.0f).\n"
             "    Before, every %s was at least 2^%ld times the %s it stands next to.\n", sc.shift, (double)sc.shift * 0.30103,
             sc.shift > 0 ? "constant" : "row", labs(sc.shift), sc.shift > 0 ? "row" : "constant");
    debug_scales("");
    if (sc.out_of_range()) {
      // Left alone, this ends in "no starting point could be computed", or in an iteration that does not move.
      fprintf(stderr, "%s, %s Numbers of that size are outside the range of the iteration, which carries the exponents of a double. "
              "Write the constraints in comparable units.\n", input.c_str(), scale_trouble(Scales::RANGE).c_str());
      return 1;
    }
  }
  // P.radius: an upper bound on the distance between two feasible points in the new variables.  It
  // exists when the metric is built from norm-bounded blocks alone and they see every direction.
  if (!A.cone.empty()) P.radius = (A.metric != "all" && P.nblk_metric > 0 && P.n_null_dirs == 0) ? P.native_diam : 0;
  const double T2 = omp_get_wtime();
  debug_memory("the change of variables is done");
  {
    char route[96];
    if (P.ortho.fast) snprintf(route, sizeof route, "exact products modulo primes");
    else snprintf(route, sizeof route, "Gram-Schmidt at %ld bits", A.prec);
    printf("  preconditioning: %.1f s (change of variables by %s: %.2f s); metric from %ld bounding blocks (%ld rows); "
           "cancellation depth of the basis ~ 2^%.0f (1e%.0f)\n",
           T2 - T1, route, P.ortho.seconds, P.nblk_metric, P.m_metric, P.cond_estimate, P.cond_estimate * 0.30103);
    if (!P.ortho.fast && !P.ortho.why_gs.empty()) printf("    Gram-Schmidt because %s\n", P.ortho.why_gs.c_str());
    // [keep-beyond] (a run that keeps exact products beyond their first limit says so, with the spread, the bound of the measure and the limit)
    if (P.ortho.beyond) printf("    %s\n", keep_kept().c_str());
    if (!P.ortho.developer.empty()) printf("  NOTE: %s\n", P.ortho.developer.c_str());
    // [keep-beyond] (the developer setting of the tests of that change, in an eligible run: it has its note here, like those of the exact products)
    if (ortho.fault != pmp::OrthoChoice::no_fault) {
      using Fault = pmp::OrthoChoice::Fault;
      const char* const does =
          ortho.fault == Fault::fault_exit ? "an attempt that has kept the exact products of the change of variables beyond their first limit returns exit status 1 "
                                             "where it would return 0"
          : ortho.fault == Fault::fault_count ? "in the first computation of the exact products of the change of variables the count of the entries of their triangular "
                                                "matrix that must be zero ends as it does without memory"
          : ortho.fault == Fault::fault_measure ? "in the first computation of the exact products of the change of variables the product of their rows with themselves "
                                                  "in double-double ends as it does without memory"
          : ortho.fault == Fault::fault_count2 ? "in a second computation of the exact products of the change of variables the count of the entries of their triangular "
                                                 "matrix that must be zero ends as it does without memory"
          : ortho.fault == Fault::fault_measure2 ? "in a second computation of the exact products of the change of variables the product of their rows with themselves "
                                                   "in double-double ends as it does without memory"
          : ortho.fault == Fault::fault_exit2 ? "an attempt ends with exit status 1 in the change of variables, right after a second computation of the exact products"
                                              : "a second computation of the exact products of the change of variables is taken as one that could not certify its result";
      const char* const value = getenv("SCONE_KEEP_FAULT");
      printf("  NOTE: the developer setting SCONE_KEEP_FAULT is in force (environment: SCONE_KEEP_FAULT=%s): %s: this run is not the solver as the README "
             "describes it\n", value ? value : "", does);
    }
    // [keep-beyond]
    if (P.ortho.fast && P.ortho.apart.far.what != Apart::nothing) {
      const std::pair<std::string, std::string> apart = apart_text(P.ortho.apart);
      printf("  NOTE: the scales of this file are beyond what the exact products modulo primes are safe for, and --ortho fast keeps their result\n"
             "    all the same: %s, %s.\n    With --ortho auto, the default, Gram-Schmidt computes the change of variables of such a file.\n",
             apart.first.c_str(), apart.second.c_str());
    }
  }
  if (P.n_null_dirs)
    printf("  %ld directions are not seen by those blocks at all: the feasible set is unbounded along them\n", P.n_null_dirs);
  if (P.cond_estimate > 0.6 * (double)A.prec)
    printf("  WARNING: the cancellation depth is more than 60%% of --prec; raise --prec\n");

  // ---- the blocks of the solver's own data at a point of its variables ------------------------------
  // S_j = c_j + B_j u_j with u = Q yt: the blocks as the solver holds them, after reduction, change of
  // variables and scaling.  The data are taken as they are.  What is evaluated from them carries a bound
  // on the rounding of the evaluation, so that the sign of a block is decided where the bound allows it
  // (pmp::block_sign) and is not announced where rounding decides it.
  struct RowsAt {
    std::vector<Mp> u;       // u = Q yt
    std::vector<long> err;   // u[i] is off by less than 2^err[i]; LONG_MIN: it is exact
  };
  auto rows_at = [&](const std::vector<Mp>& yt) {
    const long m = P.m;
    RowsAt R;
    R.u.resize(m);
    R.err.assign(m, LONG_MIN);
    // A row is the sum of n terms, each below 2^top: a product is rounded by less than 2^(top - prec), a
    // partial sum, which is below n 2^top, by less than n 2^(top - prec); n (n + 2) 2^(top - prec) bounds
    // the whole, second order included.
    std::vector<long> top(m, LONG_MIN);
    std::vector<char> rounded(m, 0);
    const long prec = (long)Mp::prec;
    long spread = 0;
    while ((1L << spread) < (long)P.n * (P.n + 2)) ++spread;
#pragma omp parallel
    {
      Mp t;
#pragma omp for schedule(static)
      for (long i0 = 0; i0 < m; i0 += 256) {
        const long len = std::min<long>(256, m - i0);
        for (int k = 0; k < P.n; ++k) {
          const Mp* col = &P.Q[(size_t)k * m + i0];
          for (long i = i0; i < i0 + len; ++i) {
            const int r1 = mpfr_mul(t.v, yt[k].v, col[i - i0].v, MPFR_RNDN);
            const int r2 = mpfr_add(R.u[i].v, R.u[i].v, t.v, MPFR_RNDN);
            if (mpfr_regular_p(t.v) && (long)mpfr_get_exp(t.v) > top[i]) top[i] = (long)mpfr_get_exp(t.v);
            if (r1 | r2) rounded[i] = 1;
          }
        }
        for (long i = i0; i < i0 + len; ++i)
          if (rounded[i]) R.err[i] = top[i] - prec + spread;
      }
    }
    return R;
  };
  // block j at that point: its entries, packed, and a bound on the error of each
  // (constant = false: without the constants of the block, that is (A v)_j for the vector v of R)
  auto block_at = [&](const RowsAt& R, long j, std::vector<Mp>& val, std::vector<Mp>& err, bool constant = true) {
    const int p = pdim(P.d[j]), r = P.r[j];
    val.assign(p, Mp());
    err.assign(p, Mp());
    Mp t, mag, w;
    for (int a = 0; a < p; ++a) {
      Mp& acc = val[a];
      if (constant) acc = P.c[P.offS[j] + a];
      int rounded = 0;
      mpfr_abs(mag.v, acc.v, MPFR_RNDU);
      for (int q = 0; q < r; ++q) {
        const Mp& coef = P.B[P.offB[j] + a * r + q];
        const long row = P.offR[j] + q;
        rounded |= mpfr_mul(t.v, coef.v, R.u[row].v, MPFR_RNDN);
        rounded |= mpfr_add(acc.v, acc.v, t.v, MPFR_RNDN);
        mpfr_abs(t.v, t.v, MPFR_RNDU);
        mpfr_add(mag.v, mag.v, t.v, MPFR_RNDU);
        if (R.err[row] != LONG_MIN && !mpfr_zero_p(coef.v)) {   // what the error of u[row] does to this entry
          mpfr_abs(w.v, coef.v, MPFR_RNDU);
          mpfr_mul_2si(w.v, w.v, R.err[row], MPFR_RNDU);
          mpfr_add(err[a].v, err[a].v, w.v, MPFR_RNDU);
        }
      }
      if (rounded) {   // r products and r sums of this entry: less than (r + 2) 2^-prec of the size of its terms
        mpfr_mul_ui(w.v, mag.v, (unsigned long)r + 2, MPFR_RNDU);
        mpfr_mul_2si(w.v, w.v, -(long)std::min(mpfr_get_prec(acc.v), mpfr_get_prec(t.v)), MPFR_RNDU);
        mpfr_add(err[a].v, err[a].v, w.v, MPFR_RNDU);
      }
    }
  };

  if (!A.eval_y.empty()) {
    std::vector<Mp> yo(P.n);
    for (int k = 0; k < P.n; ++k) yo[k] = eval_yfile[P.n_full ? P.efree[k] : k];   // the eliminated variables follow from these
    const std::vector<Mp> yt = pmp::to_solver(P, yo);
    // (the objective as the solver holds it, at this y, with a bound on what it can differ by from the objective of
    // the file there: the rounding of its n products and sums, and what the reader knows of the numbers it has reduced)
    Mp nn(0), obj = P.obj_const, obj_err = mag_mp(P.obj_const_err);
    {
      Mp terms = abs(P.obj_const), t;
      for (int k = 0; k < P.n; ++k) {
        nn += yt[k] * yt[k];
        t = P.b[k] * yo[k];
        obj += t;
        mpfr_abs(t.v, t.v, MPFR_RNDU);
        mpfr_add(terms.v, terms.v, t.v, MPFR_RNDU);
        if (k < (int)P.b_err.size()) {
          mpfr_abs(t.v, yo[k].v, MPFR_RNDU);
          mpfr_mul(t.v, t.v, mag_mp(P.b_err[k]).v, MPFR_RNDU);
          mpfr_add(obj_err.v, obj_err.v, t.v, MPFR_RNDU);
        }
      }
      mpfr_mul_ui(terms.v, terms.v, (unsigned long)P.n + 6, MPFR_RNDU);
      mpfr_mul_2si(terms.v, terms.v, 1 - (long)Mp::prec, MPFR_RNDU);
      mpfr_add(obj_err.v, obj_err.v, terms.v, MPFR_RNDU);
    }
    // (sizes are sorted and printed as MPFR numbers: a y of size 1e-600 is not zero)
    std::vector<Mp> ay(P.n);
    for (int k = 0; k < P.n; ++k) ay[k] = abs(yt[k]);
    std::sort(ay.begin(), ay.end());
    printf("  objective %s%s\n  |y| in the preconditioned variables: 2-norm %s, largest component %s, median %s\n",
           known_text(obj, obj_err, 25, A.prec).c_str(), eval_moved ? " (at that other point)" : "", mp_str(sqrt(nn), 5).c_str(), mp_str(ay.back(), 4).c_str(),
           mp_str(ay[P.n / 2], 4).c_str());
    {   // the blocks as the solver holds them, at this y: the sign of each, and its slack on its own scale
      const RowsAt rows = rows_at(yt);
      long nbad = 0, nundecided = 0, wj = -1;
      Mp rel, worst;
      std::vector<Mp> sj, se;
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j];
        block_at(rows, j, sj, se);
        const int sign = pmp::block_sign(d, sj.data(), se.data(), &rel);
        if (sign < 0 && ++nbad <= 8)
          printf("    %s of the file (size %d) is not positive semidefinite: the entry that decides it, relative to the largest diagonal entry, is %s\n",
                 place(j).c_str(), d, mp_str(rel, 4).c_str());
        if (sign == 0 && ++nundecided <= 8)
          printf("    %s of the file (size %d): %ld bits do not decide its sign (smallest pivot relative to the largest diagonal entry %s)\n",
                 place(j).c_str(), d, A.prec, mp_str(rel, 4).c_str());
        if (wj < 0 || rel < worst) { worst = rel; wj = j; }
      }
      printf("  in the solver's own representation: %ld of %ld blocks not positive semidefinite", nbad, P.nblk);
      if (nundecided) printf(", and %ld bits do not decide the sign of %ld more", A.prec, nundecided);
      printf("; smallest pivot of a block relative to its largest diagonal entry %s (%s of the file, size %d)\n",
             wj >= 0 ? mp_str(worst, 4).c_str() : "none", wj >= 0 ? place(wj).c_str() : "no block", wj >= 0 ? P.d[wj] : 0);
    }
    return eval_verdict();
  }

  // ---- precision ladder ------------------------------------------------------------
  std::vector<std::unique_ptr<StageBase>> stages(ladder.size());
  auto stage = [&](size_t i) -> StageBase& {
    if (stages.size() < ladder.size()) stages.resize(ladder.size());   // (the driver may have added an entry: see where a path ends)
    if (!stages[i]) {
      debug_memory("before an entry of --work is set up");
      stages[i] = make_stage(ladder[i], rungs[i], P, A.prec);
      debug_memory(("the entry is set up: " + ladder[i]).c_str());
    }
    return *stages[i];
  };
  auto options = [&](const StageBase& sg, const std::string& tag) {
    IpmOptions opt;
    opt.maxit = A.maxit;
    opt.verbose = A.verbose;
    opt.kappa = A.kappa;
    opt.gap_tol = std::max(A.gap, sg.gap_floor);
    opt.feas_tol = std::max(A.feas, sg.feas_floor);
    opt.tag = tag.c_str();
    opt.rho0 = A.rho;
    opt.lin_tol = std::min(1e-24, 1e-12 * A.gap);
    opt.radius = P.radius;
    opt.schur_tiles = A.schur == "tiles";
    opt.gap_metric = metric_rule;
    // (developer: the rho at which an entry of --work offers a point to the certificate.  It moves that offer only: the
    // limit of the certificate is a constant of this file, CERT_ETA_MAX, which no setting reaches.)
    if (getenv("SCONE_GAP_RHO")) opt.rho_max = atof(getenv("SCONE_GAP_RHO"));
    // [sdpb-out]
    opt.iterations = A.sdpb.log();
    // [sdpb-out]
    opt.qr_fast = A.qr == "fast";
    opt.qr_fault = qr_fault;
    opt.qr_debug = getenv("SCONE_DEBUG") != nullptr;
    if (getenv("SCONE_INIT_S")) opt.init_s = atof(getenv("SCONE_INIT_S"));
    if (getenv("SCONE_SINGLE")) opt.single_step = atoi(getenv("SCONE_SINGLE")) != 0;
    if (getenv("SCONE_STALL")) opt.stall_iters = atoi(getenv("SCONE_STALL"));
    return opt;
  };

  // r = A^T x + b at high precision, in the preconditioned variables (b of unit length), in two steps: what the
  // multipliers put on the rows, w = B^T G x, and the rows transposed times that, Q^T w.  (The second is the costly
  // one, a product of all rows with a vector.  Its time follows the bits of the entries of w: the rule "metric"
  // calls it with entries cut to the bits that matter.)
  auto row_weights = [&](const std::vector<Mp>& xv) {
    std::vector<Mp> wv(P.m);
#pragma omp parallel for schedule(static)
    for (long j = 0; j < P.nblk; ++j) {
      const int d = P.d[j], r = P.r[j];
      for (int q = 0; q < r; ++q) {   // w = B^T G x
        Mp acc(0);
        for (int i2 = 0; i2 < d; ++i2)
          for (int k2 = 0; k2 <= i2; ++k2) {
            Mp t = P.B[P.offB[j] + pk(i2, k2) * r + q] * xv[P.offS[j] + pk(i2, k2)];
            acc += t;
            if (i2 != k2) acc += t;
          }
        wv[P.offR[j] + q] = acc;
      }
    }
    return wv;
  };
  auto rows_transposed = [&](const std::vector<Mp>& wv) {
    std::vector<Mp> g(P.n);
#pragma omp parallel for schedule(static)
    for (int k = 0; k < P.n; ++k) g[k] = dot_k(&P.Q[(size_t)k * P.m], wv.data(), P.m);
    return g;
  };
  auto multiplier_residual = [&](const std::vector<Mp>& xv, const std::vector<Mp>& bsc) {
    const std::vector<Mp> wv = row_weights(xv);
    std::vector<Mp> rv = rows_transposed(wv);
    for (int k = 0; k < P.n; ++k) rv[k] = rv[k] + bsc[k];
    return rv;
  };
  auto max_abs = [](const std::vector<Mp>& v) {
    Mp top(0);
    for (const Mp& x : v) { const Mp a = abs(x); if (a > top) top = a; }
    return top;
  };
  // Without a bound on the size of the feasible set the residual term of the gap rests on an
  // estimated distance, and the residual has a tolerance of its own (see Ipm::run).
  const Mp feas_tol(A.feas), gap_tol(A.gap);   // (compared with MPFR numbers as MPFR numbers)
  // ---- the certificate ------------------------------------------------------------------------------------------------
  // What decides that a run ends as solved (exit status 0).  Everything is evaluated here, at --prec bits, from the
  // data as the solver holds them at that precision (P.Q, P.B, P.c: binary numbers, known exactly), with a bound on
  // the rounding of every evaluation; nothing is taken from the iteration but the point y and the multipliers x.
  //
  // THE THEOREM (docs/CERTIFICATE.md states it, with what it proves and what it does not).  Write the
  // problem as  maximise b.y  subject to  s = c + A y in K,  K a product of cones of positive semidefinite matrices,
  // with the trace product x.s on the blocks and A^T its adjoint.  Let y be feasible, let xh be multipliers with
  // every block positive definite, and put
  //     e     = A^T xh + b                       what the multipliers miss of their equation,
  //     lam   = a lower bound on the smallest eigenvalue of every block of xh,
  //     sigma = a lower bound on the smallest singular value of the rows:  ||A u|| >= sigma |u| for every u,
  //     eta   = |e| / (sigma lam).
  // Then for EVERY feasible y*, with s* = c + A y* and d = y* - y:
  //     b.d = e.d - xh.(A d) = e.d + xh.s - xh.s*                                             (an identity)
  //     |d| <= ||A d|| / sigma <= |d|_M / (sigma lam) <= (xh.s + xh.s*) / (sigma lam)          (M = A^T (xh (x) xh) A;
  //            |d|_M^2 = sum_j |xh_j^1/2 (A d)_j xh_j^1/2|^2 >= lam^2 ||A d||^2, and block by block the matrix inside
  //            is the difference of two positive semidefinite ones with traces xh_j.s*_j and xh_j.s_j)
  //     b.d <= (1 + eta) xh.s - (1 - eta) xh.s*  <=  (1 + eta) xh.s      as soon as eta <= 1,  since xh.s* >= 0.
  // No distance to the optimum, no size of the feasible set and no assumption on it enters.  eta <= 1 for one xh
  // proves that the objective is bounded; a problem whose objective grows without bound cannot pass, and neither can
  // one with a direction of the feasible set along which the objective is constant (there eta >= 1 for every xh
  // inside the cone: no wrong answer, no answer).
  //
  // HOW IT IS USED.  The run ends as solved only if (a) the y that is written satisfies every constraint of the
  // FILE (the final check: cone::verify or pmp::verify, which read the file again and use nothing of the solver's),
  // and (b) this certificate holds with eta <= CERT_ETA_MAX = 1/2 and its upper bound
  //     b.y + (1 + eta) xh.s + allowances
  // is within the gap asked.  The theorem needs eta <= 1: the factor two is a margin.  It covers what the
  // allowances below do not name one by one (the rounding at --prec bits of the operations that bring the blocks
  // to unit size, of relative size 2^-prec times the condition of a block; the rounding of the y that is written
  // against the point of the solver's variables at which the slacks are evaluated here).  No setting moves it.
  //   xh     the multipliers of the iteration, or those corrected for what they miss: xh = x - x (A v) x block by
  //          block, with v an approximate solution of M v = r refined against the rows at --prec bits (below).
  //          Every xh_j is a set of numbers computed here, each with a bound on its rounding (CertEval, xe).
  //   lam    per block a floor under the eigenvalues of scale_j xh_j scale_j inside those bounds (pmp::eig_floor: an
  //          elimination in balls of X - tau; it gives no floor when tau is not well above the rounding of the
  //          elimination, and then there is no certificate).  scale_j: the frame of sigma, next.
  //   sigma  In the frame in which the change of variables leaves the rows orthonormal (HiProblem::frame, "frame 0":
  //          the blocks before they are brought to unit size, S_j = D_j S0_j D_j): sigma^2 >= wmin (1 - dev), wmin
  //          from the layout of the blocks and dev from Gershgorin's circles on Q^T Q - 1, less what the rows of
  //          the file can differ from the rows that are held (cert_sigma).  The multipliers go to that frame as
  //          D_j xh_j D_j; xh.s and A^T xh are the same numbers in both frames, so e and the complementarity are
  //          evaluated on the data as they are held.  If that frame does not exist (Gram-Schmidt with directions
  //          that the rows of its inner product do not see), sigma comes from a factorisation of the Gram matrix
  //          of the rows as the entry of --work holds them (Ipm::rows_floor), and the scales are 1.
  //   |e|    the 2-norm of A^T xh + b evaluated from the rows at --prec bits, PLUS: a bound on the rounding of that
  //          evaluation (allow: every term at most the largest entry of its row times the row weight, m + 2
  //          roundings; and the uncertainty of the row weights, which carry the bounds of xh); what the rows that
  //          are held can differ from the rows of the file, sum_i row_err_i |w_i| (data: HiProblem::row_err, from
  //          the error bound of the routine that made the change of variables); and what rounding has done to the
  //          objective vector in the solver's variables (pmp::objective_rounding).
  //   xh.s   evaluated with the bounds of xh and of the slacks S_j(y) (block_at), plus the same row bounds times |y|.
  // The statement is about the constraints of the file in this sense: y is checked against the file itself; the rows
  // that are held are those of the file in the solver's variables up to row_err, which is counted in |e|, in sigma
  // and in xh.s; equalities are eliminated by the reader in fractions and its rounded rows carry the bound of that
  // elimination; a matrix file has its normalisation substituted by the reader in the same way.
  const double CERT_ETA_MAX = 0.5;    // the largest eta with which a run ends as solved (the theorem holds up to 1)
  const double CERT_ETA_GOAL = 1e-3;  // the correction of the multipliers goes on until eta is below this, if it can
  struct Certificate {
    long nviol = 0, nxbad = 0;                 // blocks S_j(y), and multipliers x_j of the iteration, that are not positive semidefinite
    long nundecided = 0, nxundecided = 0;      // and those of which the precision does not decide the sign
    Mp rnorm, rmax, ynorm, dobj, slack0;       // |A^T x + b| of the multipliers of the iteration (2-norm, largest entry); |y|; b.y; beta x.s
    // What the objective of the file, at the y that is written, can differ by from dobj as it is evaluated (the objective
    // vector that is held against that of the file, times |y|; the rounding of the products of b.y; the constant; the
    // rounding of the y that is written), and dobj less that, rounded downwards: the number that the report prints as
    // "b.y" and out.txt holds as dualObjective.  Where y satisfies every constraint it is a bound from below on the optimum.
    Mp dobj_allow, dlow;
    Mp allow_objective;                        // of dobj_allow: what the reader and the change of variables leave open of the objective itself
    Mp allow_rows, allow_rows_in;              // of bound_allow: the rows held against the rows of the file, times |y|; and of that, what the reader handed on
    bool flat = false;                         // the objective does not depend on y: every feasible point is optimal, and no multipliers are needed
    bool evaluated = false;                    // the numbers of the certifying multipliers below exist
    bool factor = false;                       // the entry of --work formed and factorised M
    int solves = 0;                            // correction solves, each followed by two products of all rows with a short vector
    int moves = 0;                             // times the multipliers were moved before the correction that is reported (see `certificate`)
    long nhbad = 0, nhundecided = 0;           // certifying multipliers outside the cone, and without a floor under their eigenvalues
    Mp rho_v;                                  // the size of the correction that was applied, in the metric of the multipliers of the iteration
    Mp e_norm, e_all;                          // |e| as computed, and with all its allowances
    Mp e_round, e_rows, e_obj;                 // the three allowances: rounding of the evaluation, rows held against rows of the file, objective vector
    Mp e_rows_in;                              // of e_rows: what the reader of the file handed on (its eliminations, a block reduction), without the change of variables
    Mp lam;                                    // the floor under the eigenvalues of the certifying multipliers (zero: none)
    long lam_block = -1;
    Mp sigma;                                  // the floor under the singular values of the rows (zero: none)
    bool frame0 = false;                       // sigma is that of the frame of the change of variables
    Mp eta;                                    // |e| / (sigma lam), rounded upwards (infinite: not established)
    // eta is |e| / mu: mu a floor under the metric of the multipliers with every block at its own smallest eigenvalue
    // (see `weighted_mu`), which is at least sigma lam and can be far above it
    bool weighted = false;
    Mp mu;
    bool ok = false;                           // eta <= CERT_ETA_MAX with everything established: pobj is an upper bound on the optimum
    // the upper bound and its parts, in units of the objective: slack_term = beta xh.s, resid_term = the rest (eta xh.s and the allowances)
    // bound_allow: what of the distance between the two bounds is allowance (of b.y, on both sides, and of xh.s)
    Mp pobj, gap, slack_term, resid_term, bound_allow;
    // (rule "distance" only: the distance of its estimate)
    Mp dist;
    double seconds = 0;                        // what the part after the feasibility of y took
  };
  auto up_add = [](const Mp& a, const Mp& b) { Mp r; mpfr_add(r.v, a.v, b.v, MPFR_RNDU); return r; };
  auto up_mul = [](const Mp& a, const Mp& b) { Mp r; mpfr_mul(r.v, a.v, b.v, MPFR_RNDU); return r; };
  // row i of Q has no entry of size 2^row_top[i] or more (found when first needed; LONG_MIN: the row is zero), and
  // q_top is the largest of these
  std::vector<long> row_top;
  long q_top = LONG_MIN;
  auto rows_top = [&]() {
    if (row_top.empty()) {
      row_top.assign(P.m, LONG_MIN);
#pragma omp parallel for schedule(static)
      for (long i = 0; i < P.m; ++i)
        for (int k = 0; k < P.n; ++k) {
          const Mp& q = P.Q[(size_t)k * P.m + i];
          if (mpfr_regular_p(q.v) && (long)mpfr_get_exp(q.v) > row_top[i]) row_top[i] = (long)mpfr_get_exp(q.v);
        }
      q_top = LONG_MIN + 1;
      for (long i = 0; i < P.m; ++i) q_top = std::max(q_top, row_top[i]);
    }
    return q_top;
  };
  // sigma, once for the problem (see the comment above and HiProblem::frame).  What the rows of the file can differ
  // from the rows that are held moves the smallest singular value by at most the Frobenius norm of the difference.
  struct CertSigma {
    bool done = false, ok = false, frame0 = false;
    Mp value;
    std::string why;
    double seconds = 0;
  } cert_sigma;
  auto sigma_of = [&](StageBase* sg) -> const CertSigma& {
    if (cert_sigma.done) return cert_sigma;
    cert_sigma.done = true;
    const double t0 = omp_get_wtime();
    if (P.frame.ok) {
      cert_sigma.frame0 = true;
      mpfr_sqrt(cert_sigma.value.v, P.frame.sig2.v, MPFR_RNDD);
      cert_sigma.ok = mpfr_number_p(cert_sigma.value.v) && cert_sigma.value > Mp(0);
      if (!cert_sigma.ok) cert_sigma.why = "the floor under the rows is not a positive number";
    } else if (sg) {
      const RowsFloor f = sg->rows_floor();
      if (f.ok && f.floor > 0) {
        // the rows of the entry are those of --prec bits rounded to its type (f.unit of each entry: at most that
        // times the root of the trace of their Gram matrix in the Frobenius norm); and the rows of the file
        Mag rows2;
        for (long i = 0; i < P.m; ++i) rows2 = rows2 + P.row_err[i] * P.row_err[i];
        for (const Mag& v : P.ent_err) rows2 = rows2 + v * v * 2.0;   // (an entry off the diagonal counts twice in the trace norm)
        Mp s, lost;
        mpfr_set_d(s.v, f.floor, MPFR_RNDD);
        mpfr_sqrt(s.v, s.v, MPFR_RNDD);
        mpfr_set_d(lost.v, 2.0 * f.unit * std::sqrt(f.trace), MPFR_RNDU);
        lost = up_add(lost, mag_mp(pmp::mag_sqrt(rows2)));
        mpfr_sub(cert_sigma.value.v, s.v, lost.v, MPFR_RNDD);
        cert_sigma.ok = mpfr_number_p(cert_sigma.value.v) && cert_sigma.value > Mp(0);
        if (!cert_sigma.ok) cert_sigma.why = "the floor under the rows as the entry of --work holds them is within their rounding";
      } else
        cert_sigma.why = "no floor under the smallest singular value of the rows could be established (" + P.frame.why +
                         ", and the Gram matrix of the rows as they are held is singular to the rounding of the arithmetic that factorised it)";
    } else cert_sigma.why = P.frame.why;
    cert_sigma.seconds = omp_get_wtime() - t0;
    return cert_sigma;
  };
  // One step of the refinement of the correction, for the rows u = Q dv of a step dv: w = B^T G (x (A dv) x), what the
  // correction of the multipliers puts on the rows (so that M dv = Q^T w); *w1: the sum over the rows of the size of the
  // entry times the largest entry of the row, which bounds the terms of a component of Q^T w; *quad: dv^T M dv.
  auto cert_increment = [&](const std::vector<Mp>& xb, const std::vector<Mp>& u, Mp* w1, Mp* quad) {
    std::vector<Mp> wv(P.m);
    Mp sum1(0), sumq(0);
#pragma omp parallel
    {
      std::vector<Mp> U, X, Um, T, Wm, Wp;
      Mp l1(0), lq(0);
#pragma omp for schedule(static) nowait
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j], p = pdim(d), r = P.r[j];
        U.assign(p, Mp());
        for (int a = 0; a < p; ++a)
          for (int q = 0; q < r; ++q) U[a] += P.B[P.offB[j] + a * r + q] * u[P.offR[j] + q];
        X.assign((size_t)d * d, Mp()); Um.assign((size_t)d * d, Mp()); T.assign((size_t)d * d, Mp()); Wm.assign((size_t)d * d, Mp());
        Wp.assign(p, Mp());
        sm::unpack<Mp>(d, &xb[P.offS[j]], X.data());
        sm::unpack<Mp>(d, U.data(), Um.data());
        sm::mul<Mp>(d, X.data(), Um.data(), T.data());
        sm::mul<Mp>(d, T.data(), X.data(), Wm.data());   // x U x
        sm::pack<Mp>(d, Wm.data(), Wp.data());
        lq += sm::ip<Mp>(d, U.data(), Wp.data());
        for (int q = 0; q < r; ++q) {
          Mp acc(0);
          for (int i2 = 0; i2 < d; ++i2)
            for (int k2 = 0; k2 <= i2; ++k2) {
              Mp t = P.B[P.offB[j] + pk(i2, k2) * r + q] * Wp[pk(i2, k2)];
              acc += t;
              if (i2 != k2) acc += t;
            }
          if (row_top[P.offR[j] + q] != LONG_MIN) {
            Mp sz = abs(acc);
            mpfr_mul_2si(sz.v, sz.v, row_top[P.offR[j] + q], MPFR_RNDU);
            l1 += sz;
          }
          wv[P.offR[j] + q] = acc;
        }
      }
#pragma omp critical
      { sum1 += l1; sumq += lq; }
    }
    *w1 = sum1;
    *quad = sumq;
    return wv;
  };
  // The evaluation that the certificate rests on.  xb: the multipliers that are corrected (numbers known exactly: those
  // of the iteration, or what earlier moves of the correction have made of them).  rows: Q v for the correction v, each
  // row with the bound on its rounding (nullptr: no correction, xh = xb exactly).  sall, serr: the blocks S_j(y), packed,
  // and the bound on each entry.  It gives: the multipliers xh = xb - xb (A v) xb with a bound on the rounding of every entry; for each block a
  // floor under the eigenvalues of scale_j xh_j scale_j (the smallest is lam; a block without a floor is counted as
  // outside the cone or as undecided); xh.s with a bound on its error; e = A^T xh + b with the bounds described
  // above; and the size v^T M v of the correction.  One product of all rows with a vector at --prec bits.
  struct CertEval {
    bool ok = false;                 // every number came out finite
    Mp rho2, enorm, allow, data, xhs, xhs_err, lam;
    Mp data_in;   // of `data`: the part that the reader of the file handed on (HiProblem::row_in, ent_err)
    Mp cdata;     // the multipliers against the bounds on the constants of the blocks (HiProblem::c_err): part of xhs_err
    long lam_block = -1, nhbad = 0, nhund = 0;
    std::vector<Mp> lams;   // per block: the floor under the eigenvalues of scale xh scale (zero: none)
    // the largest eigenvalue, over the blocks, of xb^1/2 (A v) xb^1/2: xb - theta xb (A v) xb is inside the cone exactly
    // when theta times this is below 1 (zero without a correction; not a number if it could not be computed)
    Mp tmax;
    std::vector<Mp> e, xh;
  };
  auto cert_eval = [&](const std::vector<Mp>& xb, const std::vector<Mp>& sall, const std::vector<Mp>& serr, const RowsAt* rows, const std::vector<Mp>& bsc) {
    CertEval E;
    const int n = P.n;
    const long prec = (long)Mp::prec;
    rows_top();
    std::vector<Mp> xh(P.ptot), lams(P.nblk);
    // sum over the rows i of 2^row_top[i] times |w_i|, w = B^T G xh, and the same with the bound on the error of w_i;
    // and the sum of (|w_i| + its bound) times the bound on row i
    Mp rho2(0), xhs(0), xhs_err(0), xhs_abs(0), w1(0), dw1(0), data(0), data_in(0), cdata(0), lam, tmax(0);
    long nbad = 0, nund = 0, lam_block = -1;
#pragma omp parallel
    {
      std::vector<Mp> U, Ue, xe, X, Um, T, Wm, Wp, Xa, Ua, Uea, Wa, Ea, Lc, ev;
      std::vector<Ball> X0;
      Mp lrho(0), lxhs(0), lxerr(0), lxabs(0), lw1(0), ldw1(0), ldata(0), ldin(0), lcd(0), rel, a1, a2, coef, wsize, werr, lo, llam, t1, t2, ltmax(0);
      long lbad = 0, lund = 0, lblock = -1;
#pragma omp for schedule(static) nowait
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j], p = pdim(d), r = P.r[j];
        const size_t dd2 = (size_t)d * d;
        const Mp* xj = &xb[P.offS[j]];
        Mp* xhj = &xh[P.offS[j]];
        xe.assign(p, Mp());
        if (rows) {
          block_at(*rows, j, U, Ue, false);   // U = (A v)_j, each entry to within Ue
          X.assign(dd2, Mp()); Um.assign(dd2, Mp()); T.assign(dd2, Mp()); Wm.assign(dd2, Mp());
          Wp.assign(p, Mp());
          sm::unpack<Mp>(d, xj, X.data());
          sm::unpack<Mp>(d, U.data(), Um.data());
          sm::mul<Mp>(d, X.data(), Um.data(), T.data());
          sm::mul<Mp>(d, T.data(), X.data(), Wm.data());   // x U x
          sm::pack<Mp>(d, Wm.data(), Wp.data());
          lrho += sm::ip<Mp>(d, U.data(), Wp.data());
          {   // the largest eigenvalue of xb^1/2 U xb^1/2, which is that of L^T U L for xb = L L^T (it steers the next move
              // of the correction and proves nothing: the multipliers that come out are tested for what they are)
            if (d == 1) { t1 = xj[0] * U[0]; if (!(t1 <= ltmax)) ltmax = t1; }
            else {
              Lc.assign(dd2, Mp()); ev.assign(d, Mp());
              sm::unpack<Mp>(d, xj, Lc.data());
              if (sm::chol<Mp>(d, Lc.data())) {
                sm::mul<Mp>(d, Um.data(), Lc.data(), T.data());      // U L
                sm::tmul<Mp>(d, Lc.data(), T.data(), Wm.data());     // L^T U L
                for (int i2 = 0; i2 < d; ++i2)
                  for (int k2 = 0; k2 < i2; ++k2) Wm[k2 * d + i2] = Wm[i2 * d + k2];
                sm::jacobi<Mp>(d, Wm.data(), ev.data(), nullptr);
                for (int i2 = 0; i2 < d; ++i2)
                  if (!(ev[i2] <= ltmax)) ltmax = ev[i2];
              } else mpfr_set_nan(ltmax.v);
            }
          }
          // How far an entry of x U x is known, entry by entry (a block can hold numbers of very different sizes):
          // |x| dU |x| for the error dU of U, and the rounding of the two products, 2 d + 2 operations on the terms of
          // |x| |U| |x|, each to 2^-prec.  Then the difference x - x U x adds 2^-prec of its own size.  (Rounded upwards;
          // the factor 2 covers the rounding of the bound itself.)
          Xa.assign(dd2, Mp()); Ua.assign(dd2, Mp()); Uea.assign(dd2, Mp()); Wa.assign(dd2, Mp()); Ea.assign(dd2, Mp());
          for (size_t a = 0; a < dd2; ++a) { Xa[a] = abs(X[a]); Ua[a] = abs(Um[a]); }
          sm::unpack<Mp>(d, Ue.data(), Uea.data());
          sm::mul<Mp>(d, Xa.data(), Ua.data(), T.data());
          sm::mul<Mp>(d, T.data(), Xa.data(), Wa.data());   // |x| |U| |x|
          sm::mul<Mp>(d, Xa.data(), Uea.data(), T.data());
          sm::mul<Mp>(d, T.data(), Xa.data(), Ea.data());   // |x| dU |x|
          for (int i2 = 0; i2 < d; ++i2)
            for (int k2 = 0; k2 <= i2; ++k2) {
              const int a = pk(i2, k2);
              xhj[a] = xj[a] - Wp[a];
              mpfr_mul_2si(a1.v, Wa[i2 * d + k2].v, -prec, MPFR_RNDU);
              mpfr_mul_ui(a1.v, a1.v, (unsigned long)(2 * d + 6), MPFR_RNDU);
              mpfr_add(a1.v, a1.v, Ea[i2 * d + k2].v, MPFR_RNDU);
              mpfr_abs(a2.v, xhj[a].v, MPFR_RNDU);
              mpfr_mul_2si(a2.v, a2.v, 1 - prec, MPFR_RNDU);
              mpfr_add(a1.v, a1.v, a2.v, MPFR_RNDU);
              mpfr_mul_2si(xe[a].v, a1.v, 1, MPFR_RNDU);
            }
        } else
          for (int a = 0; a < p; ++a) xhj[a] = xj[a];   // (the multipliers of the iteration: numbers known exactly)
        // the floor under the eigenvalues of this block, in the frame of sigma: scale xh scale, in balls
        {
          const Mp* sc = &P.frame.scale[P.frame.off[j]];
          X0.assign(p, Ball());
          for (int i2 = 0; i2 < d; ++i2)
            for (int k2 = 0; k2 <= i2; ++k2) {
              Ball bx;
              bx.v = xhj[pk(i2, k2)];
              bx.e = xe[pk(i2, k2)];
              X0[pk(i2, k2)] = (bx * Ball(sc[i2])) * Ball(sc[k2]);
            }
          if (pmp::eig_floor(d, X0.data(), &lo)) {
            lams[j] = lo;
            if (lblock < 0 || lo < llam) { llam = lo; lblock = j; }
          } else {
            // (no floor: outside the cone if the sign test says so, without a decision otherwise)
            const int sign = pmp::block_sign(d, xhj, xe.data(), &rel);
            if (sign < 0) ++lbad;
            else ++lund;
          }
        }
        // xh.s of this block, and how far it is known: |xh| ds + |s| dxh + dxh ds, and the rounding of its own
        // d (d + 1) products and sums, each to 2^-prec of the terms
        {
          const Mp* sj = &sall[P.offS[j]];
          const Mp* se = &serr[P.offS[j]];
          lxhs += sm::ip<Mp>(d, xhj, sj);
          for (int i2 = 0; i2 < d; ++i2)
            for (int k2 = 0; k2 <= i2; ++k2) {
              const int a = pk(i2, k2);
              mpfr_abs(a1.v, xhj[a].v, MPFR_RNDU);
              mpfr_abs(a2.v, sj[a].v, MPFR_RNDU);
              mpfr_mul(t1.v, a1.v, se[a].v, MPFR_RNDU);                    // |xh| ds
              mpfr_add(t2.v, a2.v, se[a].v, MPFR_RNDU);
              mpfr_mul(t2.v, t2.v, xe[a].v, MPFR_RNDU);                    // (|s| + ds) dxh
              mpfr_add(t1.v, t1.v, t2.v, MPFR_RNDU);
              mpfr_mul(t2.v, a1.v, a2.v, MPFR_RNDU);                       // |xh| |s|, to 2^-prec times the operations
              mpfr_mul_2si(t2.v, t2.v, -prec, MPFR_RNDU);
              mpfr_mul_ui(t2.v, t2.v, (unsigned long)(d * (d + 1) + 4), MPFR_RNDU);
              mpfr_add(t1.v, t1.v, t2.v, MPFR_RNDU);
              if (i2 != k2) mpfr_mul_2si(t1.v, t1.v, 1, MPFR_RNDU);
              mpfr_add(lxerr.v, lxerr.v, t1.v, MPFR_RNDU);
              // (the sizes of the terms of xh.s, for the rounding of the sums over the blocks and over the threads, below)
              mpfr_mul(t2.v, a1.v, a2.v, MPFR_RNDU);
              if (i2 != k2) mpfr_mul_2si(t2.v, t2.v, 1, MPFR_RNDU);
              mpfr_add(lxabs.v, lxabs.v, t2.v, MPFR_RNDU);
            }
        }
        // What the entries and the constants of this block can differ by from those of the file, beyond what is said
        // of its rows (HiProblem::ent_err, c_err), against these multipliers: sum over the entries of the block, an
        // entry off the diagonal twice, of (|xh| + its bound) times the bound of the entry.  The first goes with the
        // rows (it is part of what the multipliers miss of their equation, and of xh.s times the size of y), the
        // second with xh.s.
        for (int i2 = 0; i2 < d; ++i2)
          for (int k2 = 0; k2 <= i2; ++k2) {
            const int a = pk(i2, k2);
            const Mag& be = P.ent_err[P.offS[j] + a];
            const Mag& bc = P.c_err[P.offS[j] + a];
            if (be.m == 0 && bc.m == 0) continue;
            mpfr_abs(a1.v, xhj[a].v, MPFR_RNDU);
            mpfr_add(a1.v, a1.v, xe[a].v, MPFR_RNDU);
            if (i2 != k2) mpfr_mul_2si(a1.v, a1.v, 1, MPFR_RNDU);
            if (be.m != 0) {
              t1 = mag_mp(be);
              mpfr_mul(t1.v, t1.v, a1.v, MPFR_RNDU);
              mpfr_add(ldata.v, ldata.v, t1.v, MPFR_RNDU);
              mpfr_add(ldin.v, ldin.v, t1.v, MPFR_RNDU);
            }
            if (bc.m != 0) {
              t1 = mag_mp(bc);
              mpfr_mul(t1.v, t1.v, a1.v, MPFR_RNDU);
              mpfr_add(lcd.v, lcd.v, t1.v, MPFR_RNDU);
            }
          }
        // what these multipliers put on each row of the block, |B^T G xh|, and how far that is known: on the scale of
        // the largest entry of the row (for the rounding of e), and times the bound on the row (rows held against
        // rows of the file)
        for (int q = 0; q < r; ++q) {
          const long top = row_top[P.offR[j] + q];
          wsize = Mp(0); werr = Mp(0);
          for (int i2 = 0; i2 < d; ++i2)
            for (int k2 = 0; k2 <= i2; ++k2) {
              mpfr_abs(coef.v, P.B[P.offB[j] + pk(i2, k2) * r + q].v, MPFR_RNDU);
              if (i2 != k2) mpfr_mul_2si(coef.v, coef.v, 1, MPFR_RNDU);
              mpfr_abs(a1.v, xhj[pk(i2, k2)].v, MPFR_RNDU);
              mpfr_mul(a1.v, a1.v, coef.v, MPFR_RNDU);
              mpfr_add(wsize.v, wsize.v, a1.v, MPFR_RNDU);
              mpfr_mul(a1.v, xe[pk(i2, k2)].v, coef.v, MPFR_RNDU);
              mpfr_add(werr.v, werr.v, a1.v, MPFR_RNDU);
            }
          // (the products and sums of this row weight itself: d (d + 1) operations to 2^-prec of the terms)
          mpfr_mul_2si(a1.v, wsize.v, -prec, MPFR_RNDU);
          mpfr_mul_ui(a1.v, a1.v, (unsigned long)(d * (d + 1) + 2), MPFR_RNDU);
          mpfr_add(werr.v, werr.v, a1.v, MPFR_RNDU);
          {   // rows held against rows of the file, and of that the part that the reader handed on
            const Mp bound = mag_mp(P.row_err[P.offR[j] + q]);
            mpfr_add(a2.v, wsize.v, werr.v, MPFR_RNDU);
            mpfr_mul(a1.v, a2.v, bound.v, MPFR_RNDU);
            mpfr_add(ldata.v, ldata.v, a1.v, MPFR_RNDU);
            const Mag& bin = P.row_in[P.offR[j] + q];
            if (bin.m != 0) {
              t1 = mag_mp(bin);
              mpfr_mul(t1.v, t1.v, a2.v, MPFR_RNDU);
              mpfr_add(ldin.v, ldin.v, t1.v, MPFR_RNDU);
            }
          }
          // A row that the solver holds as zero has no products in the evaluation of e, and adds nothing to its rounding.
          // Its bound against the row of the file was counted just above, and must be: the reader hands on a bound for a
          // coefficient that it has taken for zero because it was not above its bound, so the row of the file need not be
          // zero where the row that is held is.
          if (top == LONG_MIN) continue;
          mpfr_mul_2si(wsize.v, wsize.v, top, MPFR_RNDU);
          mpfr_mul_2si(werr.v, werr.v, top, MPFR_RNDU);
          mpfr_add(lw1.v, lw1.v, wsize.v, MPFR_RNDU);
          mpfr_add(ldw1.v, ldw1.v, werr.v, MPFR_RNDU);
        }
      }
#pragma omp critical
      {
        rho2 += lrho; xhs += lxhs; nbad += lbad; nund += lund;
        mpfr_add(xhs_err.v, xhs_err.v, lxerr.v, MPFR_RNDU);
        mpfr_add(xhs_abs.v, xhs_abs.v, lxabs.v, MPFR_RNDU);
        mpfr_add(w1.v, w1.v, lw1.v, MPFR_RNDU);
        mpfr_add(dw1.v, dw1.v, ldw1.v, MPFR_RNDU);
        mpfr_add(data.v, data.v, ldata.v, MPFR_RNDU);
        mpfr_add(data_in.v, data_in.v, ldin.v, MPFR_RNDU);
        mpfr_add(cdata.v, cdata.v, lcd.v, MPFR_RNDU);
        if (lblock >= 0 && (lam_block < 0 || llam < lam || (llam == lam && lblock < lam_block))) { lam = llam; lam_block = lblock; }
        if (!(ltmax <= tmax)) tmax = ltmax;   // (also takes what is not a number)
      }
    }
    E.tmax = tmax;
    E.e = multiplier_residual(xh, bsc);   // A^T xh + b = r - M v
    Mp e2(0);
    for (int k = 0; k < n; ++k) e2 += E.e[k] * E.e[k];
    mpfr_sqrt(E.enorm.v, e2.v, MPFR_RNDU);
    mpfr_mul_2si(e2.v, E.enorm.v, 2 - prec, MPFR_RNDU);   // (the rounding of that sum of squares and of its root)
    mpfr_mul_ui(e2.v, e2.v, (unsigned long)n + 2, MPFR_RNDU);
    mpfr_add(E.enorm.v, E.enorm.v, e2.v, MPFR_RNDU);
    // The rounding of that product, for one component: m products and m sums, each to 2^-prec of the terms so far,
    // every term at most the largest entry of its row times the row weight; the uncertainty of the row weights; and
    // the objective, which is of unit length.  Times sqrt(n) for the 2-norm, and 2 for the rounding of these sums.
    Mp al;
    mpfr_mul_2si(al.v, w1.v, -prec, MPFR_RNDU);
    mpfr_mul_ui(al.v, al.v, (unsigned long)P.m + 2, MPFR_RNDU);
    mpfr_add(al.v, al.v, dw1.v, MPFR_RNDU);
    Mp one;
    mpfr_set_ui_2exp(one.v, 1, 1 - prec, MPFR_RNDU);
    mpfr_add(al.v, al.v, one.v, MPFR_RNDU);
    {
      Mp rootn;
      mpfr_sqrt_ui(rootn.v, (unsigned long)n, MPFR_RNDU);
      mpfr_mul(E.allow.v, al.v, rootn.v, MPFR_RNDU);
      mpfr_mul_2si(E.allow.v, E.allow.v, 1, MPFR_RNDU);
    }
    E.data = data;
    E.data_in = data_in;
    E.cdata = cdata;
    mpfr_add(xhs_err.v, xhs_err.v, cdata.v, MPFR_RNDU);   // (the constants of the blocks are part of the slacks)
    {
      // xh.s is the sum of its blocks, added block after block within a thread and thread after thread: one rounding
      // of the sum so far for every block and for every thread, each at most 2^-prec of the sizes of all the terms.
      // (The count above is that of the operations inside a block.)
      Mp sums;
      mpfr_mul_ui(sums.v, xhs_abs.v, (unsigned long)P.nblk + (unsigned long)omp_get_max_threads() + 2, MPFR_RNDU);
      mpfr_mul_2si(sums.v, sums.v, 1 - prec, MPFR_RNDU);
      mpfr_add(xhs_err.v, xhs_err.v, sums.v, MPFR_RNDU);
    }
    E.rho2 = rho2; E.xhs = xhs; E.xhs_err = xhs_err; E.nhbad = nbad; E.nhund = nund; E.lam = lam; E.lam_block = lam_block;
    if (getenv("SCONE_DEBUG"))
      fprintf(stderr, "  [debug]   evaluated in full: |e| %s, rounding of that evaluation at most %s (terms %s, their uncertainty %s), rows %s; v^T M v %s; "
              "multipliers outside the cone %ld, without a floor %ld; smallest eigenvalue at least %s (block %ld)\n", mp_str(E.enorm, 3).c_str(),
              mp_str(E.allow, 3).c_str(), mp_str(w1, 3).c_str(), mp_str(dw1, 3).c_str(), mp_str(E.data, 3).c_str(), mp_str(rho2, 3).c_str(), nbad, nund,
              mp_str(lam, 3).c_str(), lam_block);
    E.ok = mpfr_number_p(rho2.v) && mpfr_number_p(E.enorm.v) && mpfr_number_p(xhs.v) && mpfr_number_p(E.allow.v) && mpfr_number_p(E.data.v) &&
           mpfr_number_p(E.xhs_err.v);
    E.xh = std::move(xh);
    E.lams = std::move(lams);
    return E;
  };
  // EVERY BLOCK AT ITS OWN WEIGHT.  The theorem bounds the length of d = y* - y by |d|_M / (sigma lam), with lam the
  // smallest eigenvalue over ALL the multipliers: one constraint that is far from active, whose multiplier is tiny
  // (a row that holds by 1e100, data written at 1e300 next to data of order one), makes lam tiny although the
  // constraints that matter have multipliers of ordinary size and their rows span the variables.  The same proof
  // gives more.  Block by block, with x0_j = scale_j xh_j scale_j and lam_j a floor under ITS eigenvalues,
  //     |x0_j^1/2 (A0 d)_j x0_j^1/2|^2 = tr(x0_j U x0_j U) >= lam_j^2 tr(U^2) = lam_j^2 ||(A0 d)_j||^2      (U = (A0 d)_j symmetric;
  //         tr(X U X U) - tr(Y U Y U) = tr((X - Y) U X U) + tr(Y U (X - Y) U) >= 0 for X >= Y >= 0, with Y = lam_j 1),
  // so  |d|_M^2 >= sum_j lam_j^2 ||(A0 d)_j||^2 >= mu^2 |d|^2  for any mu^2 that is a floor under the smallest
  // eigenvalue of  sum_j lam_j^2 A0_j^T A0_j,  and then, as in the theorem,
  //     b.d = e.d + xh.s - xh.s* <= |e| |d|_M / mu + xh.s - xh.s* <= (1 + eta) xh.s - (1 - eta) xh.s*,     eta = |e| / mu.
  // Theorem C is the case mu = sigma min_j lam_j, which is a floor of that matrix; any larger floor serves as well.
  // The floor that is established here.  In frame 0 the entry (i, k) of block j, as a function of d, is the entry of
  // B_j (rows_j d) over scale_i scale_k, so ||(A0 d)_j||^2 = v^T K0_j v with v = rows_j d and
  // K0_j = B_j^T diag(wt_a / (scale_i scale_k)^2) B_j, an r x r matrix of the data as held: k0_j, a floor under its
  // eigenvalues by an elimination in balls (pmp::eig_floor), gives ||(A0 d)_j||^2 >= k0_j |rows_j d|^2, hence
  //     sum_j lam_j^2 ||(A0 d)_j||^2 >= sum over the rows i of kappa_j(i) (a_i . d)^2,        kappa_j = lam_j^2 k0_j,
  // the Gram matrix of the rows, each times the root of its kappa.  The entry of --work that produced the point
  // forms that matrix in its own arithmetic and establishes a floor under it by a shifted Cholesky factorisation with
  // the rounding of the product and of the factorisation counted (Ipm::gram_floor; the weights are taken relative to
  // the largest and rounded downwards, which can only lower the matrix).  From its root: the rounding of the rows when
  // they were cast to that arithmetic and multiplied by their weight (three units of each entry), and what the
  // entries of the file can differ from the entries that are held, with the same weights:
  // sqrt(sum_j lam_j^2 sum_a wt_a ((sum_q |B_aq| row_err_q + ent_err_a) / (scale_i scale_k))^2).
  // Zero: no such floor (a block of more than 64 rows, for which K0 is not formed; a floor within the rounding of the
  // entry's arithmetic).
  std::vector<Mp> k0floor;
  bool k0_done = false, k0_ok = true;
  auto weighted_mu = [&](const CertEval& ev, StageBase* sg) -> Mp {
    Mp none(0);
    const long prec = (long)Mp::prec;
    if (!sg || (long)ev.lams.size() != P.nblk) return none;
    if (!k0_done) {
      k0_done = true;
      k0floor.assign(P.nblk, Mp(0));
      for (long j = 0; j < P.nblk && k0_ok; ++j)
        if (P.r[j] > 64) k0_ok = false;
      if (k0_ok) {
        long nfail = 0;
#pragma omp parallel reduction(+ : nfail)
        {
          std::vector<Ball> K, wa;
          Mp lo;
#pragma omp for schedule(dynamic, 64)
          for (long j = 0; j < P.nblk; ++j) {
            const int d = P.d[j], r = P.r[j];
            const Mp* Bj = &P.B[P.offB[j]];
            const Mp* sc = &P.frame.scale[P.frame.off[j]];
            wa.assign(pdim(d), Ball());
            for (int i2 = 0; i2 < d; ++i2)
              for (int k2 = 0; k2 <= i2; ++k2) {
                Ball den = Ball(sc[i2]) * Ball(sc[k2]);
                den = den * den;
                wa[pk(i2, k2)] = Ball(Mp(1)) / den;
                if (i2 != k2) wa[pk(i2, k2)] = wa[pk(i2, k2)] + wa[pk(i2, k2)];
              }
            K.assign(pdim(r), Ball());
            for (int q = 0; q < r; ++q)
              for (int q2 = 0; q2 <= q; ++q2) {
                Ball acc;
                for (int a = 0; a < pdim(d); ++a) {
                  const Mp& b1 = Bj[(size_t)a * r + q];
                  const Mp& b2 = Bj[(size_t)a * r + q2];
                  if (mpfr_zero_p(b1.v) || mpfr_zero_p(b2.v)) continue;
                  acc = acc + (Ball(b1) * Ball(b2)) * wa[a];
                }
                K[pk(q, q2)] = acc;
              }
            if (pmp::eig_floor(r, K.data(), &lo)) k0floor[j] = lo;
            else ++nfail;
          }
        }
        if (nfail) k0_ok = false;
      }
    }
    if (!k0_ok) return none;
    std::vector<Mp> kappa(P.nblk);
    Mp top(0);
    for (long j = 0; j < P.nblk; ++j) {
      if (!(ev.lams[j] > Mp(0))) return none;
      mpfr_mul(kappa[j].v, ev.lams[j].v, ev.lams[j].v, MPFR_RNDD);
      mpfr_mul(kappa[j].v, kappa[j].v, k0floor[j].v, MPFR_RNDD);
      if (kappa[j] > top) top = kappa[j];
    }
    if (!(top > Mp(0)) || !mpfr_number_p(top.v)) return none;
    std::vector<double> wrow(P.m, 0.0);
    {
      Mp q;
      for (long j = 0; j < P.nblk; ++j) {
        mpfr_div(q.v, kappa[j].v, top.v, MPFR_RNDD);
        mpfr_sqrt(q.v, q.v, MPFR_RNDD);
        double w = mpfr_get_d(q.v, MPFR_RNDD);
        if (!(w > 1e-140)) w = 0.0;   // (its square is no double: the block is left out, which lowers the matrix)
        if (w > 1.0) w = 1.0;
        for (int t = 0; t < P.r[j]; ++t) wrow[P.offR[j] + t] = w;
      }
    }
    const RowsFloor f = sg->weighted_floor(wrow);
    if (!f.ok || !(f.floor > 0) || !std::isfinite(f.floor) || !std::isfinite(f.trace)) return none;
    Mp root, lost, mu;
    mpfr_set_d(root.v, f.floor, MPFR_RNDD);
    mpfr_sqrt(root.v, root.v, MPFR_RNDD);
    mpfr_set_d(lost.v, 3.0 * f.unit * std::sqrt(f.trace) * (1.0 + 0x1p-40), MPFR_RNDU);
    mpfr_sub(root.v, root.v, lost.v, MPFR_RNDD);
    if (!(root > Mp(0))) return none;
    mpfr_sqrt(mu.v, top.v, MPFR_RNDD);
    mpfr_mul(mu.v, mu.v, root.v, MPFR_RNDD);
    // what the entries of the file can differ from those that are held, with the weights lam_j, in frame 0
    Mp d2(0);
    {
      Mp err, t, den;
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j], r = P.r[j];
        const Mp* Bj = &P.B[P.offB[j]];
        const Mp* sc = &P.frame.scale[P.frame.off[j]];
        Mp blk(0);
        for (int i2 = 0; i2 < d; ++i2)
          for (int k2 = 0; k2 <= i2; ++k2) {
            const int a = pk(i2, k2);
            err = mag_mp(P.ent_err[P.offS[j] + a]);
            for (int q = 0; q < r; ++q) {
              const Mag& re = P.row_err[P.offR[j] + q];
              if (re.m == 0 || mpfr_zero_p(Bj[(size_t)a * r + q].v)) continue;
              mpfr_abs(t.v, Bj[(size_t)a * r + q].v, MPFR_RNDU);
              mpfr_mul(t.v, t.v, mag_mp(re).v, MPFR_RNDU);
              mpfr_add(err.v, err.v, t.v, MPFR_RNDU);
            }
            if (mpfr_zero_p(err.v)) continue;
            mpfr_mul(den.v, sc[i2].v, sc[k2].v, MPFR_RNDD);
            mpfr_abs(den.v, den.v, MPFR_RNDD);
            mpfr_div(err.v, err.v, den.v, MPFR_RNDU);
            mpfr_mul(err.v, err.v, err.v, MPFR_RNDU);
            if (i2 != k2) mpfr_mul_2si(err.v, err.v, 1, MPFR_RNDU);
            mpfr_add(blk.v, blk.v, err.v, MPFR_RNDU);
          }
        if (mpfr_zero_p(blk.v)) continue;
        mpfr_mul(blk.v, blk.v, ev.lams[j].v, MPFR_RNDU);
        mpfr_mul(blk.v, blk.v, ev.lams[j].v, MPFR_RNDU);
        mpfr_add(d2.v, d2.v, blk.v, MPFR_RNDU);
      }
    }
    mpfr_sqrt(d2.v, d2.v, MPFR_RNDU);
    mpfr_sub(mu.v, mu.v, d2.v, MPFR_RNDD);
    {   // (the scales as they are held against the congruence of their factors: 2^(8 - prec) of it, as for sigma lam)
      Mp less;
      mpfr_mul_2si(less.v, mu.v, 8 - prec, MPFR_RNDU);
      mpfr_abs(less.v, less.v, MPFR_RNDU);
      mpfr_sub(mu.v, mu.v, less.v, MPFR_RNDD);
    }
    if (getenv("SCONE_DEBUG"))
      fprintf(stderr, "  [debug]   every block at its own weight: floor of the weighted rows %.3e (trace %.3e, %.3f s), largest kappa %s, what the "
              "entries can differ by %s: mu %s\n", f.floor, f.trace, f.seconds, mp_str(top, 3).c_str(), mp_str(d2, 3).c_str(), mp_str(mu, 3).c_str());
    return mpfr_number_p(mu.v) && mu > Mp(0) ? mu : none;
  };
  const int cert_refinements = 80;   // (the most correction solves; a run on a bootstrap problem typically uses none to five)
  // (of the objective that is being solved: what its constant can differ by from what its file gives, Objective::cst_err)
  Mp cert_cst_err(0);
  // The certificate of a state (y, x).
  //   bt, bsc, beta, cst   the objective in the solver's variables, the same at unit length, its length, the constant
  //   bt_err               a bound on the rounding of bt (pmp::objective_rounding)
  //   sg                   the entry of --work that produced the state: its arithmetic forms the factor of M for the
  //                        correction, and establishes sigma if the frame of the change of variables gives none
  //   offered              the entry has offered this point (its own test is passed).  A point that no entry has offered
  //                        (the end of a path that did not arrive) is corrected only if its complementarity alone is
  //                        within the gap asked: the correction costs several products of all rows, and far from the
  //                        end of the path it has nothing to prove.
  //   estimate             rule "distance" on a path from a centred point: no certificate; the estimate of that
  //                        rule is evaluated in its place (ref: the point from which the distance is counted)
  auto certificate = [&](const StateHi& stx, const std::vector<Mp>& ref, const std::vector<Mp>& bt, const std::vector<Mp>& bsc,
                         const Mp& beta, const Mp& cst, const Mp& bt_err, StageBase* sg, bool offered, bool estimate) {
    Certificate C;
    const int n = P.n;
    const long prec = (long)Mp::prec;
    const RowsAt rows = rows_at(stx.y);
    std::vector<Mp> sall(P.ptot), serr(P.ptot);   // the blocks S_j(y), and the bound on each entry
    Mp xs(0);
#pragma omp parallel
    {
      std::vector<Mp> sj, se;
      long lv = 0, lu = 0, lx = 0, lxu = 0;
      Mp lxs(0), rel;
#pragma omp for schedule(static) nowait
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j];
        block_at(rows, j, sj, se);
        lxs += sm::ip<Mp>(d, sj.data(), &stx.x[P.offS[j]]);
        for (int a = 0; a < pdim(d); ++a) { sall[P.offS[j] + a] = sj[a]; serr[P.offS[j] + a] = se[a]; }
        // (a block that is not a number is undecided: a computation that failed is never "positive")
        const int sign = pmp::block_sign(d, sj.data(), se.data(), &rel);
        if (sign < 0) ++lv;
        if (sign == 0) ++lu;
        // The multiplier must be in the cone as well: the bound is void otherwise.  It is a number of the
        // iteration, known exactly.
        const int xsign = pmp::block_sign(d, &stx.x[P.offS[j]], nullptr, &rel);
        if (xsign < 0) ++lx;
        if (xsign == 0) ++lxu;
      }
#pragma omp critical
      { C.nviol += lv; C.nundecided += lu; xs += lxs; C.nxbad += lx; C.nxundecided += lxu; }
    }
    Mp y2(0), ay(0);   // |y|^2, and sum_k |bt_k y_k|
    C.dobj = cst;
    for (int k = 0; k < n; ++k) {
      y2 += stx.y[k] * stx.y[k];
      const Mp term = bt[k] * stx.y[k];
      C.dobj += term;
      ay = up_add(ay, abs(term));
    }
    mpfr_sqrt(C.ynorm.v, y2.v, MPFR_RNDU);
    C.slack0 = beta * xs;
    mpfr_set_inf(C.eta.v, 1);
    // The allowance of b.y, for every point that is reported, with or without a certificate.  dobj is evaluated in the
    // solver's variables with the objective as the solver holds it; the objective of the file at the y that is written
    // lies within these of it:
    //   the objective vector that is held against that of the file (its rounding, and what the reader hands on of an
    //     objective that it has reduced through equalities or a normalisation), times |y|;
    //   the rounding of the n products and sums of bt.y;
    //   the constant of the objective, as far as the reader knows it;
    //   the y that is written, and checked against the file: it is the image of this point under the change of
    //     variables, computed at --prec bits, and stands for a point of the solver's variables that is within
    //     2 (n + 2) 2^-prec kappa |y| of this one (HiProblem::kappa); the objective moves by at most its length times that.
    // b.y less this allowance, rounded downwards, is what is reported as the bound from below.  (Not b.y as evaluated, which could
    // be too high: where the reader knows the objective to little, or y is so large that the products cancel, it can lie
    // above the optimum.)
    // (The length of the objective vector of the file, in the solver's variables: at most that of the vector that is held
    // plus what the two can differ by.  An objective that does not depend on y, every number of it zero with no rounding
    // on the way, has the length zero: `beta` is then a stand-in, 1, and must not be taken for its length.  Such an
    // objective has the same value at every y, and nothing is subtracted from it but the bound on its constant.)
    bool flat_objective = mpfr_zero_p(bt_err.v) != 0;
    for (int k = 0; k < n && flat_objective; ++k)
      if (!mpfr_zero_p(bsc[k].v)) flat_objective = false;
    const Mp objective_length = flat_objective ? Mp(0) : up_add(beta, bt_err);
    Mp y_moved = mag_mp(mag_shift(P.kappa, -prec) * (2.0 * ((double)n + 2.0)));
    y_moved = up_mul(up_mul(y_moved, C.ynorm), objective_length);
    Mp dot_allow;
    mpfr_mul_2si(dot_allow.v, ay.v, 1 - prec, MPFR_RNDU);
    mpfr_mul_ui(dot_allow.v, dot_allow.v, (unsigned long)n + 2, MPFR_RNDU);
    C.allow_objective = up_add(up_mul(bt_err, C.ynorm), cert_cst_err);
    const Mp obj_allow = up_add(up_add(C.allow_objective, dot_allow), y_moved);
    C.dobj_allow = obj_allow;
    mpfr_sub(C.dlow.v, C.dobj.v, obj_allow.v, MPFR_RNDD);
    const double tm = omp_get_wtime();
    if (estimate) {
      // ---- the rule "distance": an estimate, not a certificate ----
      //     b.y* - b.y = beta [ r.(yt* - yt) - x.(s* - s) ] <= beta [ x.s + |r| |yt* - yt| ],
      // with |yt* - yt| at most P.radius, the diameter of the feasible set, when the norm-bounded blocks give one;
      // otherwise ESTIMATED by twice the distance from the point `ref` where the path started.
      Mp r2(0);
      const std::vector<Mp> rv = multiplier_residual(stx.x, bsc);
      for (int k = 0; k < n; ++k) r2 += rv[k] * rv[k];
      C.rnorm = sqrt(r2); C.rmax = max_abs(rv);
      if (P.radius > 0) C.dist = Mp(P.radius);
      else {
        Mp d2(0);
        for (int k = 0; k < n; ++k) { Mp dk = stx.y[k] - ref[k]; d2 += dk * dk; }
        C.dist = Mp(2) * sqrt(d2);
      }
      C.slack_term = beta * xs;
      C.resid_term = beta * C.rnorm * C.dist;
      C.pobj = C.dobj + C.slack_term + C.resid_term;   // upper bound on the optimum, on that distance
      Mp den = abs(C.pobj) + abs(C.dobj);
      if (den < Mp(1)) den = Mp(1);
      C.gap = (C.slack_term + C.resid_term) / den;
      return C;
    }
    // An objective that does not depend on y (once the equalities are imposed): every feasible point is optimal.  The
    // multipliers of that statement are zero, which is in the cone and satisfies the equation exactly.
    // (Exactly: every number of the objective in the solver's variables is zero, and nothing was rounded on the way to
    // it.  An objective that vanishes only to within a bound is not known to be constant.)
    C.flat = flat_objective;
    if (C.flat) {
      C.ok = true;
      C.evaluated = true;
      C.eta = Mp(0); C.e_norm = Mp(0); C.e_all = Mp(0); C.rnorm = Mp(0); C.rmax = Mp(0);
      // (the value is the constant of the objective, as far as that is known: between dlow and the constant plus its bound)
      mpfr_add(C.pobj.v, C.dobj.v, cert_cst_err.v, MPFR_RNDU);
      C.slack_term = Mp(0);
      mpfr_sub(C.resid_term.v, C.pobj.v, C.dlow.v, MPFR_RNDU);
      C.bound_allow = C.resid_term;
      Mp den = abs(C.pobj) + abs(C.dlow);
      if (den < Mp(1)) den = Mp(1);
      mpfr_div(C.gap.v, C.resid_term.v, den.v, MPFR_RNDU);
      return C;
    }
    const CertSigma& sig = sigma_of(sg);
    C.sigma = sig.ok ? sig.value : Mp(0);
    C.frame0 = sig.frame0;
    // what rounding has done to the objective vector, relative to its length
    Mp e_obj;
    mpfr_div(e_obj.v, bt_err.v, beta.v, MPFR_RNDU);
    // eta of an evaluation: (|e| + its allowances) / (sigma lam), rounded upwards; infinite if a part is missing
    auto eta_of = [&](const CertEval& ev) {
      Mp eta;
      mpfr_set_inf(eta.v, 1);
      if (!ev.ok || !sig.ok || ev.nhbad || ev.nhund || ev.lam_block < 0 || !(ev.lam > Mp(0))) return eta;
      Mp num = up_add(up_add(ev.enorm, ev.allow), up_add(ev.data, e_obj)), den, less;
      mpfr_mul(den.v, sig.value.v, ev.lam.v, MPFR_RNDD);
      // (lam is that of scale xh scale with the scales as they are held: products of up to two factors, each rounded
      // once, where the congruence is that of the factors themselves.  2^(8 - prec) of it covers that.)
      mpfr_mul_2si(less.v, den.v, 8 - prec, MPFR_RNDU);
      mpfr_sub(den.v, den.v, less.v, MPFR_RNDD);
      if (!(den > Mp(0))) return eta;
      mpfr_div(eta.v, num.v, den.v, MPFR_RNDU);
      return eta;
    };
    // The multipliers of the iteration as they are: the first candidate, and the one that stays if no correction does better.
    debug_memory("certificate: the slacks are evaluated");
    CertEval best = cert_eval(stx.x, sall, serr, nullptr, bsc);
    debug_memory("certificate: the multipliers of the iteration are evaluated");
    Mp best_eta = eta_of(best);
    {
      Mp r2(0);
      for (int k = 0; k < n; ++k) r2 += best.e[k] * best.e[k];
      C.rnorm = sqrt(r2); C.rmax = max_abs(best.e);
    }
    C.rho_v = Mp(0);
    // Is the correction worth its cost?  Not if eta is small already; not for a point that no entry offered and whose
    // complementarity alone misses the gap asked; not if the multipliers of the iteration are not known to be inside
    // the cone (M cannot be formed), or sigma is missing (no eta will come out).
    Mp room = abs(C.dobj) + abs(C.dobj);
    if (room < Mp(1)) room = Mp(1);
    const bool near_end = offered || C.slack0 < room * gap_tol;
    const Mp goal(CERT_ETA_GOAL);
    const bool correct = sg && sig.ok && near_end && C.nxbad == 0 && C.nxundecided == 0 && best.ok && best.lam_block >= 0 && best.nhbad == 0 &&
                         best.nhund == 0 && !(best_eta <= goal) && mpfr_number_p(C.rnorm.v);
    double t_factor = 0, t_solve = 0, t_rows = 0, t_blocks = 0, t_trans = 0, t_full = 0;   // (for SCONE_DEBUG)
    std::string bits_used;
    if (correct) {
      // The correction: v with M v = r, M = A^T (x (x) x) A as in Ipm::run, so that xh = x - x (A v) x misses its
      // equation by e = r - M v.  The entry of --work that produced the point forms and factorises M in its own
      // arithmetic (Stage::metric_factor), and its solves are refined here against the rows at --prec bits (M is never
      // formed here), until |e| is small against sigma lam (eta at CERT_ETA_GOAL, with the lam of the multipliers that
      // are corrected), or the refinement gains nothing more.  A step is a solve dv = F^-1 e, v += dv, e -= M dv, and
      // M dv takes two products of all rows with a vector: Q dv, and Q^T w with w = B^T G (x (A dv) x).  Both are cheap.
      // dv has the two machine words of a double-double, and Q dv is accumulated, so that Q v is at hand at the end
      // with every digit.  And of w only the bits that are above the accuracy wanted of e in the end count.  When the
      // steps have come to their end, xh and e are evaluated in full from the accumulated Q v (cert_eval), and it is
      // this evaluation that the certificate rests on; the steps continue from it if it is not enough.  A correction
      // that comes out worse than none is dropped: the multipliers that were there stay.
      // MOVES.  xh = x - x (A v) x is inside the cone exactly when every eigenvalue of x^1/2 (A v) x^1/2 is below 1.
      // Near a solution of the multiplier equation it is (their squares sum to v^T M v, which is small).  The
      // multipliers of an iterate that did not come down a centred path need not be near one, although one exists
      // inside the cone: where an optimum is not unique, two constraints that are not active have multipliers of the
      // size of mu each, and they satisfy the equation only if they balance; the iteration leaves them unbalanced by
      // a fixed fraction, however far it is taken (seen: rho = 3.8 at every iterate from mu = 1 to mu = 1e-46).  So
      // when the corrected multipliers are not inside the cone, the multipliers are MOVED by a part of the correction,
      // x <- x - theta x (A v) x with theta = 0.9 / (largest eigenvalue), which keeps them inside (no eigenvalue falls
      // below a tenth of what it was) and removes the fraction theta of what they miss; M is formed and factorised
      // again for the multipliers that came out, and the correction starts afresh from them.  The multipliers after a
      // move are a set of numbers like any other: what counts is the evaluation of the multipliers that are finally
      // exhibited (cert_eval: their sign, lam, e, xh.s), not the way that led to them.  If the multiplier equation has
      // no solution inside the cone (a direction of the feasible set along which the objective does not change), the
      // moves take some multipliers towards zero, lam goes with them, and eta stays above 1: no certificate.
      const int cert_moves = 12;
      std::vector<Mp> xbase = stx.x;   // the multipliers that are corrected: those of the iteration, then what the moves make of them
      CertEval base = best;            // their evaluation
      Mp base_eta = best_eta;
      bool done = false;
      for (int move = 0; move <= cert_moves && !done; ++move) {
        if (!(base.lam > Mp(0)) || base.lam_block < 0) break;
        Mp target;   // of |e|
        mpfr_mul(target.v, sig.value.v, base.lam.v, MPFR_RNDD);
        target = target * goal / Mp(4);
        // (never below what |e| is known to: the rounding of its evaluation, the rows, the objective.  With one multiplier
        // of 1e-100000000, of a constraint that is far from active, the target above is out of every reach, and the
        // correction ran to its last solve, the eightieth, for nothing: what is left then is for the floor with every
        // block at its own weight to judge.)
        {
          const Mp known_to = Mp(4) * up_add(up_add(base.allow, base.data), e_obj);
          if (target < known_to) target = known_to;
        }
        // The factor through QR when more than 150 bits are to be gained (a solve gains 60 to 70 of them with QR in
        // double-double), the factor that the iteration would take otherwise; and QR after all if that one gains little.
        bool by_qr = mpfr_regular_p(base.enorm.v) && mpfr_regular_p(target.v) && (long)mpfr_get_exp(base.enorm.v) - (long)mpfr_get_exp(target.v) > 150;
        double tt0 = omp_get_wtime();
        C.factor = sg->metric_factor(xbase, by_qr);
        t_factor += omp_get_wtime() - tt0;
        debug_memory("certificate: the factor of the metric");
        if (!C.factor) break;
        // Q v, accumulated over the steps, and for each row the largest bound on the rounding of a term of that sum
        RowsAt usum;
        usum.u.assign(P.m, Mp(0));
        usum.err.assign(P.m, LONG_MIN);
        std::vector<long> etop(P.m, LONG_MIN);
        std::vector<Mp> e = base.e, dv;
        Mp enorm = base.enorm, w1, quad;
        const Mp half_target = target / Mp(2);
        rows_top();
        bool outside = false;   // the last evaluation gave multipliers that are not inside the cone
        CertEval last;
        for (int round = 0; round < 8; ++round) {
          int stall = 0;
          const int before = C.solves;
          while (C.factor && C.solves < cert_refinements && mpfr_number_p(enorm.v) && enorm > half_target) {
            double tt = omp_get_wtime();
            sg->metric_apply(e, dv);
            ++C.solves;
            t_solve += omp_get_wtime() - tt; tt = omp_get_wtime();
            const RowsAt uk = rows_at(dv);   // Q dv: dv has the bits of the factorisation type, and the product is cheap
            t_rows += omp_get_wtime() - tt; tt = omp_get_wtime();
            for (long i = 0; i < P.m; ++i) {
              // (a sum that is rounded is off by less than 2^-prec of its size)
              if (mpfr_add(usum.u[i].v, usum.u[i].v, uk.u[i].v, MPFR_RNDN) && (long)mpfr_get_exp(usum.u[i].v) - prec > etop[i])
                etop[i] = (long)mpfr_get_exp(usum.u[i].v) - prec;
              if (uk.err[i] > etop[i]) etop[i] = uk.err[i];
            }
            std::vector<Mp> wk = cert_increment(xbase, uk.u, &w1, &quad);
            // The bits of w that count: an entry cut at 2^-bits of its size changes a component of Q^T w by at most
            // 2^-bits times the sum over the rows of the size of the entry times the largest entry of its row (w1), and
            // the 2-norm by sqrt(n) times that, which must stay below an eighth of the accuracy wanted of e.
            if (!mpfr_regular_p(w1.v) || !mpfr_regular_p(half_target.v)) break;
            long bits = (long)mpfr_get_exp(w1.v) - (long)mpfr_get_exp(half_target.v) + 4;
            for (long nn = 1; nn < P.n; nn *= 4) ++bits;
            bits = 64 * (std::max<long>(bits, 64) / 64 + 1);
            if (bits < prec) {
              Mp::prec = bits;
              std::vector<Mp> cut(P.m, Mp());
              Mp::prec = prec;
#pragma omp parallel for schedule(static)
              for (long i = 0; i < P.m; ++i) mpfr_set(cut[i].v, wk[i].v, MPFR_RNDN);
              wk.swap(cut);
            }
            t_blocks += omp_get_wtime() - tt; tt = omp_get_wtime();
            bits_used += " " + std::to_string(std::min(bits, prec));
            const std::vector<Mp> g = rows_transposed(wk);   // M dv
            t_trans += omp_get_wtime() - tt;
            Mp e2(0);
            for (int k = 0; k < n; ++k) { e[k] -= g[k]; e2 += e[k] * e[k]; }
            const Mp was = enorm;
            enorm = sqrt(e2);
            if (getenv("SCONE_DEBUG")) fprintf(stderr, "  [debug]   solve %d: |e| %s -> %s (dv^T M dv = %s)\n", C.solves, mp_str(was, 3).c_str(), mp_str(enorm, 3).c_str(), mp_str(quad, 3).c_str());
            // A solve that gains less than thirty bits with the cheaper factor: the factor through QR takes over.
            if (!by_qr && !(enorm < half_target) && mpfr_number_p(enorm.v) && !(enorm * Mp(1073741824.0) < was)) {
              const double tq = omp_get_wtime();
              by_qr = true;
              if (!sg->metric_factor(xbase, true)) { C.factor = false; break; }
              t_factor += omp_get_wtime() - tq;
              stall = 0;
              continue;
            }
            if (!(enorm * Mp(4) < was)) { if (++stall >= 2) break; }   // (less than a factor four, twice: the factor has nothing more to give)
            else stall = 0;
          }
          if (C.solves == before) break;
          for (long i = 0; i < P.m; ++i) usum.err[i] = etop[i] == LONG_MIN ? LONG_MIN : etop[i] + 8;   // (up to 80 terms and as many sums, each off by less than 2^etop)
          double tt = omp_get_wtime();
          CertEval ev = cert_eval(xbase, sall, serr, &usum, bsc);
          t_full += omp_get_wtime() - tt;
          debug_memory("certificate: the corrected multipliers are evaluated");
          if (!ev.ok) break;
          const Mp ev_eta = eta_of(ev);
          if (getenv("SCONE_DEBUG"))
            fprintf(stderr, "  [debug]   move %d, after %d solves: eta %s (best so far %s); largest eigenvalue of the correction %s\n", move, C.solves,
                    mp_str(ev_eta, 3).c_str(), mp_str(best_eta, 3).c_str(), mp_str(ev.tmax, 3).c_str());
          outside = ev.nhbad > 0 || ev.nhund > 0;
          last = ev;
          if (outside) break;                 // not inside the cone: a move (below)
          if (!(ev_eta < best_eta)) break;    // the steps since the last evaluation gained nothing: what was there stays
          C.rho_v = ev.rho2 > Mp(0) ? sqrt(ev.rho2) : Mp(0);
          C.moves = move;
          best = std::move(ev);
          best_eta = ev_eta;
          if (best_eta <= goal) { done = true; break; }
          if (best.enorm <= up_add(best.allow, best.data)) { done = true; break; }   // (as small as the rows and the evaluation are known)
          if (!C.factor || C.solves >= cert_refinements) { done = true; break; }
          e = best.e;   // on from the residual as it is
          enorm = best.enorm;
        }
        if (done || !outside || move == cert_moves || C.solves >= cert_refinements) break;
        // ---- a move: x <- x - theta x (A v) x ----
        if (!mpfr_number_p(last.tmax.v) || !(last.tmax > Mp(0))) break;
        Mp theta = Mp(0.9) / last.tmax;
        if (!(theta < Mp(1))) theta = Mp(0.5);   // (the eigenvalue was below 1 and the multipliers came out undecided: half the way)
        bool moved = false;
        for (int attempt = 0; attempt < 4 && !moved; ++attempt) {
          RowsAt part = usum;
          for (long i = 0; i < P.m; ++i) {
            mpfr_mul(part.u[i].v, part.u[i].v, theta.v, MPFR_RNDN);
            if (part.err[i] != LONG_MIN) part.err[i] += 1;   // (theta is below 1; one more rounding)
            else if (!mpfr_zero_p(part.u[i].v)) part.err[i] = (long)mpfr_get_exp(part.u[i].v) - prec + 1;
          }
          CertEval ev = cert_eval(xbase, sall, serr, &part, bsc);
          if (ev.ok && ev.nhbad == 0 && ev.nhund == 0) {
            xbase = ev.xh;   // (the centres of the balls: a set of multipliers known exactly from here on)
            moved = true;
          } else theta = theta / Mp(4);
        }
        if (!moved) break;
        base = cert_eval(xbase, sall, serr, nullptr, bsc);
        if (!base.ok || base.nhbad || base.nhund) break;
        base_eta = eta_of(base);
        if (getenv("SCONE_DEBUG"))
          fprintf(stderr, "  [debug]   moved by theta = %s: |e| %s, eta %s, lam %s\n", mp_str(theta, 3).c_str(), mp_str(base.enorm, 3).c_str(),
                  mp_str(base_eta, 3).c_str(), mp_str(base.lam, 3).c_str());
        if (base_eta < best_eta) { best = base; best_eta = base_eta; C.moves = move + 1; C.rho_v = Mp(0); }
        if (best_eta <= goal) done = true;
      }
    }
    // The multipliers are inside the cone and eta is above its limit with lam the smallest eigenvalue of all of them:
    // the floor with every block at its own weight (weighted_mu, above) is tried.
    if (sg && best.ok && sig.ok && !(best_eta <= Mp(CERT_ETA_MAX)) && best.nhbad == 0 && best.nhund == 0 && best.lam_block >= 0 && C.nxbad == 0 &&
        C.nxundecided == 0) {
      const Mp mu = weighted_mu(best, sg);
      if (mu > Mp(0)) {
        Mp num = up_add(up_add(best.enorm, best.allow), up_add(best.data, e_obj)), eta_w;
        mpfr_div(eta_w.v, num.v, mu.v, MPFR_RNDU);
        if (mpfr_number_p(eta_w.v) && eta_w < best_eta) { best_eta = eta_w; C.weighted = true; C.mu = mu; }
      }
    }
    C.evaluated = best.ok;
    C.nhbad = best.nhbad; C.nhundecided = best.nhund;
    C.e_norm = best.enorm;
    C.e_round = best.allow; C.e_rows = best.data; C.e_obj = e_obj; C.e_rows_in = best.data_in;
    C.e_all = up_add(up_add(best.enorm, best.allow), up_add(best.data, e_obj));
    C.lam = best.lam_block >= 0 ? best.lam : Mp(0);
    C.lam_block = best.lam_block;
    C.eta = best_eta;
    C.ok = best.ok && mpfr_number_p(best_eta.v) && best_eta <= Mp(CERT_ETA_MAX) && C.nxbad == 0 && C.nxundecided == 0;
    // The upper bound: b.y + (1 + eta) xh.s, with the allowances of both numbers.
    //   xh.s   its own bound (cert_eval), and the rows held against the rows of the file: |xh.(dA y)| <= |y| sum_i row_err_i |w_i|
    //   b.y    its allowance (above, where the bound from below is formed)
    C.slack_term = beta * best.xhs;
    if (C.ok) {
      Mp xs_up = up_add(up_add(best.xhs, best.xhs_err), up_mul(best.data, C.ynorm));
      Mp one_eta = up_add(Mp(1), best_eta);
      Mp upper = up_mul(up_mul(beta, one_eta), xs_up);
      // The allowance of b.y on the side of the upper bound: that of the bound from below (above), with one part
      // counted anew.  The bound of the theorem at the point that the written y stands for differs from the one that is
      // evaluated here by ((1 + eta) e - eta b) . (the difference of the two points), the objective b being of unit
      // length here: at most (1 + eta) |e| + eta times the length of the difference, with |e| and its allowances as in
      // eta.  That factor is below 1 wherever what the multipliers miss is small; it is taken as it comes out, and never
      // below 1.  (It cannot be taken for 1, which eta <= 1/2 does not give: multipliers of size 20 that miss their
      // equation by 10 have eta = 1/2 and the factor 15.5.)
      Mp y_factor = up_add(up_mul(one_eta, up_add(up_add(best.enorm, best.allow), up_add(best.data, e_obj))), best_eta);
      if (!(y_factor > Mp(1))) y_factor = Mp(1);
      const Mp obj_up = up_add(up_add(C.allow_objective, dot_allow), up_mul(y_moved, y_factor));
      const Mp rows_factor = up_mul(up_mul(beta, one_eta), C.ynorm);
      C.allow_rows = up_mul(rows_factor, best.data);
      C.allow_rows_in = up_mul(rows_factor, best.data_in);
      C.bound_allow = up_add(up_add(obj_up, obj_allow), up_mul(up_mul(beta, one_eta), up_add(best.xhs_err, up_mul(best.data, C.ynorm))));
      mpfr_add(C.pobj.v, C.dobj.v, upper.v, MPFR_RNDU);
      mpfr_add(C.pobj.v, C.pobj.v, obj_up.v, MPFR_RNDU);
      // (the two bounds are pobj and dlow: the gap is that of these two, and what of it is not the complementarity of the
      // certifying multipliers is resid_term)
      mpfr_sub(C.resid_term.v, C.pobj.v, C.dlow.v, MPFR_RNDU);
      mpfr_sub(C.resid_term.v, C.resid_term.v, C.slack_term.v, MPFR_RNDU);
      Mp den = abs(C.pobj) + abs(C.dlow);
      if (den < Mp(1)) den = Mp(1);
      mpfr_sub(C.gap.v, C.pobj.v, C.dlow.v, MPFR_RNDU);
      mpfr_div(C.gap.v, C.gap.v, den.v, MPFR_RNDU);
    } else {
      // no certificate: for the report, the complementarity of the multipliers of the iteration alone (NOT a bound)
      C.slack_term = C.slack0;
      C.resid_term = Mp(0);
      C.pobj = C.dobj + C.slack0;
      Mp den = abs(C.pobj) + abs(C.dobj);
      if (den < Mp(1)) den = Mp(1);
      C.gap = C.slack0 / den;
    }
    C.seconds = omp_get_wtime() - tm;
    if (getenv("SCONE_DEBUG"))
      fprintf(stderr, "  [debug] certificate: %.3f s: sigma %.3f, factor %.3f, %d solves %.3f, rows times the corrections %.3f, blocks %.3f, "
              "rows transposed times the increments %.3f (bits kept:%s), evaluations in full %.3f; eta %s, lam %s (block %ld), sigma %s%s, "
              "|e| %s + %s (rounding) + %s (rows) + %s (objective)\n", C.seconds, sig.seconds, t_factor, C.solves, t_solve, t_rows, t_blocks, t_trans,
              bits_used.c_str(), t_full, mp_str(C.eta, 3).c_str(), mp_str(C.lam, 3).c_str(), C.lam_block, mp_str(C.sigma, 3).c_str(),
              C.frame0 ? " (frame of the change of variables)" : " (rows as held)", mp_str(C.e_norm, 3).c_str(), mp_str(C.e_round, 3).c_str(),
              mp_str(C.e_rows, 3).c_str(), mp_str(C.e_obj, 3).c_str());
    return C;
  };
  // The lines of the report about the factorisations through QR of one attempt of a stage (a centring with the path
  // that follows it, a path that is continued, a generic start; or a centring or a start that failed: `attempt`
  // then names it): how many there were, the seconds they took (the routine, the check, and where the loop had to
  // take over the scaled rows formed again and the loop), and who computed the factor of each.  Every
  // factorisation through QR of a run is in exactly one of these lines.
  auto qr_report = [&](const std::string& tag, const IpmResult& res, const char* attempt) {
    if (res.n_qr <= 0) return;
    if (res.qr_fast) {
      printf("%s   %s%ld factorisations through QR in %.2f s: %ld by the fast routine; %ld by the Gram-Schmidt loop because the routine gave no factor, "
             "%ld because the check refused its factor", tag.c_str(), attempt, res.n_qr, res.t_qr_routine + res.t_qr_check + res.t_qr_rows + res.t_qr_loop,
             res.n_qr_fast, res.n_qr_false, res.n_qr_rejected);
      // (the routine is not asked again in a run in which it has just given no factor that was taken several times in a row)
      if (res.n_qr_unasked)
        printf(" (for %ld of those without a factor the routine was not asked: it had given none that was taken %d times in a row)", res.n_qr_unasked,
               qr_check::IN_VAIN_MAX);
      printf("\n");
    } else {
      char why[160];
      if (res.qr_why == 3)
        snprintf(why, sizeof why, "the fast routine is asked from %d unknowns and %ld rows for each: here %ld rows, %d unknowns", qr_check::MIN_N, qr_check::MIN_ROWS, P.m, P.n);
      else snprintf(why, sizeof why, "%s", res.qr_why == 1 ? "--qr gs" : "the fast routine is for a factorisation in double-double");
      printf("%s   %s%ld factorisations through QR in %.2f s, all by the Gram-Schmidt loop (%s)\n", tag.c_str(), attempt, res.n_qr, res.t_qr_loop, why);
    }
    if (getenv("SCONE_DEBUG"))
      fprintf(stderr, "%s [debug] QR route, %s%ld factorisations of %ld x %d; seconds: fast routine %.3f, check %.3f, "
              "scaled rows formed again %.3f, Gram-Schmidt loop %.3f (with SCONE_DEBUG the loop also runs for the comparison, uncounted)\n",
              tag.c_str(), attempt[0] ? attempt : "centring included: ", res.n_qr, P.m, P.n, res.t_qr_routine, res.t_qr_check, res.t_qr_rows, res.t_qr_loop);
  };
  StateHi warm;   // the centred point of the latest objective: where the next centring starts
  // The anchor of the run: a strictly feasible point of the constraints, the deepest that any entry has reported so
  // far, on any path and for any objective (StateHi::anchor; Ipm::run keeps the deeper of the one it is given and of
  // the points of its own path).  Every path starts with it.  (Also with the anchor of
  // another path: a strictly feasible point is one whatever found it.  Without an anchor a generic start that
  // follows a centred path which has stalled has nothing to move its end towards, and ends outside the cone.)
  std::vector<Mp> run_anchor;
  Mp run_anchor_depth(0);
  bool run_anchor_judged = false;   // run_anchor_depth is that of run_anchor (it is evaluated when a second candidate comes)
  // How deep a point is inside the cone, as the driver judges it: the smallest, over the blocks of the solver's data at
  // --prec bits, of a floor under the eigenvalues of the block with the bounds of its evaluation (pmp::eig_floor); zero if
  // a block has none.  An entry of --work reports the anchor that ITS arithmetic finds deepest, and an entry of few
  // digits can take a point for strictly feasible that is not, or prefer a shallow one of its own to a deep one that it
  // does not resolve: the anchor of the run changes only for a point that is deeper by this measure.
  auto depth_at_prec = [&](const std::vector<Mp>& yt) {
    Mp depth;
    if ((int)yt.size() != P.n) return depth;
    const RowsAt rows = rows_at(yt);
    bool none = false, first = true;
#pragma omp parallel
    {
      std::vector<Mp> sj, se;
      std::vector<Ball> M;
      Mp lo, mine;
      bool have = false, bad = false;
#pragma omp for schedule(static) nowait
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j];
        block_at(rows, j, sj, se);
        M.assign(pdim(d), Ball());
        for (int a = 0; a < pdim(d); ++a) { M[a].v = sj[a]; M[a].e = se[a]; }
        if (!pmp::eig_floor(d, M.data(), &lo)) { bad = true; continue; }
        if (!have || lo < mine) { mine = lo; have = true; }
      }
#pragma omp critical
      {
        if (bad) none = true;
        if (have && (first || mine < depth)) { depth = mine; first = false; }
      }
    }
    if (none || first) depth = Mp(0);
    return depth;
  };
  // the anchor that an entry has handed back in st: taken for the run if it is deeper than the one there is; otherwise
  // the one of the run goes back into st, for the next entry
  auto take_anchor = [&](StateHi& st) {
    if ((int)st.anchor.size() != P.n) { st.anchor = run_anchor; return; }
    if (run_anchor.empty()) { run_anchor = st.anchor; run_anchor_judged = false; return; }   // (the first: nothing to compare it with)
    bool same = run_anchor.size() == st.anchor.size();
    for (size_t k = 0; same && k < st.anchor.size(); ++k) same = st.anchor[k] == run_anchor[k];
    if (same) return;
    if (!run_anchor_judged) { run_anchor_depth = depth_at_prec(run_anchor); run_anchor_judged = true; }
    const Mp d = depth_at_prec(st.anchor);
    if (d > run_anchor_depth) { run_anchor = st.anchor; run_anchor_depth = d; }
    else st.anchor = run_anchor;
  };

  // ---- a feasible set without interior (the centring asks: Ipm::pd_newton) ------------------------------------------
  // blocks: blocks of the solver whose slacks have shrunk together for many iterations.  The question is decided on
  // the numbers of the input file, in fractions: is there a combination of the matrices S_j(y) of these records, with
  // weights Z_j that are positive semidefinite and not all zero, and of the equalities of the file, with any weights,
  // that is zero for every y,
  //       sum_j <Z_j, S_j(y)> + sum_e w_e (c_e + p_e.y)  =  0   identically in y ?
  // At a point that satisfies the constraints every term <Z_j, S_j(y)> is non-negative, so each of them is zero there:
  // S_j(y) Z_j = 0 on the whole feasible set (a linear row that has a weight is zero there).  No point is strictly
  // inside these constraints, and no centring can succeed, at any precision.
  // The combinations that vanish identically form a linear space, which elimination in fractions gives exactly.  Each
  // vector of the basis it finds is examined: it is such a combination if all its blocks are positive semidefinite, or
  // all negative, which is decided in fractions as well (cone::exact_psd).  A combination that is a sum of several
  // basis vectors, and none of them alone, is not found; nor is one whose weights are not rational, or one that needs
  // an equality which the reader found in disguise.  Then nothing is concluded and the centring goes on as before.
  struct Flat {
    bool found = false;
    std::vector<long> lines;   // of the records that can hold only with equality (indices of lines, increasing)
    std::string sentence;      // what was found, for the report
    // The same combination can show more: that no y satisfies the constraints.  That is so when one of its records has
    // a weight Z that is positive definite while the trace of its matrix S(y) is the same positive number for every y
    // (a disc: twice its radius; a unitarity record: 2; coupled channels: twice their number).  Both matrices being
    // positive semidefinite where the constraints hold, <Z, S> is at least the smallest eigenvalue of Z times the
    // trace of S: positive, where the combination needs it to be zero.  Weight and trace are decided in fractions.
    bool infeasible = false;
    long infeasible_line = -1;    // the line of that record
    std::string why_infeasible;   // for the message
    std::unique_ptr<cone::File> file;                 // the input file: its lines, found the first time the question is asked
    const char* base = nullptr;                       // where it was mapped when the lines were last placed
    std::vector<std::vector<long>> asked;             // the sets of records that were examined and gave nothing
  } flat;
  auto no_interior = [&](const std::vector<long>& blocks) -> bool {
    if (flat.found) return true;
    if (A.cone.empty() || blocks.empty() || blocks.size() > 64) return false;
    if (!flat.file) {
      flat.file.reset(new cone::File());
      cone::scan(A.cone, *flat.file);
      flat.base = flat.file->data;
    }
    // The lines of the file are found once and kept; the mapping is not.  Finding the lines touches every page of the
    // file, and the pages of a mapping count as memory of the process for as long as it is there.  Kept to the end of
    // the run, it would stand next to the second mapping of the final check: a run whose centring asks this question
    // once would have a peak one file size above that of a run that does not (on large files a fifth to two fifths
    // of the whole).  So the file is unmapped when the question is answered
    // and mapped again, with the lines moved to the new address, when it is asked once more.
    if (!flat.file->data) {
      cone::File& f = *flat.file;
      f.fd = open(A.cone.c_str(), O_RDONLY);
      struct stat st;
      if (f.fd < 0 || fstat(f.fd, &st) != 0 || (size_t)st.st_size != f.size) { if (f.fd >= 0) close(f.fd); f.fd = -1; return false; }
      const char* d = (const char*)mmap(nullptr, f.size, PROT_READ, MAP_PRIVATE, f.fd, 0);
      if (d == MAP_FAILED) { close(f.fd); f.fd = -1; return false; }
      const std::ptrdiff_t delta = (std::ptrdiff_t)((std::uintptr_t)d - (std::uintptr_t)flat.base);
      for (cone::Line& l : f.lines) { l.p += delta; l.e += delta; }
      f.data = d;
      flat.base = d;
    }
    struct Release {
      cone::File& f;
      ~Release() { f.close_(); }
    } release{*flat.file};
    const cone::File& F = *flat.file;
    const int nv = F.n;
    std::vector<long> recs;   // the records of these blocks
    for (const long j : blocks) {
      const long line = P.orig[j] + 3;
      const auto it = std::lower_bound(F.recs.begin(), F.recs.end(), line, [](const cone::Rec& r, long l) { return r.line < l; });
      if (it == F.recs.end() || it->line != line || it->kind == 'E') return false;
      // A block from which the reader has removed a direction (its matrix vanishes there for every y: cone::read) is
      // no longer the matrix of its record.  The record does hold only with equality along that direction, which says
      // nothing about what is left of it: such a block is not examined.
      if (P.d[j] != cone::block_d(*it)) continue;
      recs.push_back((long)(it - F.recs.begin()));
    }
    if (recs.empty()) return false;
    std::sort(recs.begin(), recs.end());
    recs.erase(std::unique(recs.begin(), recs.end()), recs.end());
    if (std::find(flat.asked.begin(), flat.asked.end(), recs) != flat.asked.end()) return false;
    flat.asked.push_back(recs);
    std::vector<long> eqs;
    for (size_t i = 0; i < F.recs.size(); ++i)
      if (F.recs[i].kind == 'E') eqs.push_back((long)i);
    long nz = 0;
    std::vector<long> off(recs.size());
    for (size_t i = 0; i < recs.size(); ++i) { off[i] = nz; nz += pdim(cone::block_d(F.recs[recs[i]])); }
    const long N = nz + (long)eqs.size();
    // (at most N^2 (n + 1) operations on fractions; beyond the allowance nothing is concluded)
    if (N > 600 || (double)N * (double)N * (double)(nv + 1) > 5e7) return false;
    // B[e * r + q]: the integer with which row q of a record enters entry e of its matrix, as cone::read_once lays it out
    auto layout = [&](const cone::Rec& rec, std::vector<int>& B) {
      const int d = cone::block_d(rec), r = cone::block_r(rec), s = rec.sz;
      B.assign((size_t)pdim(d) * r, 0);
      auto at = [&](int e, int q) -> int& { return B[(size_t)e * r + q]; };
      switch (rec.kind) {
        case 'U': at(0, 0) = -1; at(1, 1) = 1; at(2, 0) = 1; break;
        case 'D': at(0, 0) = 1; at(1, 1) = 1; at(2, 0) = -1; break;
        case 'L': at(0, 0) = 1; break;
        case 'Q': at(0, 0) = 1; at(1, 1) = 1; at(2, 2) = 1; break;
        case 'P':
          for (int a = 0; a < pdim(s); ++a) at(a, a) = 1;
          break;
        case 'H':
          for (int i = 0; i < s; ++i)
            for (int jj = 0; jj <= i; ++jj) {
              const int qa = pk(i, jj);
              at(pk(i, jj), qa) = 1; at(pk(s + i, s + jj), qa) = 1;
              if (i != jj) {
                const int qb = pdim(s) + i * (i - 1) / 2 + jj;
                at(pk(s + i, jj), qb) = 1; at(pk(s + jj, i), qb) = -1;
              }
            }
          break;
        default:   // C
          for (int i = 0; i < s; ++i)
            for (int jj = 0; jj <= i; ++jj) {
              const int qx = 2 * pk(i, jj), qy = qx + 1;
              at(pk(i, jj), qx) = 1; at(pk(s + i, s + jj), qx) = -1;
              at(pk(s + i, jj), qy) = 1;
              if (i != jj) at(pk(s + jj, i), qy) = 1;
            }
      }
    };
    // T: N rows of n + 1 fractions.  Row (j, e): the coefficients of the variables, then the constant, of entry e of
    // S_j(y), twice off the diagonal (the weight of that entry in <Z, S>).  Then one row for each equality.
    const size_t width = (size_t)nv + 1;
    std::vector<cone::Rat> T((size_t)N * width);
    {
      cone::ExactBlock xb;
      std::vector<int> B;
      cone::Rat t;
      for (size_t i = 0; i < recs.size(); ++i) {
        const cone::Rec& rec = F.recs[recs[i]];
        if (!cone::exact_block(F, rec, nv, true, xb)) return false;   // (a number beyond the reach of the fractions)
        layout(rec, B);
        const int d = cone::block_d(rec), r = cone::block_r(rec);
        for (int a = 0; a < d; ++a)
          for (int c = 0; c <= a; ++c) {
            const int e = pk(a, c), twice = a == c ? 1 : 2;
            cone::Rat* row = &T[(size_t)(off[i] + e) * width];
            for (int q = 0; q < r; ++q) {
              const int w = B[(size_t)e * r + q] * twice;
              if (w == 0) continue;
              for (int k = 0; k < nv; ++k) cone::add_times(row[k], w, xb.rows[(size_t)q * nv + k], t);
            }
            cone::add_times(row[nv], twice, xb.c[e], t);
          }
      }
      std::vector<cone::Line> tok;
      for (size_t i = 0; i < eqs.size(); ++i) {
        const cone::Line& l = F.lines[F.recs[eqs[i]].line];
        cone::split(l.p + 2, l.e, tok);
        if (tok.size() != width) return false;
        cone::Rat* row = &T[(size_t)(nz + (long)i) * width];
        if (!cone::rat_of(tok[0], row[nv])) return false;
        for (int k = 0; k < nv; ++k)
          if (!cone::rat_of(tok[k + 1], row[k])) return false;
      }
    }
    // The weights zeta (N of them) with sum_i zeta_i T[i][k] = 0 for every k: orthogonal to the n + 1 columns of T.
    // The work is counted as the reader counts that of its equalities, in operations times the bits of the fractions,
    // a count of the data alone; beyond the allowance nothing is concluded.
    cone::RatEchelon ech((int)N, true);
    {
      std::vector<cone::Rat> col(N);
      std::vector<Mag> none(N);
      double work = 0, longest = 0;   // (longest: the bits of the longest fraction of the basis so far)
      for (size_t k = 0; k < width; ++k) {
        double bits = 0;
        for (long i = 0; i < N; ++i) {
          col[i] = T[(size_t)i * width + k];
          none[i] = Mag();
          bits = std::max(bits, cone::bits_of(col[i]));
        }
        work += (double)(ech.rank + 1) * (double)N * (bits + longest);
        if (work > 1e9) return false;
        const int rank = ech.rank;
        ech.add(col.data(), none.data());
        if (ech.rank == (int)N) return false;   // no combination vanishes
        if (ech.rank > rank)
          for (int sv = 0; sv < ech.rank; ++sv)
            for (long i = 0; i < N; ++i) longest = std::max(longest, cone::bits_of(ech.bv[(size_t)sv * N + i]));
      }
    }
    std::vector<char> pivot(N, 0);
    for (int sv = 0; sv < ech.rank; ++sv) pivot[ech.pcol[sv]] = 1;
    std::vector<cone::Rat> zeta(N), M;
    std::vector<long> lines, with, first;   // the records that hold only with equality; the equalities used; the records of the first combination
    std::vector<long> bad_lines, bad_with;  // the records and the equalities of the combination that shows that no y is feasible, if one does
    long bad_line = -1;                     // its record with the positive definite weight
    int groups = 0;
    for (long f = 0; f < N; ++f) {
      if (pivot[f]) continue;
      for (long i = 0; i < N; ++i) mpq_set_ui(zeta[i].q, 0, 1);
      mpq_set_ui(zeta[f].q, 1, 1);
      for (int sv = 0; sv < ech.rank; ++sv) mpq_neg(zeta[ech.pcol[sv]].q, ech.bv[(size_t)sv * N + f].q);
      for (int sign = 1; sign >= -1; sign -= 2) {
        bool all = true;
        std::vector<long> these;
        long definite = -1;   // a record whose weight is positive definite and whose matrix has a trace that is a positive constant
        for (size_t i = 0; i < recs.size() && all; ++i) {
          const cone::Rec& rec = F.recs[recs[i]];
          const int d = cone::block_d(rec);
          M.assign(pdim(d), cone::Rat());
          bool weight = false;
          for (int e = 0; e < pdim(d); ++e) {
            M[e] = zeta[off[i] + e];
            if (sign < 0) mpq_neg(M[e].q, M[e].q);
            weight = weight || !cone::zero(M[e]);
          }
          if (!weight) continue;
          const int psd = cone::exact_psd(d, M.data());
          if (psd < 0) { all = false; continue; }
          these.push_back(rec.line);
          if (psd > 0 && definite < 0) {
            // the trace of the matrix of this record: the sum of the rows of T of its diagonal entries.  Every
            // coefficient of a variable zero, and the constant positive?
            bool fixed = true;
            cone::Rat trace;
            for (size_t k = 0; k < width && fixed; ++k) {
              mpq_set_ui(trace.q, 0, 1);
              for (int a = 0; a < d; ++a) mpq_add(trace.q, trace.q, T[(size_t)(off[i] + pk(a, a)) * width + k].q);
              fixed = k < (size_t)nv ? cone::zero(trace) : cone::sgn(trace) > 0;
            }
            if (fixed) definite = rec.line;
          }
        }
        if (!all || these.empty()) continue;
        if (++groups == 1) first = these;
        lines.insert(lines.end(), these.begin(), these.end());
        std::vector<long> used;   // the equalities of this combination
        for (size_t i = 0; i < eqs.size(); ++i)
          if (!cone::zero(zeta[nz + (long)i])) used.push_back(F.recs[eqs[i]].line);
        with.insert(with.end(), used.begin(), used.end());
        if (definite >= 0 && bad_line < 0) { bad_line = definite; bad_lines = these; bad_with = used; }
        break;
      }
    }
    if (groups == 0) return false;
    auto unique_sorted = [](std::vector<long>& v) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); };
    unique_sorted(lines);
    unique_sorted(with);
    auto named = [](const std::vector<long>& v, bool capital) {
      const std::string word = capital ? "Line" : "line";
      return v.size() == 1 ? word + " " + std::to_string(v[0] + 1)
                           : v.size() == 2 ? word + "s " + std::to_string(v[0] + 1) + " and " + std::to_string(v[1] + 1) : word + "s " + cone::lines_text(v);
    };
    flat.found = true;
    flat.lines = lines;
    const bool one = lines.size() == 1;
    flat.sentence = named(lines, true) + " of the file can hold only with equality: " +
                    (one ? "with a positive weight this constraint is" : "combined with positive weights these constraints are") +
                    " zero for every y" + (with.empty() ? "" : " that satisfies the equalities of the file (" + named(with, false) + ")") +
                    (groups > 1 ? " (there are " + std::to_string(groups) + " separate combinations of this kind; the first is that of " + named(first, false) + ")" : "") +
                    ", as the numbers of the file show in exact arithmetic; no term of such a combination can be negative where the constraints hold, "
                    "so each term is zero there. Write these constraints as equalities: one E record with the numbers of one of two opposite rows L, "
                    "or the E records of the combination of variables that a disc or a matrix record of this kind pins down. The reader eliminates "
                    "equalities before the solve, and what is left has an interior. If these constraints cannot all be zero together, the problem "
                    "has no solution.";
    if (bad_line >= 0) {
      unique_sorted(bad_lines);
      unique_sorted(bad_with);
      const bool alone = bad_lines.size() == 1;
      flat.infeasible = true;
      flat.infeasible_line = bad_line;
      flat.why_infeasible = named(bad_lines, true) + " of the file " + (alone ? "cannot hold" : "cannot hold together") +
                            (bad_with.empty() ? "" : " with the equalities of the file (" + named(bad_with, false) + ")") + ": " +
                            (alone ? "with a positive weight this constraint is" : "combined with positive weights these constraints are") +
                            " zero for every y" + (bad_with.empty() ? "" : " that satisfies those equalities") +
                            ", as the numbers of the file show in exact arithmetic; no term of such a combination can be negative where the constraints "
                            "hold, so each term would have to be zero there. That of line " + std::to_string(bad_line + 1) + " cannot be: its weight is "
                            "positive definite, and the trace of the matrix of this constraint is the same positive number for every y (for a disc or a "
                            "unitarity record: twice its radius). No y satisfies these constraints: the problem is infeasible";
    }
    return flat.found;
  };
  const double T3 = omp_get_wtime();

  // [larger-starts] ====================================================================================================
  // THE LARGER STARTS.  The generic start begins outside the feasible set: at its first point it adds a multiple of
  // the unit matrix to the slack matrix c + A y of every constraint, so that the smallest eigenvalue of every one is
  // at least the STARTING SLACK (IpmOptions::init_s: 1, unless the developer setting SCONE_INIT_S names another).
  // Where nothing bounds the unknowns, the solution can lie at unknowns that are many orders of magnitude larger
  // than those of that start.  The path then enters the feasible set far from the central path, the boundary of the
  // cone cuts every step to a few per cent, and the path needs hundreds of iterations, more than the entries of
  // --work may give it by their rules (sampled positivity conditions of a conformal bootstrap problem with several
  // correlators; positivity bounds of high order).  A start whose slacks are about as large as the solution arrives
  // in far fewer.  That size is not known in advance, so it is looked for, AFTER the run as it always was:
  //   1. The first path of an objective that begins at the generic start is followed to its own end, by every
  //      rule that it always had.  On it the WATCH (IpmOptions::watch with WATCH_ITERATIONS) only RECORDS, in
  //      variables of its own, that an entry of --work has shown the sign of that travel for so many iterations
  //      in a row (IpmOptions::watch_records; `watch_seen` below).  It ends nothing.
  //   2. When that path has ended, the statements that follow it are those that always followed it, up to the
  //      verdict.  Only if the verdict is not going to call the result solved, and the watch has recorded the sign,
  //      is something new done, in front of the verdict, before anything of it is counted or printed: the generic
  //      start is made again, from the first entry of --work, with the starting slack 1e6 times its own, then
  //      1e12 times, then 1e18 times (LARGER_SLACK).  Each of these is a path from the generic start like any
  //      other: every rule of the driver applies to it.  On these the watch ACTS: the entry of --work that shows
  //      the sign is ended there, and the path is LEFT.
  //   3. Whatever ends such a start without a result that the verdict calls solved leads to the next slack: the
  //      watch; an end without a point that passed the certificate (a limit of iterations, no progress, digits
  //      that are used up, a factorisation that failed, no starting point); a point that passed the certificate
  //      and that the checks of the result do not confirm.
  //   4. After the last of them the generic start is made once more as it was made first: with its own starting
  //      slack, not watched, from the state in which the first one began.  What the run reports is what the
  //      statements that always followed that path make of it.
  // WHAT HOLDS, and why.
  //   (a) From the beginning of an objective until the verdict has been asked about its first path, the statements
  //       that run are those of a run without any of this, and statements that write only variables of the larger
  //       starts: keep_start() below, which reads what the driver holds; two members of the options of an entry
  //       that only the watch reads; in Ipm::run the count of the watch and three members of the result that only
  //       this driver reads; the copy of those three; and conditions that are false.  The one place at which the
  //       first path can lead to something else is the block in front of the verdict, and its condition is the
  //       negation of the expression by which the verdict calls a result solved.  So an objective that the verdict
  //       calls solved after its first path has been solved by the statements that always solved it and by
  //       nothing that they read; and a run in which that is so for every objective is that run, statement for
  //       statement, with one objective or with several.
  //   (b) Exit status 0 is decided by the statements that decided it before, the verdict below: the result of a
  //       larger start is reported only if those statements call it solved.
  //   (c) If no larger start gives such a result, the run ends as a run without them.  Before every start that is
  //       made again, the last one included, everything that a generic start or the statements after it read, and
  //       that a path or those statements can have changed, is put back to what it was where the first generic
  //       start of this objective began (StartKept is the list; back_to_start() puts it back).  So the last start
  //       finds what the first one found, and from there on the statements are those of a run without the larger
  //       starts.  This rests on that list, where (a) rests on nothing but the condition named there.
  // WHAT DOES NOT.  With several objectives, an objective that follows one whose first path did not end as solved
  // begins with what the start that was made last for that one left for it (the anchor of the run, what the
  // solvers of the entries keep): after a larger start that gave the result, that is not what a run without the
  // larger starts would have left.
  // The developer settings: SCONE_INIT_S asks for one start with the starting slack that it names, and
  // SCONE_ONE_ATTEMPT for the run as it was before the larger starts (see "one attempt"); with either nothing is
  // kept, nothing is recorded and no larger start is made.
  // [keep-beyond] Nor is any made in an attempt that has kept exact products of the change of variables beyond their
  // first limit: the larger starts come after the path of the run as it always was, which for such an attempt is the
  // second attempt (`watching`, in the driver of one objective).
  // Nor under --gap-rule distance (the same condition).  A larger start is judged by the certificate there too (a path
  // from the generic start is under the rule of the certificate whatever the option says); but with several objectives
  // an objective that it certifies can turn the exit status of the run from 1 to 0 where another objective has ended
  // on the estimate of that rule, which is no certificate.  Under that rule the run is the run that it always was.
  const int WATCH_ITERATIONS = 25;
  const double LARGER_SLACK[3] = {1e6, 1e12, 1e18};   // times the starting slack of the generic start itself
  struct StartKept {
    bool taken = false;
    // Of the driver of one objective: every variable that a path from the generic start, or the statements
    // between its end and the verdict, read and that they can change.  Among them what the path from a centred
    // point ended with, st_centred: the choice between the two ends, which stands in front of the verdict, moves it
    // into the state that is reported.  (Not kept, because nothing between the first generic start and the place in
    // front of the verdict writes them: the four variables that go with st_centred, which that choice only reads;
    // the centred point of the latest objective, `warm`, which only a centring writes; what the centring found
    // about a feasible set without interior, `flat`; the count of the objectives that failed, n_fail, which the
    // verdict changes after the place where a start is given up.)
    StateHi st, st_offer, st_centred;
    std::vector<Mp> ref;
    IpmResult res, res_offer;
    int mode = 2, total_iters = 0, n_refused = 0, unsure_budget = 0, gap_budget = 0, extensions_left = 0, extensions_refused = 0;
    bool have_centre = false, centring_failed = false, generic_tried = false, no_centre = false, have_cert = false, arrived = false;
    bool rows_short = false, have_offer = false, use_cert = false;
    Certificate cert, cert_offer;
    StageBase* st_stage = nullptr;
    StageBase* stage_offer = nullptr;
    double t_cert_refused = 0, offer_below = 0, unsure_below = 0;
    Mp rows_short_eta;
    size_t si_start = 0;
    // Of the run: the entries of --work (the driver adds entries on the way), which of them were set up and what
    // the solver of each keeps from one run to the next (IpmHistory), the anchor of the run, the floor under the
    // rows that the first certificate establishes with the entry that asks for it, and how many Newton iterations
    // the log of the output folder held.
    std::vector<std::string> ladder;
    std::vector<Rung> rungs;
    std::vector<char> entry_there;
    std::vector<IpmHistory> entry_history;
    std::vector<Mp> run_anchor;
    Mp run_anchor_depth;
    bool run_anchor_judged = false;
    CertSigma cert_sigma;
    size_t logged = 0;
  };
  // [larger-starts] ====================================================================================================

  // ---- objectives -----------------------------------------------------------------
  const int n = P.n;
  int n_fail = 0;
  if (!A.out.empty()) mkdir(A.out.c_str(), 0755);
  for (size_t oi = 0; oi < objs.size(); ++oi) {
    const Objective& ob = objs[oi];
    const double To = omp_get_wtime();
    // [sdpb-out]
    if (const int status = A.sdpb.begin(T0, To, oi, objs.size(), ob.label)) return status;
    // [sdpb-out]
    // objective in the preconditioned variables, normalised to unit length
    const std::vector<Mp> bt = pmp::objective_to_solver(P, ob.b);
    // (what the objective vector can differ by from that of its file, in the solver's variables: the rounding of the
    // product with the triangular matrix, and what the reader's bounds on its numbers are there.  For the certificate.)
    const Mp bt_err = up_add(pmp::objective_rounding(P, ob.b, bt), pmp::objective_input_error(P, ob.b_err));
    cert_cst_err = mag_mp(ob.cst_err);
    std::vector<Mp> bsc(n);
    Mp beta(0);
    for (int k = 0; k < n; ++k) beta += bt[k] * bt[k];
    beta = sqrt(beta);
    if (mpfr_zero_p(beta.v)) beta = Mp(1);
    for (int k = 0; k < n; ++k) bsc[k] = bt[k] / beta;
    if (objs.size() > 1 || !ob.label.empty()) printf("\n=== objective %zu/%zu  %s\n", oi + 1, objs.size(), ob.label.c_str());

    StateHi st;
    st.anchor = run_anchor;
    std::vector<Mp> ref;        // where the path started: the centred point, or the generic start
    IpmResult res;
    int mode = A.center ? 0 : 2, total_iters = 0;
    bool have_centre = false;   // ref is the centred point of this objective
    bool centring_failed = false, generic_tried = !A.center;
    bool no_centre = !A.center;   // the path that is being followed began at the generic start
    Certificate cert;           // of the state st, once have_cert
    bool have_cert = false;
    bool arrived = false;       // the path has ended with a point that passed (the certificate; under "distance", the estimate)
    // the entry of --work that produced st, whose arithmetic forms the factor for the certificate; the certificates
    // that refused a point, and what they took
    StageBase* st_stage = nullptr;
    double t_cert_refused = 0;
    int n_refused = 0;
    // A point that was refused had multipliers inside the cone, and what they miss of their equation is what the rows
    // that the exact products of the change of variables hand on can differ from the rows of the file, and nothing else:
    // the report names the option that holds the rows to more (the last point of the run can be another one, with
    // another reason).
    bool rows_short = false;
    Mp rows_short_eta;
    // After a refusal that more digits do not remove, no entry offers a point before the complementarity has come
    // below a tenth of that of the point refused (IpmOptions::offer_below): the same point is not offered twice.
    double offer_below = std::numeric_limits<double>::infinity();
    double unsure_below = std::numeric_limits<double>::infinity();   // (the same for the offers of the second kind: IpmOptions::unsure_below)
    // The last point of the path that an entry offered, that the certificate refused, and that was feasible in the
    // solver's blocks at --prec bits.  If the path ends at a point that is not feasible (an entry that went on to its
    // last digits after the refusal), this one is reported in its place: a run that cannot be certified ends at a
    // feasible y, whose b.y is a bound from below.
    // Offers of the second kind (IpmResult::unsure) that the path may still make: four in all.
    int unsure_budget = 4;
    // offers whose certificate held and whose bound was short of the gap asked, after which the same entry may go on
    // (per path; see where an offer is refused)
    int gap_budget = 6;
    StateHi st_offer;
    Certificate cert_offer;
    IpmResult res_offer;
    StageBase* stage_offer = nullptr;
    bool have_offer = false;
    auto back_to_the_offer = [&]() {
      if (arrived || !have_offer) return;
      if (!st.x.empty() && have_cert && cert.nviol == 0 && cert.nundecided == 0) return;
      st = st_offer; cert = cert_offer; res = res_offer; st_stage = stage_offer; have_cert = true;
      printf("  the path ended at a point that is not feasible: the last point that an entry of --work offered is reported in its place\n");
    };
    // The end of a path that is not feasible, where no entry has offered a point that was: it is moved towards the
    // anchor of the path, the deepest strictly feasible point that the entries have seen (StateHi::anchor),
    //     y <- y + theta (y_anchor - y),        c + A y <- (1 - theta) (c + A y) + theta (c + A y_anchor),
    // by twice the smallest theta = 2^-k at which every block is inside the cone at --prec bits (the feasible thetas
    // are an interval that ends at 1: the cone is convex).  An entry does the same in its own arithmetic before it
    // offers a point (Ipm::run); it cannot where its arithmetic does not resolve the slack at all (|y| = 1e44 in an
    // entry of 57 digits: c + A y is known to 1e-13 there, the entry never saw its iterate inside the cone, never
    // offered it, and the run ended at a y that violated a constraint by 4e-15 of its size, with multipliers that
    // passed the certificate).  Two evaluations of the blocks, at the end and at the anchor, and eliminations of
    // their combinations; then the certificate of the point that results, which decides as for any other point.
    auto to_the_anchor = [&]() {
      if (arrived || st.x.empty() || (int)st.anchor.size() != n || !have_cert) return;
      if (cert.nviol == 0 && cert.nundecided == 0) return;
      const double t0 = omp_get_wtime();
      const RowsAt r_end = rows_at(st.y), r_anc = rows_at(st.anchor);
      std::vector<Mp> s0(P.ptot), e0(P.ptot), s1(P.ptot), e1(P.ptot);
#pragma omp parallel
      {
        std::vector<Mp> sj, se;
#pragma omp for schedule(static)
        for (long j = 0; j < P.nblk; ++j) {
          const int pd = pdim(P.d[j]);
          block_at(r_end, j, sj, se);
          for (int a = 0; a < pd; ++a) { s0[P.offS[j] + a] = sj[a]; e0[P.offS[j] + a] = se[a]; }
          block_at(r_anc, j, sj, se);
          for (int a = 0; a < pd; ++a) { s1[P.offS[j] + a] = sj[a]; e1[P.offS[j] + a] = se[a]; }
        }
      }
      const long prec = (long)Mp::prec;
      // every block of (1 - 2^-k) S_end + 2^-k S_anchor inside the cone, with the bounds of both and of the combination
      auto inside = [&](long k, std::vector<Mp>* keep) {
        long bad = 0;
#pragma omp parallel reduction(+ : bad)
        {
          std::vector<Mp> v, e;
          Mp d, t, rel;
#pragma omp for schedule(static)
          for (long j = 0; j < P.nblk; ++j) {
            const int pd = pdim(P.d[j]);
            v.assign(pd, Mp()); e.assign(pd, Mp());
            for (int a = 0; a < pd; ++a) {
              const long i = P.offS[j] + a;
              int rounded = mpfr_sub(d.v, s1[i].v, s0[i].v, MPFR_RNDN);
              rounded |= mpfr_mul_2si(d.v, d.v, -k, MPFR_RNDN);
              rounded |= mpfr_add(v[a].v, s0[i].v, d.v, MPFR_RNDN);
              // |error| <= e0 + 2^-k (e0 + e1) + the rounding of the three operations
              mpfr_add(t.v, e0[i].v, e1[i].v, MPFR_RNDU);
              mpfr_mul_2si(t.v, t.v, -k, MPFR_RNDU);
              mpfr_add(e[a].v, e0[i].v, t.v, MPFR_RNDU);
              if (rounded) {
                mpfr_abs(t.v, s0[i].v, MPFR_RNDU);
                mpfr_abs(rel.v, s1[i].v, MPFR_RNDU);
                mpfr_add(t.v, t.v, rel.v, MPFR_RNDU);
                mpfr_mul_2si(t.v, t.v, 3 - prec, MPFR_RNDU);
                mpfr_add(e[a].v, e[a].v, t.v, MPFR_RNDU);
              }
            }
            if (pmp::block_sign(P.d[j], v.data(), e.data(), &rel) <= 0) ++bad;
            else if (keep)
              for (int a = 0; a < pd; ++a) (*keep)[P.offS[j] + a] = v[a];
          }
        }
        return bad == 0;
      };
      if (!inside(0, nullptr)) return;   // (the anchor itself is not inside the cone at --prec bits: nothing to move towards)
      // the largest k with 2^-k inside: doubling, then bisection
      long lo = 0, hi = 1;
      const long kmax = 2 * prec;
      while (hi <= kmax && inside(hi, nullptr)) { lo = hi; hi *= 2; }
      if (hi > kmax) return;   // (the end is feasible to the last bit by this test, and not by the certificate's: left as it is)
      while (hi - lo > 1) {
        const long mid = lo + (hi - lo) / 2;
        if (inside(mid, nullptr)) lo = mid; else hi = mid;
      }
      const long k = std::max(0L, lo - 1);   // twice the smallest: a margin for the check against the file
      StateHi moved = st;
      if (!inside(k, &moved.s)) return;
      Mp d;
      for (int i = 0; i < n; ++i) {
        mpfr_sub(d.v, st.anchor[i].v, st.y[i].v, MPFR_RNDN);
        mpfr_mul_2si(d.v, d.v, -k, MPFR_RNDN);
        mpfr_add(moved.y[i].v, st.y[i].v, d.v, MPFR_RNDN);
      }
      Certificate c2 = certificate(moved, ref, bt, bsc, beta, ob.cst, bt_err, st_stage, false, false);
      if (c2.nviol || c2.nundecided) return;   // (not inside by the certificate's own evaluation: the end stays as it was)
      st = std::move(moved); cert = c2;
      printf("  the path ended at a point that is not feasible: it is moved by 2^-%ld (%.1e) of the way towards the deepest feasible point of the\n"
             "    path, where every constraint holds at %ld bits, and that point is taken in its place (%.2f s)\n",
             k, std::ldexp(1.0, (int)-std::min(k, 1000L)), A.prec, omp_get_wtime() - t0);
      if (cert.ok && cert.gap < gap_tol) arrived = true;
    };
    // (what the path from a centred point ended with, while the generic start is tried after it: see below)
    StateHi st_centred;
    std::vector<Mp> ref_centred;
    IpmResult res_centred;
    Certificate cert_centred;
    StageBase* st_stage_centred = nullptr;
    if (A.center && !warm.y.empty()) { st.y = warm.y; st.s = warm.s; }
    if (A.center && flat.found) {
      // (an earlier objective has established it, and it is a property of the constraints: no centring is tried)
      printf("  the feasible set has no interior, as the centring of an earlier objective found (the lines are named there): the generic start is used\n");
      mode = 2; generic_tried = true; centring_failed = true; no_centre = true;
    }
    bool use_cert = metric_rule || no_centre;   // the rule of the path that is being followed (see below)
    size_t si_start = 0;        // the entry of --work at which the path goes on (the first, but for an entry that the driver has added)
    int extensions_left = 2;    // entries that the driver may still add to the default ladder for this objective (see where a path ends)
    int extensions_refused = 0; // of those that were added: at a point whose multipliers the certificate had refused
    // [larger-starts] (see THE LARGER STARTS, before the loop over the objectives)
    StartKept kept;                                                // what was held where the generic start of this objective began
    // The first path from the generic start is watched, and larger starts can follow it: not under the developer
    // setting SCONE_INIT_S, which asks for one start with the starting slack that it names, nor under
    // SCONE_ONE_ATTEMPT (see "one attempt").
    // [keep-beyond] Nor in an attempt that has kept exact products of the change of variables beyond their first limit
    // (second::first.kept, set after the change of variables and before the first objective): the path of the run as
    // it always was comes first, and a larger start only after it has failed; for such an attempt that path is the
    // second attempt, which follows if this one returns 1, keeps the exact products within the first limit alone, and
    // has the larger starts.  Here an objective is then driven by the statements of a run under SCONE_ONE_ATTEMPT:
    // nothing is kept, nothing recorded, no larger start made, and no line of the larger starts printed.
    // Nor under --gap-rule distance (metric_rule is false; see THE LARGER STARTS): the same statements, and nothing
    // is said.
    const bool watching = getenv("SCONE_INIT_S") == nullptr && !one_attempt && !second::first.kept && metric_rule;
    const double own_slack = IpmOptions().init_s;                  // the starting slack of the generic start itself (where it is watched)
    int larger = 0;            // 0: the generic start has its own starting slack; k: LARGER_SLACK[k - 1] times that
    bool own_last = false;     // the generic start with its own starting slack is being made once more, after the larger ones: it is not watched
    bool entry_left = false;   // the watch has ended the entry of --work that has just run (on a larger start)
    // What the watch recorded on the first path from the generic start, the first time that its count was reached
    // there: that it was, in which entry of --work, in which of the runs of that entry on the path, at which
    // iteration of that run, and with which rho.  (Variables of the larger starts: no statement that the driver had
    // before reads them.)
    bool watch_seen = false;
    std::string seen_entry;
    int seen_run = 0, seen_at = 0;
    double seen_rho = 0;
    std::vector<int> runs_on_first;   // how many times each entry of --work has run on that path so far
    int starts_done = 0;       // the starts from the generic start whose result is not reported for this objective, ...
    long iters_done = 0;       // ... the iterations that they had taken, ...
    std::string slacks_done;   // ... and their starting slacks, for the NOTEs ("1, 1e+06")
    auto slack_text = [](double v) { char t[32]; snprintf(t, sizeof t, "%g", v); return std::string(t); };
    auto iterations_text = [](long n) { return std::to_string(n) + (n == 1 ? " iteration" : " iterations"); };
    auto ordinal = [](int k) { return std::to_string(k) + (k % 100 >= 11 && k % 100 <= 13 ? "th" : k % 10 == 1 ? "st" : k % 10 == 2 ? "nd" : k % 10 == 3 ? "rd" : "th"); };
    auto keep_start = [&]() {
      kept.taken = true;
      kept.st = st; kept.st_offer = st_offer; kept.st_centred = st_centred; kept.ref = ref; kept.res = res; kept.res_offer = res_offer;
      kept.mode = mode; kept.total_iters = total_iters; kept.n_refused = n_refused; kept.unsure_budget = unsure_budget; kept.gap_budget = gap_budget;
      kept.extensions_left = extensions_left; kept.extensions_refused = extensions_refused;
      kept.have_centre = have_centre; kept.centring_failed = centring_failed; kept.generic_tried = generic_tried; kept.no_centre = no_centre;
      kept.have_cert = have_cert; kept.arrived = arrived; kept.rows_short = rows_short; kept.have_offer = have_offer; kept.use_cert = use_cert;
      kept.cert = cert; kept.cert_offer = cert_offer; kept.st_stage = st_stage; kept.stage_offer = stage_offer;
      kept.t_cert_refused = t_cert_refused; kept.offer_below = offer_below; kept.unsure_below = unsure_below;
      kept.rows_short_eta = rows_short_eta; kept.si_start = si_start;
      kept.ladder = ladder; kept.rungs = rungs;
      kept.entry_there.assign(stages.size(), 0);
      kept.entry_history.assign(stages.size(), IpmHistory());
      for (size_t i = 0; i < stages.size(); ++i)
        if (stages[i]) { kept.entry_there[i] = 1; kept.entry_history[i] = stages[i]->history(); }
      kept.run_anchor = run_anchor; kept.run_anchor_depth = run_anchor_depth; kept.run_anchor_judged = run_anchor_judged;
      kept.cert_sigma = cert_sigma;
      kept.logged = A.sdpb.iterations.size();
    };
    auto back_to_start = [&]() {
      st = kept.st; st_offer = kept.st_offer; st_centred = kept.st_centred; ref = kept.ref; res = kept.res; res_offer = kept.res_offer;
      mode = kept.mode; total_iters = kept.total_iters; n_refused = kept.n_refused; unsure_budget = kept.unsure_budget; gap_budget = kept.gap_budget;
      extensions_left = kept.extensions_left; extensions_refused = kept.extensions_refused;
      have_centre = kept.have_centre; centring_failed = kept.centring_failed; generic_tried = kept.generic_tried; no_centre = kept.no_centre;
      have_cert = kept.have_cert; arrived = kept.arrived; rows_short = kept.rows_short; have_offer = kept.have_offer; use_cert = kept.use_cert;
      cert = kept.cert; cert_offer = kept.cert_offer; st_stage = kept.st_stage; stage_offer = kept.stage_offer;
      t_cert_refused = kept.t_cert_refused; offer_below = kept.offer_below; unsure_below = kept.unsure_below;
      rows_short_eta = kept.rows_short_eta; si_start = kept.si_start;
      // (the entries that the driver has added since are gone with these two)
      ladder = kept.ladder; rungs = kept.rungs;
      // An entry that was set up since is taken down: it is set up anew when its turn comes, as in a run in which
      // this is the first generic start.  The others get back what their solvers kept.
      for (size_t i = 0; i < stages.size(); ++i) {
        if (i < kept.entry_there.size() && kept.entry_there[i]) stages[i]->set_history(kept.entry_history[i]);
        else stages[i].reset();
      }
      stages.resize(kept.entry_there.size());
      run_anchor = kept.run_anchor; run_anchor_depth = kept.run_anchor_depth; run_anchor_judged = kept.run_anchor_judged;
      cert_sigma = kept.cert_sigma;
      A.sdpb.iterations.erase(A.sdpb.iterations.begin() + (std::ptrdiff_t)kept.logged, A.sdpb.iterations.end());
    };
    // A start from the generic start has given no result that the verdict calls solved: the first one, which is the
    // path of a run without the larger starts and has come to its own end, or a larger one, which the watch has
    // ended or which has come to its end.  The NOTE of the report: why (`reason`: whole sentences of the place that
    // calls this), and what comes next; then everything is put back, and the next start is set: the next larger
    // starting slack, or, after the last of them, the generic start with its own starting slack once more, not
    // watched.  iters: the path iterations of the start that is given up.
    // (Every sentence here that speaks of the lines after it says where they end.)
    auto start_again = [&](const std::string& reason, long iters) {
      const bool first = !larger;   // (the start that is given up is the first one)
      ++starts_done;
      iters_done += iters;
      slacks_done += (slacks_done.empty() ? "" : ", ") + slack_text(larger ? LARGER_SLACK[larger - 1] * own_slack : own_slack);
      back_to_start();
      printf("  NOTE: %s\n", reason.c_str());
      if (larger < 3) {
        ++larger;
        printf("    The generic start is made again, from the first entry of --work, with the starting slack %s; nothing of the %s\n"
               "    is used.\n", slack_text(LARGER_SLACK[larger - 1] * own_slack).c_str(), first ? "path above" : "start before it");
        // (the words "starting slack" and "the watch" are explained where they first stand in the report of an objective)
        if (first)
          printf("    (The starting slack: at its first point a generic start adds a multiple of the unit matrix to the slack matrix c + A y of\n"
                 "    every constraint, so that the smallest eigenvalue of every one is at least this number.  It was %s on the path above.\n"
                 "    The watch: on a start that is made again with a larger starting slack, an entry of --work in which the sign described\n"
                 "    above shows again is ended there, and its line says \"ended by the watch\".)\n", slack_text(own_slack).c_str());
        printf("    The lines of that start follow.  They end at the NOTE that says why it gave no result, or, if it gives the result of this\n"
               "    objective, at the end of the report of this objective, whose last NOTE then names this starting slack.\n");
      } else {
        larger = 0;
        own_last = true;
        printf("    No larger starting slack is tried: with the starting slacks %s the generic start gave no result that\n"
               "    the run can report as solved.  It is now made once more as the run made it first: with the starting slack %s and not\n"
               "    watched, every entry of --work with its own limits, from the state in which that first start began.  From here to the\n"
               "    end of the report of this objective the lines are those of that start and of what the run makes of it: the lines of the\n"
               "    first path from the generic start, which stand above the first NOTE of these starts, are repeated (times apart), and the\n"
               "    result of this objective follows them.\n",
               slacks_done.c_str(), slack_text(own_slack).c_str());
      }
    };
    // (a larger start whose result the verdict does not call solved comes back to this label)
  the_paths:
    // [larger-starts]
    for (;;) {
      // Which rule the entries of this path apply.  The rule of the certificate, unless --gap-rule distance asks for
      // the estimate of that rule; and that estimate exists only on a path from a centred point (twice the
      // way travelled from it), so a path that began at the generic start is under the rule of the certificate whatever
      // the option says.  (A generic start can stop one unit from its origin in a feasible set 1e30 units long, and
      // twice that way is no distance to the optimum.)
      use_cert = metric_rule || no_centre;
      for (size_t si = si_start; si < ladder.size();) {
        // [larger-starts] the generic start of this objective begins here for the first time: what the driver holds is kept
        if (watching && mode == 2 && !kept.taken) keep_start();
        StageBase& sg = stage(si);
        const std::string tag = "[" + sg.name + "]";
        IpmOptions opt = options(sg, tag);
        // [larger-starts] The starting slack of a larger start.  And the watch, on every path from the generic start but
        // the one that is made last: on the first of them, the path of a run without the larger starts, it only records
        // (two members of the options that nothing but the watch of Ipm::run reads); on a larger start it ends the entry.
        if (larger) opt.init_s = LARGER_SLACK[larger - 1] * own_slack;
        if (watching && no_centre && !own_last) { opt.watch = WATCH_ITERATIONS; opt.watch_records = larger == 0; }
        opt.obj_scale = to_double(beta);
        opt.obj_const = to_double(ob.cst);
        opt.gap_metric = use_cert;
        opt.offer_below = offer_below;
        opt.unsure_below = unsure_below;
        opt.unsure_offers = unsure_budget;
        if (!A.cone.empty()) opt.no_interior = no_interior;
        double mu1 = 0;
        int itc = 0;
        const double ts = omp_get_wtime();
        const bool more = si + 1 < ladder.size();
        res = sg.solve(bsc, st, mode, opt, mu1, itc, &warm, ref);
        // [larger-starts] On the first path from the generic start the watch has only recorded.  What it recorded is taken
        // from the result the first time that there is something: into variables of the larger starts, and nothing else
        // is written here.
        if (opt.watch_records) {
          if (runs_on_first.size() <= si) runs_on_first.resize(si + 1, 0);
          ++runs_on_first[si];
          if (res.watch_seen && !watch_seen) { watch_seen = true; seen_entry = tag; seen_run = runs_on_first[si]; seen_at = res.watch_at; seen_rho = res.watch_rho; }
        }
        // On a larger start the watch has ended this entry: the line of the entry, and the path is left (after this loop).
        // (The NOTE that the line names is the next line of the report that begins with "  NOTE:": the lines about
        // factorisations through QR, which can stand between the two, have no such beginning.)
        if (res.watch_left) {
          printf("%s %s: ended by the watch after %d iterations (the next NOTE says what it saw); stage time %.2f s (path: scaling %.2f, Schur %.2f, Cholesky %.2f, "
                 "rest %.2f)\n", tag.c_str(), mode == 1 ? "continued" : centring_failed ? "generic start (the centring failed)" : "generic start", res.iters,
                 omp_get_wtime() - ts, res.t_scal, res.t_schur, res.t_chol, res.t_rest);
          qr_report(tag, res, "");
          entry_left = true;
          break;
        }
        // [larger-starts]
        total_iters += res.iters;
        debug_memory(("an entry of --work has run: " + sg.name).c_str());
        take_anchor(st);
        if (mode == 0 && itc < 0) {
          // The centring failed.  For lack of digits, as far as the iteration can tell (CENTRE_FAILED): a higher
          // precision may centre where this one could not, and a centred start is worth more than a generic one,
          // so the next entry of --work is tried first, and the generic start only when the centring has failed
          // in all of them (then from the first entry again).  For a reason that no precision changes: the
          // feasible set has no interior, the iteration limit was reached with every digit it needed, or there
          // is no objective.  Then the other entries would repeat the same iterations, and the generic start
          // comes at once.
          const double took = omp_get_wtime() - ts;
          if (itc == CENTRE_NO_INTERIOR && flat.infeasible) {
            // The combination that stopped the centring shows that no y satisfies the constraints (see Flat): the run
            // ends here, as it ends where the reader finds a file infeasible.
            fflush(stdout);
            fprintf(stderr, "%s, line %ld: %s\n", A.cone.c_str(), flat.infeasible_line + 1, flat.why_infeasible.c_str());
            stages.clear();
            if (flat.file) flat.file->close_();
            return 3;
          }
          const bool whatever_the_precision = itc == CENTRE_NO_INTERIOR || itc == CENTRE_LIMIT || itc == CENTRE_NO_OBJECTIVE;
          if (itc == CENTRE_NO_INTERIOR)
            printf("%s the centring was stopped (%.2f s): the feasible set has no interior, and an interior-point iteration needs one.\n"
                   "%s   %s\n"
                   "%s   This does not depend on the precision: the centring is not repeated at the other entries of --work, and the\n"
                   "%s   generic start, which does not need an interior to begin, is tried.\n",
                   tag.c_str(), took, tag.c_str(), flat.sentence.c_str(), tag.c_str(), tag.c_str());
          else if (itc == CENTRE_LIMIT)
            printf("%s the centring did not arrive within its %d iterations (%.2f s), and not for lack of digits: this arithmetic resolved\n"
                   "%s   every slack and every Newton step to the end.  More digits would repeat the same iterations, so the centring is\n"
                   "%s   not tried at the other entries of --work: %s\n",
                   tag.c_str(), opt.center_maxit, took, tag.c_str(), tag.c_str(), "falling back to a generic start");
          else if (itc == CENTRE_NO_OBJECTIVE)
            printf("%s the objective vector is zero: there is no central path of the objective to centre on, at any precision; a generic start is used\n",
                   tag.c_str());
          else
            printf("%s the centring failed at this precision (%.2f s): %s\n", tag.c_str(), took,
                   more ? "trying the next entry of --work" : "falling back to a generic start");
          qr_report(tag, res, "in that centring: ");
          centring_failed = true;
          if (more && !whatever_the_precision) ++si;
          else { mode = 2; si = 0; generic_tried = true; no_centre = true; use_cert = true; }   // (a path without a centred point: the rule of the certificate)
          continue;
        }
        if (st.x.empty()) {   // (generic start: the Schur complement of the rows could not be factorised in this arithmetic)
          printf("%s generic start: no starting point could be computed at this precision%s\n", tag.c_str(),
                 more ? "; trying the next entry of --work" : "");
          qr_report(tag, res, "in that attempt: ");
          if (!more) break;
          ++si;
          continue;
        }
        if (mode == 0) {
          printf("%s centred on the path at mu = %.3e in %d Newton iterations\n", tag.c_str(), mu1, itc);
          have_centre = true;
        }
        // (an entry that stops with its test passed has "reached its target" by its own word; under the rule of the
        // certificate that word offers the point to the certificate, and no more)
        printf("%s %s: %s after %d iterations; stage time %.2f s (path: scaling %.2f, Schur %.2f, Cholesky %.2f, rest %.2f)\n", tag.c_str(),
               mode == 0 ? "path following" : mode == 1 ? "continued" : centring_failed ? "generic start (the centring failed)" : "generic start",
               res.status == 0 ? "target reached" : res.status == 1 ? "iteration limit" : "no further progress at this precision",
               res.iters, omp_get_wtime() - ts, res.t_scal, res.t_schur, res.t_chol, res.t_rest);
        if (res.kept >= 0)
          printf("%s   the iterate that is kept is that of iteration %d, the best of this stage: the later ones lost digits\n", tag.c_str(), res.kept);
        if (res.status == 0 && res.theta > 0)
          printf("%s   the point that is handed on is that iterate moved by %.1e of the way towards the deepest feasible point of the path, so that\n"
                 "%s   every slack is above the rounding of this arithmetic\n", tag.c_str(), res.theta, tag.c_str());
        if (res.status == 0 && res.restored)
          printf("%s   the point that is handed on is not that iterate, at which c + A y is outside the cone by more than rounding, but the point of a\n"
                 "%s   full step towards the centre of that iterate, at which every constraint holds as this arithmetic sees it; the multipliers are\n"
                 "%s   those of the iterate\n", tag.c_str(), tag.c_str(), tag.c_str());
        if (res.status == 0 && res.unsure)
          printf("%s   (the complementarity alone is within the gap asked; what the multipliers miss of their equation, rho = %.1e in their own metric,\n"
                 "%s   is above the limit of an entry and has stopped coming down: the point is offered to the certificate all the same)\n",
                 tag.c_str(), res.rho, tag.c_str());
        if (getenv("SCONE_DEBUG") && res.n_prod > 0)
          fprintf(stderr, "%s [debug] Schur complement, centring included: %ld products of %ld x %d, %.3f s in the product itself (%.2f ms each), %.3f s in scaling the rows before it\n",
                  tag.c_str(), res.n_prod, P.m, P.n, res.t_prod, 1e3 * res.t_prod / (double)res.n_prod, res.t_rows);
        if (res.lin_iters > 0) printf("%s   inner conjugate-gradient iterations: %ld\n", tag.c_str(), res.lin_iters);
        if (res.used_qr) printf("%s   the last iterations factorised through QR (Schur complement too ill-conditioned for Cholesky)\n", tag.c_str());
        qr_report(tag, res, "");
        mode = 1;
        st_stage = &sg;
        have_cert = false;
        if (res.status == 0 && use_cert) {
          // The entry offers its point.  The certificate decides, at --prec bits; the run never ends as solved on the
          // word of an entry.  If the certificate refuses, the run goes on at the next entry of --work, from this point.
          cert = certificate(st, ref, bt, bsc, beta, ob.cst, bt_err, &sg, true, false);
          have_cert = true;
          const bool in_cone = cert.nviol == 0 && cert.nundecided == 0;
          if (in_cone && cert.ok && cert.gap < gap_tol) { arrived = true; break; }
          ++n_refused;
          t_cert_refused += cert.seconds;
          if (in_cone && !cert.ok && P.ortho.fast && mpfr_number_p(cert.eta.v) && cert.nhbad == 0 && cert.nhundecided == 0 && cert.lam_block >= 0 &&
              !(cert.e_norm > Mp(4) * cert.e_rows) && cert.e_rows > up_add(cert.e_round, cert.e_obj) && !(cert.e_rows_in * Mp(2) > cert.e_rows) &&
              !rows_short) {
            rows_short = true;
            rows_short_eta = cert.eta;
          }
          // The certificate holds and its bound is short of the gap asked, by the complementarity of its multipliers and
          // not by an allowance: what brings that down is more iterations, of this same entry (its digits were enough
          // for a certificate).  If the entry ended there, and with it, at the last entry of --work, the path, a
          // run would stop 3e-10 from an optimum that its next two iterations reach.  A few times on one path.
          const bool short_of_gap = !res.unsure && in_cone && cert.ok && gap_budget > 0 && res.comp > 0 && std::isfinite(res.comp) &&
                                    !(cert.bound_allow > cert.slack_term * Mp(0.25));
          const char* next = res.unsure ? "not this point" : short_of_gap ? "not yet" : more ? "continuing at the next precision" : "this was the last entry of --work";
          bool gate = true;   // the refusal is not one that more digits alone remove
          if (cert.nviol) { printf("%s the point is not feasible at %ld bits: %s\n", tag.c_str(), A.prec, next); gate = false; }
          else if (cert.nundecided) {
            printf("%s %ld bits do not decide whether the point is feasible (%ld blocks): %s\n", tag.c_str(), A.prec, cert.nundecided, next);
            gate = false;
          } else if (cert.nxbad || cert.nxundecided)
            printf("%s the multipliers of this point are not all inside their cones at %ld bits: %s\n", tag.c_str(), A.prec, next);
          else if (!mpfr_number_p(cert.eta.v))
            printf("%s the certificate at %ld bits could not be evaluated for this point (%s): %s\n", tag.c_str(), A.prec,
                   cert.nhbad || cert.nhundecided ? "the multipliers, corrected or not, are not shown to be inside their cones"
                   : !(cert.sigma > Mp(0)) ? "no floor under the singular values of the rows" : "no floor under the eigenvalues of the multipliers", next);
          else if (!cert.ok)
            // (the entry computed its rho from a residual that carries the rounding of its arithmetic: here everything is evaluated from the rows)
            printf("%s the certificate at %ld bits refuses this point: eta = %s where it must be at most %.1f (this entry had rho = %.1e): %s\n",
                   tag.c_str(), A.prec, mp_str(cert.eta, 3).c_str(), CERT_ETA_MAX, res.rho, next);
          else
            printf("%s the certificate holds at %ld bits (eta = %s), and its upper bound is not within the gap asked (relative gap %s): %s\n",
                   tag.c_str(), A.prec, mp_str(cert.eta, 3).c_str(), mp_str(cert.gap, 3).c_str(), next);
          if (gate && res.comp > 0 && std::isfinite(res.comp)) {
            if (res.unsure) unsure_below = std::min(unsure_below, 0.1 * res.comp);
            else offer_below = std::min(offer_below, 0.1 * res.comp);
          }
          const bool again = (res.unsure && gate) || short_of_gap;   // this entry has not come to its end
          if (res.unsure) --unsure_budget;
          if (short_of_gap) --gap_budget;
          res.status = 2;
          if (in_cone) { st_offer = st; cert_offer = cert; res_offer = res; stage_offer = &sg; have_offer = true; }
          if (again) {
            // (the same entry goes on from this point.  After an offer of the second kind: its own test was never
            // passed, and from a false optimum the path still leads to the true one.  After a certificate that was
            // short of the gap: see above.  The next offer needs a tenth of this complementarity.)
            printf("%s   this entry goes on from that point\n", tag.c_str());
            have_cert = false;
            continue;
          }
        } else if (res.status == 0 && res.gap < A.gap) {
          // The rule "distance" (a path from a centred point).  A rung may believe a point feasible that is not, when a
          // slack is below what its arithmetic resolves; and it has computed the residual of the multiplier equation in
          // that arithmetic, where a residual below its last digit is zero and the gap is then complementarity alone.
          // The estimate is evaluated at high precision before leaving the ladder.
          if (!more) break;
          cert = certificate(st, ref, bt, bsc, beta, ob.cst, bt_err, &sg, true, true);
          have_cert = true;
          if (cert.nviol) printf("%s the point is not feasible at %ld bits: continuing at the next precision\n", tag.c_str(), A.prec);
          else if (cert.nundecided)
            printf("%s %ld bits do not decide whether the point is feasible (%ld blocks): continuing at the next precision\n", tag.c_str(), A.prec, cert.nundecided);
          else if (!(P.radius > 0) && cert.rmax > feas_tol)
            printf("%s the residual of the multiplier equation is above --feas at %ld bits: continuing at the next precision\n", tag.c_str(), A.prec);
          else if (!(cert.gap < gap_tol))
            printf("%s the gap is not reached when it is evaluated at %ld bits: continuing at the next precision\n", tag.c_str(), A.prec);
          else break;
          have_cert = false;
          res.status = 2;
        }
        ++si;
      }
      // [larger-starts] The watch has ended the last entry that ran, on a larger start: the path is left, and the next start is made.
      if (entry_left) {
        entry_left = false;
        const long iters = (long)(total_iters - kept.total_iters) + res.iters;   // (those of the entries of this path before the last, and of the last)
        char why[1200];
        snprintf(why, sizeof why,
                 "the path from the generic start with the starting slack %s is left after %ld iterations%s: the watch has ended its\n"
                 "    entry of --work.  At each of the last %d iterations of that entry it had c + A y - s below %.0e (y satisfies every constraint to\n"
                 "    within that, in the units of the solver), rho above %g (%.1e at the last: by the entry's measure the multipliers are far from a\n"
                 "    solution of their equation, and the iterate from the central path), and both step lengths below %g (the columns c+Ay-s, rho,\n"
                 "    step-y and step-x of the table of its iterations, which is printed without --quiet).",
                 slack_text(LARGER_SLACK[larger - 1] * own_slack).c_str(), iters,
                 iters == (long)res.iters ? "" : (", " + std::to_string(res.iters) + " of them in the entry that the watch ended").c_str(),
                 WATCH_ITERATIONS, WATCH_SLACK, WATCH_RHO, res.rho, WATCH_STEP);
        start_again(why, iters);
        continue;
      }
      // [larger-starts]
      if (!use_cert && !arrived) {
        // (rule "distance": the last entry's own word; the estimate is evaluated below)
        arrived = !st.x.empty() && res.status == 0 && res.gap < A.gap;
      }
      if (arrived) break;
      // The path has ended without a point that passed.  Under the rule of the certificate, what it ended with is put
      // to the certificate here, whichever start the path had: a point that no entry offered is still a point.  (The
      // correction of its multipliers is tried if the entry's own number says that they are near a solution of their
      // equation, rho within the entry's limit, also where the complementarity is not within the gap yet: what comes
      // out decides what is done next.)
      bool near_end = false;   // the certificate holds at a feasible point of this path, and its bound is short of the gap
      if (use_cert && !st.x.empty()) {
        if (!have_cert) {
          const bool rho_ok = res.rho >= 0 && res.rho <= 0.5;
          cert = certificate(st, ref, bt, bsc, beta, ob.cst, bt_err, st_stage, rho_ok, false);
          have_cert = true;
          if (cert.nviol == 0 && cert.nundecided == 0 && cert.ok && cert.gap < gap_tol) { arrived = true; break; }
        }
        back_to_the_offer();
        to_the_anchor();
        if (arrived) break;
        near_end = cert.nviol == 0 && cert.nundecided == 0 && cert.ok;
        // ONE MORE ENTRY.  The certificate holds here: y is feasible, multipliers inside the cone are exhibited, and
        // the optimum is known to lie within the bound, which is short of the gap asked because the last entry of
        // --work came to the end of its digits before the complementarity was small enough.  What takes the path to
        // its end is an entry with more digits, and one that factorises in its own arithmetic: a mixed entry (mpN/dd)
        // ends where a factor in double-double no longer preconditions its solves.  With the default ladder the
        // driver adds that entry itself, mpN with N from the bits of the last entry and from how far the
        // complementarity has to come down, and the path goes on from this point (twice at most for an objective).
        // A ladder that was given with --work is the user's: nothing is added, and the report names the entry.
        // (Without it a large problem ended "NOT converged" 4.5e-8 below its optimum, a second
        // path from the generic start included; with the ladder dd,mp192/dd,mp256 the same problem is certified.)
        // Only where it is the complementarity that misses the gap.  Where the allowance of the bound alone misses it
        // (the objective or the rows of the file known to too few digits at this --prec), no entry changes that: an
        // entry added there would run for one iteration, and the report would say that the last entry had "come to the end of
        // its digits" right after that entry had reached its target.  (res.status is 2 here also after an entry that
        // reached its own target and whose point the certificate did not take: see where the certificate refuses.)
        Mp room_now = abs(cert.dobj) + abs(cert.dobj);
        if (room_now < Mp(1)) room_now = Mp(1);
        room_now *= gap_tol;
        const bool allowance_misses = near_end && cert.bound_allow > room_now * Mp(0.25);
        if (near_end && res.status == 2 && !allowance_misses && !A.work_given && extensions_left > 0) {
          const long shrink = mpfr_regular_p(cert.slack_term.v) && mpfr_regular_p(room_now.v)
                                  ? std::max(1L, (long)mpfr_get_exp(cert.slack_term.v) - (long)mpfr_get_exp(room_now.v) + 4) : 16;
          long bits = 64 * ((rungs.back().bits + shrink + shrink / 2 + 16 + 63) / 64);
          bits = std::max(bits, 256L);
          if (bits <= rungs.back().bits) bits = 64 * (rungs.back().bits / 64 + 1);
          if (bits <= A.prec) {
            Rung added;
            added.bits = bits;
            added.mp = true;
            ladder.push_back("mp" + std::to_string(bits));
            rungs.push_back(added);
            --extensions_left;
            printf("  the last entry of --work ended at a point where the certificate holds (eta = %s), short of the gap asked by the\n"
                   "    complementarity of its multipliers: the optimum is within %s of b.y, and the gap asked leaves room for %s.\n"
                   "    One more entry is added to the ladder, %s (multiprecision throughout; --work %s names the ladder), and the\n"
                   "    path goes on from this point.\n", mp_str(cert.eta, 3).c_str(), mp_str(cert.pobj - cert.dlow, 3).c_str(), mp_str(room_now, 3).c_str(),
                   ladder.back().c_str(), ladder_text().c_str());
            si_start = ladder.size() - 1;
            mode = 1;
            have_cert = false;
            continue;
          }
        }
        // ONE MORE ENTRY, where the certificate refuses at the end of the last path.  y is feasible, complementarity
        // alone is within the gap asked, the multipliers of the iteration are inside the cone, and what they miss of
        // their equation is too much for the smallest of them: multipliers of very different sizes (an LP whose
        // certifying multipliers are (t, 1e-50 (1 + t), 1 + t) ended here, at the right b.y, where a third entry
        // certifies it), or a point at which the iteration stands and from which more digits let it travel on.
        // Not where the entry's rho is 1 to six digits, the signature of a problem without multipliers inside the
        // cone (a direction of the feasible set that the objective ignores, an optimum that is not attained): more
        // digits change nothing there.  Nor where what the multipliers miss is an allowance (the rows that the solver
        // holds against the rows of the file, the objective vector, the rounding of the evaluation): the iteration
        // has nothing to add to that.  The default ladder only, and within the two entries of an objective.
        if (!near_end && generic_tried && !A.work_given && extensions_left > 0 && cert.nviol == 0 && cert.nundecided == 0 && cert.nxbad == 0 &&
            cert.nxundecided == 0 && !cert.ok && !cert.flat && mpfr_number_p(cert.eta.v) && cert.lam_block >= 0 && !(res.rho >= 1.0 && res.rho < 1.000001) &&
            cert.e_norm > Mp(4) * up_add(up_add(cert.e_round, cert.e_rows), cert.e_obj)) {
          const long bits = std::max(256L, 64 * (rungs.back().bits / 64 + 1));
          if (cert.slack0 < room_now && bits <= A.prec) {
            Rung added;
            added.bits = bits;
            added.mp = true;
            ladder.push_back("mp" + std::to_string(bits));
            rungs.push_back(added);
            --extensions_left;
            ++extensions_refused;
            printf("  the last entry of --work ended at a point that satisfies the constraints, with complementarity within the gap asked and\n"
                   "    multipliers inside the cone that the certificate refuses (eta = %s): they miss their equation by more than the smallest\n"
                   "    of them allows.  One more entry is added to the ladder, %s (multiprecision throughout; --work %s names the\n"
                   "    ladder), and the path goes on from this point.\n", mp_str(cert.eta, 3).c_str(), ladder.back().c_str(), ladder_text().c_str());
            si_start = ladder.size() - 1;
            mode = 1;
            have_cert = false;
            continue;
          }
        }
      }
      // [larger-starts] A larger start has ended without a point that passed (whatever ended it): the next start.
      // (Not the first path from the generic start: `larger` is 0 on it, and it goes on through the statements below
      // to the place in front of the verdict, as it does in a run without the larger starts.)
      if (larger && !arrived) {
        const std::string slack = slack_text(LARGER_SLACK[larger - 1] * own_slack);
        const long iters = (long)(total_iters - kept.total_iters);
        std::string why;
        if (st.x.empty()) why = "with the starting slack " + slack + " the generic start gave no starting point in any entry of --work.";
        else if (near_end)
          why = "the path from the generic start with the starting slack " + slack + " ended after " + iterations_text(iters) +
                " at a point where the certificate\n    holds with a relative gap of " + mp_str(cert.gap, 3) + ", which is not within the gap asked.";
        else
          why = "the path from the generic start with the starting slack " + slack + " ended after " + iterations_text(iters) +
                " at a point without a certificate\n    (the lines above say how its last entry of --work ended).";
        start_again(why, iters);
        continue;
      }
      // [larger-starts]
      if (generic_tried) break;
      // The path from the centred point has ended without a point that passed.  The generic start gets its turn,
      // from the first entry of --work: a centring can "succeed" far out along a direction in which the feasible
      // set is unbounded, or at a point that is no centre at all (a false centre, at the last digits of an entry),
      // from where no path leads to the optimum, in a problem that the generic start solves.  Under the rule
      // "distance" it is tried only where a centring had failed on the way.
      if (!use_cert && !centring_failed) break;
      // Not where the certificate holds at the end of the centred path: there the optimum is known to lie within the
      // bound, the path was the right one, and what is missing is digits, which a second path through the same
      // entries does not have either.
      if (use_cert && near_end) break;
      printf("  the path from that centred point did not arrive: the generic start is tried, from the first entry of --work\n");
      st_centred = std::move(st); ref_centred = ref; res_centred = res; st_stage_centred = st_stage; cert_centred = cert;
      const bool had_cert = have_cert;
      st = StateHi(); ref.clear();
      st.anchor = run_anchor;
      mode = 2; generic_tried = true; have_cert = false; no_centre = true;
      si_start = 0;
      offer_below = unsure_below = std::numeric_limits<double>::infinity();
      have_offer = false;
      unsure_budget = 4;
      gap_budget = 6;
      if (!had_cert) cert_centred = Certificate();
    }
    // (a spread of 2^64 between the scales of the constraints is not ordinary, and is named when the solve fails.  On the
    // exact products of a file whose scales are too far apart for them, a weak column can be their own mixing and its
    // record the wrong one: there the note under "preconditioning" has said which record stands apart.)
    const std::string trouble = P.ortho.fast && P.ortho.apart.far.what != Apart::nothing
                                    ? "the exact products of the change of variables, on a file whose scales are too far apart for them (the note "
                                      "above). --ortho auto, the default, leaves such a file to Gram-Schmidt."
                                    : scale_trouble(64);
    if (st.x.empty() && st_centred.x.empty()) {
      printf("  FAILED: no starting point could be computed in any entry of --work%s\n", A.center ? ", neither by centring nor by the generic start" : "");
      if (!trouble.empty()) printf("  a likely reason: %s\n", trouble.c_str());
      ++n_fail;
      continue;
    }
    const double Ts = omp_get_wtime();
    // The state that is reported.  The one that arrived, if one did.  Otherwise the end of the path, certified here if
    // it can be: a point that no entry offered is still a point, and the certificate does not need the word of an
    // entry (the entries' test is the cheaper of the two, not the stronger).
    const bool use_cert_final = metric_rule || no_centre;
    if (!st.x.empty() && !have_cert) {
      cert = certificate(st, ref, bt, bsc, beta, ob.cst, bt_err, st_stage, false, !use_cert_final);
      have_cert = true;
      if (use_cert_final && cert.nviol == 0 && cert.nundecided == 0 && cert.ok && cert.gap < gap_tol) arrived = true;
    }
    if (use_cert_final) {
      back_to_the_offer();
      to_the_anchor();
    }
    bool reported_centred = false;   // what is reported is the end of the path from the centred point, after the generic start was tried
    if (!st_centred.x.empty()) {
      // Both paths were tried.  The generic start is reported if it arrived; otherwise the better of the two ends: a
      // point that is feasible before one that is not, and of two feasible points the one with the larger objective
      // (b.y at a feasible point is a bound from below, and the larger one says more).
      const bool gen_ok = !st.x.empty() && cert.nviol == 0 && cert.nundecided == 0;
      const bool cen_ok = cert_centred.nviol == 0 && cert_centred.nundecided == 0 && mpfr_number_p(cert_centred.dobj.v) && !mpfr_zero_p(cert_centred.ynorm.v);
      bool take_centred = false;
      if (!arrived) {
        if (st.x.empty()) take_centred = true;
        else if (cen_ok && (!gen_ok || !(cert.dlow > cert_centred.dlow))) take_centred = true;
        else if (!cen_ok && !gen_ok) take_centred = true;
      }
      if (take_centred) {
        st = std::move(st_centred); ref = ref_centred; res = res_centred; st_stage = st_stage_centred; no_centre = false;
        // (its certificate was evaluated when that path ended, unless the rule was "distance")
        if (metric_rule && (mpfr_number_p(cert_centred.dobj.v) && !mpfr_zero_p(cert_centred.ynorm.v))) cert = cert_centred;
        else cert = certificate(st, ref, bt, bsc, beta, ob.cst, bt_err, st_stage, false, !metric_rule);
        reported_centred = true;
      } else have_centre = false;
    }
    const bool certificate_rule = metric_rule || no_centre;   // the rule under which the reported state is judged
    const long nviol = cert.nviol, nxbad = cert.nxbad;
    // (dobj, from here on: the bound from below that is reported, b.y less its allowance and rounded downwards)
    const Mp &rnorm = cert.rnorm, &rmax = cert.rmax, &ynorm = cert.ynorm, &dist = cert.dist, &dobj = cert.dlow;
    const Mp &slack_term = cert.slack_term, &resid_term = cert.resid_term, &pobj = cert.pobj, &gap = cert.gap;
    const std::vector<Mp> yo = pmp::to_file(P, st.y);   // y in the original variables: Rp y = yt
    const std::vector<Mp> yfile = cone::expand(P, yo);   // equalities eliminated at read time: back to the file's variables
    debug_memory("before the check against the file");
    Mp ymax(0);
    for (size_t k = 0; k < yfile.size(); ++k) {
      const Mp size = abs(yfile[k]);
      if (size > ymax) ymax = size;
    }
    // Feasibility of y from the INPUT FILE: nothing derived by the solver is used.
    cone::Verdict fv;
    pmp::FileVerdict fm;
    long file_violated = 0, file_undecided = 0;
    if (!A.cone.empty()) {
      fv = cone::verify(A.cone, yfile, nullptr, &P.boundary);
      file_violated = fv.n_violated + fv.n_eq_violated;
      file_undecided = fv.n_undecided;
    }
    else {
      // [sdpb-out] (the last argument is the place where the check leaves the blocks that it evaluates: Folder::keep)
      fm = pmp::verify(A.pmp, yfile, P.inorm, nullptr, &P.boundary, A.sdpb.keep(P));
      // [sdpb-out]
      file_violated = fm.n_violated;
      file_undecided = fm.n_undecided;
    }
    const double Te = omp_get_wtime();
    debug_memory("the certificate and the check against the file are done");
    // feasible: every constraint of the file is known to hold.  A constraint whose sign the
    // precision does not decide is not a violation, and it is not a success either.
    const bool feasible = file_violated == 0 && file_undecided == 0;
    const bool rigorous_radius = P.radius > 0;
    const long nxundecided = cert.nxundecided;
    // ---- the verdict -----------------------------------------------------------------------------------------------
    // Under the rule of the certificate (the default; and every path that did not start from a centred point):
    //   solved, exit status 0, if and only if  y satisfies every constraint of the file (feasible)  and  the certificate
    //   holds (cert.ok: eta <= 1/2 with multipliers shown to be inside the cone, and a floor under the rows)  and  its
    //   upper bound is within the gap asked.  Nothing else enters: not what an entry of --work said of its own point,
    //   not --feas, not a distance.
    // Under the rule "distance" on a path from a centred point: the estimate of that rule (the
    // last entry's word, the residual within --feas, the gap on the estimated distance).  Its result is called an
    // estimate; with a diameter of the feasible set from the norm-bounded blocks the distance is a bound, and the
    // result line says that.
    const bool gap_ok = gap < gap_tol && (!certificate_rule || cert.ok);
    const bool resid_ok = certificate_rule || rigorous_radius || rmax <= feas_tol;
    const bool converged = certificate_rule ? arrived : (res.status == 0 && res.gap < A.gap && resid_ok);
    // [larger-starts] THE ONE PLACE AT WHICH THE FIRST PATH FROM THE GENERIC START CAN LEAD TO SOMETHING NEW, and the place
    // at which a larger start that has come this far is judged.  The condition is the negation of the expression of
    // `solved`, which stands two lines down, on the same values: if the verdict is going to call this result solved,
    // nothing is done here, whichever start gave it.  Otherwise, before anything is counted or printed:
    //   the first path (larger is 0, and the generic start is not the one made last): only if the watch has recorded
    //     its sign on it.  The path has come to its own end and the statements after it have run as they always did;
    //     the generic start is now made again with the first larger starting slack.
    //   a larger start: the next start.
    if ((larger || (watch_seen && !own_last)) && !(converged && feasible && nxbad == 0 && nxundecided == 0 && gap_ok)) {
      const long iters = (long)(total_iters - kept.total_iters);
      std::string why;
      if (!larger) {
        // (the certificate of the state that the run would report holds, and its bound is short of the gap asked: said
        // with its gap, which a user can ask for; these are the conditions under which the result line would say the same)
        const std::string held = certificate_rule && feasible && nxbad == 0 && nxundecided == 0 && !cert.flat && cert.ok && !(gap < gap_tol)
                                     ? "\n    (the certificate holds at the point that the run would report, with a relative gap of " + mp_str(gap, 3) +
                                       ", which is not within the gap\n    asked)" : "";
        char seen[1400];
        snprintf(seen, sizeof seen,
                 "    On that path the program has seen the sign for which it watches a path from the generic start: %d iterations in a row, the\n"
                 "    iterations %d to %d of the entry %s%s, at each of which c + A y - s was below %.0e (y satisfies every constraint to within\n"
                 "    that, in the units of the solver), rho was above %g (%.1e at the last of them: by the entry's measure the multipliers are\n"
                 "    far from a solution of their equation, and the iterate from the central path) and both step lengths were below %g (the\n"
                 "    columns c+Ay-s, rho, step-y and step-x of the table of its iterations, which is printed without --quiet).  The program takes\n"
                 "    this for a sign that the solution may lie at unknowns that are orders of magnitude larger than those of the generic start.",
                 WATCH_ITERATIONS, seen_at - WATCH_ITERATIONS + 1, seen_at, seen_entry.c_str(),
                 seen_run > 1 ? (", in its " + ordinal(seen_run) + " run on that path").c_str() : "", WATCH_SLACK, WATCH_RHO, seen_rho, WATCH_STEP);
        why = "the path from the generic start has ended after " + iterations_text(iters) + " without a result that the run can report as solved" + held + ".\n" + seen;
      } else {
        std::string what;
        if (!feasible) what = "the check of y against the file: " + std::to_string(file_violated) + " not satisfied, " + std::to_string(file_undecided) + " undecided";
        if (nxbad || nxundecided)
          what += (what.empty() ? "" : "; ") + ("the multipliers of the iteration: " + std::to_string(nxbad) + " outside the cone, " + std::to_string(nxundecided) + " undecided");
        if (what.empty()) what = "the verdict does not call it solved";
        why = "the path from the generic start with the starting slack " + slack_text(LARGER_SLACK[larger - 1] * own_slack) + " ended after " +
              iterations_text(iters) + " at a point that passed the\n    certificate in the blocks as the solver holds them, and the checks of the result "
              "do not confirm it (" + what + "): it is not\n    reported.";
      }
      start_again(why, iters);
      goto the_paths;
    }
    // [larger-starts]
    if (!converged) ++n_fail;
    const bool solved = converged && feasible && nxbad == 0 && nxundecided == 0 && gap_ok;
    const bool certified = solved && certificate_rule;
    const bool only_undecided = converged && file_violated == 0 && file_undecided > 0 && nxbad == 0 && gap_ok;
    const bool only_multipliers = !certificate_rule && converged && feasible && nxbad == 0 && nxundecided > 0 && gap_ok;
    // y is made from the solved form of the equalities: if it misses one, it is for lack of digits
    const bool only_equalities = converged && fv.n_violated == 0 && fv.n_eq_violated > 0 && file_undecided == 0 && nxbad == 0 && gap_ok;
    if (converged && !solved) ++n_fail;
    // (an entry of --work offered a point of this path and the certificate refused it: "the iteration converged", by the
    // word of that entry, and the check at high precision did not confirm it)
    const bool offered_and_refused = certificate_rule && !converged && n_refused > 0;
    // (rule of the certificate) y passes the check against the file and the multipliers are inside the cone: the two checks
    // that the report prints.  Then the run is not solved for want of a certificate, or of one within the gap asked.
    const bool both_checks = certificate_rule && !solved && feasible && nxbad == 0 && nxundecided == 0 && !cert.flat;
    const bool no_certificate = both_checks && !cert.ok, short_certificate = both_checks && cert.ok;

    printf("result: %s\n", certified && cert.flat ? "optimal to the requested tolerance, certified at high precision: the objective does not depend on y, and y satisfies every constraint"
                           : certified ? "optimal to the requested tolerance, certified at high precision: no point that satisfies the constraints has an "
                                         "objective above the upper bound (see below)"
                           : solved && rigorous_radius ? "optimal to the requested tolerance by the rule --gap-rule distance (y verified feasible; the gap rests on the "
                                                         "diameter of the feasible set, see below; not the certificate of the default rule)"
                           : solved ? "optimal to the requested tolerance by the ESTIMATE of --gap-rule distance (y verified feasible; the bound is an estimate "
                                      "and NOT a certificate, see below)"
                           : only_undecided ? "the iteration converged, but y is NOT verified: the precision does not decide every constraint (raise --prec)"
                           : only_multipliers ? "the iteration converged, but the gap is NOT verified: the precision does not decide whether every multiplier "
                                                "is in its cone (raise --prec)"
                           : only_equalities ? "the iteration converged, but y satisfies the equalities to fewer digits than the final check asks (raise --prec)"
                           // (rule of the certificate, and both checks that are printed below pass: what is missing is the
                           // certificate, or its bound within the gap, and the line says which.  It does not read "the iteration
                           // converged but the high-precision checks FAILED" under two checks that have passed.)
                           : no_certificate ? "NOT solved: no certificate.  y satisfies every constraint, so b.y is a bound from below; no upper bound is "
                                              "established (see \"why no certificate\" below)"
                           : short_certificate ? "NOT solved to the requested tolerance: the certificate holds, and its upper bound is not within the gap asked "
                                                 "(see below)"
                                    : converged || offered_and_refused ? "the iteration converged but the high-precision checks FAILED"
                                                : "NOT converged to the requested tolerance");
    // (the digits of a bound are bounds: the bound from below is printed with its last digit rounded downwards, the
    // upper bound with its last digit rounded upwards)
    printf("  bound: b.y                         = %s\n", mp_str_down(dobj, 40).c_str());
    const std::string entry = st_stage ? "[" + st_stage->name + "]" : "the last entry of --work";
    Mp room = abs(dobj) + abs(dobj);   // what the gap asked leaves, in units of the objective
    if (room < Mp(1)) room = Mp(1);
    room *= Mp(A.gap);
    // Where the allowance of b.y can be seen next to the gap asked, the report says what was subtracted and why.
    if (mpfr_number_p(cert.dobj_allow.v) && cert.dobj_allow > room * Mp(1e-3))
      printf("    (b.y as it is evaluated is %s, and the objective of the file at this y is known to within %s of that:\n"
             "    %s for what the solver holds of the objective against the objective of the file%s,\n"
             "    the rest for the rounding, at --prec %ld, of the products of b.y and of the y that is written.  The number above\n"
             "    is the first less the second.)\n",
             mp_str(cert.dobj, 20).c_str(), mp_str(cert.dobj_allow, 3).c_str(), mp_str(cert.allow_objective, 3).c_str(),
             A.cone.empty() ? " (the normalisation of the matrix file is\n    substituted in rounded numbers)"
             : P.n_full ? " (it is reduced through the\n    equalities, and what that leaves of larger terms is known to the rounding of those terms)" : "",
             A.prec);
    if (certificate_rule) {
      // ---- what the certificate established, in the order of the theorem (see `certificate`) ----
      if (cert.flat) {
        printf("  upper bound on the optimum         = %s\n", mp_str_up(pobj, 40).c_str());
        printf("  relative gap 0: the objective does not depend on y%s, so every point that satisfies the constraints is optimal;\n"
               "    no multipliers are needed\n", P.n_full ? " once the equalities are imposed" : "");
      } else if (cert.ok && feasible) {
        printf("  upper bound on the optimum         = %s\n", mp_str_up(pobj, 40).c_str());
        printf("  relative gap %s  (in units of the objective: %s the complementarity xh.s of the certifying multipliers, %s for eta\n"
               "    and for rounding)\n", mp_str(gap, 4).c_str(), mp_str(slack_term, 3).c_str(), mp_str(resid_term, 3).c_str());
      } else if (cert.ok) {
        // (multipliers that satisfy the certificate, at a y that does not pass the check against the file: the bound
        // of the theorem is a statement about a feasible y, and none is made)
        printf("  upper bound on the optimum         = none: y is not shown to satisfy the constraints of the file (see below)\n");
        printf("  relative gap: not known  (the multipliers pass the certificate, eta = %s, with complementarity %s in units of the\n"
               "    objective; the bound that follows from them needs a y that satisfies the constraints)\n", mp_str(cert.eta, 3).c_str(),
               mp_str(slack_term, 3).c_str());
      } else {
        printf("  upper bound on the optimum         = none: no certificate (see below)\n");
        printf("  relative gap: not known  (the complementarity x.s of the multipliers of the iteration is %s in units of the objective;\n"
               "    without a certificate it bounds nothing)\n", mp_str(cert.slack0, 3).c_str());
      }
      if (!cert.flat) {
        // (one line with the numbers of the certificate: the paper quotes it)
        if (cert.evaluated && mpfr_number_p(cert.eta.v)) {
          printf("  certificate at %ld bits: eta = %s (limit %.1f), lam = %s, sigma = %s, |e| = %s, %d correction solve%s (%.2f s)\n", A.prec,
                 mp_str(cert.eta, 3).c_str(), CERT_ETA_MAX, mp_str(cert.lam, 3).c_str(), mp_str(cert.sigma, 3).c_str(), mp_str(cert.e_all, 3).c_str(),
                 cert.solves, cert.solves == 1 ? "" : "s", cert.seconds);
          if (cert.weighted)
            // (the block with the smallest eigenvalue: a constraint that is far from active, or, for a matrix block, one that
            // is active in some directions and far from it in another; the report says no more than what lam is)
            printf("    (eta is |e| / mu here, mu = %s: a floor under the metric of the multipliers with every block at the smallest eigenvalue of\n"
                   "    its own multiplier, where sigma lam takes the smallest of all for every block; lam is the smallest eigenvalue of the\n"
                   "    multiplier of %s: a constraint, or a direction of a matrix constraint, that is far from active)\n", mp_str(cert.mu, 3).c_str(),
                   cert.lam_block >= 0 ? place(cert.lam_block).c_str() : "a block");
        }
        else
          printf("  certificate at %ld bits: eta = not established, lam = %s, sigma = %s, |e| = %s, %d correction solve%s (%.2f s)\n", A.prec,
                 cert.lam_block >= 0 ? mp_str(cert.lam, 3).c_str() : "none", cert.sigma > Mp(0) ? mp_str(cert.sigma, 3).c_str() : "none",
                 cert.evaluated ? mp_str(cert.e_all, 3).c_str() : "not evaluated", cert.solves, cert.solves == 1 ? "" : "s", cert.seconds);
        if (cert.ok && feasible) {
          printf("    What is proved.  y satisfies every constraint of the file (the check below).  Multipliers xh inside the cone are\n"
                 "    exhibited: the smallest eigenvalue of every one of them is at least lam%s.\n"
                 "    They miss their equation A^T xh + b = 0 by e, with |e| as above: %s as evaluated from the rows at %ld bits,\n"
                 "    plus %s for the rounding of that evaluation, %s for what the rows that the solver holds can differ\n"
                 "    from the rows of the file, and %s for what the objective vector that it holds can differ from that of the\n"
                 "    file.  sigma is a lower bound on the smallest singular value of the constraint rows\n"
                 "    (%s).\n"
                 "    With eta = |e| / %s below 1 (the certificate asks for 1/2 at most), every point y* that satisfies the constraints has\n"
                 "        b.y* <= b.y + (1 + eta) xh.s.\n"
                 "    The upper bound above is that number with its allowances added, and b.y above is printed with its own subtracted:\n"
                 "    %s in all, for the rounding of b.y and of xh.s and for what the numbers that the solver holds can differ from those\n"
                 "    of the file.  No distance to the optimum and no size of the feasible set is estimated or assumed; the objective is\n"
                 "    thereby shown to be bounded.\n",
                 cert.frame0 ? " (in the units in which the constraints stood before the solver\n    brought them to unit size)" : "",
                 mp_str(cert.e_norm, 3).c_str(), A.prec, mp_str(cert.e_round, 3).c_str(), mp_str(cert.e_rows, 3).c_str(), mp_str(cert.e_obj, 3).c_str(),
                 cert.frame0 ? "from the orthonormal rows of the change of variables" : "from a factorisation of the rows as the solver holds them",
                 cert.weighted ? "mu" : "(sigma lam)", mp_str(cert.bound_allow, 3).c_str());
          if (cert.solves > 0 && cert.moves > 0)
            printf("    The multipliers xh are not those of the iteration, which miss their equation by %s of the objective vector (in the\n"
                   "    solver's variables) and are not near a solution of it: they were moved %d time%s by a part of their correction, staying\n"
                   "    inside the cone, and then corrected (%s of their own size), in %d solves in all with factors computed in the arithmetic\n"
                   "    of %s.  What is proved is proved of the multipliers that came out, whatever the way to them.\n",
                   mp_str(rnorm, 3).c_str(), cert.moves, cert.moves == 1 ? "" : "s", mp_str(cert.rho_v, 3).c_str(), cert.solves, entry.c_str());
          else if (cert.solves > 0)
            printf("    The multipliers xh are those of the iteration, corrected for what these miss of their equation (%s of the objective\n"
                   "    vector, in the solver's variables): a correction of %s of their own size, in %d solve%s with a factor computed in the\n"
                   "    arithmetic of %s.\n", mp_str(rnorm, 3).c_str(), mp_str(cert.rho_v, 3).c_str(), cert.solves, cert.solves == 1 ? "" : "s", entry.c_str());
          else
            printf("    The multipliers xh are those of the iteration, as they are.\n");
        }
      }
      if (n_refused && certified)
        printf("    (%d earlier point%s of this run had passed the test of an entry of --work and not the certificate: %.2f s)\n", n_refused,
               n_refused == 1 ? "" : "s", t_cert_refused);
    } else {
      // ---- the rule "distance": an estimate, not a certificate ----
      // (the numbers of the report are printed as the MPFR numbers they are: as doubles, those below 1e-308 are zeros)
      printf("  upper bound on the optimum         = %s%s\n", mp_str_up(pobj, 40).c_str(), rigorous_radius ? "" : "   (estimate)");
      printf("  relative gap %s  (complementarity %s + residual term %s, in units of the objective)\n",
             mp_str(gap, 4).c_str(), mp_str(slack_term, 3).c_str(), mp_str(resid_term, 3).c_str());
      if (!rigorous_radius)
        printf("    --gap-rule distance: the residual term assumes that the optimum lies within %s of this solution in the solver's variables\n"
               "    (twice its distance from the %s); no bound on the size of the feasible set is known in this metric,\n"
               "    so the gap is an estimate and not a certificate.  The residual itself, max |A^T x + b| / |b|, is %s: %s --feas %.1e\n",
               mp_str(dist, 3).c_str(), have_centre ? "centred point" : "point where the iteration started", mp_str(rmax, 3).c_str(),
               resid_ok ? "within" : "ABOVE", A.feas);
      else
        printf("    --gap-rule distance: the residual term counts what the multipliers miss of their equation, %s, times the diameter of the\n"
               "    feasible set in the solver's variables, %s, which the norm-bounded blocks give.\n", mp_str(rnorm, 3).c_str(), mp_str(dist, 3).c_str());
    }
    if (!A.cone.empty()) print_file_check(fv, A.prec);
    else print_matrix_check(fm, A.prec);
    if (nviol != 0 && feasible)
      printf("  NOTE: %ld blocks are violated in the solver's own representation although the file check passes\n", nviol);
    printf("  multipliers: %ld of %ld outside the cone\n", nxbad, P.nblk);
    if (nxundecided)
      printf("    %ld more undecided: %ld bits do not tell whether they are in the cone, and the bound on the optimum holds only if they are.  Raise --prec.\n",
             nxundecided, A.prec);
    if (reported_centred)
      printf("  (two paths were followed, from the centred point and from the generic start; neither arrived, and this is the end of the first)\n");
    if (!solved && !trouble.empty()) printf("  a likely reason of the failure: %s\n", trouble.c_str());
    if (!solved && flat.found)
      printf("  the feasible set has no interior, which the iteration needs: %s\n", flat.sentence.c_str());
    if (certificate_rule && !solved && !cert.flat) {
      // ---- no certificate: why, in one sentence, and what would help where the numbers of the run say it ----
      // (one "why" line in every case)
      const bool at_end = cert.slack0 < room;   // complementarity alone is within the gap asked
      // the entry of --work that would take a path further that has run out of digits: more bits than the last one, by one
      // and a half times what the complementarity still has to come down, and multiprecision throughout
      auto longer_ladder = [&](const Mp& have, std::string* text) {
        const long shrink = mpfr_regular_p(have.v) && mpfr_regular_p(room.v) ? std::max(1L, (long)mpfr_get_exp(have.v) - (long)mpfr_get_exp(room.v) + 4) : 16;
        long bits = 64 * ((rungs.back().bits + shrink + shrink / 2 + 16 + 63) / 64);
        bits = std::max(bits, 256L);
        if (bits <= rungs.back().bits) bits = 64 * (rungs.back().bits / 64 + 1);
        std::string work = A.work;
        for (size_t i = work.empty() ? 0 : std::count(work.begin(), work.end(), ',') + 1; i < ladder.size(); ++i) work += "," + ladder[i];   // (entries that the driver added)
        *text = "--work " + work + ",mp" + std::to_string(bits) + (bits > A.prec ? " with --prec " + std::to_string(2 * bits) : "");
        return bits <= pmp::PREC_MAX / 2;
      };
      // the --prec at which a part of |e| that is a rounding of --prec bits would leave eta at its limit, with 16 bits to spare
      auto prec_for_eta = [&]() {
        long add = 16;
        if (mpfr_regular_p(cert.eta.v)) add += std::max<long>(0, (long)mpfr_get_exp(cert.eta.v) + 1);
        return 64 * ((A.prec + add + 63) / 64);
      };
      // (an objective that grows without bound has no certificate, and the iteration then travels: said where |y| has grown
      // by eight orders of magnitude from the point where the path started)
      auto travelled = [&]() {
        if (ref.size() != st.y.size() || mpfr_zero_p(ynorm.v)) return;
        Mp r2(0);
        for (const Mp& v : ref) r2 += v * v;
        Mp start = sqrt(r2);
        if (start < Mp(1)) start = Mp(1);
        if (ynorm > start * Mp(1e8))
          printf("    |y| has grown from %s, where this path started, to %s: the objective may have no bound along a direction of the feasible set.\n"
                 "    (A certificate proves that the objective is bounded; where it grows without bound there is none, and the iteration travels.)\n",
                 mp_str(sqrt(r2), 2).c_str(), mp_str(ynorm, 2).c_str());
      };
      if (!feasible) {
        printf("  why no certificate: y is not shown to satisfy the constraints of the file (the check above), and the bound of the certificate is a\n"
               "    statement about a y that does.  Either the problem has no solution, or the iteration stopped before it reached one: the lines\n"
               "    above say where it stopped.%s\n",
               cert.ok ? "\n    (The multipliers of this point do pass the certificate; nothing follows from that without a y that satisfies the constraints.)" : "");
      } else if (nxbad || nxundecided) {
        printf("  why no certificate: %ld of the %ld multipliers of this point %s not shown to be inside %s cone (%ld outside, %ld undecided at %ld bits):\n"
               "    the iteration lost them at the last digits of %s, and the certificate needs multipliers inside the cone.\n",
               nxbad + nxundecided, P.nblk, nxbad + nxundecided == 1 ? "is" : "are", nxbad + nxundecided == 1 ? "its" : "their", nxbad, nxundecided, A.prec,
               entry.c_str());
        std::string work;
        if (at_end && longer_ladder(cert.slack0, &work)) printf("    An entry with more digits at the end of the ladder may keep them: %s\n", work.c_str());
      } else if (cert.ok && !(gap < gap_tol)) {
        if (!at_end) {
          printf("  why no certificate within the gap asked: the iteration stopped before the end of the path.  The certificate holds (eta = %s),\n"
                 "    and the upper bound that it gives, %s, is proved; it is not within the gap asked: the\n"
                 "    complementarity is %s in units of the objective, where the gap leaves room for %s.\n",
                 mp_str(cert.eta, 3).c_str(), mp_str_up(pobj, 20).c_str(), mp_str(slack_term, 3).c_str(), mp_str(room, 3).c_str());
          // (the last entry of --work came to the end of its digits, or of its iterations: what takes the path further)
          std::string work;
          if (res.status == 1) printf("    The last entry of --work ended at its iteration limit: a larger --maxit lets it go on.\n");
          else if (longer_ladder(slack_term, &work))
            printf("    The last entry of --work (%s) came to the end of its digits there.  An entry with more digits, which factorises in its own\n"
                   "    arithmetic, takes the path further: %s\n", ladder.back().c_str(), work.c_str());
        } else if (cert.bound_allow > room * Mp(0.25)) {
          // The allowance of the two bounds is what misses the gap.  Its parts, and the hint that goes with the largest:
          // what the solver holds of the objective against the objective of the file (the reader reduces it through
          // equalities or a normalisation: more bits of --prec); what the reader hands on of the rows (the same); the
          // rows of the change of variables against the rows of the file (the exact products hold them to 2^-261 of
          // their size, Gram-Schmidt to the bits of --prec: --ortho gs for the first, --prec for the second); the rest
          // is rounding at --prec bits.
          const Mp a_obj = cert.allow_objective * Mp(2);                    // (it is in both bounds)
          const Mp a_in = cert.allow_rows_in;
          Mp a_rows = cert.allow_rows - cert.allow_rows_in;
          if (!(a_rows > Mp(0))) a_rows = Mp(0);
          const int part = a_obj >= a_in && a_obj >= a_rows ? 0 : a_in >= a_rows ? 1 : 2;
          const long add = mpfr_regular_p(cert.bound_allow.v) && mpfr_regular_p(room.v) ? (long)mpfr_get_exp(cert.bound_allow.v) - (long)mpfr_get_exp(room.v) + 16 : 64;
          const long prec = 64 * ((A.prec + std::max(add, 16L) + 63) / 64);
          printf("  why no certificate within the gap asked: the certificate holds (eta = %s), and its upper bound, %s, and b.y carry\n"
                 "    %s for what b.y and xh.s can differ from their values on the numbers of the file, where the gap asked leaves room for %s.\n",
                 mp_str(cert.eta, 3).c_str(), mp_str_up(pobj, 20).c_str(), mp_str(cert.bound_allow, 3).c_str(), mp_str(room, 3).c_str());
          if (part == 0)
            printf("    Most of it, %s, is what the solver holds of the objective against the objective of the file%s.\n    ",
                   mp_str(a_obj, 3).c_str(), A.cone.empty() ? ": the normalisation of the\n    matrix file is substituted in rounded numbers"
                   : P.n_full ? ": it is reduced\n    through the equalities, and what that leaves of larger terms is known to the rounding of those terms at --prec bits" : "");
          else if (part == 1)
            printf("    Most of it, %s, is what the reader hands on of the rows against the rows of the file (a coefficient that is what an\n"
                   "    elimination leaves of larger terms is known to the rounding of those terms), times the size of the solution, %s.\n    ",
                   mp_str(a_in, 3).c_str(), mp_str(ynorm, 2).c_str());
          else
            printf("    Most of it, %s, is what the rows of the change of variables can differ from the rows of the file (the solver holds\n"
                   "    them to %s), times the size of the solution, %s.\n    ", mp_str(a_rows, 3).c_str(),
                   P.ortho.fast ? "2^-261 of their size, by the exact products of the change of variables" : "the bits of --prec less the cancellation of the basis, by Gram-Schmidt",
                   mp_str(ynorm, 2).c_str());
          if (part == 2 && P.ortho.fast) printf("--ortho gs holds them to the bits of --prec.\n");
          else if (prec <= pmp::PREC_MAX) printf("A higher --prec holds more of it: --prec %ld\n", prec);
          else printf("That would take more than the largest --prec (%ld bits).\n", pmp::PREC_MAX);
        } else
          printf("  why no certificate within the gap asked: the certificate holds (eta = %s) and its upper bound, %s, misses the gap\n"
                 "    asked by the factor 1 + eta and by its rounding (%s where there is room for %s).\n",
                 mp_str(cert.eta, 3).c_str(), mp_str_up(pobj, 20).c_str(), mp_str(up_add(slack_term, resid_term), 3).c_str(), mp_str(room, 3).c_str());
      } else if (!(cert.sigma > Mp(0))) {
        printf("  why no certificate: %s.\n", cert_sigma.why.empty() ? "no floor under the smallest singular value of the constraint rows was established" : cert_sigma.why.c_str());
        if (A.cone.empty() && P.red_block >= 0 && P.red_bits > -(A.prec - 128))
          printf("    The reduction of block %ld of the matrix file leaves 2^%ld of one of its entries out of the block that the solver holds (an entry\n"
                 "    that is a multiple of another to that accuracy, and not exactly, is taken for dependent on it), and that is counted against\n"
                 "    the rows.  The native format (--cone) keeps every row of a record.\n", P.red_block, P.red_bits);
      } else if (cert.nhbad || cert.nhundecided || cert.lam_block < 0)
        printf("  why no certificate: %ld of the %ld multipliers %s not shown to be inside %s cone at %ld bits (%ld outside, %ld without a floor under\n"
               "    their eigenvalues).\n", cert.nhbad + cert.nhundecided, P.nblk, cert.nhbad + cert.nhundecided == 1 ? "is" : "are",
               cert.nhbad + cert.nhundecided == 1 ? "its" : "their", A.prec, cert.nhbad, cert.nhundecided);
      else if (mpfr_number_p(cert.eta.v)) {
        // eta is above its limit.  Which of the parts of |e| decides, and what the entry's rho says.
        const Mp rounding = cert.e_round;
        const bool by_obj = !(cert.e_norm > Mp(4) * cert.e_obj) && !(cert.e_rows > cert.e_obj) && cert.e_obj > rounding;
        const bool by_rounding = !by_obj && !(cert.e_norm > Mp(4) * up_add(rounding, cert.e_obj)) && !(cert.e_rows > up_add(rounding, cert.e_obj));
        const bool by_rows = !by_obj && !(cert.e_norm > Mp(4) * cert.e_rows) && cert.e_rows > up_add(rounding, cert.e_obj);
        // (of the rows: what the reader handed on, against what the change of variables left)
        const bool by_reader = by_rows && cert.e_rows_in * Mp(2) > cert.e_rows;
        // (rho of the entry that produced the point: 1 to six digits is what a direction of the feasible set along which the
        // objective does not change gives, and an optimum that is not attained, and an optimum on a face that is very long)
        const bool rho_one = res.rho >= 1.0 && res.rho < 1.000001;
        printf("  why no certificate: eta = %s, where the certificate needs at most %.1f.  The multipliers %s miss their equation by\n"
               "    |e| = %s, and the smallest eigenvalue of one of them is only lam = %s (%s).\n",
               mp_str(cert.eta, 3).c_str(), CERT_ETA_MAX, cert.solves ? "of the iteration, once corrected," : "of the iteration", mp_str(cert.e_all, 3).c_str(),
               mp_str(cert.lam, 3).c_str(), cert.lam_block >= 0 ? place(cert.lam_block).c_str() : "no block");
        if (by_obj) {
          // the objective itself is not known well enough: its numbers cancel once the equalities (or the normalisation) are substituted
          const long prec = prec_for_eta();
          printf("    What they miss is what the objective vector can differ by from the objective of the file, %s of its length: its numbers were\n"
                 "    reduced through %s in rounded numbers, and what is left of them after the cancellation is known to that only.\n    ",
                 mp_str(cert.e_obj, 3).c_str(), A.cone.empty() ? "the normalisation of the matrix file" : "the equalities");
          if (prec <= pmp::PREC_MAX) printf("A higher --prec holds more of them: --prec %ld\n", prec);
          else printf("That would take more than the largest --prec (%ld bits).\n", pmp::PREC_MAX);
        } else if (by_rounding && at_end && !extensions_refused) {
          // |e| is the rounding of its own evaluation: more bits in --prec make it smaller, by 2 per bit
          const long prec = prec_for_eta();
          printf("    What they miss is the rounding of its own evaluation at --prec %ld, against multipliers that small.  ", A.prec);
          if (prec <= pmp::PREC_MAX) printf("A higher --prec makes it smaller: --prec %ld\n", prec);
          else printf("That would take more than the largest --prec (%ld bits).\n", pmp::PREC_MAX);
        } else if (by_reader && at_end && !extensions_refused) {
          // the numbers that the reader hands on, against the numbers of the file
          const long prec = prec_for_eta();
          if (A.cone.empty() && P.red_block >= 0 && P.red_bits > -(A.prec - 128))
            printf("    What they miss is what the blocks that the solver holds can differ from the blocks of the matrix file, %s: the reduction of\n"
                   "    block %ld leaves 2^%ld of one of its entries out (an entry that is a multiple of another to that accuracy, and not exactly, is\n"
                   "    taken for dependent on it).  No --prec changes that; the native format (--cone) keeps every row of a record.\n",
                   mp_str(cert.e_rows_in, 3).c_str(), P.red_block, P.red_bits);
          else {
            printf("    What they miss is what the numbers that the reader hands on can differ from the numbers of the file, %s: a coefficient that\n"
                   "    is what an elimination (%s) leaves of larger terms is known to the rounding of those terms at --prec %ld,\n    whatever its own size.  ",
                   mp_str(cert.e_rows_in, 3).c_str(), A.cone.empty() ? "the normalisation of the matrix file, the equalities of opposite blocks" : "the equalities of the file",
                   A.prec);
            if (prec <= pmp::PREC_MAX) printf("A higher --prec holds more of it: --prec %ld\n", prec);
            else printf("That would take more than the largest --prec (%ld bits).\n", pmp::PREC_MAX);
          }
        } else if (by_rows && at_end && !extensions_refused)
          printf("    What they miss is what the rows that the solver holds can differ from the rows of the file (%s)%s\n",
                 P.ortho.fast ? "the exact products of the change of variables give them to 2^-261 of their size" : "Gram-Schmidt at --prec bits, with the cancellation of the basis",
                 P.ortho.fast ? ": --ortho gs holds them to the bits of --prec." : ": a higher --prec holds them to more.");
        else if (!at_end) {
          printf("    The iteration stopped before the end of the path (complementarity %s in units of the objective, where the gap asked leaves\n"
                 "    room for %s), and its multipliers are not near a solution of their equation%s.\n", mp_str(cert.slack0, 3).c_str(), mp_str(room, 3).c_str(),
                 cert.solves ? ": the correction did not bring them there" : "");
          travelled();
        } else if (rho_one) {
          // Complementarity alone is within the gap asked, y is feasible, and in the metric of the multipliers themselves what
          // they miss is rho = 1 to six digits: the signature of a problem whose multiplier equation has no solution inside
          // the cone.
          printf("    Complementarity alone is within the gap asked, and no multipliers INSIDE the cone were found that satisfy their equation:\n"
                 "    the correction (%d solve%s with factors computed in the arithmetic of %s) left what they miss\n"
                 "    far above the rounding of --prec %ld.  In the metric of the multipliers themselves, what those of the last iterate miss is\n"
                 "    rho = 1 to six digits.\n"
                 "    That is what the problem itself produces when the multiplier equation has no solution inside the cone, or none but\n"
                 "    with multipliers too small for this precision: a direction of the feasible set along which the objective does not\n"
                 "    change, an optimum that is not attained, or an optimum on a face that is very long (README, \"Limits\").  In the first\n"
                 "    two cases the certificate cannot hold at any precision, and no option changes that.  b.y is a bound from below; nothing\n"
                 "    here says how far the optimum lies above it.\n",
                 cert.solves, cert.solves == 1 ? "" : "s", entry.c_str(), A.prec);
          travelled();
        } else {
          // Complementarity alone is within the gap asked and the multipliers are far from their equation in their own
          // metric, with a rho that is not 1.  Two different things show these numbers, a point at which the iteration has
          // stalled (a false optimum) and a problem without multipliers inside the cone whose rho happens not to be 1
          // (an optimum that is not attained): the report names both and claims neither.
          char rho_text[128];
          if (std::isfinite(res.rho) && res.rho >= 0) snprintf(rho_text, sizeof rho_text, "they miss it by rho = %.2g at the last iterate", res.rho);
          else snprintf(rho_text, sizeof rho_text, "no bound on what they miss could be established at the last iterate");
          printf("    Complementarity alone is within the gap asked, and no multipliers INSIDE the cone were found that satisfy their equation: in\n"
                 "    their own metric %s, and the correction (%d solve%s) did not bring them there.\n"
                 "    Two things show these numbers, and the run does not tell them apart.  The iteration has stalled at a point that is not\n"
                 "    the optimum, next to a constraint that it does not resolve (a row written at a scale far from the others: \"a likely\n"
                 "    reason\" above names it if there is one).  Or the problem itself has no multipliers inside the cone, or none but with\n"
                 "    multipliers too small for this precision: a direction of the feasible set along which the objective does not\n"
                 "    change, an optimum that is not attained, or an optimum on a face that is very long (README, \"Limits\").\n"
                 "    b.y is a bound from below; nothing here says how far the optimum lies above it.\n",
                 rho_text, cert.solves, cert.solves == 1 ? "" : "s");
          travelled();
        }
        if (extensions_refused)
          printf("    (The driver had added %d entr%s to the ladder at such a point, for multipliers that the certificate refused: more digits\n"
                 "    did not bring multipliers that it accepts.  Where the smallest of them goes down with the complementarity, as here\n"
                 "    (lam = %s at the end), the problem has no multipliers inside the cone, or none that this precision holds.)\n",
                 extensions_refused, extensions_refused == 1 ? "y" : "ies", mp_str(cert.lam, 3).c_str());
      } else
        printf("  why no certificate: the multipliers of this point could not be evaluated at %ld bits.\n", A.prec);
      if (rows_short)
        printf("    An earlier point of this run had multipliers inside the cone that the certificate refused (eta = %s) for one reason only:\n"
               "    what the rows that the solver holds can differ from the rows of the file, which the exact products of the change of\n"
               "    variables give to 2^-261 of their size.  --ortho gs holds them to the bits of --prec: the certificate may hold then.\n",
               mp_str(rows_short_eta, 3).c_str());
      if (n_refused)
        printf("    (%d point%s of this run passed the test of an entry of --work and not the certificate: %.2f s)\n", n_refused, n_refused == 1 ? "" : "s",
               t_cert_refused);
    }
    // (rule "distance": the advice below reads the two terms of the estimate)
    if (!certificate_rule && !solved && feasible && nxbad == 0 && nxundecided == 0 && !gap_ok && mpfr_number_p(resid_term.v) && mpfr_number_p(slack_term.v)) {
      // y is feasible, the multipliers are in the cone, and the gap is not reached.  What the numbers of the run
      // say about why, and no more than that:
      //   - complementarity alone is within the gap asked and the multipliers satisfy their equation as --feas asks:
      //     the path was followed to its end, and the gap is missed by its residual term.  The last entry of --work
      //     could not make the residual smaller, and an entry with more digits can: this is the one case in which a
      //     longer ladder is advised.  (Not whenever the residual term is the larger of the two: on 12,065 small
      //     test files that wider advice would be given 497 times and would solve the file 77 times; in 405
      //     of the others the residual is still above 1e-3, the size it has where an iteration starts.)
      //   - the residual is not small: the multipliers did not approach a solution of their equation (y may well be
      //     near the optimum: it is feasible, and b.y is a bound whatever the multipliers are);
      //   - the residual is small and complementarity is not: the iteration stopped before the end of the path.
      const bool multipliers = rmax <= feas_tol, path_done = slack_term < room;
      if (!multipliers)
        printf("  the multipliers did not approach a solution of their equation: its residual, max |A^T x + b| / |b|, is %s, where a\n"
               "    solution has it below --feas (%.1e) and a starting point has it of order one.  y is feasible, so b.y is a bound, but no\n"
               "    gap follows from these multipliers; nothing in the numbers of this run says that more digits in --work would change that.\n",
               mp_str(rmax, 3).c_str(), A.feas);
      else if (!path_done)
        printf("  the iteration stopped before the end of the path: the complementarity term is %s in units of the objective, where the gap\n"
               "    asked leaves room for %s; the multipliers satisfy their equation to %s.  The numbers of this run do not say whether\n"
               "    more digits in --work would take it further.\n", mp_str(slack_term, 3).c_str(), mp_str(room, 3).c_str(), mp_str(rmax, 3).c_str());
      else if (!mpfr_zero_p(rmax.v)) {
        // How many bits.  The residual term must shrink by 2^shrink.  The last entry stopped where rounding feeds its
        // residual: at about 2^-(its bits) times what cancels in A^T x + b.  That amount is not constant along the
        // path.  On small problems with one constraint at 1e100 it grew like mu^-1/2 while the residual fell like mu,
        // and the entry that the former rule named (the size of the residual to reach, plus 64 bits) stopped short:
        // mp448 where mp512 arrives.  Hence one and a half times shrink, on top of the bits of the last entry, which
        // also makes the entry advised longer than every entry that has run.
        const long shrink = std::max(1L, (long)mpfr_get_exp(resid_term.v) - (long)mpfr_get_exp(room.v) + 4);   // bits, with a margin
        const long bits = 64 * ((rungs.back().bits + shrink + shrink / 2 + 16 + 63) / 64);
        const long prec = bits > A.prec ? 2 * bits : A.prec;   // (the final checks must resolve the residual that the entry reaches)
        printf("  the gap is missed by its residual term: the residual of the multiplier equation would have to be 2^%ld times smaller,\n"
               "    which the last entry of --work (%s) does not reach.  ", shrink, ladder.back().c_str());
        if (prec <= pmp::PREC_MAX)
          printf("A higher precision at the end of the ladder can: --work %s,mp%ld%s\n", A.work.c_str(), bits,
                 prec > A.prec ? (" with --prec " + std::to_string(prec)).c_str() : "");
        else printf("That is beyond the largest --prec (%ld bits).\n", pmp::PREC_MAX);
        printf("    (The default rule, without --gap-rule distance, has no residual term: it does not need that ladder.)\n");
      }
    }
    printf("  |y|: %s in the solver's variables, max %s in the original basis\n", mp_str(ynorm, 4).c_str(), mp_str(ymax, 4).c_str());
    if (P.ortho.fast && !mpfr_zero_p(ynorm.v)) {
      // The rows the solver holds are those of the file times T to 2^-ROW_BITS of each row (src/ortho_modular.hpp), so a
      // slack as the iteration saw it differs from the slack of the file by up to that, times sqrt(n) |yt|.  The rule on
      // the tolerances (pmp::OrthoChoice) leaves 40 bits for this factor, which it cannot know in advance: say so when the
      // solution has used them up.  (The check against the file above does not depend on any of this.)
      const double used = 0.5 * std::log2((double)n) + (double)mpfr_get_exp(ynorm.v);
      const double asked = -std::log2(certificate_rule ? A.gap : std::min(A.gap, A.feas));
      if (used + asked > (double)ortho_modular::ROW_BITS - 8)
        printf("  NOTE: with the exact products of the change of variables the solver holds its rows to 2^-%d, so with a solution\n"
               "    of this size its slacks are those of the file to 2^%.0f only, which is not well below the tolerance asked for\n"
               "    (2^-%.0f).  The check against the file above does not depend on this; --ortho gs has no such limit.\n",
               (int)ortho_modular::ROW_BITS, used - (double)ortho_modular::ROW_BITS, asked);
    }
    printf("  %d path iterations; solve %.2f s + checks %.2f s\n", total_iters, Ts - To, Te - Ts);
    // [larger-starts] Which start gave the result that is reported, where the generic start was made more than once.
    // (Both sentences speak of lines above them only.  The second does not say "the result of the last start": after it
    // the run can report the end of the path from a centred point in its place, as it always could.)
    if (starts_done) {
      const char* counts = A.sdpb.active ? "(path iterations, points that the certificate refused, the iterations of iterations.json)"
                                         : "(path iterations, points that the certificate refused)";
      if (larger)
        printf("  NOTE: this result is that of the generic start with the starting slack %s.  Before it the generic start was made %d time%s without\n"
               "    a result that the run can report as solved (the NOTE%s above: with the starting slack%s %s), in %ld iterations in all.\n"
               "    The counts of this report %s do not include %s; the solve time does.\n",
               slack_text(LARGER_SLACK[larger - 1] * own_slack).c_str(), starts_done, starts_done == 1 ? "" : "s", starts_done == 1 ? "" : "s",
               starts_done == 1 ? "" : "s", slacks_done.c_str(), iters_done, counts, starts_done == 1 ? "that start" : "those starts");
      else
        printf("  NOTE: for this objective the generic start was made %d times.  The first %d (with the starting slacks %s:\n"
               "    the NOTEs above) gave no result that the run can report as solved, in %ld iterations in all; the last was the first one made\n"
               "    again, and the result above is the one that the run has after it.  The counts of this report\n"
               "    %s do not include the first %d; the solve time does.\n",
               starts_done + 1, starts_done, slacks_done.c_str(), iters_done, counts, starts_done);
    }
    // [larger-starts]

    // ---- out.txt, in the directory of --out and in the folder of --outDir: what this run has established ----
    // SDPB's words for an optimum are written only for a result that is certified (solved under the rule of the
    // certificate).  An upper bound is written only where one is established: under the rule of the certificate when y
    // satisfies every constraint of the file and the certificate holds (cert.ok, which includes the objective that does
    // not depend on y); under the rule "distance" only for a run that this rule ends as solved, and the words then say
    // that it is that rule's estimate.  In every other case primalObjective and dualityGap are "inf" (sdpb_out::Outcome,
    // and the README).  These are the runs whose report prints "upper bound on the optimum" with a number, but for one
    // case: an objective that does not depend on y at a y that fails the check against the file, where the report
    // prints the constant and out.txt says that y is not shown to satisfy the constraints.
    sdpb_out::Outcome outcome{sdpb_out::reason::not_feasible, false};
    if (certificate_rule) {
      const bool upper_proved = feasible && cert.ok;
      if (certified) outcome = sdpb_out::Outcome{sdpb_out::reason::optimal, true};
      else if (upper_proved) outcome = sdpb_out::Outcome{gap < gap_tol ? sdpb_out::reason::unconfirmed : sdpb_out::reason::short_of_gap, true};
      else if (feasible) outcome = sdpb_out::Outcome{sdpb_out::reason::no_certificate, false};
    } else {
      if (solved) outcome = sdpb_out::Outcome{rigorous_radius ? sdpb_out::reason::diameter : sdpb_out::reason::estimate, true};
      else if (feasible) outcome = sdpb_out::Outcome{sdpb_out::reason::no_estimate, false};
    }
    if (outcome.upper) ++second::first.bounded;   // (remembered: an upper bound that is established is not put at risk by a second attempt)
    // The order of the two writers.  An out.txt is what a script reads to learn how the run ended, in the directory of
    // --out as in the folder of --outDir, so nothing that can still end the run otherwise may come after one is written.
    // The folder goes first: it may not be given for this file at all (exit status 1; sdpb_out::Folder::write names the
    // block and the reason), or a file of it may not be written (exit status 5), and then nothing is written into the
    // directory of --out, whose out.txt has been empty or absent since the run started.  The two files of --out come
    // after it; if one of them cannot be written the out.txt of the folder is emptied again.
    // (with a certificate the residual that is written is that of the certifying multipliers, of which pobj is the bound)
    // [sdpb-out]
    if (const int status = A.sdpb.write(A.pmp, A.prec, outcome, pobj, dobj, gap, certificate_rule && cert.ok ? cert.e_all : rnorm, res.derr, yfile, P, st.x, beta)) {
      // (without a folder the status is that of a sample scaling that is not positive, which Folder::write tests in every run)
      if (!A.out.empty())
        fprintf(stderr, "Nothing is written into the directory of --out%s: its out.txt says how a run ended, and this run ends with exit status %d.\n",
                A.sdpb.active ? " either" : "", status);
      return status;
    }
    // [sdpb-out]
    if (!A.out.empty() && !write_out(oi, ob.label, outcome, pobj, dobj, gap, certificate_rule && cert.ok ? cert.e_all : rnorm, res.derr, Te - To, yfile)) {
      A.sdpb.withdraw();
      return 5;
    }
    // [sdpb-out]
    // (the report names the folder of --outDir, as it names the two files of --out: when everything is written, so that
    // the line stands only for a folder whose out.txt has its text)
    if (A.sdpb.active)
      printf("  wrote %s: the output folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json%s%s)\n", A.sdpb.folder.c_str(),
             A.sdpb.list.empty() ? "" : " and the files of --writeSolution ", A.sdpb.list.c_str());
    // [sdpb-out]
  }
  const double T4 = omp_get_wtime();
  printf("\ntime: read %.1f + precondition %.1f + %zu objective(s) %.1f = %.1f s\n", T1 - T0, T2 - T1, objs.size(), T4 - T3,
         T4 - T0);
  stages.clear();
  if (flat.file) flat.file->close_();
  second::first.objectives = (long)objs.size();   // (remembered: every objective has been through its solve)
  // [keep-beyond] (The developer setting SCONE_KEEP_FAULT=1, read in an eligible run only: an attempt that has kept exact
  // products beyond their first limit returns 1 where it would return 0, and says so.  For the tests of the second
  // attempt, on files that are solved.)
  if (ortho.fault == pmp::OrthoChoice::fault_exit && P.ortho.beyond && n_fail == 0) {
    printf("NOTE: SCONE_KEEP_FAULT=1: this attempt has kept the exact products of the change of variables beyond their first limit, and it ends with exit "
           "status 1 where it would have ended with exit status 0.\n");
    return 1;
  }
  // [keep-beyond]
  return n_fail == 0 ? 0 : 1;
}

// The program: the run as it always was, and what is remembered of it for the handler that `second::start` has
// registered (see "the second attempt" above).  Its first statement is the one place where the developer setting
// SCONE_ONE_ATTEMPT is read (see "one attempt" above): an empty value is no setting.
int main(int argc, char** argv) {
  if (const char* value = getenv("SCONE_ONE_ATTEMPT")) one_attempt = *value ? value : nullptr;
  second::start(argv);
  second::first.status = attempt(argc, argv);
  return second::first.status;
}
