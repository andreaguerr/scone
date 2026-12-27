// scone: interior-point solver for S-matrix bootstrap cone problems.  This file is the driver: the command line, the
// precision ladder of --work, the certificate, the check against the input file, the report and the output files.
#include <fcntl.h>
#if defined(__GLIBC__)
#include <malloc.h>        // malloc_trim
#endif
#include <omp.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#include <algorithm>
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
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#if defined(__APPLE__)
#include <mach-o/dyld.h>   // _NSGetExecutablePath
#endif
#if defined(__linux__)
#include <sched.h>         // sched_getaffinity, sched_setaffinity
#endif
#include "ipm.hpp"
#include "pmp.hpp"
#include "cone.hpp"
#include "sdpb_out.hpp"
#include "path_file.hpp"

// Set by the Makefile from the file VERSION; a build that does not go through the Makefile says "unreleased".
#ifndef SCONE_VERSION
#define SCONE_VERSION "unreleased"
#endif

// DEFAULT_WORK_BITS and DD_BITS are the bits of the two entries of DEFAULT_WORK: change them together.
const char* const DEFAULT_WORK = "dd,mp192/dd";
const long DEFAULT_WORK_BITS = 192, DD_BITS = 106;

struct Args {
  std::string pmp, cone, metric = "all", row_weights = "on", direct = "on", out, work = DEFAULT_WORK, objectives, eval_y, dump_rows, schur = "auto", ortho = "auto";
  std::string save_start, hot_start;   // the folders of --save-start and --hot-start
  std::string gap_rule = "metric";
  std::string qr = QR_FAST_BY_DEFAULT ? "fast" : "gs";
  long prec = 768;
  double gap = 1e-12, feas = 1e-15, kappa = 3.0, rho = 0.0;
  int threads = 0, maxit = 200;
  bool verbose = true, center = true;
  bool work_given = false, row_weights_given = false;
  bool stages = false;   // set by --verbose
  sdpb_out::Folder sdpb;   // --outDir, --writeSolution
};

const long THREADS_MAX = 4096, MAXIT_MAX = 1000000;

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

// listed_option() reads this text: every option is listed, one that takes a value as "  --name VALUE", one that takes
// none as "  --name" followed by two blanks or more.
static std::string usage_text() {
  return text_of(
          "usage: scone --cone FILE [options]      native cone problem (the recommended input)\n"
          "       scone --pmp FILE [options]       SDPB matrix file of degree zero (for comparisons)\n"
          "The value of an option is the next word of the command line: --gap 1e-15, not --gap=1e-15 (the two options that\n"
          "scone shares with SDPB, --outDir and --writeSolution, are also read in SDPB's form, --outDir=DIR).\n"
          "  --help             print this text and exit (also -h)\n"
          "  --version          print the version of the program and exit (this one prints \"scone %s\")\n"
          "  --metric WHICH     rows over which the inner product of the change of variables is taken: all | unitarity.\n"
          "                     all: every constraint row (for --pmp: the blocks that the reader takes for bounding, as a\n"
          "                     unitarity disc bounds, in the frame in which they bound the unknowns, and every other block\n"
          "                     with its own rows).  unitarity: the rows of the norm-bounded blocks only (--cone: U, D, C;\n"
          "                     --pmp: the blocks taken for bounding).  The exact products of --ortho need the inner product\n"
          "                     over all rows: where unitarity leaves rows out, Gram-Schmidt computes the change of\n"
          "                     variables.  A matrix file in which the reader takes no block for bounding, or every block, is\n"
          "                     read in the same way with either value  [all]\n"
          "  --row-weights WHICH   on: with --metric all, each row enters that inner product at a size of its own, so that\n"
          "                     rows whose numbers are all tiny (high spins near threshold) do not slow the iterations down.\n"
          "                     The problem and its certificate are the same.  Where every row is about as large as the\n"
          "                     constants of its block nothing changes; a run that ends without a certificate within the\n"
          "                     gap asked is followed by the same run with off.  off: every row in the units of the file,\n"
          "                     as in versions before 0.3.0  [on]\n"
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
          "  --objectives FILE  solve for several objectives over the same constraints.  Line 1 of FILE is\n"
          "                     \"scone-objectives 3\" with --cone, \"scone-matrix-objectives 1\" with --pmp; then one\n"
          "                     objective per line: [label:] followed by the numbers of an objective as the input file\n"
          "                     has them (--cone: the constant, then the n coefficients; --pmp: one number for each\n"
          "                     variable of the file), separated by blanks or tabs.  Results go to DIR/<label>/; no\n"
          "                     two labels may be the same.\n"
          "  --eval-y FILE      do not solve: check the y of FILE against the problem and show it in the solver's\n"
          "                     variables.  FILE has the layout of y.txt: a line \"<n> 1\", then the n numbers,\n"
          "                     separated by blanks, tabs or line ends.  Exit status 0 if this y satisfies every\n"
          "                     constraint of the file; 1 if a constraint is violated, or --prec bits do not decide it.\n"
          "  --save-start DIR   at the end of a run whose every objective is certified, write iterates of the path of the\n"
          "                     first to DIR/path_points.bin, for the --hot-start of a later run (and a point inside every\n"
          "                     constraint to DIR/centred_y.txt, in the layout of y.txt).  Any other run leaves DIR as it is\n"
          "  --hot-start DIR    follow the path of the first objective from an iterate of the run that wrote DIR, as late\n"
          "                     a one as the new constraints allow, instead of from the beginning.  For a sequence of\n"
          "                     similar files in the same variables: constraints added, which that iterate may violate,\n"
          "                     or taken away, or another objective.  Where no iterate is a start, or the path from it\n"
          "                     does not end with a certificate in about the steps that the other run had left there,\n"
          "                     the run goes on from scratch\n"
          "  --prec BITS        precision, in bits, of the data and of the final checks, and of the change of variables\n"
          "                     when Gram-Schmidt computes it (--ortho); between %ld and %ld  [768]\n"
          "  --work LIST        precision ladder, comma separated: double | dd | dd/double | mp<BITS> | mp<BITS>/dd |\n"
          "                     mp<BITS>/double, BITS between 64 and --prec (X/Y: iterate in X, factorise in Y with\n"
          "                     iterative refinement).  To the default ladder the driver adds an entry, mp<BITS>, when\n"
          "                     the last one comes to the end of its digits at a point where the certificate holds and\n"
          "                     its bound is short of --gap, and once more after that one; a ladder that is given is\n"
          "                     left as it is\n"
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
          "  --direct WHICH     on: the path to the optimum begins at once at a generic start, without a centring, and each\n"
          "                     of its steps takes up to three corrections from the factorisation that it has (with several\n"
          "                     objectives: a centring first, for each from the centred point of the one before it, then\n"
          "                     the path with these corrections).  Where that does not end with a certificate within the\n"
          "                     gap asked, the run of off follows.\n"
          "                     off: the centring on the central path first and the path after it, as in versions before\n"
          "                     1.0.  (Under --gap-rule distance always off.)  [on]\n"
          "  --no-center        in the run of --direct off: a generic infeasible start instead of the centring\n"
          "  --kappa X          the central path is entered at mu = X * sqrt(b^T H^-1 b); above 0, at most 1e6  [3]\n"
          "  --rho X            proximal weight of the path (0 = exact central path); 0 to 1e6  [0]\n"
          "  --schur WHICH      how the Schur complement is formed where the factorisation is in double-double:\n"
          "                     auto: from 192 unknowns in machine numbers, as long as conjugate gradients in double-double\n"
          "                     arrive with its factor, on the paths with corrections (those of --direct on and of a hot\n"
          "                     start) and their centrings; tiles after that and in the run of --direct off.  tiles: always\n"
          "                     the blocked product of src/syrk_tiles.hpp in double-double.  dot: one dot product per entry,\n"
          "                     the slower way, kept for tests  [auto]\n"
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
          "                     other, or within the larger limit that the run measures on what fast has computed; gs\n"
          "                     otherwise, and whenever fast cannot certify its result)  [auto]\n"
          "  --verbose          also the stage times of the change of variables (on stderr)\n"
          "  --quiet            no iteration log\n"
          "  --dump-rows FILE   for development: write the constraint rows as they are read, before the change of\n"
          "                     variables, to FILE (MPFR's binary format), and stop\n",
          SCONE_VERSION, pmp::PREC_MIN, pmp::PREC_MAX, THREADS_MAX, MAXIT_MAX, QR_FAST_BY_DEFAULT ? "fast" : "gs", qr_check::MIN_N, qr_check::MIN_ROWS);
}
static void usage(FILE* to) { fputs(usage_text().c_str(), to); }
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
    {"--checkpointDir", "SDPB's --checkpointDir has no counterpart: a run that has ended can hand its path on to a later one, --save-start DIR and --hot-start DIR"},
    {"-c", "SDPB's -c has no counterpart: a run that has ended can hand its path on to a later one, --save-start DIR and --hot-start DIR"},
    {"--checkpointInterval", "SDPB's --checkpointInterval has no counterpart, scone writes no checkpoint of a run that is stopped"},
    {"--noFinalCheckpoint", "SDPB's --noFinalCheckpoint has no counterpart, scone writes no checkpoint of a run that is stopped"},
    {"--procsPerNode", "SDPB's --procsPerNode has no counterpart, scone is one process: --threads N"},
    {"--verbosity", "SDPB's --verbosity has no counterpart: --quiet, --verbose"},
  };
  for (const auto& row : table)
    if (name == row.sdpb) return row.here;
  return "";
}
// 0: not an option of the usage text; 1: an option that takes a value; 2: one that takes none.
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
// Read whole and range-checked, not by atof, atol or atoi, which take "abc" for 0 and "768abc" for 768.
[[noreturn]] static void bad_value(const char* option, const char* value, const std::string& meaning) {
  fprintf(stderr, "bad value '%s' of %s: %s\n", value, option, meaning.c_str());
  exit(2);
}
static bool whole_number(const char* s, long lo, long hi, long* out) {
  const size_t len = strlen(s);
  if (len == 0 || len > 18) return false;   // 18 digits fit in a long
  for (const char* p = s; *p; ++p)
    if (*p < '0' || *p > '9') return false;
  char* end;
  const long v = strtol(s, &end, 10);
  if (*end != '\0' || v < lo || v > hi) return false;
  *out = v;
  return true;
}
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

// One entry of --work.
struct Rung {
  long bits = 0;
  bool mp = false;
  std::string factor;
};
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

// An iterate at --prec bits.  anchor: a strictly feasible point, the deepest that the entries of --work have reported
// (Ipm::yanchor), which they hand to each other; empty: none.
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
  if (pmp::by_groups && P.n >= pmp::GROUPS_MIN_N) {
    W.groups = find_groups(P.m, P.n, [&](long i, int k) { return is_zero(W.At[(size_t)k * P.m + i]); });
    if (W.groups.count < 2) W.groups = Groups();
  }
  W.finalize();
  // The scales of the frame in which the rows are orthonormal (HiProblem::frame), for the bound on rho of Ipm::run.  Left
  // out (sig2 = 0) if a scale is not a number of this type: the stage then establishes its own floor under the rows.
  if (P.frame.ok) {
    W.scale.resize(P.frame.scale.size());
    bool fine = (long)P.frame.scale.size() == W.D;
    for (size_t i = 0; i < P.frame.scale.size(); ++i) {
      from_mp(W.scale[i], P.frame.scale[i]);
      const double v = to_double(W.scale[i]);
      if (!(v > 0) || !std::isfinite(v) || !std::isfinite(1.0 / (v * v))) fine = false;
    }
    const double s2 = mpfr_get_d(P.frame.sig2.v, MPFR_RNDD);
    W.weak = P.frame.weak;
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
  // mode 0: centre (from st.{y,s} if given, from scratch otherwise), copy the centred point to *centred, then follow the
  // path; a failed centring (it_centre < 0) does nothing more.  mode 1: continue from st.{y,s,x}; mode 2: generic start.
  // ref: where the path started (Ipm::yref), written by the stage that starts the path, read by those that continue it.
  virtual IpmResult solve(const std::vector<Mp>& b_scaled, StateHi& st, int mode, const IpmOptions& opt, double& mu1,
                          int& it_centre, StateHi* centred, std::vector<Mp>& ref) = 0;
  // For the certificate of the driver, in the arithmetic of this entry: Ipm::rows_floor and Ipm::gram_floor (with the
  // rounding of the cast from --prec bits), Ipm::metric_factor and Ipm::metric_apply.
  virtual RowsFloor rows_floor() = 0;
  virtual RowsFloor weighted_floor(const std::vector<double>& wrow) = 0;
  virtual bool metric_factor(const std::vector<Mp>& x, bool qr) = 0;
  virtual void metric_apply(const std::vector<Mp>& e, std::vector<Mp>& dv) = 0;
  virtual IpmHistory history() const = 0;
  virtual bool by_groups() const = 0;   // the products of this entry are made by groups of unknowns
  virtual void set_history(const IpmHistory& h) = 0;
  virtual long hot_raised() const = 0;   // --hot-start: blocks raised by the last centring from a given point
  virtual long hot_outside() const = 0;  // --hot-start: blocks outside the cone (or on its boundary) at that point
  // --save-start: a path begins in this entry, `steps` iterations behind it (--hot-start); the iterates kept of another path go.
  virtual void path_begins(long steps) = 0;
  // y of the next of them, from number i on, whose slacks are c + A y in the arithmetic of the entry; i: the number after it.  false: none
  virtual bool next_inside(size_t& i, std::vector<Mp>& y) const = 0;
  // The iterates that this entry has kept of its path: y (at --prec bits) and x in the solver's variables, x as two doubles a number.
  virtual void kept_points(std::vector<path_file::Point>& out) const = 0;
  // --hot-start: Ipm::start_from at st.y with the multipliers st.x of the blocks of `given`, and with their slacks st.s where
  // it has them; st gets the whole start.  Returns
  // the number of blocks that are not inside the cone at st.y (st is left as it is if there is one).
  virtual long start_from(const std::vector<Mp>& b_scaled, const std::vector<char>& given, double mu, StateHi& st) = 0;
  // and before it Ipm::slacks_of at yt
  virtual void slacks_of(const std::vector<Mp>& yt, const std::vector<long>& who, std::vector<double>& e) = 0;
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
  void store(StateHi& st, bool with_x) {   // call with Mp::prec = hi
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
        if (st.s.empty()) ipm->slack_at(ipm->y, ipm->s);   // --hot-start: c + A y in this arithmetic (the centring raises the blocks below its floor)
        else for (long a = 0; a < P.ptot; ++a) from_mp(ipm->s[a], st.s[a]);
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
          // (last column: 1 for a block taken for bounding: the first nblk_bounding where the metric was widened, none of an
          // unframed file, else the first nblk_metric)
          const long bounding = P.widened ? P.nblk_bounding : P.unframed ? 0 : P.nblk_metric;
          for (long j = 0; j < P.nblk; ++j) fprintf(fo, "%ld %ld %d\n", j, P.orig[j], j < bounding ? 1 : 0);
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
    // The anchor is shared by every entry, path and objective: strict feasibility depends on none of them.  Ipm::run keeps it
    // only if its own arithmetic finds it strictly inside the cone, and replaces it by a deeper point of its own path.
    if ((int)st.anchor.size() == P.n) {
      ipm->yanchor.resize(P.n);
      for (int k = 0; k < P.n; ++k) from_mp(ipm->yanchor[k], st.anchor[k]);
    } else ipm->yanchor.clear();
    IpmResult res;
    if (ok) res = ipm->run();
    else res.status = 2;
    if (!ok) ipm->take_qr_counts(res);
    Mp::prec = hi;
    if (ok) {
      store(st, true);
      // (an entry that has dropped the anchor leaves the driver's as it was, for the entries after it)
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
    // (the rows are those of --prec bits rounded to R, and once more to RF if that is another type: half an ulp each time)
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
  // (x and e are brought to unit size by powers of two: the factorisation type may have the exponent range of a double, and
  // M is of the size of x squared.  metric_apply() uses the shift of the last metric_factor().)
  long metric_shift = 0;
  bool metric_factor(const std::vector<Mp>& x, bool qr) override {
    long top = LONG_MIN;
    for (const Mp& a : x)
      if (mpfr_regular_p(a.v) && (long)mpfr_get_exp(a.v) > top) top = (long)mpfr_get_exp(a.v);
    if (top == LONG_MIN) return false;
    metric_shift = top;
    std::vector<R> xr(P.ptot);
    {
      Mp t;   // made before Mp::prec changes: at the high precision the shift is exact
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
    // dv at the precision of the factorisation type, in whole machine words, so that products with it stay cheap
    const long word = std::is_same_v<RF, Mp> ? 64 * ((bits + 63) / 64) : 128;
    Mp::prec = word;
    dv.assign(P.n, Mp());
    Mp::prec = hi;
    if (top == LONG_MIN) return;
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
  IpmHistory history() const override { return ipm->history(); }
  bool by_groups() const override { return ipm->W.groups.count > 1; }
  long hot_raised() const override { return ipm->hot_raised(); }
  long hot_outside() const override { return ipm->hot_outside(); }
  void path_begins(long steps) override { ipm->kept_points.clear(); ipm->steps_before = steps; }
  bool next_inside(size_t& i, std::vector<Mp>& y) const override {   // call with Mp::prec = hi
    for (; i < ipm->kept_points.size(); ++i) {
      const auto& k = ipm->kept_points[i];
      if (!k.s.empty()) continue;
      y.clear();
      for (const R& v : k.y) y.push_back(to_mp(v));
      ++i;
      return true;
    }
    return false;
  }
  void kept_points(std::vector<path_file::Point>& out) const override {   // call with Mp::prec = hi
    out.clear();
    for (const auto& k : ipm->kept_points) {
      path_file::Point p;
      p.mu = k.mu; p.step = k.step;
      p.y.resize(P.n);
      for (int i = 0; i < P.n; ++i) p.y[i] = to_mp(k.y[i]);
      auto pairs = [&](const std::vector<R>& from, std::vector<double>& to) {
        to.resize(2 * from.size());
        for (size_t a = 0; a < from.size(); ++a) {
          dd v;
          cvt(v, from[a]);
          to[2 * a] = v.hi; to[2 * a + 1] = v.lo;
        }
      };
      pairs(k.x, p.x);
      pairs(k.s, p.s);
      out.push_back(std::move(p));
    }
  }
  long start_from(const std::vector<Mp>& bsc, const std::vector<char>& given, double mu, StateHi& st) override {
    if (bits) Mp::prec = bits;
    for (int k = 0; k < P.n; ++k) { from_mp(ipm->b[k], bsc[k]); from_mp(ipm->y[k], st.y[k]); }
    for (long j = 0; j < P.nblk; ++j)
      if (given[j]) for (long a = P.offS[j]; a < P.offS[j] + pdim(P.d[j]); ++a) from_mp(ipm->x[a], st.x[a]);
    if (!st.s.empty())
      for (long j = 0; j < P.nblk; ++j)
        if (given[j]) for (long a = P.offS[j]; a < P.offS[j] + pdim(P.d[j]); ++a) from_mp(ipm->s[a], st.s[a]);
    const long outside = ipm->start_from(given, !st.s.empty(), mu);
    Mp::prec = hi;
    if (!outside) store(st, true);
    return outside;
  }
  void slacks_of(const std::vector<Mp>& yt, const std::vector<long>& who, std::vector<double>& e) override {
    if (bits) Mp::prec = bits;
    for (int k = 0; k < P.n; ++k) from_mp(ipm->y[k], yt[k]);
    ipm->slacks_of(who, e);
    Mp::prec = hi;
  }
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
  std::vector<Mp> b;   // the n free variables, before the change of variables
  Mp cst;
  // bounds on what b and cst can differ by from the file, once the normalisation and the equalities are substituted
  std::vector<Mag> b_err;
  Mag cst_err;
  std::vector<Mp> gone;   // of a list: the entries of the variables that the equalities eliminated (HiProblem::epiv), as given
};

// ---- the two small text files of the command line: objectives (--objectives) and a point (--eval-y) ----
// Not read with `>>`, for which a form feed or a carriage return inside a line also separates numbers.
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

// Line 1 of an --objectives file (sdpb_out::list_head, by which objective_labels judges it too): the first line of a list
// for this kind of problem file, or the run ends here with exit status 1.  A list of the other kind, and a list without
// its first line (whose objectives for a cone problem may end with their constant), are refused at line 1, never read
// in another order.  next(raw): the next line of the file after line 1 (false at its end), read only where line 1 is
// no first line.
// The words for a list without its first line tell how to rotate its numbers, which in a list written constant first
// would change their meaning without a word.  So they are given only where nothing shows such a list: a line 1 meant
// as a first line and misspelled (sdpb_out::list_word), or a first line on a later line (after a comment or a blank
// line), gets words without the rotation.
template <class Next>
static void objectives_first_line(const std::string& path, const std::string& line, bool native, Next next) {
  using sdpb_out::ListHead;
  const ListHead head = sdpb_out::list_head(line);
  const ListHead want = native ? ListHead::cone : ListHead::matrix;
  if (head == want) return;
  const char* p = path.c_str();
  if (head == ListHead::none) {
    ListHead seen = sdpb_out::list_word(line);
    long at = 0;   // the line of a first line found after line 1; 0: line 1 is a first line misspelled
    if (seen == ListHead::none) {
      std::string raw;
      for (long ln = 2; next(raw); ++ln) {
        if (!raw.empty() && raw.back() == '\r') raw.pop_back();
        const ListHead h = sdpb_out::list_head(raw);
        if (h == ListHead::cone || h == ListHead::matrix) { seen = h; at = ln; break; }
      }
    }
    const std::string where = at ? "; here it stands at line " + std::to_string(at) : std::string();
    if (seen == want) {
      fprintf(stderr, "%s, line 1: the line \"%s\" must be line 1 of the list, alone, with nothing before it (not even a comment or a blank line) and "
              "one blank between the word and the %s%s. Put it there and change nothing else: %s\n", p, native ? "scone-objectives 3" : "scone-matrix-objectives 1",
              native ? "3" : "1", where.c_str(),
              native ? "the objectives after it are read constant first." : "each line after it is read as one number for each variable of the matrix file, in the file's order.");
      exit(1);
    }
    if (seen != ListHead::none) {
      const std::string at_text = at ? " at line " + std::to_string(at) : std::string();
      if (native)
        fprintf(stderr, "%s, line 1: this list names \"scone-matrix-objectives\"%s, the first line of a list for a matrix file (--pmp), whose numbers are "
                "those of the variables of the matrix file; a list of objectives for a cone problem (--cone) begins with the line \"scone-objectives 3\", "
                "alone on line 1, and each objective after it is written constant first: [label:] <constant> <v_1> ... <v_n>.\n", p, at_text.c_str());
      else
        fprintf(stderr, "%s, line 1: this list names \"scone-objectives\"%s, the first line of a list for a cone problem (--cone); a list of objectives for a "
                "matrix file (--pmp) begins with the line \"scone-matrix-objectives 1\", alone on line 1, and each line after it has one number for each "
                "variable of the matrix file, in the file's order.\n", p, at_text.c_str());
      exit(1);
    }
  }
  if (head == ListHead::unknown)
    fprintf(stderr, "%s, line 1: unknown version of the list of objectives (with %s this program reads a list that begins with the line \"%s\")\n", p,
            native ? "--cone" : "--pmp", native ? "scone-objectives 3" : "scone-matrix-objectives 1");
  else if (native && head == ListHead::matrix)
    fprintf(stderr, "%s, line 1: \"scone-matrix-objectives 1\" begins a list for a matrix file (--pmp), whose numbers are those of the variables of "
            "the matrix file; a list of objectives for a cone problem (--cone) begins with the line \"scone-objectives 3\", and each objective after "
            "it is written constant first: [label:] <constant> <v_1> ... <v_n>.\n", p);
  else if (native)
    fprintf(stderr, "%s, line 1: a list of objectives for a cone problem begins with the line \"scone-objectives 3\", and each objective after it is "
            "written constant first: [label:] <constant> <v_1> ... <v_n>. A list without that line is not read, as its objectives may end with "
            "their constant: to use it, move the constant of each line to its front and add the line, both together. A list "
            "written for a matrix file (--pmp) is not a list for a cone problem.\n", p);
  else if (head == ListHead::cone)
    fprintf(stderr, "%s, line 1: \"scone-objectives 3\" begins a list for a cone problem (--cone); a list of objectives for a matrix file (--pmp) "
            "begins with the line \"scone-matrix-objectives 1\", and each line after it has one number for each variable of the matrix file, in "
            "the file's order.\n", p);
  else
    fprintf(stderr, "%s, line 1: a list of objectives for a matrix file (--pmp) begins with the line \"scone-matrix-objectives 1\", and each line "
            "after it has one number for each variable of the matrix file, in the file's order. A list without that line is not read. If it "
            "was written for this matrix file, add the line and change nothing else; a list written for a cone "
            "problem (--cone) is not a list for a matrix file, and adding the line does not make it one.\n", p);
  exit(1);
}

// The lines of a regular file from its beginning, as std::getline gives them, read with pread: the offset of the
// descriptor never moves (a path such as /dev/stdin can share its descriptor's offset with the standard input).
struct PreadLines {
  int fd;
  off_t at = 0;
  std::string buf;
  size_t pos = 0;
  bool end = false;
  explicit PreadLines(int fd_) : fd(fd_) {}
  bool next(std::string& line) {
    for (;;) {
      const size_t nl = buf.find('\n', pos);
      if (nl != std::string::npos) { line.assign(buf, pos, nl - pos); pos = nl + 1; return true; }
      if (end) {
        if (pos == buf.size()) return false;
        line.assign(buf, pos, std::string::npos);
        pos = buf.size();
        return true;
      }
      buf.erase(0, pos);
      pos = 0;
      char chunk[1 << 16];
      const ssize_t got = pread(fd, chunk, sizeof chunk, at);
      if (got < 0 && errno == EINTR) continue;
      if (got <= 0) { end = true; continue; }   // (an error of reading is left to read_objectives, which reads the file again)
      buf.append(chunk, (size_t)got);
      at += got;
    }
  }
};

// Line 1 of the file of --objectives, judged before the problem file is read, with the words of read_objectives (which
// judges it again): a problem file of a gigabyte is not read for a list that is refused at its line 1.  Only a regular
// file that a reader opens at its beginning is read here, with pread; a pipe, a named pipe or the standard input from a
// pipe is read once, by read_objectives (opening and closing a named pipe here could end the writer's side of it).
static void objectives_first_line_early(const std::string& path, bool native) {
  struct stat st;
  if (path.empty() || stat(path.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) return;
  const int errno_before = errno;
  const int fd = open(path.c_str(), O_RDONLY | O_NONBLOCK | O_CLOEXEC);
  if (fd < 0) { errno = errno_before; return; }
  if (fstat(fd, &st) == 0 && S_ISREG(st.st_mode) && lseek(fd, 0, SEEK_CUR) == 0) {
    PreadLines lines(fd);
    std::string raw;
    if (lines.next(raw)) objectives_first_line(path, checked_line(path, 1, raw), native, [&](std::string& s) { return lines.next(s); });
  }
  close(fd);
  errno = errno_before;
}

// kept: the equalities solved in fractions, if the reader kept them; with it a line is reduced from its decimal
// numbers, as the objective of the problem file is (cone::reduce_objective).
static std::vector<Objective> read_objectives(const std::string& path, const HiProblem& P, const std::vector<Mp>& nrm, bool native,
                                              const cone::KeptForm& kept) {
  std::vector<Objective> out;
  std::vector<long> where;
  std::vector<char> automatic;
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
    if (ln == 1) {
      objectives_first_line(path, line, native, [&](std::string& s) { return (bool)std::getline(f, s); });
      continue;
    }
    const size_t a = line.find_first_not_of(" \t");
    if (a == std::string::npos || line[a] == '#') continue;
    Objective o;
    const size_t colon = line.find(':');
    if (colon != std::string::npos) {
      o.label = line.substr(a, colon - a);
      while (!o.label.empty() && (o.label.back() == ' ' || o.label.back() == '\t')) o.label.pop_back();
    }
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
    std::vector<std::string> toks = blank_separated(colon == std::string::npos ? line : line.substr(colon + 1));
    for (const std::string& tok : toks) {
      full.emplace_back();
      if (!cone::set_number(full.back(), tok.data(), tok.data() + tok.size())) {
        fprintf(stderr, "%s, line %ld: '%s' is not a number (objective '%s')\n", path.c_str(), ln, tok.c_str(), o.label.c_str());
        exit(1);
      }
    }
    if ((int)full.size() != P.nz) {
      fprintf(stderr, "%s, line %ld: objective '%s' has %zu numbers; it needs %d: %s\n", path.c_str(), ln, o.label.c_str(), full.size(), P.nz,
              native ? "the constant, then one coefficient for each variable of the problem file" : "one for each variable of the matrix file");
      exit(1);
    }
    // A line for a cone problem has the constant first, as line 3 of the file; from here on it is held as the reader holds
    // that line, the constant last (P.inorm = n): the numbers and the decimal texts both (after the count, which an empty
    // line would not pass).
    if (native) {
      std::rotate(full.begin(), full.begin() + 1, full.end());
      std::rotate(toks.begin(), toks.begin() + 1, toks.end());
    }
    // The bounds of pmp::reduce_block for the entries of a block: each number within one rounding of the line; with a
    // normalisation that is not a unit vector the constant is a quotient, and each coefficient a difference.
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
    if (P.n_full) {   // equalities were eliminated
      std::vector<cone::Rat> bx((size_t)P.n_full + 1);
      bool exact = kept.have;
      for (int k = 0; k < P.nz && exact; ++k) {
        const cone::Line t{toks[k].data(), toks[k].data() + toks[k].size()};
        exact = cone::rat_of(t, bx[k == P.inorm ? P.n_full : (k < P.inorm ? k : k - 1)]);
      }
      const std::string at = path + ", line " + std::to_string(ln);
      for (const int q : P.epiv) o.gone.push_back(o.b[q]);
      cone::reduce_objective(P, o.b, o.cst, o.b_err, o.cst_err, exact ? &kept.X : nullptr, exact ? &bx : nullptr, &at);
    }
    out.push_back(std::move(o));
    where.push_back(ln);
    automatic.push_back(unnamed);
  }
  return out;
}

static void print_matrix_check(const pmp::FileVerdict& fm, long prec) {
  printf("  feasibility of y, re-evaluated from the input file at %ld bits: %ld of %ld blocks violated\n"
         "    (smallest pivot of a block, relative to its largest diagonal entry: %s, in block %ld, counting from 0)\n",
         prec, fm.n_violated, fm.n_blocks, fm.worst_text.c_str(), fm.worst_block);
  if (fm.n_violated) printf("    the first violated block is block %ld\n", fm.first_violated);
  if (fm.n_undecided)
    printf("    %ld undecided (the first is block %ld): the slack is smaller than what %ld bits resolve, so the block\n"
           "    is neither known to hold nor known to fail.  Raise --prec.  (No precision decides a slack that is exactly zero.)\n",
           fm.n_undecided, fm.first_undecided, prec);
  if (!fm.as_equalities.empty()) {
    const bool one = fm.as_equalities.size() == 1;
    printf("    %zu of these %s that the reader read as an equality (two opposite blocks state one), and %s as an equality does:\n"
           "    zero to 2^-%ld of the size of %s terms.  Block%s, counting from 0: ", fm.as_equalities.size(), one ? "is a 1 x 1 block" : "are 1 x 1 blocks",
           one ? "holds" : "hold", prec / 2, one ? "its" : "their", one ? "" : "s");
    for (size_t i = 0; i < fm.as_equalities.size() && i < 12; ++i) printf("%s%ld", i ? ", " : "", fm.as_equalities[i]);
    printf("%s\n", fm.as_equalities.size() > 12 ? ", ..." : "");
  }
}

// Silences stdout and stderr while the input file is read again (its readers would print what the first reading
// printed); if a reader ends the program meanwhile, what it said is shown after all.
struct Hush {
  static inline Hush* at_work = nullptr;
  static inline int wider = 0;
  int out, err;
  FILE* said;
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
    // the whole list, in the form that tools/check_cone.py --boundary takes: never cut short
    const bool one = fv.on_boundary.size() == 1;
    printf("    %zu of these %s on the boundary of %s for every y, as the reader found, and %s as an equality does:\n"
           "    zero there to 2^-%ld of the terms, and satisfied on the rest.  Line%s (for check_cone.py: --boundary) ",
           fv.on_boundary.size(), one ? "lies" : "lie", one ? "its cone" : "their cones", one ? "holds" : "hold", prec / 2, one ? "" : "s");
    printf("%s\n", cone::lines_text(fv.on_boundary).c_str());
  }
  if (fv.n_eq)
    printf("    %ld equalities: %ld not satisfied; largest residual relative to its terms %s\n", fv.n_eq, fv.n_eq_violated, fv.worst_eq_text.c_str());
}

// (SCONE_DEBUG) peak resident size in MB: ru_maxrss is in bytes on macOS, in kilobytes on Linux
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

static std::string known_text(const Mp& value, const Mp& err, int most, long prec) {
  if (!mpfr_number_p(value.v) || !mpfr_regular_p(err.v) || mpfr_sgn(err.v) <= 0) return mp_str(value, most);
  long digits = 1;
  if (mpfr_regular_p(value.v)) digits = (long)std::floor(((double)mpfr_get_exp(value.v) - (double)mpfr_get_exp(err.v)) * 0.30103);
  if (digits >= most) return mp_str(value, most);
  return mp_str(value, (int)std::max(digits, 1L)) + "   (known to within " + mp_str(err, 2) + " only: its terms cancel, and --prec " + std::to_string(prec) +
         " bits leave no more of it)";
}

// The folder of --save-start, made and tested for a new file before any work, as the folder of --out: 0, or 5 with its
// line printed.  (What it holds of an earlier run stays until this run writes its own point there.)
static int save_start_folder(const std::string& dir) {
  for (size_t at = 1; at <= dir.size(); ++at) {
    if (at < dir.size() && dir[at] != '/') continue;
    const std::string part = dir.substr(0, at);
    if (mkdir(part.c_str(), 0755) != 0 && errno != EEXIST) {
      fprintf(stderr, "--save-start: cannot make %s: %s\n", part.c_str(), strerror(errno));
      return 5;
    }
  }
  struct stat st;
  if (stat(dir.c_str(), &st) != 0 || !S_ISDIR(st.st_mode)) {
    fprintf(stderr, "--save-start: %s is not a directory\n", dir.c_str());
    return 5;
  }
  const std::string probe = dir + "/.scone_write_test_" + std::to_string((long)getpid());
  const int fd = open(probe.c_str(), O_WRONLY | O_CREAT, 0644);
  if (fd < 0) { fprintf(stderr, "--save-start: cannot write a new file in %s: %s\n", dir.c_str(), strerror(errno)); return 5; }
  close(fd);
  unlink(probe.c_str());
  return 0;
}

// Makes DIR and tests it for writing before any work, so that a folder that cannot be written costs no solve: 0, or 5
// with its line printed.  An out.txt that is there is opened, not emptied: sdpb_out::forget_earlier_out does that.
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
// The value of SCONE_ONE_ATTEMPT, set in main() (nullptr without it, or with an empty value).  With it: no second attempt,
// no net, no larger starts, and no exact products kept beyond their first limit.
static const char* one_attempt = nullptr;

// ---- the second attempt --------------------------------------------------------------------------------------------
// at_exit() decides whether a run that ends with exit status 1, or inside its change of variables, is followed by
// another: the same command line in a new process image (execve), so that no state of this one reaches it, with one more
// environment variable: SCONE_ROW_WEIGHTS, SCONE_NO_BOUNDING, SCONE_METRIC_NET (the net) or SCONE_ORTHO_LIMIT40
// (docs/DEVELOPING.md).
extern char** environ;

namespace second {

const char* const VARIABLE = "SCONE_NO_BOUNDING";
const char* const LIMIT40 = "SCONE_ORTHO_LIMIT40";   // the second attempt after exact products kept beyond their first limit
const char* const NET = "SCONE_METRIC_NET";          // the net
const char* const WEIGHTS = "SCONE_ROW_WEIGHTS";     // the attempt without weights of the rows, after one with them (pmp::weigh_rows)

static bool no_bounding = false;   // VARIABLE is set: no block is taken for bounding, and no further attempt is made
static bool is_second = false;     // this is the second attempt: VARIABLE was set by the first attempt of this process
static bool metric_net = false;    // this process is the net: it reads a matrix file as --metric unitarity reads it
static bool no_weights = false;    // WEIGHTS is set by an earlier attempt of this process: the rows have no weights
static bool armed = false;         // at_exit is registered
static bool limit40 = false;       // LIMIT40 is set: no limit beyond the first is measured, and no further attempt is made
static bool limit40_second = false;   // this is the second attempt: LIMIT40 was set by the first attempt of this process

// What the reader of a matrix file took for bounding, and what the rows of those blocks see.
struct Seen {
  long blocks = 0, rows = 0;
  long all_rows = 0;
  long unknowns = 0;
  long counted = 0;
  long prec = 0;
  bool widened = false;
  long others = 0;
  void take(const HiProblem& P) {
    blocks = P.nblk_metric; rows = P.m_metric; all_rows = P.m; unknowns = P.n; counted = P.n_null_dirs; prec = (long)Mp::prec;
    widened = P.widened;
    if (widened) { blocks = P.nblk_bounding; rows = P.m_bounding; counted = 0; others = P.nblk - P.nblk_bounding; }
  }
  // rows < unknowns proves that a direction is unseen; counted > 0 is a count of Gram-Schmidt at a threshold, no proof.
  bool unseen() const { return blocks > 0 && rows > 0 && rows < all_rows && (rows < unknowns || counted > 0); }
  std::string text() const {
    if (widened) {
      const char* const s = rows == 1 ? "" : "s";
      const std::string see = rows < unknowns ? text_of(", which see%s no more than %ld of the %ld directions (independent combinations of the unknowns),",
                                                        rows == 1 ? "s" : "", rows, unknowns)
                                              : std::string();
      return blocks == 1
                 ? text_of("its reader took 1 block of the file for a bounding block (one that bounds the unknowns, as a unitarity disc does), next to %ld "
                           "block%s that it did not take for bounding, and the %ld row%s of that block%s entered the inner product of the change of variables, "
                           "which is over all %ld rows, in the frame in which such a block bounds the unknowns", others, others == 1 ? "" : "s", rows, s,
                           see.c_str(), all_rows)
                 : text_of("its reader took %ld blocks of the file for bounding blocks (blocks that bound the unknowns, as a unitarity disc does), next to %ld "
                           "block%s that it did not take for bounding, and the %ld row%s of those blocks%s entered the inner product of the change of variables, "
                           "which is over all %ld rows, in the frame in which such blocks bound the unknowns", blocks, others, others == 1 ? "" : "s", rows, s,
                           see.c_str(), all_rows);
    }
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

// What the first attempt remembers, for at_exit.
struct First {
  const HiProblem* in_change = nullptr;   // set while the change of variables runs on a matrix file (enter, leave)
  Seen seen;
  int status = -1;        // of attempt(); -1: it has not returned
  long objectives = 0;    // set once every objective has been through its solve
  long bounded = 0;       // objectives that ended with an upper bound established
  bool verdict = false;   // --eval-y has given its verdict
  bool folder = false;    // the status is that of sdpb_out::Folder::write
  long failed = 0;        // objectives without a certificate within the gap asked, set with objectives
  void enter(const HiProblem* P) { in_change = P; }
  void leave() {
    if (in_change) seen.take(*in_change);
    in_change = nullptr;
  }
  // Exact products kept beyond their first limit (set in an eligible run only):
  int kept = 0;             // 72 or 120: the bits of the triangular matrix of the exact products kept beyond the first limit; 0: none
  long spread = 0;          // the scales lie 2^spread apart on the rows of that computation, whose limit is 2^limit (while in_wider: the 72-bit one)
  long limit = 0;
  bool in_wider = false;    // the second call of pmp::precondition, with 120 bits, is under way
  bool refused = false;     // in that call the routine of the exact products was refused memory (second::refused)
  // Weights of the rows (pmp::weigh_rows):
  bool weighted = false;          // this attempt has them
  bool weighted_change = false;   // and its change of variables is under way
  bool flat = false;              // the numbers of the file show that the feasible set has no interior, which weights do not change
};
// (Never destroyed, nor are executable and named: at_exit reads them, and no end of the program, in whichever thread, may
// have destroyed them first.)
static First& first = *new First;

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

static char** args = nullptr;
static std::string& executable = *new std::string;   // empty: not found; never destroyed (see first)
static FileId executable_id;
static sigset_t signals;
static bool signals_known = false;

// The input files that the command line names, as they were before the run read anything.
struct Named {
  struct Input {
    std::string path;   // empty: the command line names no such file
    FileId id;
    void take(const std::string& name) { path = name; id = FileId::of(name); }
    // Can a second attempt read this file as it was read: a regular file (a named pipe would wait for a writer that is
    // gone), the same file (unless !the_same_file), and one that a reader opens at its beginning (/dev/stdin or /dev/fd/N
    // can reopen a descriptor of this process at its offset).  O_NONBLOCK: for a path that became a pipe since stat().
    bool as_it_was(bool the_same_file = true) const {
      if (path.empty()) return true;
      if (!(the_same_file ? id.same(FileId::of(path)) : FileId::of(path).known)) return false;
      const int fd = open(path.c_str(), O_RDONLY | O_NONBLOCK | O_CLOEXEC);
      if (fd < 0) return false;
      const bool at_its_beginning = lseek(fd, 0, SEEK_CUR) == 0;
      close(fd);
      return at_its_beginning;
    }
  };
  Input input, objectives, eval_y;
  bool estimate_rule = false;         // --gap-rule distance
  bool inputs_as_they_were() const { return input.as_it_was() && objectives.as_it_was() && eval_y.as_it_was(); }
  // For the attempt without weights of the rows, which had can_start() at the start: a file that this attempt read through a
  // descriptor it was given (/dev/stdin on macOS) is at its end now, and goes back to its beginning.
  bool inputs_back_as_they_were() const {
    for (const Input* file : {&input, &objectives, &eval_y})
      if (!file->path.empty() && file->id.same(FileId::of(file->path))) {
        const int fd = open(file->path.c_str(), O_RDONLY | O_NONBLOCK | O_CLOEXEC);
        if (fd >= 0) { lseek(fd, 0, SEEK_SET); close(fd); }
      }
    return inputs_as_they_were();
  }
  // For the attempt behind exact products kept beyond their first limit: every file a regular file that a reader opens at
  // its beginning, the same file or not (can_start() asked that).  The first file that is not; nullptr: none.
  const Input* not_read_again() const {
    for (const Input* file : {&input, &objectives, &eval_y})
      if (!file->as_it_was(false)) return file;
    return nullptr;
  }
};
// (never destroyed: see first)
static Named& named = *new Named;

// Called by attempt() when the command line is read and before any file is; errno is left as it was found.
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
// The processors on which the thread of main() may run at the start, put back before execve, joined with the places of
// the OpenMP runtime: a thread bound to one processor would otherwise start the next attempt on that one alone.
static cpu_set_t* cpus = nullptr;   // nullptr: not known
static size_t cpus_count = 0;
static size_t cpus_bytes = 0;

// The kernel refuses (EINVAL) a set with room for fewer processors than it knows: the room is doubled until it is taken.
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

// cpus joined with the processors of the OpenMP places: a runtime that binds the thread of main() before main() begins
// (GNU's) has left one place in cpus.  nullptr if cpus is not known or there is no memory for the set.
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

// (SCONE_DEBUG) for tests of the second attempt under a binding of threads: the first number must be the same in both.
static void say_processors() {
  int places = 0;
  cpu_set_t* set = processors_of_the_run(&places);
  if (!set) { fprintf(stderr, "  [debug] processors: the set on which this process may run could not be read\n"); return; }
  fprintf(stderr, "  [debug] processors: this process may run on %d (the thread of main() on %d when the program starts; the OpenMP runtime has %d places)\n",
          CPU_COUNT_S(cpus_bytes, set), CPU_COUNT_S(cpus_bytes, cpus), places);
  CPU_FREE(set);
}
#endif

// Not argv[0], which the caller chooses.  On macOS the path may be relative to the starting directory: realpath() is
// right because the program never changes its directory.
static std::string own_executable() {
#if defined(__APPLE__)
  std::vector<char> raw(PATH_MAX);
  uint32_t size = (uint32_t)raw.size();
  if (_NSGetExecutablePath(raw.data(), &size) != 0) {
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

static std::string head_limit40() {
  if (limit40_second)
    return "this is the second attempt on this file. In this attempt the exact products of the change of variables are kept only while the scales of the file lie "
           "within 2^40, and no further attempt is made";
  const char* value = getenv(LIMIT40);
  return text_of("the developer setting %s is in force (environment: %s=%s): no limit beyond the first one of 2^40 is measured for the exact products of the change "
                 "of variables, and no second attempt is made: this run is not the solver as the README describes it", LIMIT40, LIMIT40, value ? value : "");
}
// (for a run with SCONE_ONE_ATTEMPT, which leaves named empty)
static bool readable_again(const std::string& path) {
  Named::Input file;
  file.take(path);
  return file.as_it_was();
}
static bool can_start() { return armed && !executable.empty() && named.inputs_as_they_were(); }

// Registered by start() before the run registers anything else, so it runs after every handler of the run and before
// the streams are closed.  Every exit() that pmp::precondition can reach (src/pmp.hpp) has the status 1: an end while
// first.in_change is set is taken for one.  It may run in a thread of a parallel loop, whose exits go through end_now
// (src/mp.hpp): it runs once.
static void at_exit() {
  Seen seen = first.seen;
  char how = 'e';                                               // 'e': attempt() returned 1; 'c': an end in the change of variables; 'm': memory refused there
  bool net = false;
  // After exact products kept beyond their first limit (route), the second attempt follows whatever this attempt has
  // established: the conditions of the other second attempt are not asked.
  bool route = (first.kept != 0 && first.status == 1) || first.in_wider;
  // An attempt with weights of the rows is followed by the same command without them: a first attempt of its own, which all
  // that is below can follow.  Where it cannot be, or could change nothing, what is below follows this one.
  const bool weights = first.weighted && (first.status == 1 || first.weighted_change) && !first.folder && !first.verdict && !first.flat &&
                       named.inputs_back_as_they_were();
  if (weights) {
    how = first.refused ? 'm' : first.weighted_change ? 'c' : 'e';
    route = false;
    goto the_executable;
  }
  if (route) {
    how = first.refused ? 'm' : first.in_wider ? 'c' : 'e';
    goto the_executable;
  }
  if (first.in_change) { seen.take(*first.in_change); how = 'c'; }
  else if (first.status != 1) return;
  // The net follows a widened first attempt whatever upper bounds it established.
  if (seen.widened) {
    if (metric_net || first.folder || first.verdict || named.estimate_rule || !named.inputs_as_they_were()) return;
    net = true;
    goto the_executable;
  }
  if (!seen.unseen() || first.verdict) return;
  // Under --gap-rule distance exit status 0 can rest on an estimate: a second attempt must never lead to one.
  if (named.estimate_rule) return;
  if (!named.inputs_as_they_were()) return;
  if (first.bounded > 0) {
    // An upper bound stands for some objectives: no second attempt, which could lose it.
    if (first.bounded < first.objectives)
      printf("NOTE: %s. An objective above that ended without an upper bound may have ended so because of that reading: what is advised there (to raise "
             "--prec, for one) need not apply. The file is not solved a second time in this run, because %ld of its %ld objectives ended with an upper bound "
             "established, which stands as it is reported. In a run on the other objectives alone the file is solved a second time, with no block taken "
             "for bounding and the inner product of the change of variables over all rows, if none of them ends with an upper bound established there.\n",
             seen.text().c_str(), first.bounded, first.objectives);
    return;
  }
the_executable:
  const char* const could_not = weights ? "a second attempt on this file, without weights of the rows (the same command line with --row-weights off), could not be started" :
                                route ? "a second attempt on this file, with the exact products of the change of variables kept only within their first limit (the same "
                                        "command line with --ortho gs computes the change of variables as that attempt would), could not be started" :
                                net ? "a second attempt on this file, with the file read as under --metric unitarity, could not be started" :
                                "a second attempt on this file, with no block taken for bounding, could not be started";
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
  if (!executable_id.same(FileId::of(executable))) {
    fprintf(stderr, "NOTE: %s: %s is not found as it was when the program was started (a regular file with the same device, inode, size and time of change). "
            "The run ends as it stands above.\n", could_not, executable.c_str());
    return;
  }
  // The environment of the next attempt, a list of its own: other threads may be reading that of this process.
  std::string entry = text_of("%s=%ld:%c:%ld:%ld:%ld:%ld:%ld:%ld", VARIABLE, (long)getpid(), how, seen.blocks, seen.rows, seen.all_rows, seen.unknowns,
                              seen.counted, seen.prec);
  if (route) entry = text_of("%s=%ld:%c:%d:%ld:%ld", LIMIT40, (long)getpid(), how, first.in_wider ? 120 : first.kept, first.spread, first.limit);
  if (weights) entry = text_of("%s=%ld:%c", WEIGHTS, (long)getpid(), how);
  if (net)
    entry = text_of("%s=%ld:%c:%ld:%ld:%ld:%ld:%ld:%ld:%ld", NET, (long)getpid(), how, seen.blocks, seen.rows, seen.all_rows, seen.unknowns, seen.others,
                    first.objectives, first.failed);
  std::vector<char*> env;
  // (without VARIABLE and NET: the net has its own record in its environment, and hands on none; and without a WEIGHTS that
  // this attempt was given and did not take for a record: the next one would find it before its own)
  auto sets = [](const char* e, const char* variable) { const size_t n = strlen(variable); return strncmp(e, variable, n) == 0 && e[n] == '='; };
  for (char** e = environ; e && *e; ++e)
    if (!sets(*e, VARIABLE) && !sets(*e, NET) && !(weights && sets(*e, WEIGHTS))) env.push_back(*e);
  env.push_back(&entry[0]);
  env.push_back(nullptr);
  // stdout only, not fflush(nullptr), which takes the lock of every stream, stderr's too, that a thread blocked in a write
  // on a full pipe may hold.  Then the signal mask of the start: a thread of the OpenMP runtime may have blocked others.
  fflush(stdout);
  if (signals_known) pthread_sigmask(SIG_SETMASK, &signals, nullptr);
#if defined(__linux__)
  {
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

// Called by the routine of the exact products (modmat::pool_refused) before its abort() where memory is refused: starts
// the second attempt or the net.  It calls at_exit itself, as exit() would first destroy the static tables of the
// routine (modmat::crt_ctx, modmat::pool_items) under threads still using them.  Only with glibc and GCC, whose OpenMP
// runtime registers no exit handler (on macOS that of the runtime must run before a new image starts).
static void refused() {
#if defined(__GLIBC__) && defined(__GNUC__) && !defined(__clang__)
  end_gate();             // one thread passes; any other waits here until the process has ended
  first.refused = true;
  at_exit();              // returns only if no attempt could be started; the caller then aborts
#endif
}

// Called by main() right after it reads SCONE_ONE_ATTEMPT, before the command line is read and before the run asks the
// OpenMP runtime for anything.
static void start(char** argv) {
  if (one_attempt) return;
#if defined(__linux__)
  keep_processors();
  if (getenv("SCONE_DEBUG")) say_processors();
#endif
  args = argv;
  if (const char* value = getenv(WEIGHTS)) {
    // (the record stays in the environment of the attempts that follow this one: they have no weights either, and leave the
    // NOTE to this one)
    long process = 0;
    char how = 0;
    int end = 0;
    if (sscanf(value, "%ld:%c%n", &process, &how, &end) == 2 && value[end] == '\0' && process == (long)getpid() && (how == 'e' || how == 'c' || how == 'm')) {
      no_weights = true;
      if (!getenv(LIMIT40) && !getenv(VARIABLE) && !getenv(NET)) {
        printf("NOTE: in the run above each row of the constraints entered the inner product of the change of variables at a size of its own (--row-weights "
               "on, the default), and that run %s, possibly because of it: what it advises (to raise --prec, for one) need not apply. A second attempt "
               "follows: the same command line from the start, without weights of the rows. Everything below this NOTE, to the end of the output of this "
               "run, is the output that the same command line with --row-weights off gives, its own second attempt included where it makes one.\n",
               how == 'e' ? "ended without a certificate within the gap asked" : how == 'c' ? "stopped in its change of variables" : "was refused memory in its change of variables");
        fflush(stdout);
      }
    }
  }
  if (const char* value = getenv(LIMIT40)) {
    limit40 = true;
    long process = 0, spread = 0, limit = 0;
    char how = 0;
    int kept = 0, end = 0;
    if (sscanf(value, "%ld:%c:%d:%ld:%ld%n", &process, &how, &kept, &spread, &limit, &end) == 5 && value[end] == '\0' && process == (long)getpid() &&
        ((how == 'e' && (kept == 72 || kept == 120)) || ((how == 'c' || how == 'm') && kept == 120))) {
      limit40_second = true;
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
      fflush(stdout);   // the NOTE goes out at once: see below
    }
  }
  if (const char* value = getenv(VARIABLE)) {
    no_bounding = true;
    // The NOTE is printed by the attempt that it announces: a first attempt that could not start one has not announced it.
    Seen seen;
    long process = 0;
    char how = 0;
    int end = 0;
    if (sscanf(value, "%ld:%c:%ld:%ld:%ld:%ld:%ld:%ld%n", &process, &how, &seen.blocks, &seen.rows, &seen.all_rows, &seen.unknowns, &seen.counted, &seen.prec,
               &end) == 8 &&
        value[end] == '\0' && process == (long)getpid() && (how == 'c' || how == 'e') && seen.unseen() && seen.counted >= 0 && seen.prec > 0) {
      is_second = true;
      printf("NOTE: %s. The run above relied on that reading and %s, possibly because of it: what it advises (to raise --prec, for one) need not apply. "
             "A second attempt follows: the same command line from the start, with no block taken for bounding and the inner product of the change of "
             "variables over all rows. Everything below this NOTE, to the end of the output of this run, is the report of that second attempt.\n",
             seen.text().c_str(), how == 'c' ? "stopped in its change of variables" : "ended without a certificate");
      // At once: into a file or a pipe stdout is buffered, and a run ended from outside meanwhile would lose the NOTE.
      fflush(stdout);
    }
    return;
  }
  if (limit40) return;   // no handler under either variable: a second attempt never starts a third
  // The net (a record that the first attempt of this process wrote, its number first) prints its NOTE, then registers the
  // handler below as a first attempt does, so that its own second attempt can follow it.  Any other value is ignored.
  if (const char* value = getenv(NET)) {
    Seen seen;
    long process = 0, objectives = 0, failed = 0;
    char how = 0;
    int end = 0;
    if (sscanf(value, "%ld:%c:%ld:%ld:%ld:%ld:%ld:%ld:%ld%n", &process, &how, &seen.blocks, &seen.rows, &seen.all_rows, &seen.unknowns, &seen.others,
               &objectives, &failed, &end) == 9 &&
        value[end] == '\0' && process == (long)getpid() && (how == 'c' || how == 'e')) {
      metric_net = true;
      seen.widened = true;   // for the words of Seen::text
      const std::string ended = how == 'c' ? std::string("stopped in its change of variables")
                                : objectives > 1 && failed > 0 && failed < objectives
                                    ? text_of("ended without a certificate within the gap asked for %ld of its %ld objectives", failed, objectives)
                                : objectives > 1 && failed == objectives
                                    ? text_of("ended without a certificate within the gap asked for each of its %ld objectives", objectives)
                                    : std::string("ended without a certificate within the gap asked");
      printf("NOTE: the run above read this file with its inner product over all rows (--metric all): %s. The run above relied on that reading and %s, "
             "possibly because of it: what it advises (to raise --prec, for one) need not apply. A second attempt follows: the same command line from the "
             "start, with the file read as under --metric unitarity, where the inner product of the change of variables is over the rows of the bounding "
             "blocks alone. Everything below this NOTE, to the end of the output of this run, is the output that the same command line with --metric "
             "unitarity gives, its own second attempt included where it makes one.\n",
             seen.text().c_str(), ended.c_str());
      fflush(stdout);
    }
  }
  executable = own_executable();
  executable_id = FileId::of(executable);
  if (!executable_id.known) executable.clear();
  signals_known = pthread_sigmask(SIG_SETMASK, nullptr, &signals) == 0;
  armed = atexit(at_exit) == 0;
}

}  // namespace second

// One attempt on the problem: the whole run, from the command line to the report.
static int attempt(int argc, char** argv) {
  Args A;
  for (int i = 1; i < argc; ++i) {
    std::string k = argv[i];
    auto val = [&]() -> const char* {
      if (i + 1 >= argc) { fprintf(stderr, "the option %s needs a value\n\n", k.c_str()); usage(stderr); exit(2); }
      return argv[++i];
    };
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
    else if (k == "--row-weights") { A.row_weights = val(); A.row_weights_given = true; }
    else if (k == "--direct") A.direct = val();
    else if (k == "--out") A.out = val();
    else if (k == "--outDir" || k == "-o") { A.sdpb.dir = val(); A.sdpb.dir_given = true; }
    else if (k.rfind("--outDir=", 0) == 0) { A.sdpb.dir = k.substr(9); A.sdpb.dir_given = true; }
    else if (k == "--writeSolution") { A.sdpb.list = val(); A.sdpb.list_given = true; }
    else if (k.rfind("--writeSolution=", 0) == 0) { A.sdpb.list = k.substr(16); A.sdpb.list_given = true; }
    else if (k == "--objectives") A.objectives = val();
    else if (k == "--eval-y") A.eval_y = val();
    else if (k == "--save-start") A.save_start = val();
    else if (k == "--hot-start") A.hot_start = val();
    else if (k == "--dump-rows") A.dump_rows = val();
    else if (k == "--work") { A.work = val(); A.work_given = true; }
    else if (k == "--prec") A.prec = whole("the precision in bits of the data and of the final checks (768 if the option is not given)", pmp::PREC_MIN, pmp::PREC_MAX);
    // (below 1: a gap of 1 or more is reached by every point, and so is a residual of the size of b)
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
      const size_t eq = k.rfind("--", 0) == 0 ? k.find('=') : std::string::npos;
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
        // One line, without the usage text, which is long and would scroll that line away.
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
  keep_prints = !A.save_start.empty() || !A.hot_start.empty();
  // (any other word is refused: a misspelt "all" would change the solve without a message)
  if (A.metric != "all" && A.metric != "unitarity") { fprintf(stderr, "bad value '%s' of --metric (all | unitarity)\n", A.metric.c_str()); return 2; }
  if (A.direct != "on" && A.direct != "off") { fprintf(stderr, "bad value '%s' of --direct (on | off)\n", A.direct.c_str()); return 2; }
  if (A.row_weights != "on" && A.row_weights != "off") { fprintf(stderr, "bad value '%s' of --row-weights (on | off)\n", A.row_weights.c_str()); return 2; }
  // (the net reads its matrix file as --metric unitarity does; the command line itself is left as it was given)
  if (second::metric_net && A.cone.empty()) A.metric = "unitarity";
  if (A.schur != "auto" && A.schur != "tiles" && A.schur != "dot") { fprintf(stderr, "bad value '%s' of --schur (auto | tiles | dot)\n", A.schur.c_str()); return 2; }
  if (A.gap_rule == "certificate") A.gap_rule = "metric";
  if (A.gap_rule != "distance" && A.gap_rule != "metric") {
    fprintf(stderr, "bad value '%s' of --gap-rule (metric, which is also named certificate | distance)\n", A.gap_rule.c_str());
    return 2;
  }
  const bool metric_rule = A.gap_rule == "metric";
  if (A.qr != "fast" && A.qr != "gs") { fprintf(stderr, "bad value '%s' of --qr (fast | gs)\n", A.qr.c_str()); return 2; }
  // SCONE_QR_FAULT, for the tests of the QR route (docs/DEVELOPING.md): an unknown word ends the run, or a test that asks
  // for a fault and gets none would pass for the wrong reason.
  int qr_fault = 0;
  if (const char* fault = getenv("SCONE_QR_FAULT")) {
    qr_fault = !strcmp(fault, "false") ? 1 : !strcmp(fault, "row") ? 2 : !strcmp(fault, "gross") ? 3 : !strcmp(fault, "blind") ? 4 : 0;
    if (!qr_fault) { fprintf(stderr, "bad value '%s' of the developer setting SCONE_QR_FAULT (false | row | gross | blind)\n", fault); return 2; }
  }
  if (A.ortho != "auto" && A.ortho != "fast" && A.ortho != "gs") { fprintf(stderr, "bad value '%s' of --ortho (auto | fast | gs)\n", A.ortho.c_str()); return 2; }
  if (const int status = A.sdpb.check(A.out, A.cone.empty())) return status;
  if (!A.cone.empty() && A.sdpb.dir_given)
    fprintf(stderr, "NOTE: --outDir is for a matrix file (--pmp): nothing is written to '%s' for a native file. Use --out DIR, which writes "
            "out.txt and y.txt.\n", A.sdpb.dir.c_str());
  pmp::OrthoChoice ortho;
  ortho.mode = A.ortho == "fast" ? pmp::OrthoChoice::fast : A.ortho == "gs" ? pmp::OrthoChoice::gs : pmp::OrthoChoice::automatic;
  ortho.stages = A.stages;
  {
    const bool by_gap = metric_rule || !(A.gap >= A.feas);   // the tighter of the two (--feas counts only under --gap-rule distance)
    const double tol = by_gap ? A.gap : A.feas;
    ortho.allowed = pmp::ortho_fast_allowed(tol);
    if (!ortho.allowed) {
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
  // No entry may have more bits than --prec: below the 192 bits of its second entry the default ladder follows --prec.
  const bool ladder_follows_prec = !A.work_given && A.prec < DEFAULT_WORK_BITS;
  if (ladder_follows_prec) A.work = A.prec > DD_BITS ? "dd,mp" + std::to_string(A.prec) + "/dd" : "dd";
  std::vector<std::string> ladder;
  std::vector<Rung> rungs;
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
  // (before the run reads anything: a second attempt must find the input files as they are now)
  second::command_line(A.cone.empty() ? A.pmp : A.cone, A.objectives, A.eval_y, !metric_rule);
  // Before anything is read, both output places are made and tested, and an out.txt of an earlier run in them emptied,
  // every step for both before the run ends for either: a run that ends early must not leave the words of an earlier run.
  if (A.dump_rows.empty()) {
    const bool files_of_out = !A.out.empty() && A.eval_y.empty();
    const bool out_said = files_of_out && output_folder(A.out) != 0;
    int status = out_said ? 5 : 0;
    if (A.sdpb.start(A.eval_y.empty(), A.objectives)) status = 5;
    if (files_of_out && sdpb_out::forget_earlier_out(A.out, A.objectives, out_said)) status = 5;
    if (!A.save_start.empty() && A.eval_y.empty() && save_start_folder(A.save_start)) status = 5;
    if (status) return status;
  }
  if (A.threads > 0) omp_set_num_threads(A.threads);
  const int nthreads = omp_get_max_threads();
  Mp::prec = A.prec;
  const double T0 = omp_get_wtime();

  // ---- read + reduce -----------------------------------------------------------
  HiProblem P;
  std::vector<Mp> nrm;
  printf("scone %s: %s\n  threads %d; --prec %ld bits: the precision of the data and of the final checks (and of Gram-Schmidt, if it computes the change of variables)\n",
         SCONE_VERSION, A.cone.empty() ? A.pmp.c_str() : A.cone.c_str(), nthreads, A.prec);
  if (second::no_bounding && A.cone.empty()) printf("  NOTE: %s\n", second::head().c_str());
  if (second::limit40) printf("  NOTE: %s\n", second::head_limit40().c_str());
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
  if ((A.qr == "fast") != QR_FAST_BY_DEFAULT)
    printf(A.qr == "gs" ? "  --qr gs: where the factorisation goes through QR, the triangular factor is computed by the Gram-Schmidt loop, not by the fast routine\n"
                        : "  --qr fast: where the factorisation goes through QR in double-double, the triangular factor is asked of the fast routine first, and of the "
                          "Gram-Schmidt loop where that routine gives none or the solver's check refuses it\n");
  {
    // Developer settings that change what is computed (docs/DEVELOPING.md): a run that uses one says so.  Those of the
    // change of variables are reported where it is computed.
    std::string set;
    for (const char* name : {"SCONE_RANKBITS", "SCONE_INIT_S", "SCONE_SINGLE", "SCONE_STALL", "SCONE_DUMP", "SCONE_GAP_RHO", "SCONE_GAP_FACTOR", "SCONE_EXACT_WORK",
                             "SCONE_HOT_FLOOR", "SCONE_CORRECTIONS"})
      if (const char* value = getenv(name)) set += (set.empty() ? "" : ", ") + std::string(name) + "=" + value;
    if (const char* value = getenv("SCONE_QR_FAULT")) set += (set.empty() ? "" : ", ") + std::string("SCONE_QR_FAULT=") + value;
    if (!set.empty()) printf("  NOTE: developer settings are in force (environment: %s): this run is not the solver as the README describes it\n", set.c_str());
  }
  // The first line of the file of --objectives, before the problem file is read (and after the out.txt of its labels were
  // emptied above, as for every list that is refused): read_objectives judges it again, with the same words.
  if (!A.objectives.empty()) objectives_first_line_early(A.objectives, !A.cone.empty());

  // --eval-y on a native file: checked against the file before the file is read for solving, as the reader and the change
  // of variables can refuse a file, or find it infeasible.
  std::vector<Mp> eval_yfile;
  std::vector<char> eval_rounded;   // the decimal number is not exactly the binary one
  bool eval_moved = false;          // the solver's view below is that of another point
  // nfile < 0: as many numbers as line 1 announces (cone::verify compares the count with the problem)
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
  // The verdict is that of the check that the solver applies to its own y: with the records that the reader found on the
  // boundary of their cone judged as equalities (the second check below), so that the y.txt of a solved run passes.
  bool eval_holds = true;
  bool eval_as_equalities = false;
  auto eval_verdict = [&]() {
    second::first.verdict = true;   // for at_exit: no second attempt after a verdict, which does not depend on the reading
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

  // Weights of the rows: only in a run that solves and ends by a certificate, and only where an attempt without them can
  // follow (second::at_exit).
  {
    const std::string why_not =
        A.metric != "all" ? "the inner product of the change of variables is over the rows of the norm-bounded blocks only (--metric unitarity)"
        : !metric_rule ? "a result under --gap-rule distance is an estimate, and no second attempt follows such a run"
        : !A.eval_y.empty() || !A.dump_rows.empty() ? "nothing is solved"
        : !(second::can_start() || (one_attempt && second::readable_again(A.cone.empty() ? A.pmp : A.cone)))
            ? "a second attempt without them could not follow this run (a file of its command line cannot be read twice, or the program did not find its own executable)"
            : "";
    pmp::rows_weighted = A.row_weights == "on" && !second::no_weights && why_not.empty();
    pmp::by_groups = A.direct == "on" && metric_rule && A.eval_y.empty() && A.dump_rows.empty();
    if (A.row_weights_given && A.row_weights == "on" && !second::no_weights && !why_not.empty())
      printf("  NOTE: --row-weights on has no effect in this run: %s\n", why_not.c_str());
  }
  // again: a second reading of the same file, for the rows that the exact products of the change of variables overwrote
  cone::KeptForm kept_form;   // the equalities solved in fractions, if the reader kept them (for --objectives)
  auto read_problem = [&](bool again) {
    if (!A.cone.empty()) {
      cone::read(A.cone, P, A.metric == "all", A.verbose && !again, &kept_form);
      nrm.assign(P.nz, Mp(0));
      nrm[P.inorm] = Mp(1);
    } else {
      pmp::read(A.pmp, P, getenv("SCONE_RANKBITS") ? atol(getenv("SCONE_RANKBITS")) : std::min<long>(256, (3 * A.prec) / 4), A.verbose, &nrm, again,
                &kept_form, !second::no_bounding);
      // (--metric all: where the reader took some blocks for bounding and not all, the inner product is over all rows; at
      // every reading, so that a reading again gives the same problem)
      if (A.metric == "all") {
        pmp::metric_over_all_rows(P);
        pmp::weigh_rows(P);
      }
    }
  };
  read_problem(false);
  debug_memory("the file is read");
  if (!A.cone.empty())
    printf("  native cone problem; metric from %s\n", A.metric == "all" ? "all constraint rows, in the units of the file" : "the rows of the norm-bounded blocks only");
  if (P.weighted) printf("  each row enters that inner product with a weight of its own, from 2^%ld to 2^%ld (--row-weights off: without them)\n", -P.weight_hi, -P.weight_lo);
  {
    if (P.n_full)
      printf("  %ld equalities eliminated %d of the %d variables%s\n", P.n_eq, P.n_full - P.n, P.n_full,
             P.n_eq_dependent ? " (some equalities follow from the others)" : "");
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
    // nothing to solve is an error: exit status 0 means solved and verified
    if (objs.empty()) { fprintf(stderr, "%s: no objective in this file\n", A.objectives.c_str()); return 1; }
    printf("  %zu objectives from %s\n", objs.size(), A.objectives.c_str());
  }

  if (!A.dump_rows.empty()) {
    // the rows as read, before the change of variables: a header line, then P.Q (m x n, column-major) in MPFR's binary format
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
      // a matrix file: y holds the variables of the file but the one that the normalisation fixes
      read_eval_y(P.n_full ? P.n_full : P.n);
      const pmp::FileVerdict fm = pmp::verify(A.pmp, eval_yfile, P.inorm, &eval_rounded, nullptr, A.sdpb.keep());
      print_matrix_check(fm, A.prec);
      eval_holds = fm.n_violated == 0 && fm.n_undecided == 0;
      if (!P.boundary.empty()) {
        printf("  with the blocks that the reader read as equalities:\n");
        const pmp::FileVerdict fb = pmp::verify(A.pmp, eval_yfile, P.inorm, &eval_rounded, &P.boundary);
        print_matrix_check(fb, A.prec);
        eval_holds = fb.n_violated == 0 && fb.n_undecided == 0;
        eval_as_equalities = true;
      }
      if (const int status = A.sdpb.write_point(A.pmp, A.prec, eval_yfile)) return status;
    } else {
      if (!P.boundary.empty()) {
        const cone::Verdict fv = cone::verify(A.cone, eval_yfile, &eval_rounded, &P.boundary);
        printf("  with the records that the reader found on the boundary of their cone for every y:\n");
        print_file_check(fv, A.prec);
        eval_holds = fv.n_violated == 0 && fv.n_undecided == 0 && fv.n_eq_violated == 0;
        eval_as_equalities = true;
      }
      if (eval_eq_violated) {
        std::vector<Mp> yo(P.n);
        for (int k = 0; k < P.n; ++k) yo[k] = eval_yfile[P.efree[k]];
        const std::vector<Mp> ye = cone::expand(P, yo);
        // (in MPFR: at a high --prec an equality can be missed by less than a double holds, which would print as zero)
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

  // y.txt first and out.txt last (sdpb_out::put_last empties an out.txt that is cut short): a script that reads out.txt to
  // learn how the run ended finds y.txt there.  false, with a line, if a file cannot be written whole.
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
    // (the upper bound rounded upwards in its last digit, the bound from below downwards)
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
  // The one point there is goes through the same final check as a solution.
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
      // The value is the constant once the equalities are substituted, a sum that can cancel: it is the answer only if it is
      // known to within the gap asked.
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
    // (the last line of a run whose every objective is certified, as at the end of attempt())
    if (holds && all_known) printf("verdict: optimal, certified\n");
    return holds && all_known ? 0 : 1;
  }

  // ---- precondition -------------------------------------------------------------
  const std::string input = A.cone.empty() ? A.pmp : A.cone;
  auto place = [&](long j) { return A.cone.empty() ? "block " + std::to_string(P.orig[j]) : "line " + std::to_string(P.orig[j] + 4); };
  // pmp::far_apart in words.  against_unit: sizes of rows (Apart::row, Apart::weak) said to be measured against the unit of
  // the solver's variables.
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
  // ---- exact products kept beyond their first limit: is this run eligible? ----
  // The first limit: the scales of the file within 2^Scales::FAST of each other.  The one place where ortho.keep is set.
  // 1e-30: below it the certificate can fail on rows known to 2^-261 only, where it holds on those of Gram-Schmidt.
  // !P.widened: after a widened run the net must follow, not the attempt behind kept exact products.
  ortho.keep = ortho.mode == pmp::OrthoChoice::automatic && metric_rule && A.eval_y.empty() && A.gap >= 1e-30 && second::can_start() && !P.widened;
  // SCONE_KEEP_FAULT, for the tests of this change (docs/DEVELOPING.md), read in an eligible run only: an unknown word ends
  // the run, or a test that asks for a fault and gets none would pass for the wrong reason.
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
  // (enter, leave: on a matrix file an end inside this call can be followed by a second attempt or the net; on a widened
  // one the routine of the exact products calls second::refused where it is refused memory here)
  if (second::armed && A.cone.empty() && P.widened) modmat::pool_refused = second::refused;
  second::first.enter(A.cone.empty() ? &P : nullptr);
  second::first.weighted = second::first.weighted_change = P.weighted;
  pmp::Preconditioned pre = pmp::precondition(P, A.verbose, ortho);
  second::first.leave();
  // A direction that one row of raised weight sees and no other row: there the constant of that row bounds the unknowns, not
  // the unit that its weight was taken from.  The file is read again, without weights, and `how` computes its change of
  // variables.  false: no such row.
  auto lone_rows = [&](const pmp::OrthoChoice& how) {
    if (!P.weighted || P.lone_rows == 0) return false;
    const long rows = P.lone_rows;
    pmp::rows_weighted = false;
    second::first.weighted = second::first.weighted_change = false;
    P = HiProblem();
    {
      Hush hush;
      read_problem(true);
    }
    printf("  the weights of the rows are not used: %ld row%s of raised weight see%s a direction that no other row sees, and the file was read again without them\n",
           rows, rows == 1 ? "" : "s", rows == 1 ? "s" : "");
    second::first.enter(A.cone.empty() ? &P : nullptr);
    pre = pmp::precondition(P, A.verbose, how);
    second::first.leave();
    return true;
  };
  if (P.lone_undone) {   // (the same found, and the weights taken back, before the rows were overwritten)
    pmp::rows_weighted = false;
    second::first.weighted = second::first.weighted_change = false;
    printf("  the weights of the rows are not used: %ld row%s of raised weight see%s a direction that no other row sees\n", P.lone_undone, P.lone_undone == 1 ? "" : "s",
           P.lone_undone == 1 ? "s" : "");
  }
  lone_rows(ortho);
  if (second::armed && A.cone.empty() && P.widened) modmat::pool_refused = nullptr;
  // ---- a second computation of the exact products, with 120 bits (an eligible run only) ----
  // The exact products overwrote the rows: the file is read again, and precondition either keeps the exact products of
  // 120 bits or returns rows_again, for the reading and Gram-Schmidt of the block below.
  HiProblem::Ortho::Keep keep72;
  bool keep_twice = false;
  double keep72_seconds = 0, keep_read2 = 0;
  if (pre == pmp::Preconditioned::rows_again_wider) {
    keep_twice = true;
    keep72 = P.ortho.keep;
    keep72_seconds = P.ortho.seconds;
    const Apart apart72 = P.ortho.apart;
    const Scales scales72 = P.scales;
    debug_scales("exact products with 72 bits, before a second computation: ");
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
    // (what was freed goes back to the system before the memory peak of the second computation: glibc's allocator keeps it)
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
    // (for at_exit: an end inside this call can be followed by the second attempt)
    second::first.spread = keep72.spread;
    second::first.limit = keep72.limit;
    second::first.in_wider = true;
    modmat::pool_refused = second::refused;
    pre = pmp::precondition(P, A.verbose, wide);
    modmat::pool_refused = nullptr;
    second::first.in_wider = false;
    if (pre == pmp::Preconditioned::rows_again) {
      P.ortho.apart = apart72;
      P.scales = scales72;
      Hush::wider = 2;
    }
  }
  // (saved before the block below makes the problem anew)
  HiProblem::Ortho::Keep keep_last;
  if (ortho.keep && pre == pmp::Preconditioned::rows_again) keep_last = P.ortho.keep;
  // B as printed: the bits of the bound rounded down to one decimal (2^-B is then no smaller than the bound), kept within
  // 0.9 above L + ORTHO_KEEP_MARGIN for the limit L (the logarithm behind mix_bits can be off in its last bits).
  auto keep_bits = [](const HiProblem::Ortho::Keep& K) {
    const double whole = (double)(K.limit + pmp::ORTHO_KEEP_MARGIN);
    return std::max(whole, std::min(whole + 0.9, std::floor((K.mix_bits - 1e-9) * 10.0) / 10.0));
  };
  auto keep_who = [&](const Apart& a) {
    return (a.far.what == Apart::common ? std::string("the file as a whole") : place(a.far.block)) + ": " + apart_text(a, true).second;
  };
  auto keep_spread = [&](const HiProblem::Ortho::Keep& K) -> std::string {
    Apart a;
    const bool up = K.above.bits >= K.below.bits;
    a.far = up ? K.above : K.below;
    a.other = up ? K.below : K.above;
    if (a.far.what == Apart::nothing) return "2^" + std::to_string(K.spread) + " apart (no measure of the scales lies off the unit of the solver's variables)";
    return "2^" + std::to_string(K.spread) + " apart, 2^" + std::to_string(a.far.bits) + " on one side of the unit of the solver's variables and " +
           (a.other.what == Apart::nothing ? std::string("nothing") : "2^" + std::to_string(a.other.bits)) + " on the other (" + keep_who(a) + ")";
  };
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
               K.by_default.far.what == Apart::nothing
                   ? " (It is on the rows of the first computation that the scales lie beyond the first limit; on those of the second they lie within it.)" : "");
    return buf;
  };
  // The parenthesis of "Gram-Schmidt because ..." in an eligible run; empty where the usual one says all that is true.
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
  if (pre == pmp::Preconditioned::out_of_reach) {
    const bool objective = P.reach_block < 0;
    fprintf(stderr, "%s, %s: a number of %s%s has the size 2^%ld (about 1e%+.0f), beyond 2^+-%ld (about 1e+-150000000): the solver forms "
            "products of two numbers of a file, and these must stay inside the range of its arithmetic. Write the file in other units.\n",
            input.c_str(), objective ? (A.cone.empty() ? "objective" : "line 3") : place(P.reach_block).c_str(),
            objective ? "the objective" : A.cone.empty() ? "this block" : "this record", P.n_full ? ", once the equalities are imposed," : "",
            P.reach_exp, ((double)P.reach_exp + 0.5) * 0.30102999566398120, pmp::REACH_BITS);
    return 1;
  }
  if (pre == pmp::Preconditioned::rows_again) {
    // Gram-Schmidt takes over.  The exact products overwrote the rows, and a copy would add to the memory peak: the file is
    // read again.
    const std::pair<std::string, std::string> apart = apart_text(P.ortho.apart);
    const std::string why = apart.first + " for the exact products modulo primes: " + apart.second;
    const double t_discarded = P.ortho.seconds, t_again = omp_get_wtime();
    const std::string developer = P.ortho.developer;   // the report still names the settings under which the discarded products ran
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
    // (on a widened matrix file this call can end the program as the first one can: the net follows, see at_exit)
    second::first.enter(A.cone.empty() && P.widened ? &P : nullptr);
    pre = pmp::precondition(P, A.verbose, gs);
    second::first.leave();
    lone_rows(gs);
    if (pre != pmp::Preconditioned::done) {
      fprintf(stderr, "%s: the file is not what it was when it was first read\n", input.c_str());
      return 1;
    }
    char buf[320];
    snprintf(buf, sizeof buf, ". (The exact products are kept while the scales of a file lie within 2^%ld of each other; their result, computed "
             "in %.2f s, was discarded and the file read a second time, in %.1f s.)", Scales::FAST, t_discarded, t_read);
    P.ortho.why_gs = why + buf;
    if (ortho.keep) {
      const std::string said = keep_discarded(t_discarded, t_read);
      if (!said.empty()) P.ortho.why_gs = why + said;
    }
    P.ortho.developer = developer;
  }
  second::first.weighted_change = false;
  // (for at_exit: this attempt goes on with exact products kept beyond their first limit; set in an eligible run only)
  if (P.ortho.beyond) {
    second::first.kept = P.ortho.beyond;
    second::first.spread = P.ortho.keep.spread;
    second::first.limit = P.ortho.keep.limit;
  }
  if (keep_twice) Hush::wider = 0;
  // The scales of the constraints that no common factor removes (Scales, src/pmp.hpp): what is wrong and where; margin:
  // how far apart counts.  Empty if there is nothing to say.
  auto scale_trouble = [&](long margin) -> std::string {
    const Scales& sc = P.scales;
    const bool small = sc.weak_block >= 0 && sc.weak < -margin, large = sc.weak_block >= 0 && sc.strong > margin;
    const bool loose = sc.loose_block >= 0 && sc.loose < -margin;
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
  // P.radius: a bound on the distance between two feasible points in the new variables, where the metric comes from
  // norm-bounded blocks alone that see every direction (pmp::precondition sets it for a matrix file); read by --gap-rule distance.
  if (!A.cone.empty()) P.radius = (A.metric != "all" && P.nblk_metric > 0 && P.n_null_dirs == 0) ? P.native_diam : 0;
  const double T2 = omp_get_wtime();
  debug_memory("the change of variables is done");
  {
    char route[96];
    if (P.ortho.fast) snprintf(route, sizeof route, "exact products modulo primes");
    else snprintf(route, sizeof route, "Gram-Schmidt at %ld bits", A.prec);
    const auto many = [](long k) { return k == 1 ? "" : "s"; };
    const long m_other = P.m - P.m_bounding, nblk_other = P.nblk - P.nblk_bounding;
    const std::string metric_words =
        P.widened ? text_of("metric from all %ld rows (--metric all: the %ld row%s of %ld bounding block%s, in the frame in which %s the unknowns, and the "
                            "%ld row%s of the %ld other block%s)", P.m, P.m_bounding, many(P.m_bounding), P.nblk_bounding, many(P.nblk_bounding),
                            P.nblk_bounding == 1 ? "it bounds" : "they bound", m_other, many(m_other), nblk_other, many(nblk_other))
        : P.unframed ? text_of("metric from all %ld rows", P.m)
                  : text_of("metric from %ld bounding blocks (%ld rows)", P.nblk_metric, P.m_metric);
    printf("  preconditioning: %.1f s (change of variables by %s: %.2f s); %s; "
           "cancellation depth of the basis ~ 2^%.0f (1e%.0f)\n",
           T2 - T1, route, P.ortho.seconds, metric_words.c_str(), P.cond_estimate, P.cond_estimate * 0.30103);
    if (P.ortho.groups > 1) {
      std::string sizes;
      for (size_t g = 0; g < P.ortho.group_sizes.size() && g < 8; ++g) sizes += (g ? " + " : "") + std::to_string(P.ortho.group_sizes[g]);
      printf("  the unknowns fall into %d groups that no row links (%s%s of the %d): the products with the rows are made group by group\n", P.ortho.groups,
             sizes.c_str(), P.ortho.group_sizes.size() > 8 ? " + ..." : "", P.n);
    }
    if (!P.ortho.fast && !P.ortho.why_gs.empty()) printf("    Gram-Schmidt because %s\n", P.ortho.why_gs.c_str());
    if (P.ortho.beyond) printf("    %s\n", keep_kept().c_str());
    if (!P.ortho.developer.empty()) printf("  NOTE: %s\n", P.ortho.developer.c_str());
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
  // S_j = c_j + B_j u_j with u = Q yt, each entry with a bound on the rounding of its evaluation, so that the sign of a
  // block is decided only where the bound allows it (pmp::block_sign).
  struct RowsAt {
    std::vector<Mp> u;       // u = Q yt
    std::vector<long> err;   // u[i] is off by less than 2^err[i]; LONG_MIN: it is exact
  };
  auto rows_at = [&](const std::vector<Mp>& yt) {
    const long m = P.m;
    RowsAt R;
    R.u.resize(m);
    R.err.assign(m, LONG_MIN);
    // n terms below 2^top: a product is rounded by less than 2^(top - prec), a partial sum by less than n 2^(top - prec);
    // n (n + 2) 2^(top - prec) bounds the whole, second order included.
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
  // block j at R: its entries, packed, and a bound on the error of each; constant = false: without c_j, (A v)_j for v of R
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
    for (int k = 0; k < P.n; ++k) yo[k] = eval_yfile[P.n_full ? P.efree[k] : k];
    const std::vector<Mp> yt = pmp::to_solver(P, yo);
    // (obj_err: the rounding of its n products and sums, and what the reader knows of the numbers that it has reduced)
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
    {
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

  // ---- the folder of --hot-start -----------------------------------------------------------------------------------
  // path_points.bin: iterates of the path of an earlier run, from one of which the path goes on (the attempt RESUME of the
  // objectives).  A folder without that file, written by the test versions before 1.0: centred_y.txt, the centred point of the
  // earlier run in the layout of y.txt; the centring starts there (the attempt RECENTRE).  Of it only y is taken: the entry
  // computes c + A y in its own arithmetic, and the centring raises each block below its floor and builds the multipliers from the slacks.
  StateHi hot;
  auto to_solver_y = [&](const std::vector<Mp>& yfile) {
    std::vector<Mp> yo(P.n);
    for (int k = 0; k < P.n; ++k) yo[k] = yfile[P.n_full ? P.efree[k] : k];
    return pmp::to_solver(P, yo);
  };
  // The path of the earlier run, and per block of this file the place of its multipliers there (-1: that file had no block
  // with this text; of equal texts the k-th goes with the k-th).
  path_file::Path earlier;
  std::vector<long> earlier_at;
  std::vector<char> earlier_has;
  bool centred_alone = false;
  if (!A.hot_start.empty() && !A.center) printf("  --hot-start: not used under --no-center\n");
  else if (!A.hot_start.empty()) {
    const std::string path = A.hot_start + "/path_points.bin";
    struct stat there;
    centred_alone = stat(path.c_str(), &there) != 0 && stat((A.hot_start + "/centred_y.txt").c_str(), &there) == 0;
    const long want = P.n_full ? P.n_full : P.n;
    long common = 0;
    std::string why;
    if (!centred_alone) why = path_file::read(path, earlier);
    if (why.empty() && !centred_alone && earlier.nvars != want) why = text_of("it is a path in %ld variables, and this problem has %ld", earlier.nvars, want);
    if (why.empty() && !centred_alone && earlier.points.empty()) why = "it holds no iterate";
    if (why.empty() && !centred_alone) {
      std::map<std::pair<BlockPrint, long>, long> place;
      std::map<BlockPrint, long> count;
      for (long j = 0; j < earlier.nblk; ++j) place[{earlier.print[j], count[earlier.print[j]]++}] = j;
      count.clear();
      const std::vector<long> off = earlier.offsets();
      earlier_at.assign((size_t)P.nblk, -1);
      earlier_has.assign((size_t)P.nblk, 0);
      for (long j = 0; j < P.nblk; ++j) {
        const auto at = place.find({P.print[j], count[P.print[j]]++});
        if (at != place.end() && earlier.d[at->second] == P.d[j]) { earlier_at[j] = off[at->second]; earlier_has[j] = 1; ++common; }
      }
      if (!common) why = "no block of this file was in the file of that run";
    }
    if (!why.empty()) {
      earlier = path_file::Path();
      printf("  --hot-start: %s is not used (%s): the run starts from scratch\n", path.c_str(), why.c_str());
    } else if (!centred_alone)
      printf("  --hot-start: %s holds %zu iterates of the path of an earlier run, whose file had %ld blocks; %ld of the %ld blocks of this\n"
             "    file are among them\n", path.c_str(), earlier.points.size(), earlier.nblk, common, P.nblk);
  }
  if (centred_alone) {
    const long want = P.n_full ? P.n_full : P.n;
    auto read_yfile = [&](const std::string& path, std::vector<Mp>& yfile) {
      std::string why, text;
      long size = 0;
      FILE* there = path_file::open_regular(path, why, size);
      if (there && size > 1L << 30) why = "it is larger than any file of --save-start";
      if (there && why.empty()) {
        text.resize((size_t)size);
        text.resize(fread(&text[0], 1, text.size(), there));
      }
      if (there) fclose(there);
      if (why.empty()) {
        std::istringstream f(text);
        std::string raw;
        long ny = 0;
        std::vector<std::string> head;
        if (std::getline(f, raw)) head = blank_separated(raw);
        if (head.size() != 2 || !whole_number(head[0].c_str(), 1, INT_MAX, &ny) || head[1] != "1") why = "its line 1 is not \"<n> 1\"";
        else if (ny != want) why = text_of("it holds %ld numbers, and this problem has %ld variables", ny, want);
        else {
          for (long ln = 2; why.empty() && std::getline(f, raw); ++ln)
            for (const std::string& tok : blank_separated(raw)) {
              if ((long)yfile.size() == ny) { why = text_of("line %ld holds a number after the %ld that line 1 announces", ln, ny); break; }
              yfile.emplace_back();
              if (!cone::set_number(yfile.back(), tok.data(), tok.data() + tok.size())) { why = text_of("line %ld: '%s' is not a number", ln, tok.c_str()); break; }
            }
          if (why.empty() && (long)yfile.size() != ny) why = text_of("it holds %zu numbers after line 1, which announces %ld", yfile.size(), ny);
        }
      }
      return why;
    };
    const std::string path = A.hot_start + "/centred_y.txt";
    std::vector<Mp> yfile;
    const std::string why = read_yfile(path, yfile);
    if (!why.empty()) printf("  --hot-start: %s is not used (%s): the run starts from scratch\n", path.c_str(), why.c_str());
    else {
      hot.y = to_solver_y(yfile);
      printf("  --hot-start: the centring of the first objective starts from %s\n", path.c_str());
    }
  }

  // ---- precision ladder ------------------------------------------------------------
  std::vector<std::unique_ptr<StageBase>> stages(ladder.size());
  auto stage = [&](size_t i) -> StageBase& {
    if (stages.size() < ladder.size()) stages.resize(ladder.size());   // the driver may have added an entry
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
    opt.schur_tiles = A.schur != "dot";
    opt.gap_metric = metric_rule;
    // (SCONE_GAP_RHO moves the point that an entry offers to the certificate, never the limit of the certificate, CERT_ETA_MAX)
    if (getenv("SCONE_GAP_RHO")) opt.rho_max = atof(getenv("SCONE_GAP_RHO"));
    opt.iterations = A.sdpb.log();
    opt.qr_fast = A.qr == "fast";
    opt.qr_fault = qr_fault;
    opt.qr_debug = getenv("SCONE_DEBUG") != nullptr;
    if (getenv("SCONE_INIT_S")) opt.init_s = atof(getenv("SCONE_INIT_S"));
    if (getenv("SCONE_SINGLE")) opt.single_step = atoi(getenv("SCONE_SINGLE")) != 0;
    if (getenv("SCONE_STALL")) opt.stall_iters = atoi(getenv("SCONE_STALL"));
    return opt;
  };

  // r = A^T x + b at --prec bits, in two steps: w = B^T G x, then Q^T w, the costly one, whose time follows the bits of the
  // entries of w (the rule "metric" passes w cut to the bits that matter).
  auto row_weights = [&](const std::vector<Mp>& xv) {
    std::vector<Mp> wv(P.m);
#pragma omp parallel for schedule(static)
    for (long j = 0; j < P.nblk; ++j) {
      const int d = P.d[j], r = P.r[j];
      for (int q = 0; q < r; ++q) {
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
  const Mp feas_tol(A.feas), gap_tol(A.gap);
  // ---- the certificate ------------------------------------------------------------------------------------------------
  // What decides that a run ends as solved: evaluated at --prec bits from the data as held, with a bound on every
  // rounding; only y and the multipliers come from the iteration.  The theorem and its allowances: docs/CERTIFICATE.md.
  // Notation: xh the certifying multipliers, e = A^T xh + b, lam and sigma floors under the eigenvalues of xh and under
  // the singular values of the rows, eta = |e| / (sigma lam); frame 0: the blocks before they are brought to unit size,
  // S_j = D_j S0_j D_j (HiProblem::frame), with A0_j block j of the constraint map in that frame.
  const double CERT_ETA_MAX = 0.5;    // the theorem holds up to 1: the factor two covers what the allowances do not count one by one
  const double CERT_ETA_GOAL = 1e-3;  // the correction of the multipliers goes on until eta is below this, if it can
  struct Certificate {
    long nviol = 0, nxbad = 0;                 // blocks S_j(y), and multipliers x_j of the iteration, that are not positive semidefinite
    long nundecided = 0, nxundecided = 0;      // and those of which the precision does not decide the sign
    Mp rnorm, rmax, ynorm, dobj, slack0;       // |A^T x + b| of the multipliers of the iteration (2-norm, largest entry); |y|; b.y; beta x.s
    // dobj_allow: what the objective of the file at the y that is written can differ by from dobj as evaluated; dlow: dobj
    // less that, rounded downwards, "b.y" of the report and dualObjective of out.txt, a bound from below where y is feasible.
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
    bool ok = false;                           // eta <= CERT_ETA_MAX with everything established: at a feasible y, pobj is an upper bound on the optimum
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
  // sigma, once for the problem (HiProblem::frame).  Rows that differ from those held move the smallest singular value by
  // at most the Frobenius norm of the difference.
  struct CertSigma {
    bool done = false, ok = false, frame0 = false;
    Mp value;
    std::string why;
    double seconds = 0;
  } cert_sigma;
  // (for weighted_mu, below: floors under the rows of each block at the scales of P.frame, computed once; they go with those scales)
  std::vector<Mp> k0floor;
  bool k0_done = false, k0_ok = true;
  auto sigma_of = [&](StageBase* sg) -> const CertSigma& {
    if (cert_sigma.done) return cert_sigma;
    cert_sigma.done = true;
    const double t0 = omp_get_wtime();
    // (the floor of the entry's own rows; the multipliers are then taken as the solver holds them)
    auto own_floor = [&](const RowsFloor& f) {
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
      return mpfr_number_p(cert_sigma.value.v) && cert_sigma.value > Mp(0);
    };
    if (P.frame.ok && P.frame.weak && sg) {   // (as Ipm::run does)
      const RowsFloor f = sg->rows_floor();
      if (f.ok && f.floor > 0 && own_floor(f)) {
        cert_sigma.ok = true;
        P.frame.ok = false;
        P.frame.why = "the weights of the rows make its floor small";
        for (Mp& v : P.frame.scale) v = Mp(1);
        k0_done = false;
        k0_ok = true;
        cert_sigma.seconds = omp_get_wtime() - t0;
        return cert_sigma;
      }
    }
    if (P.frame.ok) {
      cert_sigma.frame0 = true;
      mpfr_sqrt(cert_sigma.value.v, P.frame.sig2.v, MPFR_RNDD);
      cert_sigma.ok = mpfr_number_p(cert_sigma.value.v) && cert_sigma.value > Mp(0);
      if (!cert_sigma.ok) cert_sigma.why = "the floor under the rows is not a positive number";
    } else if (sg) {
      const RowsFloor f = sg->rows_floor();
      if (f.ok && f.floor > 0) {
        cert_sigma.ok = own_floor(f);
        if (!cert_sigma.ok) cert_sigma.why = "the floor under the rows as the entry of --work holds them is within their rounding";
      } else
        cert_sigma.why = "no floor under the smallest singular value of the rows could be established (" + P.frame.why +
                         ", and the Gram matrix of the rows as they are held is singular to the rounding of the arithmetic that factorised it)";
    } else cert_sigma.why = P.frame.why;
    cert_sigma.seconds = omp_get_wtime() - t0;
    return cert_sigma;
  };
  // One step of the refinement of the correction, for u = Q dv: w = B^T G (x (A dv) x), so that M dv = Q^T w; *w1: the sum
  // over the rows of |w_i| times the largest entry of row i, which bounds the terms of Q^T w; *quad: dv^T M dv.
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
  // The evaluation that the certificate rests on.  xb: multipliers known exactly; rows: Q v for the correction v, with the
  // bound on each row (nullptr: none, xh = xb); sall, serr: the blocks S_j(y) and their bounds.  One product of all rows
  // with a vector at --prec bits.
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
  bool few_digits = false;   // in an attempt before the run of --direct off: numbers that only steer the correction are computed as doubles
  auto cert_eval = [&](const std::vector<Mp>& xb, const std::vector<Mp>& sall, const std::vector<Mp>& serr, const RowsAt* rows, const std::vector<Mp>& bsc) {
    CertEval E;
    const int n = P.n;
    const long prec = (long)Mp::prec;
    rows_top();
    std::vector<Mp> xh(P.ptot), lams(P.nblk);
    // w1: the sum over the rows of 2^row_top[i] |w_i|, w = B^T G xh; dw1: the same with the bound on w_i; data: the sum of
    // (|w_i| + its bound) times the bound on row i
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
                if (few_digits) {
                  // (it steers: the digits of a double are enough, on the scale of the largest entry)
                  long top = LONG_MIN;
                  bool number = true;
                  for (const Mp& v : Wm) { if (!mpfr_number_p(v.v)) number = false; else if (!mpfr_zero_p(v.v)) top = std::max(top, (long)mpfr_get_exp(v.v)); }
                  if (!number) mpfr_set_nan(ltmax.v);
                  else if (top != LONG_MIN) {
                    std::vector<double> Wd(dd2), ed(d);
                    for (int i2 = 0; i2 < d; ++i2)
                      for (int k2 = 0; k2 <= i2; ++k2) {
                        mpfr_mul_2si(t1.v, Wm[i2 * d + k2].v, -top, MPFR_RNDN);
                        Wd[i2 * d + k2] = Wd[k2 * d + i2] = mpfr_get_d(t1.v, MPFR_RNDN);
                      }
                    sm::jacobi<double>(d, Wd.data(), ed.data(), nullptr);
                    for (int i2 = 0; i2 < d; ++i2) {
                      mpfr_set_d(t1.v, ed[i2], MPFR_RNDN);
                      mpfr_mul_2si(t1.v, t1.v, top, MPFR_RNDN);
                      if (!(t1 <= ltmax)) ltmax = t1;
                    }
                  }
                } else {
                for (int i2 = 0; i2 < d; ++i2)
                  for (int k2 = 0; k2 < i2; ++k2) Wm[k2 * d + i2] = Wm[i2 * d + k2];
                sm::jacobi<Mp>(d, Wm.data(), ev.data(), nullptr);
                for (int i2 = 0; i2 < d; ++i2)
                  if (!(ev[i2] <= ltmax)) ltmax = ev[i2];
                }
              } else mpfr_set_nan(ltmax.v);
            }
          }
          // The bound on each entry of xh = x - x U x: |x| dU |x| for the error dU of U, the rounding of the 2 d + 2 operations on
          // the terms of |x| |U| |x| and of the difference (with a margin), doubled for the rounding of the bound itself.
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
        // What the entries and constants of this block can differ by from the file's (HiProblem::ent_err, c_err), against these
        // multipliers, an entry off the diagonal twice: the first goes with the rows (data), the second with xh.s (cdata).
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
        // what these multipliers put on each row of the block, |B^T G xh|, and its bound: on the scale of the largest entry of
        // the row (for the rounding of e), and times the bound on the row (rows held against rows of the file)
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
          // A row held as zero adds nothing to the rounding of e, but its bound against the file is counted above, and must be:
          // the reader may have taken for zero a coefficient that is not zero in the file.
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
    // The rounding of that product, per component: m products and m sums, each term at most the largest entry of its row
    // times the row weight; the uncertainty of the row weights; the objective, of unit length.  Times sqrt(n), and 2.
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
      // xh.s is summed block after block within a thread, and thread after thread: one rounding for every block and every
      // thread, each at most 2^-prec of the sizes of all the terms.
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
  // EVERY BLOCK AT ITS OWN WEIGHT: |d|_M >= mu |d| for any mu^2 below the smallest eigenvalue of sum_j lam_j^2 A0_j^T A0_j,
  // lam_j a floor under the eigenvalues of block j; the theorem then holds with eta = |e| / mu.  Zero: no such floor (a
  // block of more than 64 rows, or a floor within the rounding of the entry's arithmetic).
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
        if (!(w > 1e-140)) w = 0.0;   // its square, below 1e-280, is near the end of the range of a double: the block is left out, which only lowers the matrix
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
  const int cert_refinements = 80;   // the most correction solves
  const int NONE_TRIES = 5;          // the most proofs tried, per objective, that there is no solution
  // Objective::cst_err of the objective that is being solved
  Mp cert_cst_err(0);
  // The certificate of a state (y, x).  bt, bsc, beta, cst: the objective in the solver's variables, at unit length, its
  // length, its constant; bt_err: the rounding of bt; sg: the entry that produced the state (it factorises M, and gives
  // sigma where the frame gives none); offered: an entry offered this point; estimate: the rule "distance" instead.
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
        // The multiplier must be in the cone as well, or the bound is void; a number of the iteration, known exactly.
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
    // The allowance of b.y: the objective held against that of the file times |y|, the rounding of bt.y, the bound on the
    // constant, and the y that is written, which stands for a point within 2 (n + 2) 2^-prec kappa |y| of this one.  b.y less
    // it, rounded downwards, is the bound from below: b.y itself can lie above the optimum.
    // (The objective of the file has length at most beta + bt_err; one that does not depend on y, every number zero with
    // nothing rounded, has length zero, and beta is then a stand-in, 1.)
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
      // b.y* - b.y <= beta [x.s + |r| |yt* - yt|], with |yt* - yt| at most P.radius where the norm-bounded blocks give one,
      // and otherwise ESTIMATED as twice the distance from ref, where the path started.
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
      C.pobj = C.dobj + C.slack_term + C.resid_term;   // upper bound on the optimum, at that distance
      Mp den = abs(C.pobj) + abs(C.dobj);
      if (den < Mp(1)) den = Mp(1);
      C.gap = (C.slack_term + C.resid_term) / den;
      return C;
    }
    // An objective that does not depend on y: every feasible point is optimal, with multipliers zero.  Only when exactly zero
    // with nothing rounded on the way: one that vanishes only within a bound is not known to be constant.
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
      // (lam is that of scale xh scale with the scales as held, products of up to two factors each rounded once: 2^(8 - prec)
      // of it covers that)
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
    // The correction is worth its cost only near the end of a path (offered, or complementarity within the gap), for
    // multipliers inside the cone (or M cannot be formed), with sigma (or no eta), and while eta is above CERT_ETA_GOAL.
    Mp room = abs(C.dobj) + abs(C.dobj);
    if (room < Mp(1)) room = Mp(1);
    const bool near_end = offered || C.slack0 < room * gap_tol;
    const Mp goal(CERT_ETA_GOAL);
    const bool correct = sg && sig.ok && near_end && C.nxbad == 0 && C.nxundecided == 0 && best.ok && best.lam_block >= 0 && best.nhbad == 0 &&
                         best.nhund == 0 && !(best_eta <= goal) && mpfr_number_p(C.rnorm.v);
    double t_factor = 0, t_solve = 0, t_rows = 0, t_blocks = 0, t_trans = 0, t_full = 0;   // (for SCONE_DEBUG)
    std::string bits_used;
    if (correct) {
      // The correction: v with M v = r (M = A^T (x (x) x) A), so that xh = x - x (A v) x misses its equation by e = r - M v; the
      // entry factorises M, and its solves are refined here at --prec bits.  Where xh leaves the cone, the multipliers are MOVED,
      // x <- x - theta x (A v) x with theta = 0.9 / (largest eigenvalue of x^1/2 (A v) x^1/2), and corrected again.  What counts
      // is the full evaluation of the multipliers finally exhibited (cert_eval), not the way to them.
      const int cert_moves = 12;
      std::vector<Mp> xbase = stx.x;   // those of the iteration, then what the moves make of them
      CertEval base = best;
      Mp base_eta = best_eta;
      bool done = false;
      for (int move = 0; move <= cert_moves && !done; ++move) {
        if (!(base.lam > Mp(0)) || base.lam_block < 0) break;
        Mp target;   // of |e|
        mpfr_mul(target.v, sig.value.v, base.lam.v, MPFR_RNDD);
        target = target * goal / Mp(4);
        // (never below what |e| is known to: a target out of reach would run every solve for nothing)
        {
          const Mp known_to = Mp(4) * up_add(up_add(base.allow, base.data), e_obj);
          if (target < known_to) target = known_to;
        }
        // The factor through QR where more than 150 bits are to be gained (a solve with QR in double-double gains 60 to 70), the
        // factor of the iteration otherwise, and QR after all where that one gains little.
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
        bool outside = false;
        CertEval last;
        for (int round = 0; round < 8; ++round) {
          int stall = 0;
          const int before = C.solves;
          while (C.factor && C.solves < cert_refinements && mpfr_number_p(enorm.v) && enorm > half_target) {
            double tt = omp_get_wtime();
            sg->metric_apply(e, dv);
            ++C.solves;
            t_solve += omp_get_wtime() - tt; tt = omp_get_wtime();
            const RowsAt uk = rows_at(dv);
            t_rows += omp_get_wtime() - tt; tt = omp_get_wtime();
            for (long i = 0; i < P.m; ++i) {
              // (a sum that is rounded is off by less than 2^-prec of its size)
              if (mpfr_add(usum.u[i].v, usum.u[i].v, uk.u[i].v, MPFR_RNDN) && (long)mpfr_get_exp(usum.u[i].v) - prec > etop[i])
                etop[i] = (long)mpfr_get_exp(usum.u[i].v) - prec;
              if (uk.err[i] > etop[i]) etop[i] = uk.err[i];
            }
            std::vector<Mp> wk = cert_increment(xbase, uk.u, &w1, &quad);
            // The bits of w that count: an entry cut at 2^-bits of its size moves a component of Q^T w by at most 2^-bits w1, and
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
          e = best.e;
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
    // Multipliers inside the cone with eta above its limit: the floor with every block at its own weight (weighted_mu).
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
    // The upper bound b.y + (1 + eta) xh.s, with allowances: xh.s its own bound and the rows held against the file's,
    // |xh.(dA y)| <= |y| sum_i row_err_i |w_i|; b.y its allowance on this side, below.
    C.slack_term = beta * best.xhs;
    if (C.ok) {
      Mp xs_up = up_add(up_add(best.xhs, best.xhs_err), up_mul(best.data, C.ynorm));
      Mp one_eta = up_add(Mp(1), best_eta);
      Mp upper = up_mul(up_mul(beta, one_eta), xs_up);
      // On the side of the upper bound the move of y is counted anew, times (1 + eta) (|e| + allowances) + eta, never below 1:
      // eta <= 1/2 does not make that factor 1 (multipliers of size 20 that miss their equation by 10: eta = 1/2, factor 15.5).
      Mp y_factor = up_add(up_mul(one_eta, up_add(up_add(best.enorm, best.allow), up_add(best.data, e_obj))), best_eta);
      if (!(y_factor > Mp(1))) y_factor = Mp(1);
      const Mp obj_up = up_add(up_add(C.allow_objective, dot_allow), up_mul(y_moved, y_factor));
      const Mp rows_factor = up_mul(up_mul(beta, one_eta), C.ynorm);
      C.allow_rows = up_mul(rows_factor, best.data);
      C.allow_rows_in = up_mul(rows_factor, best.data_in);
      C.bound_allow = up_add(up_add(obj_up, obj_allow), up_mul(up_mul(beta, one_eta), up_add(best.xhs_err, up_mul(best.data, C.ynorm))));
      mpfr_add(C.pobj.v, C.dobj.v, upper.v, MPFR_RNDU);
      mpfr_add(C.pobj.v, C.pobj.v, obj_up.v, MPFR_RNDU);
      // (the two bounds are pobj and dlow; resid_term is what of their distance is not the complementarity of xh)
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
  // ---- NO SOLUTION -------------------------------------------------------------------------------------------------------
  // For multipliers x inside the cone, e = A^T x, and any y0: a y that satisfies the constraints has, with S(y) = c + A y in
  // frame 0, lam |S(y)| <= x.S(y) = x.S(y0) + e.(y - y0) <= x.S(y0) + |e| (|S(y)| + |S(y0)|) / sigma.  With eta = |e| /
  // (sigma lam) below 1 the terms in |S(y)| leave a number that is not negative on the left, so x.S(y0) + |e| |S(y0)| / sigma
  // cannot be negative: where it is, there is no such y.  Every block at its own weight lam_j, a floor under the eigenvalues of
  // its multiplier (weighted_mu): the same with |S| replaced by the root of the sum of lam_j^2 |S_j|^2, lam by 1 and sigma by
  // mu.  Evaluated as the certificate is (cert_eval, with the objective zero), with the same allowances for the rounding and
  // for what the rows held differ from the rows of the file.
  // The multipliers of an iterate can lie against the boundary of the cone, with lam far too small for the proof (of the 2 x 2
  // multiplier of a disc that is violated the path makes a matrix of rank one), while others next to them are well inside and
  // prove it.  Where the first evaluation proves nothing, x + t E is tried, E the unit matrix of every block in frame 0, with a
  // t of its own for each, small at first; corrected for what it misses of A^T x = 0 as the multipliers of a certificate are, by damped steps where the
  // correction leaves the cone.  What counts is the evaluation of the multipliers that come out, whatever the way to them.
  struct NoSolution {
    bool proved = false, weighted = false, frame0 = false;   // frame0: sigma is that of the change of variables (CertSigma)
    Mp xs, e_all, sigma, lam, eta, size, mu;   // bounds: x.S(y0) from above, |e| from above, the floors, eta from above, |S(y0)| from above
    Mp other, left;                            // |e| |S(y0)| / sigma, and its sum with x.S(y0), from above
    std::vector<Mp> x;                         // the multipliers of the proof where they are not those of the iterate
    double seconds = 0;
  };
  auto no_solution = [&](const StateHi& stx, StageBase* sg) {
    NoSolution N;
    const double t0 = omp_get_wtime();
    const long prec = (long)Mp::prec;
    const CertSigma& sig = sigma_of(sg);
    mpfr_set_inf(N.eta.v, 1);
    if (!sig.ok) return N;
    N.sigma = sig.value;
    const RowsAt rows = rows_at(stx.y);
    Mp y2(0), ynorm;
    for (int k = 0; k < P.n; ++k) { Mp t; mpfr_mul(t.v, stx.y[k].v, stx.y[k].v, MPFR_RNDU); mpfr_add(y2.v, y2.v, t.v, MPFR_RNDU); }
    mpfr_sqrt(ynorm.v, y2.v, MPFR_RNDU);
    std::vector<Mp> sall(P.ptot), serr(P.ptot), size2(P.nblk);   // size2: |S_j(y0)|^2 in frame 0, from above
#pragma omp parallel
    {
      std::vector<Mp> sj, se;
      Mp v, t, den;
#pragma omp for schedule(static) nowait
      for (long j = 0; j < P.nblk; ++j) {
        const int d = P.d[j], r = P.r[j];
        const Mp* sc = &P.frame.scale[P.frame.off[j]];
        block_at(rows, j, sj, se);
        Mp own(0);
        for (int i = 0; i < d; ++i)
          for (int k = 0; k <= i; ++k) {
            const int a = pk(i, k);
            sall[P.offS[j] + a] = sj[a]; serr[P.offS[j] + a] = se[a];
            // the entry of the block of the file: as evaluated, its rounding, and the bounds on the rows, entries and constants held
            v = mag_mp(P.ent_err[P.offS[j] + a]);
            for (int q = 0; q < r; ++q) {
              const Mag& re = P.row_err[P.offR[j] + q];
              if (re.m == 0) continue;
              mpfr_abs(t.v, P.B[P.offB[j] + (size_t)a * r + q].v, MPFR_RNDU);
              mpfr_mul(t.v, t.v, mag_mp(re).v, MPFR_RNDU);
              mpfr_add(v.v, v.v, t.v, MPFR_RNDU);
            }
            mpfr_mul(v.v, v.v, ynorm.v, MPFR_RNDU);
            mpfr_add(v.v, v.v, mag_mp(P.c_err[P.offS[j] + a]).v, MPFR_RNDU);
            mpfr_add(v.v, v.v, se[a].v, MPFR_RNDU);
            mpfr_abs(t.v, sj[a].v, MPFR_RNDU);
            mpfr_add(v.v, v.v, t.v, MPFR_RNDU);
            mpfr_mul(den.v, sc[i].v, sc[k].v, MPFR_RNDN);   // (frame 0; the last digits of the scales are covered by the factor below)
            mpfr_abs(den.v, den.v, MPFR_RNDD);
            mpfr_div(v.v, v.v, den.v, MPFR_RNDU);
            mpfr_mul(v.v, v.v, v.v, MPFR_RNDU);
            if (i != k) mpfr_mul_2si(v.v, v.v, 1, MPFR_RNDU);
            mpfr_add(own.v, own.v, v.v, MPFR_RNDU);
          }
        size2[j] = own;
      }
    }
    auto size_with = [&](const std::vector<Mp>* weight) {   // the root of the sum of weight_j^2 |S_j|^2, from above
      Mp sum(0), t, more;
      for (long j = 0; j < P.nblk; ++j) {
        t = size2[j];
        if (weight) { mpfr_mul(t.v, t.v, (*weight)[j].v, MPFR_RNDU); mpfr_mul(t.v, t.v, (*weight)[j].v, MPFR_RNDU); }
        mpfr_add(sum.v, sum.v, t.v, MPFR_RNDU);
      }
      mpfr_sqrt(sum.v, sum.v, MPFR_RNDU);
      mpfr_mul_2si(more.v, sum.v, 8 - prec, MPFR_RNDU);
      return up_add(sum, more);
    };
    const std::vector<Mp> none(P.n, Mp(0));
    // the numbers of the proof for the multipliers of E; those of the iterate stay in N unless others prove it
    auto judge = [&](const CertEval& E) {
      NoSolution T;
      T.sigma = sig.value;
      T.frame0 = sig.frame0;
      mpfr_set_inf(T.eta.v, 1);
      T.size = size_with(nullptr);
      if (!E.ok || E.nhbad || E.nhund || E.lam_block < 0 || !(E.lam > Mp(0))) return T;
      T.lam = E.lam;
      T.e_all = up_add(up_add(E.enorm, E.allow), E.data);
      Mp den, less;
      mpfr_mul(den.v, T.sigma.v, T.lam.v, MPFR_RNDD);
      mpfr_mul_2si(less.v, den.v, 8 - prec, MPFR_RNDU);
      mpfr_sub(den.v, den.v, less.v, MPFR_RNDD);
      if (!(den > Mp(0))) return T;
      mpfr_div(T.eta.v, T.e_all.v, den.v, MPFR_RNDU);
      T.xs = up_add(up_add(E.xhs, E.xhs_err), up_mul(E.data, ynorm));
      Mp term;
      mpfr_div(term.v, T.e_all.v, T.sigma.v, MPFR_RNDU);
      T.other = up_mul(term, T.size);
      T.left = up_add(T.xs, T.other);
      T.proved = mpfr_number_p(T.eta.v) && mpfr_number_p(T.left.v) && T.eta <= Mp(CERT_ETA_MAX) && T.left < Mp(0);
      if (!T.proved && T.xs < Mp(0)) {
        const Mp mu = weighted_mu(E, sg);
        if (mu > Mp(0)) {
          Mp eta, size = size_with(&E.lams), other, left;
          mpfr_div(eta.v, T.e_all.v, mu.v, MPFR_RNDU);
          other = up_mul(eta, size);
          left = up_add(T.xs, other);
          if (mpfr_number_p(eta.v) && mpfr_number_p(left.v) && eta <= Mp(CERT_ETA_MAX) && left < Mp(0)) {
            T.proved = T.weighted = true;
            T.mu = mu; T.eta = eta; T.size = size; T.other = other; T.left = left;
          } else if (mpfr_number_p(eta.v) && eta < T.eta) T.eta = eta;   // (for the line that says that nothing is proved)
        }
      }
      return T;
    };
    N = judge(cert_eval(stx.x, sall, serr, nullptr, none));
    int moves = 0, solves = 0;
    if (!N.proved && N.xs < Mp(0) && sg) {
      // t_j of block j, in frame 0: a level, and less where the slack of the block is so large that all of them together would change
      // x.S(y0) by more than an eighth of itself.  The levels: LOW |e| / sigma first, which is enough for the proof if the correction
      // leaves it there, and small against the multipliers that matter; then parts of the largest diagonal entry of x, for a
      // factor of the correction that double-double resolves (the condition of its matrix goes with the square of that entry over
      // the level).
      constexpr double LOW = 16;
      constexpr int SOLVES = 4;
      const Mp part = abs(N.xs) / Mp(8.0 * (double)(P.frame.off.back() + P.d.back()));
      Mp top(0);
      std::vector<Mp> slack(P.nblk, Mp(0));
      for (long j = 0; j < P.nblk; ++j)
        for (int i = 0; i < P.d[j]; ++i) {
          const Mp& sc = P.frame.scale[P.frame.off[j] + i];
          const long at = P.offS[j] + pk(i, i);
          const Mp s2 = sc * sc, here = stx.x[at] * s2, size = abs(sall[at]) / s2;
          if (here > top) top = here;
          if (size > slack[j]) slack[j] = size;
        }
      const Mp levels[3] = {Mp(LOW) * N.e_all / sig.value, top * Mp(1e-8), top * Mp(1e-4)};
      Mp last(0);
      for (int q = 0; q < 3 && !N.proved; ++q) {
        const Mp& level = levels[q];
        if (!mpfr_number_p(level.v) || !(level > last * Mp(4)) || (q == 0 && level > levels[2])) continue;
        last = level;
        std::vector<Mp> xb = stx.x;
        Mp least = level;   // the smallest t_j
        for (long j = 0; j < P.nblk; ++j) {
          const Mp t = level * slack[j] > part ? part / slack[j] : level;
          if (t < least) least = t;
          for (int i = 0; i < P.d[j]; ++i) {
            const Mp& sc = P.frame.scale[P.frame.off[j] + i];
            xb[P.offS[j] + pk(i, i)] += t / (sc * sc);
          }
        }
        const int most = q == 2 ? 12 : 3;
        for (int move = 0; move < most; ++move, ++moves) {
          std::vector<Mp> e = multiplier_residual(xb, none), dv;
          if (!sg->metric_factor(xb, false)) break;
          // v with M v = e, M = A^T (xb (x) xb) A: the sum of what the solves give, with the bound on each row of A v
          RowsAt usum;
          usum.u.assign(P.m, Mp(0));
          usum.err.assign(P.m, LONG_MIN);
          std::vector<long> etop(P.m, LONG_MIN);
          Mp e2(0), enorm, w1, quad;
          for (int k = 0; k < P.n; ++k) e2 += e[k] * e[k];
          enorm = sqrt(e2);
          const Mp enough = sig.value * least * Mp(1e-6);
          for (int s = 0; s < SOLVES && enorm > enough; ++s) {
            sg->metric_apply(e, dv);
            ++solves;
            const RowsAt uk = rows_at(dv);
            for (long i = 0; i < P.m; ++i) {
              if (mpfr_add(usum.u[i].v, usum.u[i].v, uk.u[i].v, MPFR_RNDN) && (long)mpfr_get_exp(usum.u[i].v) - prec > etop[i])
                etop[i] = (long)mpfr_get_exp(usum.u[i].v) - prec;
              if (uk.err[i] > etop[i]) etop[i] = uk.err[i];
            }
            const std::vector<Mp> g = rows_transposed(cert_increment(xb, uk.u, &w1, &quad));
            Mp left2(0);
            for (int k = 0; k < P.n; ++k) { e[k] -= g[k]; left2 += e[k] * e[k]; }
            const Mp was = enorm;
            enorm = sqrt(left2);
            if (!mpfr_number_p(enorm.v) || !(enorm * Mp(4) < was)) break;
          }
          for (long i = 0; i < P.m; ++i) usum.err[i] = etop[i] == LONG_MIN ? LONG_MIN : etop[i] + 8;   // (as in the certificate)
          CertEval ev = cert_eval(xb, sall, serr, &usum, none);
          if (!ev.ok) break;
          if (ev.nhbad == 0 && ev.nhund == 0) {
            NoSolution T = judge(ev);
            if (T.proved) { N = std::move(T); N.x = std::move(ev.xh); }
            else if (mpfr_number_p(T.eta.v) && T.eta < N.eta) N.eta = T.eta;
            break;
          }
          // the correction leaves the cone: nine tenths of the way to its boundary, and again from there
          if (!mpfr_number_p(ev.tmax.v) || !(ev.tmax > Mp(0))) break;
          Mp theta = Mp(0.9) / ev.tmax;
          if (!(theta < Mp(1))) theta = Mp(0.5);
          for (long i = 0; i < P.m; ++i) {
            mpfr_mul(usum.u[i].v, usum.u[i].v, theta.v, MPFR_RNDN);
            if (usum.err[i] != LONG_MIN) usum.err[i] += 1;
            else if (!mpfr_zero_p(usum.u[i].v)) usum.err[i] = (long)mpfr_get_exp(usum.u[i].v) - prec + 1;
          }
          ev = cert_eval(xb, sall, serr, &usum, none);
          if (!ev.ok || ev.nhbad || ev.nhund) break;
          xb = std::move(ev.xh);   // (the centres of the balls: numbers known exactly from here on)
        }
      }
    }
    N.seconds = omp_get_wtime() - t0;
    if (getenv("SCONE_DEBUG"))
      fprintf(stderr, "  [debug] no solution? %s%s, %d moves, %d solves: eta %s, x.S(y0) <= %s, |e| |S(y0)| / sigma <= %s (|e| %s, |S(y0)| %s, sigma %s, lam %s); %.3f s\n",
              N.proved ? "proved" : "not proved", N.x.empty() ? "" : " with multipliers raised from the boundary", moves, solves, mp_str(N.eta, 3).c_str(), mp_str(N.xs, 3).c_str(), mp_str(N.other, 3).c_str(),
              mp_str(N.e_all, 3).c_str(), mp_str(N.size, 3).c_str(), mp_str(N.sigma, 3).c_str(), mp_str(N.lam, 3).c_str(), N.seconds);
    return N;
  };
  // The lines of the report on the factorisations through QR of one attempt of a stage (`attempt` names a failed centring
  // or start); every factorisation through QR of a run is in exactly one such line.
  auto qr_report = [&](const std::string& tag, const IpmResult& res, const char* attempt) {
    if (res.n_qr <= 0) return;
    if (res.qr_fast) {
      printf("%s   %s%ld factorisations through QR in %.2f s: %ld by the fast routine; %ld by the Gram-Schmidt loop because the routine gave no factor, "
             "%ld because the check refused its factor", tag.c_str(), attempt, res.n_qr, res.t_qr_routine + res.t_qr_check + res.t_qr_rows + res.t_qr_loop,
             res.n_qr_fast, res.n_qr_false, res.n_qr_rejected);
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
  bool hot_pending = !hot.y.empty();        // --hot-start: no centring has started at the given point yet
  bool direct_on = A.direct == "on" && metric_rule;   // the direct start, until it fails for one objective
  bool centre_once = direct_on && A.center && objs.size() > 1;   // the attempt CENTRED, until it fails for one objective
  // --save-start DIR: the centred point of the first objective, in the file's variables and the layout of y.txt
  auto save_start = [&](const std::vector<Mp>& ysolver, const char* name, const std::string& what) {
    mkdir(A.save_start.c_str(), 0755);
    const std::vector<Mp> yfile = cone::expand(P, pmp::to_file(P, ysolver));
    const int digs = (int)(A.prec * 0.30103);
    std::string t = std::to_string(yfile.size()) + " 1\n";
    for (const Mp& v : yfile) t += mp_str(v, digs) + "\n";
    const std::string path = A.save_start + "/" + name;
    // Written under another name and then moved: a run that is stopped here, or a full disk, leaves the point that was there.
    const std::string made = path + "." + std::to_string((long)getpid());
    if (sdpb_out::put(made, t) && rename(made.c_str(), path.c_str()) == 0) {
      printf("  --save-start: wrote %s (%s)\n", path.c_str(), what.c_str());
    } else {
      unlink(made.c_str());
      printf("  --save-start: %s could not be written\n", path.c_str());
    }
  };
  // The iterates of the path of the first objective, once it is certified, for --hot-start: those that the first entry of
  // --work has kept (`steps`: the iterations of the path in each entry).  They are written at the end of the run, and only
  // where every objective is certified: until then the folder is as it was, also for the second attempt that can follow a run
  // that fails, which begins from the same folder of --hot-start as the first.  Where the path went on from an iterate of an
  // earlier one (number `from` there; -1: none), those of that path up to it stand before them, as they were: a later file can
  // cut off more of the path than this one did, and an earlier iterate is a start with the multipliers it has.
  auto path_to_save = [&](const Mp& beta, const std::vector<long>& steps, long from) {
    path_file::Path out;
    out.nvars = P.n_full ? P.n_full : P.n;
    out.nblk = P.nblk; out.nnum = P.ptot; out.gap = A.gap;
    out.work.assign(ladder.begin(), ladder.begin() + steps.size());
    out.steps = steps;
    out.print = P.print;
    out.d.assign(P.d.begin(), P.d.end());
    for (long i = 0; i <= from; ++i) {
      path_file::Point p;
      p.mu = earlier.points[i].mu; p.step = earlier.points[i].step; p.y = earlier.points[i].y;
      p.x.assign((size_t)(2 * P.ptot), 0.0);
      if (!earlier.points[i].s.empty()) p.s.assign((size_t)(2 * P.ptot), 0.0);
      for (long j = 0; j < P.nblk; ++j) {
        if (!earlier_has[j]) continue;
        std::copy_n(&earlier.points[i].x[2 * earlier_at[j]], 2 * pdim(P.d[j]), &p.x[2 * P.offS[j]]);
        if (!p.s.empty()) std::copy_n(&earlier.points[i].s[2 * earlier_at[j]], 2 * pdim(P.d[j]), &p.s[2 * P.offS[j]]);
      }
      out.points.push_back(std::move(p));
    }
    std::vector<path_file::Point> mine;
    stage(0).kept_points(mine);
    for (path_file::Point& p : mine) p.mu = to_double(Mp(p.mu) * beta);
    if (from >= 0) mine.erase(mine.begin(), std::find_if(mine.begin(), mine.end(), [&](const path_file::Point& p) { return p.mu * KEEP_RATIO <= out.points.back().mu; }));
    // (y takes about n^2 / 2 products at --prec bits: an iterate to a thread)
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < mine.size(); ++i) {
      path_file::Point& p = mine[i];
      p.y = cone::expand(P, pmp::to_file(P, p.y));
      for (long j = 0; j < P.nblk; ++j)
        for (int r = 0; r < P.d[j]; ++r)
          for (int c = 0; c <= r; ++c) {
            const Mp scales = Mp(P.dscale[j][r]) * P.dscale[j][c];
            auto put = [](double* to, const Mp& v) {
              to[0] = to_double(v);
              to[1] = to_double(v - Mp(to[0]));
            };
            double* const x = &p.x[2 * (P.offS[j] + pk(r, c))];
            put(x, (Mp(x[0]) + Mp(x[1])) * beta * scales);
            if (p.s.empty()) continue;
            double* const z = &p.s[2 * (P.offS[j] + pk(r, c))];
            put(z, (Mp(z[0]) + Mp(z[1])) / scales);
          }
    }
    for (path_file::Point& p : mine) {   // (an objective or rows so small that a number of the iterate is none as a double: not kept)
      bool whole = p.mu > 0 && std::isfinite(p.mu);
      for (size_t a = 0; a < p.x.size() && whole; ++a) whole = std::isfinite(p.x[a]);
      for (size_t a = 0; a < p.s.size() && whole; ++a) whole = std::isfinite(p.s[a]);
      if (whole) out.points.push_back(std::move(p));
    }
    return out;
  };
  auto save_path = [&](const path_file::Path& out, const std::string& whose) {
    const std::string path = A.save_start + "/path_points.bin";
    if (out.points.empty())
      printf("  --save-start: no iterate of the path is written (it did not go through the first entry of --work, or no iterate there was near the central path,\n"
             "    or its numbers are too small or too large for doubles)\n");
    else if (path_file::write(path, out, (int)(A.prec * 0.30103)))
      printf("  --save-start: wrote %s (%zu iterates of the path of %s)\n", path.c_str(), out.points.size(), whose.c_str());
    else
      printf("  --save-start: %s could not be written\n", path.c_str());
  };
  // The anchor of the run: the deepest strictly feasible point that any entry has reported, on any path and for any
  // objective; every path starts with it (without one, a generic start after a stalled centred path ends outside the cone).
  std::vector<Mp> run_anchor;
  Mp run_anchor_depth(0);
  bool run_anchor_judged = false;   // run_anchor_depth is that of run_anchor (it is evaluated when a second candidate comes)
  // How deep a point is inside the cone at --prec bits: the smallest floor under the eigenvalues of a block (zero if a
  // block has none).  An entry of few digits can take a point for strictly feasible that is not: the anchor of the run
  // changes only for a point that is deeper by this measure.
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
  auto take_anchor = [&](StateHi& st) {
    if ((int)st.anchor.size() != P.n) { st.anchor = run_anchor; return; }
    if (run_anchor.empty()) { run_anchor = st.anchor; run_anchor_judged = false; return; }
    bool same = run_anchor.size() == st.anchor.size();
    for (size_t k = 0; same && k < st.anchor.size(); ++k) same = st.anchor[k] == run_anchor[k];
    if (same) return;
    if (!run_anchor_judged) { run_anchor_depth = depth_at_prec(run_anchor); run_anchor_judged = true; }
    const Mp d = depth_at_prec(st.anchor);
    if (d > run_anchor_depth) { run_anchor = st.anchor; run_anchor_depth = d; }
    else st.anchor = run_anchor;
  };

  // ---- a feasible set without interior (the centring asks: Ipm::pd_newton) ------------------------------------------
  // Decided in fractions on the input file: a combination sum_j <Z_j, S_j(y)> + sum_e w_e (c_e + p_e.y) that is zero for
  // every y, with Z_j positive semidefinite and not all zero, makes S_j(y) Z_j = 0 on the feasible set: no interior.
  // Only single vectors of the basis of such combinations are examined; where none serves, nothing is concluded.
  struct Flat {
    bool found = false;
    std::vector<long> lines;   // of the records that can hold only with equality (indices of lines, increasing)
    std::string sentence;
    // infeasible: a record of the combination has Z positive definite and a trace of S(y) that is the same positive number
    // for every y; then <Z, S> > 0 where the constraints hold, and the combination cannot be zero: no y is feasible.
    bool infeasible = false;
    long infeasible_line = -1;    // the line of that record
    std::string why_infeasible;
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
    // The lines are kept, the mapping is not: kept to the end of the run it would add a file size to the memory peak of
    // the final check.  So the file is unmapped once the question is answered, and mapped again (lines moved) when asked.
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
    std::vector<long> recs;
    for (const long j : blocks) {
      const long line = P.orig[j] + 3;
      const auto it = std::lower_bound(F.recs.begin(), F.recs.end(), line, [](const cone::Rec& r, long l) { return r.line < l; });
      if (it == F.recs.end() || it->line != line || it->kind == 'E') return false;
      // A block from which the reader has removed a direction is no longer the matrix of its record: it is not examined.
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
    // The weights zeta with sum_i zeta_i T[i][k] = 0 for every k.  The work, counted as the reader counts that of its
    // equalities, has an allowance; beyond it nothing is concluded.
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
            // the trace of the matrix of this record, from the rows of T of its diagonal: every coefficient zero, the constant positive?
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
        std::vector<long> used;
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

  auto print_no_solution = [&](const NoSolution& N, const StateHi& stx, const std::string& tag, int iters) {
    printf("result: NO SOLUTION: no y satisfies the constraints of the file, proved at %ld bits (see below)\n", A.prec);
    printf("  multipliers x inside the cone are exhibited, %s %s after %d path iterations, that no solution allows (%.2f s):\n"
           "    |e| <= %s for e = A^T x, and x.(c + A y0) <= %s at y0, the y of that iterate;\n", N.x.empty() ? "those of" : "made from those of", tag.c_str(), iters,
           N.seconds, mp_str_up(N.e_all, 3).c_str(), mp_str_up(N.xs, 3).c_str());
    if (N.weighted)
      printf("    eta = |e| / mu <= %s (limit %.1f), mu = %s: a lower bound on the smallest singular value of the constraint rows\n"
             "    with every block at its own weight w_j, a lower bound on the smallest eigenvalue of its multiplier.\n"
             "    What is proved.  If a y satisfied every constraint, S = c + A y would be inside the cone, and with |S| the root of the\n"
             "    sum of w_j^2 |S_j|^2\n"
             "        |S| <= x.S = x.(c + A y0) + e.(y - y0) <= x.(c + A y0) + eta (|S| + |c + A y0|).\n"
             "    With eta below 1 this asks that x.(c + A y0) + eta |c + A y0| is not negative; it is at most %s.\n",
             mp_str_up(N.eta, 3).c_str(), CERT_ETA_MAX, mp_str_down(N.mu, 3).c_str(), mp_str_up(N.left, 3).c_str());
    else
      printf("    eta = |e| / (sigma lam) <= %s (limit %.1f), lam = %s a lower bound on the smallest eigenvalue of every multiplier, sigma = %s one on\n"
             "    the smallest singular value of the constraint rows (%s).\n"
             "    What is proved.  If a y satisfied every constraint, S = c + A y would be inside the cone, and\n"
             "        lam |S| <= x.S = x.(c + A y0) + e.(y - y0) <= x.(c + A y0) + |e| (|S| + |c + A y0|) / sigma.\n"
             "    With eta below 1 this asks that x.(c + A y0) + |e| |c + A y0| / sigma is not negative; it is at most %s.\n",
             mp_str_up(N.eta, 3).c_str(), CERT_ETA_MAX, mp_str_down(N.lam, 3).c_str(), mp_str_down(N.sigma, 3).c_str(),
             N.frame0 ? "from the orthonormal rows of the change of variables" : "from a factorisation of the rows as the solver holds them", mp_str_up(N.left, 3).c_str());
    printf("    The numbers carry the allowances of a certificate: the rounding of their evaluation, and what the rows that the solver\n"
           "    holds can differ from the rows of the file (docs/CERTIFICATE.md).  No size of y is assumed.\n");
    // which constraints: the largest multipliers, by their trace with every block at unit size
    std::vector<std::pair<double, long>> size(P.nblk);
    Mp all(0);
    std::vector<Mp> trace(P.nblk, Mp(0));
    for (long j = 0; j < P.nblk; ++j) {
      for (int i = 0; i < P.d[j]; ++i) trace[j] += stx.x[P.offS[j] + pk(i, i)];
      all += trace[j];
    }
    for (long j = 0; j < P.nblk; ++j) size[j] = {to_double(trace[j] / all), j};
    const size_t most = std::min<size_t>(size.size(), 6);
    std::partial_sort(size.begin(), size.begin() + most, size.end(), [](const std::pair<double, long>& a, const std::pair<double, long>& b) { return a.first > b.first || (a.first == b.first && a.second < b.second); });
    std::string who;
    double shown = 0;
    for (size_t i = 0; i < most && (i == 0 || size[i].first >= 1e-3); ++i) {
      who += (who.empty() ? "" : ", ") + place(size[i].second) + text_of(" (%.1f %%)", 100 * size[i].first);
      shown += size[i].first;
    }
    printf("    The largest multipliers are those of %s%s.\n", who.c_str(), shown > 0.999 ? "" : ", ...");
  };

  // ---- THE LARGER STARTS ----------------------------------------------------------------------------------------------
  // Where the first path of an objective from the generic start ends unsolved after the watch (IpmOptions::watch) recorded
  // its sign, the generic start is made again with the starting slack times LARGER_SLACK, then once more as at first, not
  // watched; before each, back_to_start() restores StartKept.  None where `watching` is false.  docs/HOW_IT_WORKS.md.
  const int WATCH_ITERATIONS = 25;
  const double LARGER_SLACK[3] = {1e6, 1e12, 1e18};   // times the starting slack of the generic start itself
  struct StartKept {
    bool taken = false;
    // Of the driver of one objective: every variable that a path from the generic start, or the statements up to the verdict,
    // read and can change.  (Not warm, flat, n_fail and the four companions of st_centred: nothing on that way writes them.)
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
    // Of the run: the ladder, which entries are set up and what their solvers keep (IpmHistory), the anchor, cert_sigma with
    // the frame that it can change (sigma_of; held only where it can), and how many iterations the log of the output folder held.
    std::vector<std::string> ladder;
    std::vector<Rung> rungs;
    std::vector<char> entry_there;
    std::vector<IpmHistory> entry_history;
    std::vector<Mp> run_anchor;
    Mp run_anchor_depth;
    bool run_anchor_judged = false;
    CertSigma cert_sigma;
    HiProblem::Frame frame;
    size_t logged = 0;
  };

  // ---- objectives -----------------------------------------------------------------
  const int n = P.n;
  int n_fail = 0;
  size_t lead = objs.size();   // the number of the first objective that depends on y (none yet)
  path_file::Path start_path;              // --save-start: what is written at the end of the run
  std::vector<Mp> start_point;             // the point of its centred_y.txt
  std::string start_point_is;
  bool lead_certified = false;
  int n_certified = 0;   // objectives whose result is certified: with all of them, the last line of the run is its verdict
  if (!A.out.empty()) mkdir(A.out.c_str(), 0755);
  for (size_t oi = 0; oi < objs.size(); ++oi) {
    const Objective& ob = objs[oi];
    const double To = omp_get_wtime();
    if (const int status = A.sdpb.begin(T0, To, oi, objs.size(), ob.label)) return status;
    const std::vector<Mp> bt = pmp::objective_to_solver(P, ob.b);
    // (bt_err: the rounding of bt and the reader's bounds on the numbers of the objective, in the solver's variables)
    const Mp bt_err = up_add(pmp::objective_rounding(P, ob.b, bt), pmp::objective_input_error(P, ob.b_err));
    cert_cst_err = mag_mp(ob.cst_err);
    std::vector<Mp> bsc(n);
    Mp beta(0);
    for (int k = 0; k < n; ++k) beta += bt[k] * bt[k];
    beta = sqrt(beta);
    const bool constant = mpfr_zero_p(beta.v);
    if (constant) beta = Mp(1);
    for (int k = 0; k < n; ++k) bsc[k] = bt[k] / beta;
    // --save-start and --hot-start are about one objective: the first that depends on y.
    const bool leads = !constant && lead == objs.size();
    if (leads) lead = oi;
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
    // st_stage: the entry that produced st (its arithmetic factorises M for the certificate); then the refusals and their time
    StageBase* st_stage = nullptr;
    double t_cert_refused = 0;
    int n_refused = 0;
    // rows_short: a point was refused whose multipliers miss their equation only by what the rows of the exact products can
    // differ from the file's: the report names the option that holds the rows to more.
    bool rows_short = false;
    Mp rows_short_eta;
    // After a refusal that more digits do not remove, no entry offers a point before the complementarity is below a tenth
    // of that of the point refused (IpmOptions::offer_below): the same point is not offered twice.
    double offer_below = std::numeric_limits<double>::infinity();
    double unsure_below = std::numeric_limits<double>::infinity();   // (the same for the offers of the second kind: IpmOptions::unsure_below)
    // offers of the second kind (IpmResult::unsure) that the path may still make
    int unsure_budget = 4;
    // offers whose certificate held with a bound short of the gap, after which the same entry may go on (per path)
    int gap_budget = 6;
    // st_offer: the last point of the path that an entry offered, the certificate refused, and that was feasible at --prec
    // bits; reported in place of an end that is not, so that b.y is a bound from below.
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
    // An end of the path that is not feasible, where no entry offered one that was, is moved towards the anchor by twice the
    // smallest theta = 2^-k at which every block is inside the cone at --prec bits (the feasible thetas end at 1: the cone
    // is convex).  An entry does so in its own arithmetic (Ipm::run), but not where that does not resolve the slack.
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
      if (!inside(0, nullptr)) return;   // the anchor is not inside the cone at --prec bits: nothing to move towards
      // the largest k with 2^-k inside: doubling, then bisection
      long lo = 0, hi = 1;
      const long kmax = 2 * prec;
      while (hi <= kmax && inside(hi, nullptr)) { lo = hi; hi *= 2; }
      if (hi > kmax) return;   // the end is feasible to the last bit by this test, and not by the certificate's: left as it is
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
      if (c2.nviol || c2.nundecided) return;
      st = std::move(moved); cert = c2;
      printf("  the path ended at a point that is not feasible: it is moved by 2^-%ld (%.1e) of the way towards the deepest feasible point of the\n"
             "    path, where every constraint holds at %ld bits, and that point is taken in its place (%.2f s)\n",
             k, std::ldexp(1.0, (int)-std::min(k, 1000L)), A.prec, omp_get_wtime() - t0);
      if (cert.ok && cert.gap < gap_tol) arrived = true;
    };
    // (what the path from a centred point ended with, while the generic start is tried after it)
    StateHi st_centred;
    std::vector<Mp> ref_centred;
    IpmResult res_centred;
    Certificate cert_centred;
    StageBase* st_stage_centred = nullptr;
    bool use_cert = metric_rule || no_centre;   // the rule of the path that is being followed
    size_t si_start = 0;        // the entry of --work at which the path goes on (the first, but for an entry that the driver has added)
    int extensions_left = 2;    // entries that the driver may still add to the default ladder for this objective (see where a path ends)
    int extensions_refused = 0; // of those that were added: at a point whose multipliers the certificate had refused
    StartKept kept;                                                // what was held where the generic start of this objective began
    // The first path from the generic start is watched, and larger starts may follow it, only without SCONE_INIT_S and
    // SCONE_ONE_ATTEMPT, in an attempt that kept no exact products beyond their first limit (its second attempt comes
    // first), and under the rule of the certificate.
    const bool watching = getenv("SCONE_INIT_S") == nullptr && !one_attempt && !second::first.kept && metric_rule;
    const double own_slack = IpmOptions().init_s;                  // the starting slack of the generic start itself (where it is watched)
    int larger = 0;            // 0: the generic start has its own starting slack; k: LARGER_SLACK[k - 1] times that
    bool own_last = false;     // the generic start with its own starting slack is being made once more, after the larger ones: it is not watched
    bool entry_left = false;   // the watch has ended the entry of --work that has just run (on a larger start)
    // What the watch recorded on the first path from the generic start, the first time its count was reached there.
    bool watch_seen = false;
    std::string seen_entry;
    int seen_run = 0, seen_at = 0;
    double seen_rho = 0;
    std::vector<int> runs_on_first;   // how many times each entry of --work has run on that path so far
    int starts_done = 0;       // the starts from the generic start whose result is not reported, their iterations and starting slacks (NOTEs)
    long iters_done = 0;
    std::string slacks_done;
    auto slack_text = [](double v) { char t[32]; snprintf(t, sizeof t, "%g", v); return std::string(t); };
    auto iterations_text = [](long n) { return std::to_string(n) + (n == 1 ? " iteration" : " iterations"); };
    auto ordinal = [](int k) { return std::to_string(k) + (k % 100 >= 11 && k % 100 <= 13 ? "th" : k % 10 == 1 ? "st" : k % 10 == 2 ? "nd" : k % 10 == 3 ? "rd" : "th"); };
    auto keep_start = [&](StartKept& kept) {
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
      if (P.frame.weak) kept.frame = P.frame;
      kept.logged = A.sdpb.iterations.size();
    };
    auto back_to_start = [&](const StartKept& kept) {
      if (!kept.taken) return;   // (nothing was kept: there is nothing to go back to)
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
      if (P.frame.weak) {
        P.frame = kept.frame;
        k0_done = false;
        k0_ok = true;
      }
      A.sdpb.iterations.erase(A.sdpb.iterations.begin() + (std::ptrdiff_t)kept.logged, A.sdpb.iterations.end());
    };
    // A start from the generic start gave no result that the verdict calls solved: the NOTE (reason: whole sentences of the
    // caller; iters: the path iterations of that start), then everything is put back and the next start is set.
    auto start_again = [&](const std::string& reason, long iters) {
      const bool first = !larger;
      ++starts_done;
      iters_done += iters;
      slacks_done += (slacks_done.empty() ? "" : ", ") + slack_text(larger ? LARGER_SLACK[larger - 1] * own_slack : own_slack);
      back_to_start(kept);
      printf("  NOTE: %s\n", reason.c_str());
      if (larger < 3) {
        ++larger;
        printf("    The generic start is made again, from the first entry of --work, with the starting slack %s; nothing of the %s\n"
               "    is used.\n", slack_text(LARGER_SLACK[larger - 1] * own_slack).c_str(), first ? "path above" : "start before it");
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
    // ---- the attempts on this objective ----------------------------------------------------------------------------
    // RESUME (--hot-start: the path goes on from an iterate of the earlier run), RECENTRE (--hot-start with a folder of the test
    // versions before 1.0: the centring from the point given, and the path after it), CENTRED (several objectives: the centring,
    // which serves them all, and the path after it) and DIRECT (the path at once, from a generic start), those of them that the
    // run has, then FULL.  Each begins with what was held where the one before it
    // began (before), and the first whose result the verdict calls solved gives the report.  FULL is the run of --direct off
    // without a folder of an earlier run, step for step that of 0.3.0, and its result is reported whatever it is.  The paths
    // before FULL take corrections and hold mu (IpmOptions::corrections, hold_mu, own_steps, quick_steps); those of FULL do not: the
    // watch and the larger starts, which follow them where they fail, were made for the signs that such a path shows.
    enum Attempt { NONE, RESUME, RECENTRE, CENTRED, DIRECT, FULL };
    // What an earlier objective has found of a feasible set without interior; what an attempt of this one finds goes with the attempt, so
    // that the run behind it asks again, as with --direct off.
    const bool flat_before = flat.found;
    const size_t asked_before = flat.asked.size();
    Attempt attempt = NONE;
    StartKept before;
    const StateHi warm_before = warm;
    int none_tries = 0;             // proofs tried that there is no solution (IpmOptions::none_below)
    bool centred_here = false;      // warm is the centred point of this objective
    // RESUME.  The start: the last iterate of the earlier path at which the blocks that are new to this file are inside the cone,
    // or outside it with slacks that still change (START_MOVES).  The blocks that both files have begin with the slack and the
    // multiplier they had there, the others with a slack inside the cone, near c + A y, and mu s^-1 (Ipm::start_from).  Ipm::run judges the start by rho of
    // the multipliers given (IpmOptions::start_rho_max) and by its first steps, and refuses it with status 3; then an earlier
    // iterate is tried.  The path from it has about the iterations that the earlier path had left (resume_limit); it is left
    // where it needs more, or goes on to an entry of --work that the earlier path did not need.
    std::vector<long> path_steps;   // iterations of the path that is being followed, per entry of --work (--save-start)
    bool resuming = false;          // the path that is being followed goes on from an iterate of the earlier run
    bool start_unjudged = false;    // and the entry has not taken that iterate for a start yet
    long resumed_at = -1;           // which iterate
    int resume_tries = 0;
    std::vector<std::vector<Mp>> earlier_y(leads ? earlier.points.size() : 0);   // the iterates in the solver's variables, once they are needed
    auto resume_from = [&](double least_mu) {   // the last iterate with x.s / D (for the objective of the file) at least least_mu
      const Mp unit = Mp(1) / beta;
      for (long i = (resumed_at < 0 ? (long)earlier.points.size() : resumed_at) - 1; i >= 0; --i) {
        const path_file::Point& p = earlier.points[i];
        if (!(p.mu >= least_mu)) continue;
        if (earlier_y[std::max(0L, i - 1)].empty()) {   // (about n^2 / 2 products at --prec bits: an iterate to a thread, this one and those before it)
#pragma omp parallel for schedule(dynamic, 1)
          for (long k = i; k > std::max(-1L, i - std::max(2, nthreads)); --k)
            if (earlier_y[k].empty()) earlier_y[k] = to_solver_y(earlier.points[k].y);
        }
        std::vector<char> given = earlier_has;
        for (long j = 0; j < P.nblk; ++j) {
          if (!given[j]) continue;
          const double* const x = &p.x[2 * earlier_at[j]];
          bool some = false;   // (an iterate that was handed on has zeros for a block that came after it)
          for (int a = 0; a < 2 * pdim(P.d[j]) && !some; ++a) some = x[a] != 0;
          given[j] = some;
        }
        std::vector<long> fresh;
        for (long j = 0; j < P.nblk; ++j) if (!given[j]) fresh.push_back(j);
        std::vector<double> here, there;
        stage(0).slacks_of(earlier_y[i], fresh, here);
        if (i > 0) stage(0).slacks_of(earlier_y[i - 1], fresh, there);
        long outside = 0, moving = 0;
        for (size_t k = 0; k < fresh.size(); ++k) {
          if (here[k] > 0) continue;
          ++outside;
          if (i == 0 || there[k] > 0 || std::fabs(here[k] - there[k]) >= START_MOVES * std::fabs(there[k])) ++moving;
        }
        if (2 * moving < outside) continue;
        StateHi begin;
        begin.y = earlier_y[i];
        begin.x.resize(P.ptot);
        if (!p.s.empty()) begin.s.resize(P.ptot);
        for (long j = 0; j < P.nblk; ++j) {
          if (!given[j]) continue;
          const double* const x = &p.x[2 * earlier_at[j]];
          const double* const z = p.s.empty() ? nullptr : &p.s[2 * earlier_at[j]];
          for (int r = 0; r < P.d[j]; ++r)
            for (int c = 0; c <= r; ++c) {
              const Mp scales = Mp(P.dscale[j][r]) * P.dscale[j][c];
              begin.x[P.offS[j] + pk(r, c)] = (Mp(x[2 * pk(r, c)]) + Mp(x[2 * pk(r, c) + 1])) * unit / scales;
              if (z) begin.s[P.offS[j] + pk(r, c)] = (Mp(z[2 * pk(r, c)]) + Mp(z[2 * pk(r, c) + 1])) * scales;
            }
        }
        if (stage(0).start_from(bsc, given, p.mu / to_double(beta), begin) > 0) continue;
        begin.anchor = st.anchor;
        st = std::move(begin);
        ref = st.y;
        resumed_at = i;
        path_steps.assign(1, p.step);
        stage(0).path_begins(p.step);
        mode = 1;
        no_centre = true;       // (no centred point of this objective: the rule of the certificate)
        start_unjudged = true;
        ++resume_tries;
        printf("  --hot-start: the path is taken up at iterate %ld of %zu, after %ld of the %ld iterations of the earlier run in %s (x.s/D = %.3e);\n"
               "    of the blocks that are new to this file %ld are outside the cone there\n", i + 1, earlier.points.size(), p.step, earlier.steps[0],
               earlier.work[0].c_str(), p.mu, outside);
        return true;
      }
      return false;
    };
    // the iterations that the path may take in this entry: those that the earlier path had left there and a quarter more, fifteen
    // more, and two for each factor of ten by which the gap asked is smaller than it was
    auto resume_limit = [&](size_t si) {
      bool same = true;   // (an earlier run in another arithmetic: all the iterations that it had left, wherever they were)
      long all = 0;
      for (size_t i = 0; i < earlier.steps.size(); ++i) { all += earlier.steps[i]; same = same && (i > si || earlier.work[i] == ladder[i]); }
      const long left = std::max(1L, (same ? earlier.steps[si] : all) - (si == 0 || !same ? earlier.points[resumed_at].step : 0));
      const double finer = std::log10(earlier.gap / A.gap);
      return left + left / 4 + 15 + (finer > 0 ? (long)std::ceil(2 * finer) : 0L);
    };
    // The next attempt begins; after one that is left, with everything put back.
    auto next_attempt = [&]() {
      const Attempt last = attempt;
      if (last == NONE && leads && !earlier.points.empty()) {
        attempt = RESUME;
        resuming = resume_from(0.0);
      } else if (last < RECENTRE && leads && hot_pending) {
        attempt = RECENTRE;
        st.y = hot.y;
      } else if (last < CENTRED && centre_once && !constant) {   // (without an objective there is no central path to go to)
        attempt = CENTRED;
        if (!warm.y.empty()) { st.y = warm.y; st.s = warm.s; }
      } else if (last < DIRECT && direct_on) {
        attempt = DIRECT;
        mode = 2; generic_tried = true; no_centre = true;
      } else {
        attempt = FULL;
        // (Groups that the change of variables did not have are not those of the run of --direct off: the entries without them.)
        if (P.ortho.groups <= 1)
          for (size_t i = 0; i < stages.size(); ++i) {
            if (!stages[i] || !stages[i]->by_groups()) continue;
            const IpmHistory h = stages[i]->history();
            pmp::by_groups = false;
            stages[i].reset();
            stage(i).set_history(h);
          }
        if (A.center && !warm.y.empty()) { st.y = warm.y; st.s = warm.s; }
        if (A.center && flat.found) {
          printf("  the feasible set has no interior, as the centring of an earlier objective found (the lines are named there): the generic start is used\n");
          mode = 2; generic_tried = true; centring_failed = true; no_centre = true;
        }
      }
      few_digits = attempt != FULL;
    };
    auto leave_attempt = [&](const std::string& why) {
      const long iters = (long)(total_iters - before.total_iters);
      none_tries = 0;   // (the attempt behind this one makes its tries of the proof as it would without this one)
      const std::string after = iters ? " (" + iterations_text(iters) + ")" : "";
      if (!flat_before) { flat.found = false; flat.asked.resize(asked_before); }
      const char* const goes_on = A.center && !flat.found ? "the run goes on as with --direct off, with the centring first" : "the run goes on as with --direct off";
      back_to_start(before);
      warm = warm_before;
      centred_here = false;
      if (attempt == CENTRED) {
        centre_once = false;
        printf("  NOTE: the first attempt on this objective, a path from a centred point with corrections, gives no result that the run can\n"
               "    report as solved: %s%s.\n    Nothing of it is used: %s.\n", why.c_str(), after.c_str(), direct_on ? "the direct start follows" : goes_on);
      } else if (attempt != DIRECT) {
        resuming = false;
        start_unjudged = false;
        resumed_at = -1;
        earlier = path_file::Path();   // (not used again)
        hot_pending = false;
        printf("  --hot-start: %s%s: the run goes on from scratch\n", why.c_str(), after.c_str());
      } else {
        direct_on = centre_once = false;   // (CENTRED comes before DIRECT, but for an objective that is constant)
        printf("  NOTE: the direct start gives no result that the run can report as solved: %s%s.\n"
               "    Nothing of its path is used: %s.\n", why.c_str(), after.c_str(), goes_on);
      }
      next_attempt();
    };
    if ((leads && (!earlier.points.empty() || hot_pending)) || direct_on || centre_once) {   // (an attempt before FULL may be made)
      stage(0);
      keep_start(before);
    }
    next_attempt();
    if (attempt == RESUME && !resuming) leave_attempt("no iterate of the earlier run is a start for this file");
    // (a larger start whose result the verdict does not call solved comes back to this label)
  the_paths:
    for (;;) {
      // The estimate of --gap-rule distance (twice the way travelled) exists only on a path from a centred point: a path
      // from the generic start is under the rule of the certificate whatever the option says.
      use_cert = metric_rule || no_centre;
      std::string leave_why;   // the attempt is left, and why
      for (size_t si = si_start; si < ladder.size();) {
        if (resuming && si >= earlier.steps.size()) {
          leave_why = "the path from that iterate does not arrive in the entries of --work that the earlier run needed";
          break;
        }
        // the generic start of this objective begins here for the first time: what the driver holds is kept
        if (watching && attempt == FULL && mode == 2 && !kept.taken) keep_start(kept);
        StageBase& sg = stage(si);
        const std::string tag = "[" + sg.name + "]";
        IpmOptions opt = options(sg, tag);
        if (attempt == RECENTRE && mode == 0) {   // --hot-start: blocks of the given point outside the cone or on its boundary (smallest eigenvalue
          // below 1e-30 of the floor of a cold start) are raised to that floor; the others are left as they are.  (Raising also the
          // blocks inside but near their edge, below 1e-3 of the floor, made a centring of a large problem three times longer.)
          opt.hot_floor = 1e-30 * opt.init_s;
          if (getenv("SCONE_HOT_FLOOR")) opt.hot_floor = atof(getenv("SCONE_HOT_FLOOR"));   // (developer setting)
        }
        // The starting slack of a larger start; the watch on every path from the generic start but the last: on the first it
        // only records (members that only the watch of Ipm::run reads), on a larger start it ends the entry.
        if (larger) opt.init_s = LARGER_SLACK[larger - 1] * own_slack;
        if (watching && attempt == FULL && no_centre && !own_last) { opt.watch = WATCH_ITERATIONS; opt.watch_records = larger == 0; }
        if (attempt != FULL && metric_rule) {
          opt.corrections = CORRECTIONS;
          if (getenv("SCONE_CORRECTIONS")) opt.corrections = atoi(getenv("SCONE_CORRECTIONS"));   // (developer setting)
          opt.hold_mu = true;
          opt.own_steps = true;
          opt.quick_steps = true;
          opt.tiled_factor = true;
          opt.double_factor = A.schur == "auto";
          if (none_tries < NONE_TRIES) { opt.none_below = 0.2; opt.none_far = 1e-8; opt.none_wait = none_tries ? 1 << none_tries : 0; }
        }
        if (P.ortho.groups > 1) opt.tiled_factor = true;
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
        const bool taken_up = start_unjudged;   // --hot-start: this is the first entry of the path from the earlier run's iterate
        if (mode != 1) {   // a path begins here
          path_steps.assign(si + 1, 0);
          if (stages[0]) stages[0]->path_begins(0);
        }
        if (path_steps.size() <= si) path_steps.resize(si + 1, 0);
        if (leads && si == 0 && !A.save_start.empty()) opt.keep_ratio = KEEP_RATIO;
        if (resuming) opt.maxit = (int)std::min<long>(opt.maxit, std::max(1L, resume_limit(si) - path_steps[si] + (si == 0 ? earlier.points[resumed_at].step : 0)));
        if (taken_up) { opt.start_rho_max = START_RHO; opt.start_mu = earlier.points[resumed_at].mu / to_double(beta); }
        res = sg.solve(bsc, st, mode, opt, mu1, itc, &warm, ref);
        if (res.status == 3) {
          // The iterate to try next: two iterates of a path that are a factor f apart in x.s differ by about the square root of f
          // in rho; after steps that hardly moved, one with x.s a hundred times larger.
          const double mu = earlier.points[resumed_at].mu, far = res.start_rho / START_RHO;
          double back = 100;
          if (res.start_stuck) {
            printf("  --hot-start: it is no start here: after %d iterations the steps hardly move\n", res.iters);
            total_iters += res.iters;
          } else {
            printf("  --hot-start: it is no start here: its multipliers have rho = %.1e, where a start has at most %g, and x.s/D = %.3e\n", res.start_rho, START_RHO,
                   res.mu * to_double(beta));
            back = std::min(1e8, std::max(4.0, far * far));
          }
          if (resume_tries < 5 && resume_from(mu * back)) continue;
          leave_why = "no iterate of the earlier run is taken for a start";
          break;
        }
        start_unjudged = false;
        path_steps[si] += res.iters;
        if (res.status == 4) {
          // The multipliers of this iterate may show that no y satisfies the constraints: the proof, at --prec bits.  Where it
          // fails the path goes on, and the next try waits for 2, 4, 8, ... iterations.
          const NoSolution N = no_solution(st, &sg);
          total_iters += res.iters;
          if (N.proved) {
            if (!N.x.empty()) st.x = N.x;   // (the multipliers of the proof: for the report and the folders)
            print_no_solution(N, st, tag, total_iters);
            // (the folders as after a run that did not converge: the point of this iterate, and in out.txt why there is no other)
            const std::vector<Mp> yfile = cone::expand(P, pmp::to_file(P, st.y));
            Mp by = ob.cst, no_bound;
            for (int k = 0; k < n; ++k) by += bt[k] * st.y[k];
            mpfr_set_inf(no_bound.v, 1);
            const sdpb_out::Outcome outcome{sdpb_out::reason::no_solution, false};
            second::first.folder = true;   // for at_exit: nothing follows this end
            // (c_minus_By from the file, and, also without a folder, the sample scalings: with one that is not positive SDPB imposes
            // another constraint than the block of the file, of which nothing is proved)
            if (A.cone.empty()) pmp::verify(A.pmp, yfile, P.inorm, nullptr, &P.boundary, A.sdpb.keep(P));
            for (Mp& v : A.sdpb.at.objective) v = Mp(0);   // (the proof is about A^T x: the objective has no part in it)
            if (const int status = A.sdpb.write(A.pmp, A.prec, outcome, no_bound, by, no_bound, Mp(res.perr), res.derr, yfile, P, st.x, beta)) {
              if (!A.out.empty())
                fprintf(stderr, "Nothing is written into the directory of --out%s: its out.txt says how a run ended, and this run ends with exit status %d.\n",
                        A.sdpb.active ? " either" : "", status);
              return status;
            }
            if (!A.out.empty() && !write_out(oi, ob.label, outcome, no_bound, by, no_bound, Mp(res.perr), res.derr, omp_get_wtime() - To, yfile)) {
              A.sdpb.withdraw();
              return 5;
            }
            if (A.sdpb.active)
              printf("  wrote %s: the output folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json%s%s)\n", A.sdpb.folder.c_str(),
                     A.sdpb.list.empty() ? "" : " and the files of --writeSolution ", A.sdpb.list.c_str());
            if (!A.save_start.empty()) printf("  --save-start: nothing is written, since there is no solution: %s stays as it is\n", A.save_start.c_str());
            printf("\ntime: read %.1f + precondition %.1f + solve %.1f = %.1f s\n", T1 - T0, T2 - T1, omp_get_wtime() - T3, omp_get_wtime() - T0);
            fflush(stdout);
            fprintf(stderr, "%s: no y satisfies the constraints (proved with multipliers; the report has the numbers)\n", (A.cone.empty() ? A.pmp : A.cone).c_str());
            stages.clear();
            if (flat.file) flat.file->close_();
            return 3;
          }
          ++none_tries;
          printf("%s after %d iterations the multipliers looked as where there is no solution; that is not proved there (eta = %s): the path goes on\n",
                 tag.c_str(), res.iters, mp_str(N.eta, 3).c_str());
          mode = 1;
          st_stage = &sg;
          have_cert = false;
          continue;
        }
        // What the watch recorded on the first path, taken the first time there is something; nothing else is written here.
        if (opt.watch_records) {
          if (runs_on_first.size() <= si) runs_on_first.resize(si + 1, 0);
          ++runs_on_first[si];
          if (res.watch_seen && !watch_seen) { watch_seen = true; seen_entry = tag; seen_run = runs_on_first[si]; seen_at = res.watch_at; seen_rho = res.watch_rho; }
        }
        if (res.watch_left) {
          printf("%s %s: ended by the watch after %d iterations (the next NOTE says what it saw); stage time %.2f s (path: scaling %.2f, Schur %.2f, Cholesky %.2f, "
                 "rest %.2f)\n", tag.c_str(), mode == 1 ? "continued" : centring_failed ? "generic start (the centring failed)" : "generic start", res.iters,
                 omp_get_wtime() - ts, res.t_scal, res.t_schur, res.t_chol, res.t_rest);
          qr_report(tag, res, "");
          entry_left = true;
          break;
        }
        total_iters += res.iters;
        debug_memory(("an entry of --work has run: " + sg.name).c_str());
        take_anchor(st);
        if (mode == 0 && itc < 0) {
          // The centring failed.  For lack of digits: the next entry is tried first (a centred start is worth more than a generic
          // one).  For a reason that no precision changes (no interior, the iteration limit, no objective): the generic start.
          const double took = omp_get_wtime() - ts;
          if (itc == CENTRE_NO_INTERIOR && flat.infeasible) {
            // The combination that stopped the centring shows that no y is feasible (Flat): exit status 3, as for the reader.
            fflush(stdout);
            fprintf(stderr, "%s, line %ld: %s\n", A.cone.c_str(), flat.infeasible_line + 1, flat.why_infeasible.c_str());
            stages.clear();
            if (flat.file) flat.file->close_();
            return 3;
          }
          if (attempt == RECENTRE || attempt == CENTRED) {
            printf("%s the centring%s failed (%.2f s)\n", tag.c_str(), attempt == CENTRED ? "" : " from the point of --hot-start", took);
            qr_report(tag, res, "in that centring: ");
            leave_why = attempt == CENTRED ? "its centring did not arrive" : "no centring from that point";
            break;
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
          else { mode = 2; si = 0; generic_tried = true; no_centre = true; use_cert = true; }   // a path without a centred point: the rule of the certificate
          continue;
        }
        if (st.x.empty()) {   // (generic start: the Schur complement of the rows could not be factorised in this arithmetic)
          printf("%s %s start: no starting point could be computed at this precision%s\n", tag.c_str(), attempt == DIRECT ? "direct" : "generic",
                 more ? "; trying the next entry of --work" : "");
          qr_report(tag, res, "in that attempt: ");
          if (!more) break;
          ++si;
          continue;
        }
        if (mode == 0) {
          printf("%s centred on the path at mu = %.3e in %d Newton iterations\n", tag.c_str(), mu1, itc);
          have_centre = true;
          centred_here = true;
          if (attempt == RECENTRE)
            printf("%s   (from the point of --hot-start: %ld of %ld blocks outside the cone or on its boundary there; %ld below %.3g, raised to %.3g)\n", tag.c_str(),
                   sg.hot_outside(), P.nblk, sg.hot_raised(), opt.hot_floor, std::max(opt.hot_floor, opt.init_s));
        }
        // ("target reached" is the entry's own word: under the rule of the certificate it only offers the point)
        printf("%s %s: %s after %d iterations; stage time %.2f s (path: scaling %.2f, Schur %.2f, Cholesky %.2f, rest %.2f)\n", tag.c_str(),
               mode == 0 ? "path following" : taken_up ? "hot start" : mode == 1 ? "continued" : attempt == DIRECT ? "direct start"
               : centring_failed ? "generic start (the centring failed)" : "generic start",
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
        if (res.n_doubles > 0)
          printf("%s   %d factorisation%s in machine numbers, with %ld round%s of conjugate gradients in double-double to make their solves exact enough\n", tag.c_str(),
                 res.n_doubles, res.n_doubles == 1 ? "" : "s", res.lin_iters, res.lin_iters == 1 ? "" : "s");
        else if (res.lin_iters > 0) printf("%s   inner conjugate-gradient iterations: %ld\n", tag.c_str(), res.lin_iters);
        if (res.used_qr) printf("%s   the last iterations factorised through QR (Schur complement too ill-conditioned for Cholesky)\n", tag.c_str());
        qr_report(tag, res, "");
        mode = 1;
        st_stage = &sg;
        have_cert = false;
        if (resuming && res.status == 1) {
          leave_why = "the path from that iterate has not arrived in the iterations that it may take in this entry, about those that the earlier run had left";
          break;
        }
        if (res.status == 0 && use_cert) {
          // The entry offers its point: the certificate decides, at --prec bits, never the word of an entry.  Where it refuses,
          // the run goes on at the next entry of --work, from this point.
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
          // The certificate holds and its bound misses the gap by the complementarity, not by an allowance: more iterations of
          // this same entry bring it down (a few times on one path).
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
            // (the entry's rho carries the rounding of its arithmetic; eta is evaluated from the rows)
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
            // (the same entry goes on: after an offer of the second kind its own test was never passed, and from a false optimum
            // the path still leads to the true one)
            printf("%s   this entry goes on from that point\n", tag.c_str());
            have_cert = false;
            continue;
          }
        } else if (res.status == 0 && res.gap < A.gap) {
          // Rule "distance": an entry can take a point for feasible that is not, and its residual can round to zero in its
          // arithmetic: the estimate is evaluated at --prec bits before the ladder is left.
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
      if (!leave_why.empty()) {
        leave_attempt(leave_why);
        continue;
      }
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
      if (!use_cert && !arrived) {
        // (rule "distance": the last entry's own word; the estimate is evaluated below)
        arrived = !st.x.empty() && res.status == 0 && res.gap < A.gap;
      }
      if (arrived) break;
      // The path has ended without a point that passed: under the rule of the certificate its end goes to the certificate too,
      // whichever start it had (a point that no entry offered is still a point; rho_ok lets the correction be tried).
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
        // ONE MORE ENTRY.  The certificate holds, and the complementarity, not an allowance, misses the gap: the default ladder
        // gets an entry mpN with more digits that factorises in its own arithmetic (a mixed entry stops where a factor in
        // double-double no longer preconditions its solves), twice at most per objective.  A ladder given with --work is left.
        Mp room_now = abs(cert.dobj) + abs(cert.dobj);
        if (room_now < Mp(1)) room_now = Mp(1);
        room_now *= gap_tol;
        const bool allowance_misses = near_end && cert.bound_allow > room_now * Mp(0.25);
        if (near_end && res.status == 2 && !allowance_misses && !A.work_given && extensions_left > 0 && !(resuming && ladder.size() >= earlier.steps.size())) {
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
        // ONE MORE ENTRY where the certificate refuses at the end of the last path: y feasible, complementarity within the gap,
        // multipliers inside the cone that miss their equation by more than an allowance.  Not where rho is 1 to six digits,
        // the signature of a problem without multipliers inside the cone, which more digits do not change.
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
      if (attempt != FULL) {
        leave_attempt(attempt == RESUME ? "the path from that iterate has ended without a certificate within the gap asked"
                      : attempt != DIRECT ? "the path from the centred point has ended without a certificate within the gap asked"
                                            : "its path has ended without a certificate within the gap asked");
        continue;
      }
      // A larger start ended without a point that passed: the next start.  (The first path, larger == 0, goes on below to the
      // place in front of the verdict.)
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
      if (generic_tried) break;
      // The path from the centred point did not arrive: the generic start gets its turn (a centring can stop far out along an
      // unbounded direction, or at a false centre).  Under "distance" only where a centring had failed on the way.
      if (!use_cert && !centring_failed) break;
      // Not where the certificate holds at its end: the path was the right one, and a second path lacks the same digits.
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
    // (2^64 between the scales of the constraints is named when the solve fails; on exact products of a file too far apart
    // for them a weak column can be their own mixing, so the note under "preconditioning" is named instead)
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
    // The state that is reported: the one that arrived, if one did; otherwise the end of the path, certified here if it
    // can be (the entries' test is the cheaper of the two, not the stronger).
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
      // Both paths were tried: the generic start if it arrived, otherwise the better end, a feasible point before one that is
      // not, and of two feasible points the larger b.y (a bound from below).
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
      fm = pmp::verify(A.pmp, yfile, P.inorm, nullptr, &P.boundary, A.sdpb.keep(P));
      if (!ob.gone.empty()) A.sdpb.at.objective = ob.gone;   // (that of the list, not that of the file: pair_multipliers)
      file_violated = fm.n_violated;
      file_undecided = fm.n_undecided;
    }
    const double Te = omp_get_wtime();
    debug_memory("the certificate and the check against the file are done");
    // feasible: every constraint of the file is known to hold; an undecided one is neither a violation nor a success.
    const bool feasible = file_violated == 0 && file_undecided == 0;
    const bool rigorous_radius = P.radius > 0;
    const long nxundecided = cert.nxundecided;
    // ---- the verdict -----------------------------------------------------------------------------------------------
    // Rule of the certificate (the default, and every path that did not start from a centred point): solved, exit status 0,
    // iff y satisfies every constraint of the file, cert.ok, and the upper bound is within the gap; nothing else enters.
    // Rule "distance" on a path from a centred point: the estimate of that rule.
    const bool gap_ok = gap < gap_tol && (!certificate_rule || cert.ok);
    const bool resid_ok = certificate_rule || rigorous_radius || rmax <= feas_tol;
    const bool converged = certificate_rule ? arrived : (res.status == 0 && res.gap < A.gap && resid_ok);
    if (attempt != FULL && !(converged && feasible && nxbad == 0 && nxundecided == 0 && gap_ok)) {   // (the negation of `solved`, below)
      leave_attempt("its path has ended at a point that the checks of the result do not confirm");
      goto the_paths;
    }
    // The one place where the first path from the generic start can lead to a larger start, and where a larger start is
    // judged: the condition is the negation of the expression of `solved` below, so a result that it calls solved stays.
    if ((larger || (watch_seen && !own_last)) && !(converged && feasible && nxbad == 0 && nxundecided == 0 && gap_ok)) {
      const long iters = (long)(total_iters - kept.total_iters);
      std::string why;
      if (!larger) {
        // (the conditions under which the result line says that the certificate holds and its bound is short of the gap)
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
    if (!converged) ++n_fail;
    const bool solved = converged && feasible && nxbad == 0 && nxundecided == 0 && gap_ok;
    const bool certified = solved && certificate_rule;
    if (certified) ++n_certified;
    const bool only_undecided = converged && file_violated == 0 && file_undecided > 0 && nxbad == 0 && gap_ok;
    const bool only_multipliers = !certificate_rule && converged && feasible && nxbad == 0 && nxundecided > 0 && gap_ok;
    // y is made from the solved form of the equalities: if it misses one, it is for lack of digits
    const bool only_equalities = converged && fv.n_violated == 0 && fv.n_eq_violated > 0 && file_undecided == 0 && nxbad == 0 && gap_ok;
    if (converged && !solved) ++n_fail;
    // (an entry offered a point of this path and the certificate refused it: "converged" by the word of that entry)
    const bool offered_and_refused = certificate_rule && !converged && n_refused > 0;
    // (rule of the certificate) y passes the check against the file and the multipliers are inside the cone, the two
    // checks that the report prints: the run is not solved for want of a certificate, or of one within the gap.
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
                           // (where both checks below pass, these two cases come before "the high-precision checks FAILED", which would deny them)
                           : no_certificate ? "NOT solved: no certificate.  y satisfies every constraint, so b.y is a bound from below; no upper bound is "
                                              "established (see \"why no certificate\" below)"
                           : short_certificate ? "NOT solved to the requested tolerance: the certificate holds, and its upper bound is not within the gap asked "
                                                 "(see below)"
                                    : converged || offered_and_refused ? "the iteration converged but the high-precision checks FAILED"
                                                : "NOT converged to the requested tolerance");
    // (the bound from below rounded downwards in its last digit, the upper bound upwards)
    printf("  bound: b.y                         = %s\n", mp_str_down(dobj, 40).c_str());
    const std::string entry = st_stage ? "[" + st_stage->name + "]" : "the last entry of --work";
    Mp room = abs(dobj) + abs(dobj);   // what the gap asked leaves, in units of the objective
    if (room < Mp(1)) room = Mp(1);
    room *= Mp(A.gap);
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
      // ---- what the certificate established ----
      if (cert.flat) {
        printf("  upper bound on the optimum         = %s\n", mp_str_up(pobj, 40).c_str());
        printf("  relative gap 0: the objective does not depend on y%s, so every point that satisfies the constraints is optimal;\n"
               "    no multipliers are needed\n", P.n_full ? " once the equalities are imposed" : "");
      } else if (cert.ok && feasible) {
        printf("  upper bound on the optimum         = %s\n", mp_str_up(pobj, 40).c_str());
        printf("  relative gap %s  (in units of the objective: %s the complementarity xh.s of the certifying multipliers, %s for eta\n"
               "    and for rounding)\n", mp_str(gap, 4).c_str(), mp_str(slack_term, 3).c_str(), mp_str(resid_term, 3).c_str());
      } else if (cert.ok) {
        // (the bound of the theorem is a statement about a feasible y: none is made here)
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
        // (one line with the numbers of the certificate, which the docs, the examples and tests/run.py quote)
        if (cert.evaluated && mpfr_number_p(cert.eta.v)) {
          printf("  certificate at %ld bits: eta = %s (limit %.1f), lam = %s, sigma = %s, |e| = %s, %d correction solve%s (%.2f s)\n", A.prec,
                 mp_str(cert.eta, 3).c_str(), CERT_ETA_MAX, mp_str(cert.lam, 3).c_str(), mp_str(cert.sigma, 3).c_str(), mp_str(cert.e_all, 3).c_str(),
                 cert.solves, cert.solves == 1 ? "" : "s", cert.seconds);
          if (cert.weighted)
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
    if (!solved && flat.found) {
      second::first.flat = true;
      printf("  the feasible set has no interior, which the iteration needs: %s\n", flat.sentence.c_str());
    }
    if (certificate_rule && !solved && !cert.flat) {
      // ---- no certificate: why (one line in every case), and what would help where the numbers of the run say it ----
      const bool at_end = cert.slack0 < room;   // complementarity alone is within the gap asked
      // the entry that would take a path further: more bits than the last, by one and a half times what the complementarity
      // still has to come down, and multiprecision throughout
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
      // (said where |y| has grown by eight orders of magnitude from the start of the path: the objective may be unbounded)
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
          std::string work;
          if (res.status == 1) printf("    The last entry of --work ended at its iteration limit: a larger --maxit lets it go on.\n");
          else if (longer_ladder(slack_term, &work))
            printf("    The last entry of --work (%s) came to the end of its digits there.  An entry with more digits, which factorises in its own\n"
                   "    arithmetic, takes the path further: %s\n", ladder.back().c_str(), work.c_str());
        } else if (cert.bound_allow > room * Mp(0.25)) {
          // The allowance misses the gap: its largest part, with its hint (the objective or the rows from the reader: --prec; the
          // rows of the change of variables: --ortho gs after exact products, --prec after Gram-Schmidt).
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
        // (rho of 1 to six digits: a direction along which the objective does not change, an optimum that is not attained,
        // or an optimum on a very long face)
        const bool rho_one = res.rho >= 1.0 && res.rho < 1.000001;
        printf("  why no certificate: eta = %s, where the certificate needs at most %.1f.  The multipliers %s miss their equation by\n"
               "    |e| = %s, and the smallest eigenvalue of one of them is only lam = %s (%s).\n",
               mp_str(cert.eta, 3).c_str(), CERT_ETA_MAX, cert.solves ? "of the iteration, once corrected," : "of the iteration", mp_str(cert.e_all, 3).c_str(),
               mp_str(cert.lam, 3).c_str(), cert.lam_block >= 0 ? place(cert.lam_block).c_str() : "no block");
        if (by_obj) {
          const long prec = prec_for_eta();
          printf("    What they miss is what the objective vector can differ by from the objective of the file, %s of its length: its numbers were\n"
                 "    reduced through %s in rounded numbers, and what is left of them after the cancellation is known to that only.\n    ",
                 mp_str(cert.e_obj, 3).c_str(), A.cone.empty() ? "the normalisation of the matrix file" : "the equalities");
          if (prec <= pmp::PREC_MAX) printf("A higher --prec holds more of them: --prec %ld\n", prec);
          else printf("That would take more than the largest --prec (%ld bits).\n", pmp::PREC_MAX);
        } else if (by_rounding && at_end && !extensions_refused) {
          const long prec = prec_for_eta();
          printf("    What they miss is the rounding of its own evaluation at --prec %ld, against multipliers that small.  ", A.prec);
          if (prec <= pmp::PREC_MAX) printf("A higher --prec makes it smaller: --prec %ld\n", prec);
          else printf("That would take more than the largest --prec (%ld bits).\n", pmp::PREC_MAX);
        } else if (by_reader && at_end && !extensions_refused) {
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
    if (!certificate_rule && !solved && feasible && nxbad == 0 && nxundecided == 0 && !gap_ok && mpfr_number_p(resid_term.v) && mpfr_number_p(slack_term.v)) {
      // A longer ladder is advised in one case only: complementarity within the gap and the multipliers within --feas, the
      // gap missed by its residual term (advised more widely, it would rarely help).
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
        // The residual term must shrink by 2^shrink; the rounding that feeds it can grow along the path as the residual falls,
        // hence one and a half times shrink on top of the bits of the last entry.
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
      // The rows held are those of the file to 2^-ROW_BITS of each (src/ortho_modular.hpp): a slack differs by up to that
      // times sqrt(n) |yt|, a factor that the rule on the tolerances (pmp::OrthoChoice) cannot know in advance.
      const double used = 0.5 * std::log2((double)n) + (double)mpfr_get_exp(ynorm.v);
      const double asked = -std::log2(certificate_rule ? A.gap : std::min(A.gap, A.feas));
      if (used + asked > (double)ortho_modular::ROW_BITS - 8)
        printf("  NOTE: with the exact products of the change of variables the solver holds its rows to 2^-%d, so with a solution\n"
               "    of this size its slacks are those of the file to 2^%.0f only, which is not well below the tolerance asked for\n"
               "    (2^-%.0f).  The check against the file above does not depend on this; --ortho gs has no such limit.\n",
               (int)ortho_modular::ROW_BITS, used - (double)ortho_modular::ROW_BITS, asked);
    }
    printf("  %d path iterations; solve %.2f s + checks %.2f s\n", total_iters, Ts - To, Te - Ts);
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

    // ---- out.txt, in the directory of --out and in the folder of --outDir: what this run has established ----
    // SDPB's words for an optimum only for a certified result; an upper bound only where one is established (docs/OUTPUT.md).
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
    if (outcome.upper) ++second::first.bounded;   // for at_exit: an upper bound that is established is not put at risk by a second attempt
    // The folder of --outDir first: it can still end the run (exit status 1 or 5), and an out.txt, which scripts read, comes
    // after everything that can end the run otherwise.  If a file of --out cannot be written, the folder's out.txt is emptied.
    // (with a certificate the residual that is written is that of the certifying multipliers, of which pobj is the bound; an objective that
    // is constant where the equalities hold has the multipliers zero, next to those of the pairs of rows: those of its path belong to no objective)
    if (certified && cert.flat) std::fill(st.x.begin(), st.x.end(), Mp(0));
    if (const int status = A.sdpb.write(A.pmp, A.prec, outcome, pobj, dobj, gap, certificate_rule && cert.ok ? cert.e_all : rnorm, res.derr, yfile, P, st.x, beta)) {
      // (without a folder: a sample scaling that is not positive, which Folder::write tests in every run)
      if (!A.out.empty())
        fprintf(stderr, "Nothing is written into the directory of --out%s: its out.txt says how a run ended, and this run ends with exit status %d.\n",
                A.sdpb.active ? " either" : "", status);
      second::first.folder = true;   // for at_exit: the net does not follow this end, which no reading of the metric changes
      return status;
    }
    if (!A.out.empty() && !write_out(oi, ob.label, outcome, pobj, dobj, gap, certificate_rule && cert.ok ? cert.e_all : rnorm, res.derr, Te - To, yfile)) {
      A.sdpb.withdraw();
      return 5;
    }
    // (named only when everything is written, so that the line stands for a folder whose out.txt has its text)
    if (A.sdpb.active)
      printf("  wrote %s: the output folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json%s%s)\n", A.sdpb.folder.c_str(),
             A.sdpb.list.empty() ? "" : " and the files of --writeSolution ", A.sdpb.list.c_str());
    if (leads && certified && !A.save_start.empty()) {   // --save-start: held until the end of the run
      lead_certified = true;
      start_path = path_to_save(beta, path_steps, resuming ? resumed_at : -1);
      if (centred_here) {
        start_point = warm.y;
        start_point_is = oi == 0 ? "the centred point of the first objective" : text_of("the centred point of objective %zu, the first that depends on y", oi + 1);
      } else {
        start_point.clear();   // (the first iterate that is inside every constraint at --prec bits, whatever the entry's arithmetic made of it)
        std::vector<Mp> c;
        for (size_t i = 0; start_point.empty() && stage(0).next_inside(i, c);)
          if (depth_at_prec(c) > Mp(0)) start_point = c;
        start_point_is = attempt == DIRECT || (attempt == FULL && !A.center) ? "a point of the path, inside every constraint: this run needed no centring" : "a point of the path, inside every constraint";
        if (start_point.empty()) {
          start_point = st.y;
          start_point_is = "the solution of this run, which satisfies every constraint";
        }
      }
    }
  }
  if (!A.save_start.empty()) {
    const bool every = n_fail == 0 && n_certified == (int)objs.size();
    if (lead == objs.size()) printf("  --save-start: nothing is written: the objective does not depend on y\n");
    else if (!every || !lead_certified) printf("  --save-start: nothing is written, since not every objective is certified: %s stays as it is\n", A.save_start.c_str());
    else {
      save_path(start_path, lead == 0 ? "the first objective" : text_of("objective %zu, the first that depends on y", lead + 1));
      save_start(start_point, "centred_y.txt", start_point_is);
    }
  }
  const double T4 = omp_get_wtime();
  printf("\ntime: read %.1f + precondition %.1f + %zu objective(s) %.1f = %.1f s\n", T1 - T0, T2 - T1, objs.size(), T4 - T3,
         T4 - T0);
  stages.clear();
  if (flat.file) flat.file->close_();
  second::first.objectives = (long)objs.size();   // for at_exit: set once every objective has been through its solve
  second::first.failed = (long)n_fail;            // for the NOTE of the net
  // SCONE_KEEP_FAULT=1 (docs/DEVELOPING.md): for the tests of the second attempt, on files that are solved.
  if (ortho.fault == pmp::OrthoChoice::fault_exit && P.ortho.beyond && n_fail == 0) {
    printf("NOTE: SCONE_KEEP_FAULT=1: this attempt has kept the exact products of the change of variables beyond their first limit, and it ends with exit "
           "status 1 where it would have ended with exit status 0.\n");
    return 1;
  }
  // The last line of a run whose every objective is certified (exit status 0); the other ends keep their own words.
  if (n_fail == 0 && n_certified == (int)objs.size()) printf("verdict: optimal, certified\n");
  return n_fail == 0 ? 0 : 1;
}

// SCONE_ONE_ATTEMPT is read here only; an empty value is no setting.
int main(int argc, char** argv) {
#if defined(__APPLE__)
  // LLVM's OpenMP library notes every process that uses it in the file /tmp/__KMP_REGISTERED_LIB_<process number>, and takes the file away
  // at the end.  One that is here before this process has called the library is a left-over of a dead process that had the same number.
  // Where that one was killed at its very start the file can be empty or cut, and the library would end this process at the first call,
  // with a bus error or with "OMP: Error #15".
  char left_over[64];
  snprintf(left_over, sizeof left_over, "/tmp/__KMP_REGISTERED_LIB_%d", (int)getpid());
  unlink(left_over);
#endif
  if (const char* value = getenv("SCONE_ONE_ATTEMPT")) one_attempt = *value ? value : nullptr;
  second::start(argv);
  second::first.status = attempt(argc, argv);
  return second::first.status;
}
