// The output folder of SDPB, written by scone for a matrix file (--pmp with --outDir, --writeSolution).
//
// Someone whose scripts call pmp2sdp and sdpb on a matrix file and then read SDPB's output folder can call
// scone on the same file and read this folder with the same scripts: the same file names, the same layout,
// the same variables and signs, the same notation of the numbers.  What SDPB writes is taken from its source
// (commit 72ad4d8b, version 3.0.0-90; the files concerned are the same in 3.1.0) and from folders
// that it wrote; tests/run.py compares every file below with such folders (tests/data/sdpb_ref).
//
//   out.txt                        seven lines "key = value;"                                        always
//   iterations.json                one record per Newton iteration                                   always
//   c_minus_By/c_minus_By.json     every block of the file at the solution                           always
//   y.txt                          the free variables y                                              y
//   z.txt                          all the variables z of the file                                   z
//   x_<j>.txt                      the multiplier of block j of the file, as a vector                x
//   X_matrix_<2j>.txt              the same as a matrix                                              X
//   Y_matrix_<2j>.txt              block j of the file at the solution, as a matrix                  Y
//
// (last column: the letter of --writeSolution that asks for the file; the list is SDPB's, default x,y.)
//
// out.txt says whose folder it is.  As SDPB does when it has read its command line (SDPB_Parameters.cxx), the
// directory is made and its out.txt emptied before the matrix file is opened (Folder::start), and the seven
// lines are written last, when every other file is there (Folder::write).  So an out.txt with text is that of
// this run and stands for a complete folder, and an empty one says that the run did not get that far: the file
// was refused, the run was stopped, or it is still going.  The out.txt of an earlier run does not outlive a run
// that names the folder and whose command line is accepted, unless the program may not open it for writing or may
// not look into its folder: it then stays as it is, and the run ends with exit status 5 and a line that names the
// file or the folder (at its start; for the folder of a label that is closed altogether, when the solve of that
// objective starts).  The same holds when a file of the result cannot be written, or when the folder cannot
// be given for the file (a sample scaling that is not positive, and the two other cases of Folder::write): the
// run ends with exit status 5 or 1 and its out.txt is empty.  With --out next to --outDir the folder is written
// first and the two files of --out after it, y.txt before out.txt; an out.txt that is cut short is emptied again
// (put_last), and so is the out.txt of the folder when a file of --out cannot be written (Folder::withdraw).
// When the run starts, both places are prepared and the out.txt of both emptied before the run ends for either (the
// driver, with Folder::start and forget_earlier_out).  So no out.txt that the program can write, in either place, has
// text after a run that was to write it and did not write everything it was asked for.  (A run with --dump-rows writes
// into neither place and one with --eval-y not into the directory of --out: they leave them alone.  With --objectives
// the folders are those of the labels that objective_labels reads.)
// With a native file no folder is written and nothing is made, but the run names the DIR of --outDir: an out.txt with
// text that is there, or in the folder of a label, is emptied when the run starts (Folder::start), so that the words
// of a run on a matrix file do not stand in DIR after it.  One that may not be opened for writing ends the run at its
// start with exit status 5 and its name; one in a folder that is closed altogether is not seen, and stays.
//
// out.txt says what was established, and no more (Outcome and the namespace `reason` below; the same words and
// the same rule for the out.txt of --out, which the driver writes).  SDPB's words for an optimum stand in
// terminateReason only when the run ends as solved under the rule of the certificate.  primalObjective is a
// number only where it is an upper bound on the optimum that the run has proved (or the estimate with which a
// run under --gap-rule distance ends as solved, and the words say so); where no upper bound is established it
// is "inf", and so is dualityGap.  dualObjective is always the objective of the file at the y that is written, less
// what the evaluation of that objective leaves open (the rounding of its products, and what the reader knows of an
// objective that it has reduced): where y satisfies every constraint it is a bound from below on the optimum.  The
// last digit of primalObjective is rounded upwards and that of dualObjective downwards.
//
// The variables.  The file has variables z_0 ... z_N, an objective a.z, a normalization n.z = 1 and blocks
// M_j(z) = sum_k z_k M_jk that must be positive semidefinite.  pmp2sdp removes the variable with the largest
// |n_k|, the first one among equals; so does the reader of src/pmp.hpp (HiProblem::inorm).  y is z without
// that component, z_i = (1 - sum_{k != i} n_k z_k) / n_i, and the solver maximises b0 + b.y.
//
// Where the numbers come from.  y is the solver's final point in the variables of the file, at --prec bits.
// z and the blocks M_j(z) are those of the final check (pmp::verify), which reads the file again and
// evaluates every block from the file's own numbers at --prec bits: nothing of the iteration enters them,
// and the matrices in c_minus_By are the ones that the report has judged ("0 of N blocks violated").
//
//   c_minus_By[j]   the entries of s_j M_j(z) in the order (0,0), (0,1), (1,1), (0,2), (1,2), (2,2), ...: the
//                   upper triangle column by column, which for a symmetric matrix is the lower triangle row
//                   by row, the packed order of this program (pk in src/smallmat.hpp).  No factor 2 off the
//                   diagonal.  All the blocks of the file, in the order of the file, also those that do not
//                   depend on y (which the solver drops when it reads the file).
//   s_j             the "sample scaling" of the block, by pmp2sdp's rules for a block of constants
//                   (sample_scaling below).  It is 1 unless the block has a prefactor other than 1.
//   x_<j>           with L_j the multiplier of block j, b_n + sum_j <L_j, dM_j/dy_n> = 0 for every free
//                   variable n:  x[r,r] = L_j[r][r] / s_j,  x[r,c] = 2 L_j[r][c] / s_j,  in the order above.
//   X, Y            X_matrix_<2j> = L_j and Y_matrix_<2j> = M_j(z), row by row.  (SDPB: X = (beta^2 / s_j) L_j
//                   and Y = (s_j / beta^2) M_j with beta the sampled bilinear basis of the block, and
//                   beta^2 = s_j unless the block gives a basis or a reduced scaling of its own.  A file with
//                   such a key is not served: SDPB 3.0.0-90 itself carries two of them over to the blocks
//                   that follow.)
//
// The multiplier of a block of the file.  The solver holds block j as D_j M_j D_j, D_j the diagonal congruence
// of pmp::precondition (HiProblem::dscale), its equation is A^T x + b^ = 0 with b^ the objective in its
// variables divided by its length beta, and the packed x of a block holds a symmetric matrix Xs_j.  Hence
//     L_j = beta D_j Xs_j D_j,      sum_j <L_j, dM_j/dy_n> + b_n = beta (R^T r)_n,
// r the residual that the report gives and R the triangular matrix of the change of variables; L_j = 0 for a
// block that the reader dropped.  (Checked by tests/run.py: the equation, from the files that are written.)
//
// Blocks that the reader read as an equality.  Two opposite 1 x 1 blocks, v.z >= 0 and -t v.z >= 0, are an
// equality, which the reader eliminates with one variable of the file for each (src/cone.hpp, pmp::read): the
// solver holds neither block.  Their multipliers l1, l2 >= 0 enter the equation above only through
// nu = l1 - t l2, the multiplier of the equality, and nu follows from the equation for the eliminated variables,
//     b_n + sum over the other blocks of <L_j, dM_j/dy_n> + sum over the pairs of nu_i v_i[n] = 0,
// a linear system with as many equations as variables were eliminated (pair_multipliers below).  The files then
// give l1 = nu, l2 = 0 where nu > 0 and l1 = 0, l2 = -nu / t otherwise.
//
// The notation of a number is SDPB's (number() below): its readers in the Wolfram Language apply ToExpression
// to the lines of y.txt and z.txt, which takes 5.99e-01 for an expression in the symbol e and 0.599 for a number.
//
// What is not SDPB's: see the README, "Using scone in place of SDPB".
#pragma once
#include <fcntl.h>
#include <omp.h>
#include <sys/stat.h>
#include <unistd.h>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <utility>
#include <vector>
#include "ipm.hpp"
#include "pmp.hpp"

namespace sdpb_out {

// ---- numbers -------------------------------------------------------------------------------------------
// SDPB prints every number through a C++ stream in the default floating format (set_stream_precision.hxx):
// with P1 = ceil(b log10 2) + 1 significant digits in out.txt, c_minus_By.json and iterations.json, and with
// P1 - 1 in the files of --writeSolution; b is its precision in bits, here --prec.
inline int digits_of(long prec) { return (int)std::ceil((double)prec * std::log10(2.0)) + 1; }

// v with `digits` significant digits, as that format writes it: 0 is "0"; otherwise the digits without the
// zeros at their end and, with X the decimal exponent (|v| = d.ddd x 10^X), plain notation if -4 <= X < digits
// (0.000123, 12345678.91, 1000) and d.ddd, "e", the sign of X and at least two digits of |X| otherwise
// (6.46e-15, 1.15e-104, 1e+300); "-" in front of a negative number, nothing in front of a positive one.
// plain: the count that decides between the two notations, if it is not `digits` (see the doubles below).
// towards: how the last digit is rounded.  To nearest for every number but the two bounds of out.txt: the upper
// bound is rounded upwards and the bound from below downwards, so that the digits that are written are bounds too.
inline std::string number(mpfr_srcptr v, int digits, int plain = 0, mpfr_rnd_t towards = MPFR_RNDN) {
  if (mpfr_nan_p(v)) return "nan";
  if (mpfr_inf_p(v)) return mpfr_sgn(v) < 0 ? "-inf" : "inf";
  if (mpfr_zero_p(v)) return "0";
  mpfr_exp_t e10;
  char* text = mpfr_get_str(nullptr, &e10, 10, (size_t)std::max(digits, 2), v, towards);   // 0.d1 d2 ... x 10^e10
  std::string d = text;
  mpfr_free_str(text);
  const bool negative = d[0] == '-';
  if (negative) d.erase(0, 1);
  while (d.size() > 1 && d.back() == '0') d.pop_back();
  const long X = (long)e10 - 1;
  std::string out = negative ? "-" : "";
  if (X >= -4 && X < (long)(plain > 0 ? plain : digits)) {
    if (X < 0) out += "0." + std::string((size_t)(-X - 1), '0') + d;
    else if ((long)d.size() <= X + 1) out += d + std::string((size_t)(X + 1) - d.size(), '0');
    else out += d.substr(0, (size_t)X + 1) + "." + d.substr((size_t)X + 1);
  } else {
    char exponent[32];
    snprintf(exponent, sizeof exponent, "e%c%02ld", X < 0 ? '-' : '+', labs(X));
    out += d.substr(0, 1) + (d.size() > 1 ? "." + d.substr(1) : "") + exponent;
  }
  return out;
}
inline std::string number(const Mp& v, int digits) { return number(v.v, digits); }
inline std::string number_up(const Mp& v, int digits) { return number(v.v, digits, 0, MPFR_RNDU); }
inline std::string number_down(const Mp& v, int digits) { return number(v.v, digits, 0, MPFR_RNDD); }
// A double of the iteration: in the notation of a stream that prints 17 digits, with as few of them as give
// the same double back.  More digits would be those of its binary expansion, not of the quantity.
inline std::string number(double v) {
  mpfr_t t;
  mpfr_init2(t, 53);
  mpfr_set_d(t, v, MPFR_RNDN);
  std::string s;
  for (int digits = 2; digits <= 17; ++digits) {   // (MPFR writes two digits or more)
    s = number(t, digits, 17);
    if (!std::isfinite(v) || strtod(s.c_str(), nullptr) == v) break;
  }
  mpfr_clear(t);
  return s;
}

// ---- files and directories -------------------------------------------------------------------------------
// A file or a directory that cannot be written is said on standard error, with the reason, and ends the run
// with exit status 5, as for --out.

// A file that could not be written: its name, the reason (errno), and whether it was the file itself that
// could not be made or its content that could not be written.
struct Unwritten {
  std::string path;
  int reason = 0;
  bool content = false;
  void say() const {
    if (content) fprintf(stderr, "%s: the file could not be written: %s\n", path.c_str(), strerror(reason));
    else fprintf(stderr, "%s: %s\n", path.c_str(), strerror(reason));
  }
};
// `text` becomes the content of the file `path`.  false, with *why filled in and nothing printed, if it does
// not (the files of the blocks are written by several threads, which report through this).
inline bool put(const std::string& path, const std::string& text, Unwritten* why) {
  FILE* f = fopen(path.c_str(), "w");
  if (!f) { *why = Unwritten{path, errno, false}; return false; }
  const bool written = fwrite(text.data(), 1, text.size(), f) == text.size();
  const int saved = errno;
  if (fclose(f) != 0 || !written) { *why = Unwritten{path, written ? errno : saved, true}; return false; }
  return true;
}
inline bool put(const std::string& path, const std::string& text) {
  Unwritten why;
  if (put(path, text, &why)) return true;
  why.say();
  return false;
}
// The text of an out.txt, which is the last file that is written into its directory.  A script reads the first line
// of out.txt to learn how the run ended, so the words of a result must not stand there after a run that ends because
// a file could not be written: if the text is not written whole (a full disk can cut it off after its first line),
// the file is emptied again, which needs no room.  false, with one line printed, if the text is not there.
inline bool put_last(const std::string& path, const std::string& text) {
  if (put(path, text)) return true;
  Unwritten unsaid;
  put(path, "", &unsaid);
  return false;
}
// the directory and those above it, as far as they are missing (SDPB: create_directories)
inline bool make_directories(const std::string& path) {
  for (size_t at = 1; at <= path.size(); ++at) {
    if (at < path.size() && path[at] != '/') continue;
    const std::string part = path.substr(0, at);
    if (mkdir(part.c_str(), 0755) != 0 && errno != EEXIST) { fprintf(stderr, "%s: %s\n", part.c_str(), strerror(errno)); return false; }
  }
  struct stat st;
  if (stat(path.c_str(), &st) != 0 || !S_ISDIR(st.st_mode)) { fprintf(stderr, "%s: not a directory\n", path.c_str()); return false; }
  return true;
}
// Do two names of the command line mean one directory?  By the file system if both exist, by their text
// (without doubled and final slashes and a leading "./") otherwise.
inline bool same_directory(const std::string& a, const std::string& b) {
  struct stat sa, sb;
  if (stat(a.c_str(), &sa) == 0 && stat(b.c_str(), &sb) == 0) return sa.st_dev == sb.st_dev && sa.st_ino == sb.st_ino;
  auto plain = [](const std::string& p) {
    std::string q;
    for (const char ch : p)
      if (!(ch == '/' && !q.empty() && q.back() == '/')) q += ch;
    while (q.size() > 1 && q.back() == '/') q.pop_back();
    while (q.rfind("./", 0) == 0) q.erase(0, 2);
    return q;
  };
  return plain(a) == plain(b);
}
// The labels of an objectives file (--objectives), each the name of the folder DIR/<label> of an objective, by
// the rules of read_objectives in src/main.cpp: the text of a line before its first colon, without the blanks
// around it, or obj<k> for the k-th objective (from 0) if the line has no label; empty lines and lines that
// start with # are no objectives.  Read here before the problem is, without a word and without ending the
// program: the scan stops at the first line that read_objectives will refuse for its label or for a control
// character (a label with a '/' in it, "." and ".." name no folder below DIR, and none is touched for them),
// and a file that cannot be opened has no labels.
inline std::vector<std::string> objective_labels(const std::string& path) {
  std::vector<std::string> labels;
  std::ifstream f(path);
  std::string line;
  while (f && std::getline(f, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    for (const unsigned char ch : line)
      if ((ch < 0x20 && ch != '\t') || ch == 0x7f) return labels;
    const size_t a = line.find_first_not_of(" \t");
    if (a == std::string::npos || line[a] == '#') continue;
    const size_t colon = line.find(':');
    std::string label = colon == std::string::npos ? "" : line.substr(a, colon - a);
    while (!label.empty() && (label.back() == ' ' || label.back() == '\t')) label.pop_back();
    if (label.empty()) label = "obj" + std::to_string(labels.size());
    if (label.find('/') != std::string::npos || label == "." || label == "..") return labels;
    labels.push_back(label);
  }
  return labels;
}

// ---- the sample scaling of a block -------------------------------------------------------------------------
// The text of a JSON value of the matrix file, as the reader kept it (pmp::RawBlock::keys), read here without
// ending the program on what is not expected: every function says false instead.
struct Text {
  const char *p, *e;
  explicit Text(const std::string& s) : p(s.data()), e(s.data() + s.size()) {}
  void blanks() { while (p < e && (unsigned char)*p <= ' ') ++p; }
  bool take(char ch) {
    blanks();
    if (p >= e || *p != ch) return false;
    ++p;
    return true;
  }
  bool at_end() { blanks(); return p == e; }
  // a string without escapes, or a number that is not in quotes (the reader of the blocks takes both)
  bool word(std::string& out) {
    blanks();
    out.clear();
    if (p < e && *p == '"') {
      const char* a = ++p;
      while (p < e && *p != '"') {
        if (*p == '\\') return false;
        ++p;
      }
      if (p >= e) return false;
      out.assign(a, (size_t)(p - a));
      ++p;
      return true;
    }
    const char* a = p;
    while (p < e && (isdigit((unsigned char)*p) || *p == '+' || *p == '-' || *p == '.' || *p == 'e' || *p == 'E')) ++p;
    out.assign(a, (size_t)(p - a));
    return p > a;
  }
  bool value(Mp& x) {   // a decimal number, rounded to the precision of x
    std::string w;
    if (!word(w) || w.empty()) return false;
    for (const char ch : w)
      if (!(isdigit((unsigned char)ch) || ch == '+' || ch == '-' || ch == '.' || ch == 'e' || ch == 'E')) return false;
    char* end;
    mpfr_strtofr(x.v, w.c_str(), &end, 10, MPFR_RNDN);
    return *end == '\0' && mpfr_number_p(x.v) != 0;
  }
  bool values(std::vector<Mp>& out) {   // an array of numbers
    out.clear();
    if (!take('[')) return false;
    if (take(']')) return true;
    for (;;) {
      out.emplace_back();
      if (!value(out.back())) return false;
      if (take(',')) continue;
      return take(']');
    }
  }
  bool skip() {   // any value
    blanks();
    if (p >= e) return false;
    if (*p == '"') { std::string w; return word(w); }
    if (*p != '{' && *p != '[') {
      const char* a = p;
      while (p < e && *p != ',' && *p != '}' && *p != ']' && (unsigned char)*p > ' ') ++p;
      return p > a;
    }
    long depth = 0;
    while (p < e) {
      if (*p == '"') {
        std::string w;
        if (!word(w)) return false;
        continue;
      }
      if (*p == '{' || *p == '[') ++depth;
      else if ((*p == '}' || *p == ']') && --depth == 0) { ++p; return true; }
      ++p;
    }
    return false;
  }
};

// A prefactor {"base": b, "constant": c, "poles": [p, ...]} at the point x: c b^x / prod_p (x - p), as SDPB
// evaluates it for the sample scalings (Damped_Rational.hxx, sample_scalings.cxx): a factor x - p below
// 1e-16 in size is replaced by 1e-16, and a prefactor that does not give its constant or its base has zero
// there, which is how SDPB's parser starts them (Json_Damped_Rational_Parser.hxx).  A key that SDPB does
// not know (it refuses the file) is passed over.
inline bool prefactor_at(const std::string& text, const Mp& x, Mp& value) {
  Text t(text);
  Mp constant(0), base(0);
  std::vector<Mp> poles;
  if (!t.take('{')) return false;
  if (!t.take('}')) {
    for (;;) {
      std::string key;
      if (!t.word(key) || !t.take(':')) return false;
      const bool read = key == "constant" ? t.value(constant) : key == "base" ? t.value(base) : key == "poles" ? t.values(poles) : t.skip();
      if (!read) return false;
      if (t.take(',')) continue;
      if (!t.take('}')) return false;
      break;
    }
  }
  if (!t.at_end()) return false;
  Mp numerator, denominator(1), nearest;
  mpfr_pow(numerator.v, base.v, x.v, MPFR_RNDN);   // (b^0 = 1, also for b = 0)
  numerator *= constant;
  mpfr_set_str(nearest.v, "1e-16", 10, MPFR_RNDN);
  for (const Mp& pole : poles) {
    Mp delta = x - pole;
    if (abs(delta) < nearest) delta = nearest;
    denominator *= delta;
  }
  value = numerator / denominator;
  return true;
}

// The sample scaling s_j of a block of constants, by the rules of pmp2sdp (Polynomial_Vector_Matrix.cxx,
// sample_points.cxx, sample_scalings.cxx): the number "sampleScalings"[0] if the block has that key;
// otherwise its prefactor (key "prefactor" or "DampedRational") at the sample point, which is
// "samplePoints"[0] if the block has that key and 0 otherwise; 1 if the block has no prefactor either.
// Measured on SDPB's folders: 3, 0.5 and 7 for the three spellings (tests/data/sdpb_ref/tiny_scaled).  The
// matrix files of bootstrap problems that were at hand have the prefactor 1 and none of the other keys.
// A key that is given twice counts as it stands last, as in SDPB's parser.
// basis: a key of the block that enters X and Y and nothing else (see the top of this file), if it has one.
// false, with the reason in *why, if the keys cannot be read or the scaling is not a positive number: SDPB
// imposes s_j M_j >= 0, which is the constraint that scone has solved only for s_j > 0.  "Not a positive number"
// is: a number below zero; zero; a key ("sampleScalings", "samplePoints", the prefactor) whose text cannot be
// read as numbers.  In each of these the run cannot say that it solved the constraint of the file as SDPB reads it.
inline bool sample_scaling(const pmp::Evaluated::Block& block, Mp& s, std::string* basis, std::string* why) {
  const std::string *prefactor = nullptr, *points = nullptr, *scalings = nullptr;
  basis->clear();
  for (const std::pair<std::string, std::string>& kv : block.keys) {
    if (kv.first == "prefactor" || kv.first == "DampedRational") prefactor = &kv.second;
    else if (kv.first == "samplePoints") points = &kv.second;
    else if (kv.first == "sampleScalings") scalings = &kv.second;
    else if (kv.first == "reducedPrefactor" || kv.first == "reducedSampleScalings" || kv.first == "bilinearBasis" || kv.first == "bilinearBasis_0" ||
             kv.first == "bilinearBasis_1")
      *basis = kv.first;
  }
  std::vector<Mp> list;
  Mp x(0);
  if (points) {
    Text t(*points);
    if (!t.values(list) || !t.at_end() || list.empty()) { *why = "its key \"samplePoints\" is not a list of numbers with a first entry"; return false; }
    x = list[0];
  }
  if (scalings) {
    Text t(*scalings);
    if (!t.values(list) || !t.at_end() || list.empty()) { *why = "its key \"sampleScalings\" is not a list of numbers with a first entry"; return false; }
    s = list[0];
  } else if (prefactor) {
    if (!prefactor_at(*prefactor, x, s)) { *why = "its prefactor is not of the form {\"base\": ..., \"constant\": ..., \"poles\": [...]}"; return false; }
  } else s = Mp(1);
  if (!(mpfr_number_p(s.v) && mpfr_sgn(s.v) > 0)) {
    *why = "its sample scaling (the prefactor at the sample point, or \"sampleScalings\") is " + number(s, 6) + ", not a positive number: SDPB imposes "
           "the block times this factor, which is not the constraint that was solved here";
    return false;
  }
  return true;
}

// ---- what an out.txt says -----------------------------------------------------------------------------------
// The first four lines of an out.txt, for the folder of --outDir (Folder::write) and for the out.txt of --out (the
// driver): the words of terminateReason, and whether the run has an upper bound on the optimum to give.
//   upper true    primalObjective is that upper bound and dualityGap is SDPB's formula on the two objectives,
//                 |primal - dual| / max(|primal| + |dual|, 1);
//   upper false   no upper bound is established: primalObjective and dualityGap are written as "inf".
// dualObjective is the objective of the file at the y that is written, less what its evaluation leaves open, in every
// case; it is a bound from below on the optimum exactly when that y satisfies every constraint, which the words say.
struct Outcome {
  const char* reason;
  bool upper;
};
// The words.  The first are SDPB's for an optimum, and a script that looks for them finds them only after a run
// that ends as solved under the rule of the certificate (exit status 0 for that objective).  None of the others
// contains them.
namespace reason {
// y satisfies every constraint of the file, the certificate holds and its upper bound is within the gap asked; or
// the objective does not depend on y; or the equalities fix every variable and the value there is known to the gap
const char* const optimal = "found primal-dual optimal solution";
// y satisfies every constraint and an upper bound is proved, but the two are further apart than the gap asked
const char* const short_of_gap = "not converged: the bounds are proved, the gap is not reached";
// the same bounds, within the gap, at a point that the solver's own evaluation of the constraints does not confirm
const char* const unconfirmed = "not converged: the bounds are proved, the point is not confirmed by the solver's own check";
// y satisfies every constraint, so dualObjective is a bound from below; nothing bounds the optimum from above
const char* const no_certificate = "not converged: no certificate, no upper bound is established";
// a constraint is violated at y, or the precision does not decide it: dualObjective is not a bound either
const char* const not_feasible = "not converged: y is not shown to satisfy the constraints";
// --gap-rule distance, a run that ends as solved by that rule (exit status 0): primalObjective is its estimate
const char* const estimate = "solved by the estimate of --gap-rule distance, not certified";
// the same rule with the diameter of the feasible set in the place of the estimated distance
const char* const diameter = "solved by --gap-rule distance with the diameter of the feasible set, not certified";
// --gap-rule distance, a run that does not end as solved, at a y that satisfies every constraint
const char* const no_estimate = "not converged under --gap-rule distance: no upper bound is established";
}  // namespace reason

// The out.txt of an earlier run in the directory `dir` of --out, or with an objectives file in the folders
// dir/<label> of its labels, is emptied: a run that ends before it has a result (a file that is refused or found
// infeasible while it is read, a run that is stopped) then leaves no out.txt that says "found primal-dual optimal
// solution" for it.  Nothing is made that is not there.  0, or the exit status with which the run ends (5), with one
// line for every out.txt that could not be emptied: the others are emptied all the same.  (Folder::start does the
// same with the DIR of --outDir when the input is a native file, for which no folder is written.)
//   dir_said   the test of `dir` has failed and printed its line (the driver): the out.txt of `dir` itself is emptied
//              if it can be, and no second line is printed if it cannot
inline int forget_earlier_out(const std::string& dir, const std::string& objectives, bool dir_said) {
  std::vector<std::string> folders{dir};
  if (!objectives.empty())
    for (const std::string& label : objective_labels(objectives)) folders.push_back(dir + "/" + label);
  int status = 0;
  for (size_t i = 0; i < folders.size(); ++i) {
    const std::string old = folders[i] + "/out.txt";
    struct stat st;
    if (stat(old.c_str(), &st) != 0 || !S_ISREG(st.st_mode) || st.st_size == 0) continue;
    Unwritten why;
    if (put(old, "", &why)) continue;
    if (!(i == 0 && dir_said)) why.say();
    status = 5;
  }
  return status;
}

// The multipliers of the blocks that the reader read as equalities (see the top of this file).
//   pairs      the two blocks of each pair, by their numbers in the file
//   at         the file at the final y; at.columns are the eliminated variables, as indices of z, and every block has
//              the coefficients of these variables (pmp::Evaluated)
//   L          per block of the file, its multiplier, packed (empty for a block that has none: zero)
// out[j], for a block j of a pair: its multiplier, a number that is not negative (zero for every other block).
// false if the system is too large to be solved here (more than max_rank equalities; the work grows like their cube).
const long PAIR_MAX_RANK = 1000;
inline bool pair_multipliers(const std::vector<std::pair<long, long>>& pairs, const pmp::Evaluated& at, const std::vector<std::vector<Mp>>& L,
                             std::vector<Mp>& out) {
  const long nb = (long)at.blocks.size(), rk = (long)at.columns.size(), np = (long)pairs.size();
  out.assign((size_t)nb, Mp(0));
  if (np == 0 || rk == 0) return true;
  if (rk > PAIR_MAX_RANK) return false;
  // g_q = b_q + sum_j <L_j, dM_j/dy_q> over the blocks that the solver holds: what the equalities must balance
  std::vector<Mp> g((size_t)rk);
  for (long q = 0; q < rk; ++q) g[q] = at.objective[q];
  for (long j = 0; j < nb; ++j) {
    if (L[j].empty()) continue;
    const int d = at.blocks[j].d;
    const std::vector<Mp>& coef = at.blocks[j].coef;
    for (int r = 0; r < d; ++r)
      for (int c = 0; c <= r; ++c) {
        const Mp weight = r == c ? L[j][pk(r, c)] : Mp(2) * L[j][pk(r, c)];
        if (mpfr_zero_p(weight.v)) continue;
        for (long q = 0; q < rk; ++q) g[q] += weight * coef[(size_t)pk(r, c) * rk + q];
      }
  }
  // sum_i nu_i v_i[q] = -g_q, q = 0 .. rk - 1: elimination with the largest entry as pivot, over the equations and
  // over the pairs (of pairs that repeat one another, only as many as are independent get a multiplier)
  std::vector<Mp> V((size_t)rk * np);
  for (long i = 0; i < np; ++i) {
    const pmp::Evaluated::Block& first = at.blocks[pairs[i].first];
    for (long q = 0; q < rk; ++q) V[(size_t)q * np + i] = first.coef[q];
  }
  std::vector<Mp> rhs((size_t)rk);
  for (long q = 0; q < rk; ++q) rhs[q] = -g[q];
  std::vector<long> col((size_t)np);
  for (long i = 0; i < np; ++i) col[i] = i;
  long done = 0;
  for (; done < rk; ++done) {
    long pq = -1, pi = -1;
    Mp top(0);
    for (long q = done; q < rk; ++q)
      for (long i = done; i < np; ++i) {
        const Mp size = abs(V[(size_t)q * np + col[i]]);
        if (size > top) { top = size; pq = q; pi = i; }
      }
    if (pq < 0) break;   // (what is left is zero: the equations that remain do not involve the pairs)
    if (pq != done) {
      for (long i = 0; i < np; ++i) std::swap(V[(size_t)pq * np + i], V[(size_t)done * np + i]);
      std::swap(rhs[pq], rhs[done]);
    }
    std::swap(col[pi], col[done]);
    const Mp pivot = V[(size_t)done * np + col[done]];
#pragma omp parallel for schedule(static) if ((rk - done) * (np - done) > 4096)
    for (long q = done + 1; q < rk; ++q) {
      const Mp f = V[(size_t)q * np + col[done]] / pivot;
      if (mpfr_zero_p(f.v)) continue;
      for (long i = done; i < np; ++i) V[(size_t)q * np + col[i]] -= f * V[(size_t)done * np + col[i]];
      rhs[q] -= f * rhs[done];
    }
  }
  std::vector<Mp> nu((size_t)np, Mp(0));
  for (long s = done - 1; s >= 0; --s) {
    Mp acc = rhs[s];
    for (long i = s + 1; i < done; ++i) acc -= V[(size_t)s * np + col[i]] * nu[col[i]];
    nu[col[s]] = acc / V[(size_t)s * np + col[s]];
  }
  for (long i = 0; i < np; ++i) {
    if (mpfr_sgn(nu[i].v) > 0) { out[pairs[i].first] = nu[i]; continue; }
    if (mpfr_zero_p(nu[i].v)) continue;
    // the second block is -t times the first, t > 0: t from the largest number of the first
    const pmp::Evaluated::Block& first = at.blocks[pairs[i].first];
    const pmp::Evaluated::Block& second = at.blocks[pairs[i].second];
    long q0 = 0;
    for (long q = 1; q < rk; ++q)
      if (abs(first.coef[q]) > abs(first.coef[q0])) q0 = q;
    const Mp t = -second.coef[q0] / first.coef[q0];
    if (mpfr_number_p(t.v) && mpfr_sgn(t.v) > 0) out[pairs[i].second] = -nu[i] / t;
  }
  return true;
}

// ---- the folder ----------------------------------------------------------------------------------------------
struct Folder {
  // the command line
  std::string dir;            // --outDir
  std::string list = "x,y";   // --writeSolution: SDPB's default
  bool dir_given = false, list_given = false;
  bool x = false, y = false, z = false, X = false, Y = false;
  bool active = false;        // a folder is written: --outDir was given and the input is a matrix file
  // what the run leaves here for it
  pmp::Evaluated at;                       // the file at the final y (pmp::verify fills it)
  std::vector<IpmIteration> iterations;    // the Newton iterations of the current objective (the stages add them)
  double t_program = 0, t_objective = 0;   // when the program and the current objective started (omp_get_wtime)
  std::string folder;                      // where the current objective is written

  // Before the final check (pmp::verify) of an objective: if the files of the multipliers are asked for and the reader
  // has eliminated variables through pairs of blocks that it read as equalities, the check keeps the numbers of the
  // file for those variables (pair_multipliers needs them).  Then the place where the check leaves what it evaluates.
  pmp::Evaluated* keep(const HiProblem& P) {
    // (Without a folder the check still leaves the blocks with their keys here: write() tests the sample scalings.)
    at.columns.clear();
    if (active && (x || X) && !P.eq_pairs.empty() && P.n_full > 0 && P.unit_norm)
      for (const int k : P.epiv) at.columns.push_back(k < P.inorm ? k : k + 1);
    return &at;
  }
  pmp::Evaluated* keep() {
    at.columns.clear();
    return &at;
  }
  std::vector<IpmIteration>* log() { return active ? &iterations : nullptr; }
  // After the command line is read.  out: the directory of --out; matrix_file: the input is one (--pmp).
  // 0, or the exit status with which the run ends (2), its line printed.
  int check(const std::string& out, bool matrix_file) {
    if (dir_given && dir.empty()) {
      fprintf(stderr, "bad value '' of --outDir: the name of the directory for the output folder in SDPB's layout\n");
      return 2;
    }
    if (list_given && dir.empty()) {
      fprintf(stderr, "--writeSolution names the files that go into the directory of --outDir: give --outDir DIR as well\n");
      return 2;
    }
    // SDPB's list (Write_Solution.cxx): the letters, separated by commas or blanks; an empty list for none
    for (size_t a = 0; a <= list.size();) {
      size_t b = list.find_first_of(", ", a);
      if (b == std::string::npos) b = list.size();
      const std::string w = list.substr(a, b - a);
      if (w == "x") x = true;
      else if (w == "y") y = true;
      else if (w == "z") z = true;
      else if (w == "X") X = true;
      else if (w == "Y") Y = true;
      else if (!w.empty()) {
        fprintf(stderr, "bad value '%s' of --writeSolution: a list of x, y, z, X and Y, separated by commas ('%s' is none of them)\n", list.c_str(), w.c_str());
        return 2;
      }
      a = b + 1;
    }
    if (!dir.empty() && !out.empty() && same_directory(dir, out)) {
      fprintf(stderr, "--out and --outDir name the same directory, '%s': each writes an out.txt and a y.txt there, in two notations. "
              "Give two directories, or one of the two options.\n", dir.c_str());
      return 2;
    }
    active = !dir.empty() && matrix_file;
    return 0;
  }

  // The run starts: the command line is in order, and nothing has been read yet.  As SDPB does at this point, DIR is
  // made, with the directories above it, and its out.txt is emptied: whatever happens from here on (a file that is
  // refused or found infeasible while it is read, a run that is stopped), the out.txt of an earlier run is not left to
  // speak for this one.  A DIR that cannot be made or written to is said now, not after the solve: it is tested as
  // the directory of --out is, by making a file of its own name in it, which is removed again.
  //   solving      false for --eval-y, which writes no out.txt: one that is there is removed
  //   objectives   the file of --objectives, if given: the folders are then DIR/<label>, and the out.txt that is there
  //                for a label of the file is emptied (the folder of an objective is made when its solve starts: begin)
  // 0, or the exit status with which the run ends (5), with one line for every step that failed.  A step that fails
  // does not keep the later ones from being taken: every out.txt that can be emptied is, also in a DIR in which no
  // new file can be made.
  // With a native file no folder is written, and nothing is made or tested: but the run names DIR, so an out.txt with
  // text that is there, or in the folder DIR/<label> of a label of the objectives file, is emptied as that of the
  // directory of --out is (forget_earlier_out).  Without it the words of an earlier run on a matrix file would stand
  // in DIR after a run on a native file that names DIR, whatever its end.
  int start(bool solving, const std::string& objectives) const {
    if (!active) return dir.empty() ? 0 : forget_earlier_out(dir, objectives, false);
    if (!make_directories(dir)) return 5;
    int status = 0;
    {   // (can a new file be made in DIR?  Found only when the results are written, a folder that is closed costs the solve.)
      const std::string probe = dir + "/.scone_write_test_" + std::to_string((long)getpid());
      const int fd = open(probe.c_str(), O_WRONLY | O_CREAT, 0644);
      if (fd < 0) { fprintf(stderr, "cannot write a new file in %s: %s\n", dir.c_str(), strerror(errno)); status = 5; }
      else { close(fd); unlink(probe.c_str()); }
    }
    const std::string out = dir + "/out.txt";
    struct stat st;
    if (!solving) {
      if (::remove(out.c_str()) == 0 || errno == ENOENT) return status;
      fprintf(stderr, "%s: %s\n", out.c_str(), strerror(errno));
      return 5;
    }
    // (in a DIR in which no new file can be made, an out.txt is emptied if it is there and none is made)
    if (objectives.empty()) return (status && stat(out.c_str(), &st) != 0) || put(out, "") ? status : 5;
    if (!status && access(dir.c_str(), W_OK | X_OK) != 0) { fprintf(stderr, "%s: %s\n", dir.c_str(), strerror(errno)); status = 5; }
    // (the out.txt of DIR itself, which a run without --objectives writes, is emptied as well)
    if (stat(out.c_str(), &st) == 0 && !put(out, "")) status = 5;
    for (const std::string& label : objective_labels(objectives)) {
      const std::string old = dir + "/" + label + "/out.txt";
      if (stat(old.c_str(), &st) == 0 && !put(old, "")) status = 5;
    }
    return status;
  }
  // An objective starts (objective oi of nobj, with its label): its folder is DIR, or DIR/<label> as for --out when the
  // objectives come from a file.  The folder is made and its out.txt emptied, as start() does for DIR.
  // 0, or the exit status with which the run ends (5), its line printed.
  int begin(double program_start, double now, size_t oi, size_t nobj, const std::string& label) {
    iterations.clear();
    t_program = program_start;
    t_objective = now;
    folder = dir;
    if (nobj > 1 || !label.empty()) folder += "/" + (label.empty() ? "obj" + std::to_string(oi) : label);
    if (!active) return 0;
    return make_directories(folder) && put(folder + "/out.txt", "") ? 0 : 5;
  }

  // The scalings of all the blocks of the file; false, with one line, if a block cannot be served.
  bool scalings(const std::string& file, bool matrices, std::vector<Mp>& s) const {
    s.resize(at.blocks.size());
    for (size_t j = 0; j < at.blocks.size(); ++j) {
      std::string basis, why;
      if (!sample_scaling(at.blocks[j], s[j], &basis, &why)) {
        fprintf(stderr, "%s, block %zu (counting from 0): %s. %s\n", file.c_str(), j, why.c_str(),
                active ? "No file is written to the folder of --outDir (an out.txt there stays empty)."
                       : "What this run reports is said of the blocks without that factor, and is not a result for the file as SDPB reads it.");
        return false;
      }
      if (matrices && !basis.empty()) {
        fprintf(stderr, "%s, block %zu (counting from 0): the key \"%s\" changes the matrices X and Y of SDPB (not x, y, z and c_minus_By), in a way that "
                "this program does not follow. No file is written to the folder of --outDir (an out.txt there stays empty); --writeSolution without "
                "X and Y writes it.\n", file.c_str(), j, basis.c_str());
        return false;
      }
    }
    return true;
  }
  static std::string vector_text(const std::vector<std::string>& numbers) {   // "<N> 1", then the N numbers, one per line
    std::string t = std::to_string(numbers.size()) + " 1\n";
    for (const std::string& v : numbers) t += v + "\n";
    return t;
  }
  // c_minus_By/c_minus_By.json: one object, one list per block, numbers as strings; no blank and no line end anywhere
  bool put_blocks(const std::string& where, const std::vector<Mp>& s, int digits) const {
    std::string t = "{\"c_minus_By\":[";
    for (size_t j = 0; j < at.blocks.size(); ++j) {
      t += j ? ",[" : "[";
      const std::vector<Mp>& entry = at.blocks[j].entry;
      for (size_t a = 0; a < entry.size(); ++a) t += (a ? ",\"" : "\"") + number(s[j] * entry[a], digits) + "\"";
      t += "]";
    }
    t += "]}";
    return make_directories(where + "/c_minus_By") && put(where + "/c_minus_By/c_minus_By.json", t);
  }

  // --eval-y: what follows from a given y alone, whatever the list says: y.txt, z.txt and c_minus_By.  No out.txt:
  // nothing was solved.  0, or the exit status with which the run ends.
  int write_point(const std::string& file, long prec, const std::vector<Mp>& yv) const {
    const int P1 = digits_of(prec), P2 = P1 - 1;
    std::vector<Mp> s;
    // (also without a folder: a block whose sample scaling is not positive is not the constraint that SDPB imposes)
    if (!scalings(file, false, s)) return 1;
    if (!active) return 0;
    std::vector<std::string> ys, zs;
    for (const Mp& v : yv) ys.push_back(number(v, P2));
    for (const Mp& v : at.z) zs.push_back(number(v, P2));
    const bool written = make_directories(dir) && put_blocks(dir, s, P1) && put(dir + "/y.txt", vector_text(ys)) && put(dir + "/z.txt", vector_text(zs));
    return written ? 0 : 5;
  }

  // The folder of the result of the current objective (begin).
  //   outcome, pobj, dobj, gap, perr, derr  what goes to out.txt: the words and the numbers of the out.txt of --out
  //                                         (Outcome above)
  //   yv                                    the free variables of the file
  //   P, xs, beta                           the solver's blocks, its multipliers, and the length of the objective
  //                                         in its variables (see "The multiplier of a block of the file" above)
  // 0, or the exit status with which the run ends: 5 if a file cannot be written, 1 if the file has a block that
  // cannot be served.  Nothing is printed when all is written.  Without a folder (a matrix file and no --outDir) the
  // sample scalings are tested all the same and nothing is written: 1, with the line of the block, if one is not a
  // positive number, since the run has then solved another constraint than the one that SDPB imposes.
  int write(const std::string& file, long prec, const Outcome& outcome, const Mp& pobj, const Mp& dobj, const Mp& gap, const Mp& perr, double derr,
            const std::vector<Mp>& yv, const HiProblem& P, const std::vector<Mp>& xs, const Mp& beta) const {
    const int P1 = digits_of(prec), P2 = P1 - 1;
    const long nb = (long)at.blocks.size();
    std::vector<Mp> s;
    // (also without a folder: a block whose sample scaling is not positive is not the constraint that SDPB imposes)
    if (!scalings(file, active && (X || Y), s)) return 1;
    if (!active) return 0;
    // the solver's block of each block of the file; -1: the reader dropped it (it does not depend on y)
    std::vector<long> mine(nb, -1);
    for (long k = 0; k < P.nblk; ++k) {
      const long j = P.orig[k];
      if (j < 0 || j >= nb || at.blocks[j].d != P.d[k] || (long)P.dscale.size() != P.nblk || (int)P.dscale[k].size() != P.d[k]) {
        fprintf(stderr, "internal error: the blocks of the solver do not match those of the final check\n");
        return 1;
      }
      mine[j] = k;
    }
    if (!make_directories(folder)) return 5;

    // iterations.json: "[", a record per iteration, "]".  The keys are SDPB's as far as the iteration has the
    // quantity; P-err, R-err, beta, Q_cond_number, max_block_cond_number and block_name have no counterpart
    // and are left out.  Two keys more: the phase (centring: towards the central path at a fixed mu, where no
    // objective is evaluated; path: along it) and the entry of --work.
    {
      std::string t = "[";
      double before = t_objective;
      for (size_t i = 0; i < iterations.size(); ++i) {
        const IpmIteration& r = iterations[i];
        char head[128];
        snprintf(head, sizeof head, "{ \"iteration\":%zu, \"total_time\": %.3f, \"iter_time\": %.3f", i + 1, r.time - t_program, r.time - before);
        before = r.time;
        t += i ? ",\n" : "\n";
        t += head;
        t += ", \"mu\": \"" + number(r.mu) + "\"";
        if (r.path) t += ", \"P-obj\": \"" + number(r.pobj) + "\", \"D-obj\": \"" + number(r.dobj) + "\", \"gap\": \"" + number(r.gap) + "\"";
        t += ", \"p-err\": \"" + number(r.perr) + "\", \"D-err\": \"" + number(r.derr) + "\"";
        t += ", \"P-step\": \"" + number(r.step_x) + "\", \"D-step\": \"" + number(r.step_y) + "\"";
        std::string stage = r.stage;
        if (stage.size() >= 2 && stage.front() == '[' && stage.back() == ']') stage = stage.substr(1, stage.size() - 2);
        t += std::string(", \"phase\": \"") + (r.path ? "path" : "centring") + "\", \"stage\": \"" + stage + "\" }";
      }
      t += "\n]";
      if (!put(folder + "/iterations.json", t)) return 5;
    }
    if (!put_blocks(folder, s, P1)) return 5;
    if (y) {
      std::vector<std::string> t;
      for (const Mp& v : yv) t.push_back(number(v, P2));
      if (!put(folder + "/y.txt", vector_text(t))) return 5;
    }
    if (z) {
      std::vector<std::string> t;
      for (const Mp& v : at.z) t.push_back(number(v, P2));
      if (!put(folder + "/z.txt", vector_text(t))) return 5;
    }
    if (x || X || Y) {
      // One file for every block of the file and each of the three letters.  Where making a file is slow (on a
      // network file system it can take far longer than on a local disk) these files are the whole cost
      // of the folder, and more than the solve of a file of many small blocks: the blocks are shared among the threads.
      // Every block is tried, and of the files that could not be written the one of the block that comes first is said,
      // the first of that block: the message does not depend on the threads.
      // The multiplier of every block of the file that has one: L_j = beta D_j Xs_j D_j for a block that the solver
      // holds, and for the two blocks of a pair that the reader read as an equality what the equation of the
      // eliminated variables gives them (pair_multipliers).
      std::vector<std::vector<Mp>> Lall((size_t)nb);
#pragma omp parallel for schedule(dynamic, 16)
      for (long j = 0; j < nb; ++j) {
        if (mine[j] < 0) continue;
        const long k = mine[j];
        const int d = at.blocks[j].d;
        Lall[j].assign((size_t)pdim(d), Mp(0));
        for (int r = 0; r < d; ++r)
          for (int c = 0; c <= r; ++c) Lall[j][pk(r, c)] = beta * P.dscale[k][r] * P.dscale[k][c] * xs[P.offS[k] + pk(r, c)];
      }
      if ((x || X) && !P.eq_pairs.empty()) {
        bool known = (long)at.columns.size() == (long)P.epiv.size() && !at.columns.empty();
        for (const std::pair<long, long>& pr : P.eq_pairs)
          known = known && pr.first >= 0 && pr.first < nb && pr.second >= 0 && pr.second < nb && at.blocks[pr.first].d == 1 && at.blocks[pr.second].d == 1 &&
                  mine[pr.first] < 0 && mine[pr.second] < 0 && at.blocks[pr.first].coef.size() == at.columns.size() &&
                  at.blocks[pr.second].coef.size() == at.columns.size();
        if (!known) {
          fprintf(stderr, "internal error: the pairs of blocks that the reader read as equalities do not match those of the final check\n");
          return 1;
        }
        std::vector<Mp> of_pair;
        if (!pair_multipliers(P.eq_pairs, at, Lall, of_pair)) {
          fprintf(stderr, "%s: the reader read %zu pairs of opposite 1 x 1 blocks as equalities and eliminated %zu variables with them; the multipliers of "
                  "these blocks (the files x and X) are computed here for up to %ld eliminated variables. The folder of --outDir is left unfinished (its "
                  "out.txt stays empty); --writeSolution without x and X writes it.\n", file.c_str(), P.eq_pairs.size(), at.columns.size(), PAIR_MAX_RANK);
          return 1;
        }
        for (const std::pair<long, long>& pr : P.eq_pairs)
          for (const long j : {pr.first, pr.second}) Lall[j].assign(1, of_pair[j]);
      }
      Unwritten first;
      long first_block = -1;
#pragma omp parallel
      {
        std::vector<Mp> L;
        Unwritten failed, why;
        long failed_block = -1;
#pragma omp for schedule(dynamic, 16) nowait
        for (long j = 0; j < nb; ++j) {
          auto file = [&](const std::string& path, const std::string& text) {
            if (!put(path, text, &why) && (failed_block < 0 || j < failed_block)) { failed = why; failed_block = j; }
          };
          const int d = at.blocks[j].d;
          const std::vector<Mp>& block = at.blocks[j].entry;
          if (Lall[j].empty()) L.assign((size_t)pdim(d), Mp(0));
          else L = Lall[j];
          if (x) {
            std::vector<std::string> t;
            for (int r = 0; r < d; ++r)
              for (int c = 0; c <= r; ++c) t.push_back(number(r == c ? L[pk(r, c)] / s[j] : Mp(2) * L[pk(r, c)] / s[j], P2));
            file(folder + "/x_" + std::to_string(j) + ".txt", vector_text(t));
          }
          for (const bool multiplier : {true, false}) {
            if (!(multiplier ? X : Y)) continue;
            std::string t = std::to_string(d) + " " + std::to_string(d) + "\n";
            for (int r = 0; r < d; ++r)
              for (int c = 0; c < d; ++c) t += number((multiplier ? L : block)[pk(std::max(r, c), std::min(r, c))], P2) + "\n";
            file(folder + (multiplier ? "/X_matrix_" : "/Y_matrix_") + std::to_string(2 * j) + ".txt", t);
          }
        }
#pragma omp critical
        if (failed_block >= 0 && (first_block < 0 || failed_block < first_block)) { first = failed; first_block = failed_block; }
      }
      if (first_block >= 0) { first.say(); return 5; }
    }
    // out.txt last (it has been empty since the run started): a reader that takes its text for "the run has
    // ended" then finds the whole folder.
    // terminateReason, primalObjective and dualityGap: what the run has established (Outcome above).  Solver
    // runtime: whole seconds since the start.
    std::string t = std::string("terminateReason = \"") + outcome.reason + "\";\n";
    t += "primalObjective = " + (outcome.upper ? number_up(pobj, P1) : std::string("inf")) + ";\n";
    t += "dualObjective   = " + number_down(dobj, P1) + ";\n";
    t += "dualityGap      = " + (outcome.upper ? number_up(gap, P1) : std::string("inf")) + ";\n";
    t += "primalError     = " + number(perr, P1) + ";\n";
    t += "dualError       = " + number(derr) + ";\n";
    t += "Solver runtime  = " + std::to_string((long)(omp_get_wtime() - t_program)) + ";\n";
    return put_last(folder + "/out.txt", t) ? 0 : 5;
  }

  // The out.txt of the current objective is emptied again.  The driver calls this when the folder is complete and a
  // file of --out then cannot be written: the run ends with exit status 5, and an out.txt with the words of a result
  // would say that it ended otherwise.  One line says what was done.
  void withdraw() const {
    if (!active) return;
    Unwritten why;
    if (put(folder + "/out.txt", "", &why)) fprintf(stderr, "%s/out.txt is emptied again: the run ends with exit status 5.\n", folder.c_str());
    else why.say();
  }
};

}  // namespace sdpb_out
