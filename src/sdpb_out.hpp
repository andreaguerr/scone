// The output folder in SDPB's layout, written for a matrix file under --outDir (out.txt, iterations.json,
// c_minus_By/c_minus_By.json and the files of --writeSolution), so that scripts written for SDPB can read it.
// docs/OUTPUT.md describes the files, docs/SDPB.md what differs from SDPB.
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

// SDPB's notation (a C++ stream in the default format): P1 = ceil(b log10 2) + 1 significant digits in out.txt and
// c_minus_By.json, P1 - 1 in the files of --writeSolution; b: the precision in bits, here --prec.
inline int digits_of(long prec) { return (int)std::ceil((double)prec * std::log10(2.0)) + 1; }

// v with `digits` significant digits as that stream writes it: trailing zeros dropped, plain notation if
// -4 <= X < digits (X the decimal exponent), otherwise d.ddde-XX (the sign of X, two digits of |X| at least).  plain:
// that bound, if it is not `digits`.  towards: the rounding of the last digit, up or down for the bounds of out.txt.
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
// A double: in the notation of a 17-digit stream, with the fewest digits that give the same double back.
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

struct Unwritten {
  std::string path;
  int reason = 0;
  bool content = false;
  void say() const {
    if (content) fprintf(stderr, "%s: the file could not be written: %s\n", path.c_str(), strerror(reason));
    else fprintf(stderr, "%s: %s\n", path.c_str(), strerror(reason));
  }
};
// false, with *why filled in and nothing printed (several threads report through it), if `text` is not written to
// `path`.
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
// out.txt, written last: if its text is not written whole (a full disk), the file is emptied again, which needs no
// room, so that no partial result stands in it.  false, with one line printed, if the text is not there.
inline bool put_last(const std::string& path, const std::string& text) {
  if (put(path, text)) return true;
  Unwritten unsaid;
  put(path, "", &unsaid);
  return false;
}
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
// Two names of one directory: by the file system if both exist, otherwise by their text without doubled and final
// slashes and a leading "./".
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
// Line 1 of an --objectives file, the first line of the list, with nothing before it (not even a comment), as line 1 of
// a cone file: "scone-objectives 3" begins a list for a cone problem (--cone), whose objectives are written as line 3 of
// the cone file, the constant first; "scone-matrix-objectives 1" a list for a matrix file (--pmp).  The word, a blank,
// then the number, with blanks or tabs around it; `line` without the CR of a CR LF.  A line that begins with one of the
// two words and a blank is the first line of a list, `unknown` when its number is not the one read here.  A line that
// holds a colon is never a first line (`none`): it is an objective with a label, as scone 0.1 read the label
// "scone-objectives 3" of `scone-objectives 3: 3 4 0`, and a list of 0.1 must get the words for a list of 0.1.
// read_objectives (src/main.cpp) and objective_labels judge line 1 by this function and list_word alone.
enum class ListHead { none, cone, matrix, unknown };
inline ListHead list_head(const std::string& line) {
  if (line.find(':') != std::string::npos) return ListHead::none;
  auto number_is = [&](size_t from, long want) {   // the rest of the line, as cone::parse_count reads the number of line 1
    size_t a = from, b = line.size();
    while (a < b && (line[a] == ' ' || line[a] == '\t')) ++a;
    while (b > a && (line[b - 1] == ' ' || line[b - 1] == '\t')) --b;
    if (a == b || b - a > 18) return false;   // 18 digits fit in a long
    long v = 0;
    for (size_t k = a; k < b; ++k) {
      if (line[k] < '0' || line[k] > '9') return false;
      v = 10 * v + (line[k] - '0');
    }
    return v == want;
  };
  if (line.compare(0, 17, "scone-objectives ") == 0) return number_is(17, 3) ? ListHead::cone : ListHead::unknown;
  if (line.compare(0, 24, "scone-matrix-objectives ") == 0) return number_is(24, 1) ? ListHead::matrix : ListHead::unknown;
  return ListHead::none;
}

// A line 1 that is no first line (list_head none) but is meant as one, misspelled: after an optional UTF-8 byte order
// mark and blanks it is not a comment, it holds no colon, and it names one of the two words ("scone-objectives\t3", a
// byte order mark before "scone-objectives 3").  `cone` or `matrix` by the word; `none` for any other line.  No list of
// scone 0.1 has such a line 1: 0.1 reads a line without a colon that is not blank or a comment as numbers alone, and
// refuses the word ("'scone-objectives' is not a number").
inline ListHead list_word(const std::string& line) {
  if (line.find(':') != std::string::npos) return ListHead::none;
  size_t a = line.compare(0, 3, "\xEF\xBB\xBF") == 0 ? 3 : 0;
  while (a < line.size() && (line[a] == ' ' || line[a] == '\t')) ++a;
  if (a < line.size() && line[a] == '#') return ListHead::none;
  if (line.find("scone-matrix-objectives", a) != std::string::npos) return ListHead::matrix;
  if (line.find("scone-objectives", a) != std::string::npos) return ListHead::cone;
  return ListHead::none;
}

// The labels of an --objectives file, by the rules of read_objectives (src/main.cpp), which this must follow.
// Silent; it stops at the first line whose label read_objectives refuses, or that holds a control character, so that no
// folder outside DIR is touched.  Line 1 names no objective when it is the first line of a list (list_head), of either
// kind, or a first line misspelled (list_word): this pass does not know the kind of the problem file, and
// read_objectives refuses the wrong kind, and a misspelled line, at line 1.  A first line on a later line (after a
// comment or a blank line, which read_objectives refuses at line 1 as well) names no objective either.  Any other line
// 1, which read_objectives refuses too (a list without its first line, as scone 0.1 wrote them), is read here as a line
// of objectives, as scone 0.1 read it: the folders of the labels of such a list are emptied as well (a run that ends
// early must not leave the words of an earlier run).
inline std::vector<std::string> objective_labels(const std::string& path) {
  std::vector<std::string> labels;
  std::ifstream f(path);
  std::string line;
  for (long ln = 1; f && std::getline(f, line); ++ln) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    for (const unsigned char ch : line)
      if ((ch < 0x20 && ch != '\t') || ch == 0x7f) return labels;
    const ListHead head = list_head(line);
    if (ln == 1 && (head != ListHead::none || list_word(line) != ListHead::none)) continue;
    if (head == ListHead::cone || head == ListHead::matrix) continue;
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

// A JSON value of the matrix file as the reader kept it (pmp::RawBlock::keys); every function returns false on what
// it does not expect.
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
  bool value(Mp& x) {
    std::string w;
    if (!word(w) || w.empty()) return false;
    for (const char ch : w)
      if (!(isdigit((unsigned char)ch) || ch == '+' || ch == '-' || ch == '.' || ch == 'e' || ch == 'E')) return false;
    char* end;
    mpfr_strtofr(x.v, w.c_str(), &end, 10, MPFR_RNDN);
    return *end == '\0' && mpfr_number_p(x.v) != 0;
  }
  bool values(std::vector<Mp>& out) {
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
  bool skip() {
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

// A prefactor at x, c b^x / prod_p (x - p), as SDPB evaluates it (Damped_Rational.hxx): a factor below 1e-16 in size
// becomes 1e-16, and a missing constant or base is zero, as SDPB's parser starts them; unknown keys are passed over.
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

// The sample scaling s_j of a block of constants, by pmp2sdp's rules: "sampleScalings"[0]; else the prefactor at
// "samplePoints"[0], or at 0; else 1.  The last of a repeated key counts.  basis: a key that changes X and Y.
// false, with *why, unless s_j is a positive number: SDPB imposes s_j M_j >= 0, the constraint solved here only for
// s_j > 0.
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

// The first lines of an out.txt (the folder of --outDir, and --out): the words of terminateReason, and whether
// primalObjective and dualityGap are a proved upper bound and its gap (upper) or "inf".
struct Outcome {
  const char* reason;
  bool upper;
};
// Only `optimal` holds SDPB's words for an optimum, and only a run solved under the rule of the certificate writes it;
// no other sentence may contain them.
namespace reason {
const char* const optimal = "found primal-dual optimal solution";
const char* const short_of_gap = "not converged: the bounds are proved, the gap is not reached";
const char* const unconfirmed = "not converged: the bounds are proved, the point is not confirmed by the solver's own check";
const char* const no_certificate = "not converged: no certificate, no upper bound is established";
const char* const not_feasible = "not converged: y is not shown to satisfy the constraints";
const char* const no_solution = "no solution: no y satisfies the constraints, proved with multipliers";
const char* const estimate = "solved by the estimate of --gap-rule distance, not certified";
const char* const diameter = "solved by --gap-rule distance with the diameter of the feasible set, not certified";
const char* const no_estimate = "not converged under --gap-rule distance: no upper bound is established";
}  // namespace reason

// Empties the out.txt of an earlier run in `dir`, and in dir/<label> for an objectives file, so that a run that ends
// early leaves no earlier result there; makes nothing.  0, or 5 after one line per failure.  dir_said: the failure
// of `dir` was said already.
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

// The multipliers of the pairs of opposite 1 x 1 blocks v.z >= 0, -t v.z >= 0 read as equalities: nu, the
// multiplier of the equality, solves b_n + sum_j <L_j, dM_j/dy_n> + sum_i nu_i v_i[n] = 0 over the eliminated
// variables; then l1 = nu, l2 = 0 if nu > 0, else l1 = 0, l2 = -nu / t.  false beyond PAIR_MAX_RANK eliminated
// variables (the work grows like their cube).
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

struct Folder {
  std::string dir;            // --outDir
  std::string list = "x,y";   // --writeSolution: SDPB's default
  bool dir_given = false, list_given = false;
  bool x = false, y = false, z = false, X = false, Y = false;
  bool active = false;        // a folder is written: --outDir was given and the input is a matrix file
  pmp::Evaluated at;                       // the file at the final y (pmp::verify fills it)
  std::vector<IpmIteration> iterations;    // the Newton iterations of the current objective
  double t_program = 0, t_objective = 0;   // when the program and the current objective started (omp_get_wtime)
  std::string folder;                      // where the current objective is written

  // Where pmp::verify leaves what it evaluates; with x or X asked and pairs read as equalities, it keeps the
  // coefficients of their variables too (pair_multipliers).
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
  // After the command line is read (out: the directory of --out; matrix_file: --pmp): 0, or 2 after its line.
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

  // The run starts, before anything is read: DIR is made and tested now, not after the solve, and an out.txt of an
  // earlier run in it (and in DIR/<label> with --objectives) is emptied, also after a step that failed.  solving false
  // (--eval-y): out.txt is removed.  With a native file nothing is made, but an out.txt with text in DIR is emptied
  // all the same.  0, or 5 after one line per failure.
  int start(bool solving, const std::string& objectives) const {
    if (!active) return dir.empty() ? 0 : forget_earlier_out(dir, objectives, false);
    if (!make_directories(dir)) return 5;
    int status = 0;
    {   // (a DIR that is closed is found now, not after the solve)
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
  // An objective starts: its folder (DIR, or DIR/<label>) is made and its out.txt emptied; 0, or 5 after its line.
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
  // c_minus_By/c_minus_By.json: s_j M_j(z) for every block, packed, numbers as strings; no blank and no line end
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

  // --eval-y: y.txt, z.txt and c_minus_By of the given y, whatever the list; no out.txt, since nothing was solved.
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

  // The folder of the result of the current objective.  xs: the solver's multipliers; beta: the length of the
  // objective in its variables.  0; 5 if a file cannot be written; 1 if a block cannot be served, which is tested
  // also without a folder.
  int write(const std::string& file, long prec, const Outcome& outcome, const Mp& pobj, const Mp& dobj, const Mp& gap, const Mp& perr, double derr,
            const std::vector<Mp>& yv, const HiProblem& P, const std::vector<Mp>& xs, const Mp& beta) const {
    const int P1 = digits_of(prec), P2 = P1 - 1;
    const long nb = (long)at.blocks.size();
    std::vector<Mp> s;
    // (also without a folder: a block whose sample scaling is not positive is not the constraint that SDPB imposes)
    if (!scalings(file, active && (X || Y), s)) return 1;
    if (!active) return 0;
    // the solver's block of each block of the file; -1: the reader dropped it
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

    // iterations.json: SDPB's keys where the iteration has the quantity, and two of its own, phase and stage.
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
      // The multiplier of block j of the file: L_j = beta D_j Xs_j D_j for a block that the solver holds (D_j:
      // HiProblem::dscale), from pair_multipliers for the blocks of a pair, zero otherwise.  x is L_j / s_j with the
      // entries off the diagonal doubled; X = L_j and Y = M_j(z), without s_j: SDPB's (q^2 / s_j) L_j and (s_j / q^2) M_j,
      // q its sampled bilinear basis, and q^2 = s_j wherever X or Y is written (scalings() then refuses a block with a
      // basis of its own).  Of the files that cannot be written, that of the first block is said.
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
    // out.txt last, so that its text means that the whole folder is there.
    std::string t = std::string("terminateReason = \"") + outcome.reason + "\";\n";
    t += "primalObjective = " + (outcome.upper ? number_up(pobj, P1) : std::string("inf")) + ";\n";
    t += "dualObjective   = " + number_down(dobj, P1) + ";\n";
    t += "dualityGap      = " + (outcome.upper ? number_up(gap, P1) : std::string("inf")) + ";\n";
    t += "primalError     = " + number(perr, P1) + ";\n";
    t += "dualError       = " + number(derr) + ";\n";
    t += "Solver runtime  = " + std::to_string((long)(omp_get_wtime() - t_program)) + ";\n";
    return put_last(folder + "/out.txt", t) ? 0 : 5;
  }

  // Empties the out.txt of the current objective again when a file of --out could not be written after the folder:
  // the run ends with exit status 5.
  void withdraw() const {
    if (!active) return;
    Unwritten why;
    if (put(folder + "/out.txt", "", &why)) fprintf(stderr, "%s/out.txt is emptied again: the run ends with exit status 5.\n", folder.c_str());
    else why.say();
  }
};

}  // namespace sdpb_out
