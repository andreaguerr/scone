// path_file.hpp - the file path_points.bin of --save-start, which --hot-start reads: iterates of the path of an earlier run.
//
// An iterate is kept as y, in the variables of the input file, and as the multipliers of the blocks.  A multiplier is kept
// as beta D X D, with D the scales of the block in the solver and beta the norm of the objective there: the multiplier of the
// block of the file for the objective of the file, whatever the solver's variables were.  Where the path had not brought its
// slacks to c + A y yet, they are kept as well, as D^-1 S D^-1, the slacks of the blocks of the file.  The blocks are named by
// the print of their text (BlockPrint, src/pmp.hpp), so that they are found in a file that has other blocks beside them.
//
// Layout: lines of text up to the line "binary", then binary data in the byte order of the machine that wrote it.
//   scone path 1
//   <variables> <blocks> <numbers of the multipliers of an iterate> <iterates> <--gap of the run>
//   for each entry of --work that the path went through, on one line: its name and the iterations there, as in "dd 48 mp192/dd 3"
//   for each iterate: a line "<mu> <iteration> <1 if its slacks are kept, 0 if they are c + A y>", then its y, one number a line
//   binary
//   the double 1; the print of every block (16 bytes); its size (4 bytes); for each iterate its multipliers and, where they are
//   kept, its slacks, two doubles a number (their sum; a block that this iterate has no multiplier of holds zeros); the print of
//   all that stands before (16 bytes).
#pragma once
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include "pmp.hpp"

namespace path_file {

struct Point {
  double mu = 0;          // x.s / D for the objective of the file
  long step = 0;          // its place in the path, in iterations
  std::vector<Mp> y;      // in the variables of the file
  std::vector<double> x;  // two for each number of a multiplier
  std::vector<double> s;  // two for each number of a slack; empty: the slacks are c + A y
};
struct Path {
  long nvars = 0, nblk = 0, nnum = 0;
  double gap = 0;                  // that the run asked for
  std::vector<std::string> work;   // the entries of --work that the path went through
  std::vector<long> steps;         // and its iterations in each
  std::vector<BlockPrint> print;   // per block
  std::vector<int32_t> d;
  std::vector<Point> points;       // in the order of the path
  // the offset of the multiplier of each block among the numbers of an iterate
  std::vector<long> offsets() const {
    std::vector<long> off((size_t)nblk);
    long at = 0;
    for (long j = 0; j < nblk; ++j) { off[j] = at; at += pdim(d[j]); }
    return off;
  }
};

constexpr long MOST_STEPS = 1000000000;   // (more iterations than this no run has made: the counts stay far from the end of a long)
constexpr int MOST_SIZE = 46340;          // (the largest block whose d (d + 1) / 2 numbers an int counts)

// The file open for reading, if it is a regular file (opening a named pipe would wait for its other end); else 0 and why.
inline FILE* open_regular(const std::string& path, std::string& why, long& size) {
  const int fd = open(path.c_str(), O_RDONLY | O_NONBLOCK | O_CLOEXEC);
  if (fd < 0) { why = "it cannot be opened"; return nullptr; }
  struct stat st;
  FILE* f = nullptr;
  if (fstat(fd, &st) != 0 || !S_ISREG(st.st_mode)) why = "it is not a regular file";
  else if (!(f = fdopen(fd, "rb"))) why = "it cannot be opened";
  if (!f) close(fd);
  else size = (long)st.st_size;
  return f;
}

// The print of the whole file: that of the prints of its parts, in their order.
struct Sum {
  std::vector<BlockPrint> parts;
  void add(const void* p, size_t n) { parts.push_back(print_of_text((const char*)p, n)); }
  BlockPrint value() const { return print_of_text((const char*)parts.data(), parts.size() * sizeof(BlockPrint)); }
};

// Written under another name and then moved into place: a run that is stopped here, or a full disk, leaves the file that was there.
inline bool write(const std::string& path, const Path& P, int digits) {
  char line[80];
  snprintf(line, sizeof line, " %.17g\n", P.gap);
  std::string head = "scone path 1\n" + std::to_string(P.nvars) + " " + std::to_string(P.nblk) + " " + std::to_string(P.nnum) + " " +
                     std::to_string(P.points.size()) + line;
  for (size_t i = 0; i < P.steps.size(); ++i) head += (i ? " " : "") + P.work[i] + " " + std::to_string(P.steps[i]);
  head += "\n";
  for (const Point& p : P.points) {
    snprintf(line, sizeof line, "%.17g %ld %d\n", p.mu, p.step, p.s.empty() ? 0 : 1);
    head += line;
    for (const Mp& v : p.y) head += mp_str(v, digits) + "\n";
  }
  head += "binary\n";
  const std::string made = path + "." + std::to_string((long)getpid());
  FILE* f = fopen(made.c_str(), "wb");
  if (!f) return false;
  Sum sum;
  bool ok = true;
  auto put = [&](const void* p, size_t n) { sum.add(p, n); ok = ok && fwrite(p, 1, n, f) == n; };
  const double one = 1.0;
  put(head.data(), head.size());
  put(&one, sizeof one);
  put(P.print.data(), P.print.size() * sizeof(BlockPrint));
  put(P.d.data(), P.d.size() * sizeof(int32_t));
  for (const Point& p : P.points) {
    put(p.x.data(), p.x.size() * sizeof(double));
    if (!p.s.empty()) put(p.s.data(), p.s.size() * sizeof(double));
  }
  const BlockPrint all = sum.value();
  put(&all, sizeof all);
  ok = fclose(f) == 0 && ok;
  if (ok && rename(made.c_str(), path.c_str()) == 0) return true;
  unlink(made.c_str());
  return false;
}

// The path of the file, or why it cannot be used.  Nothing of the file is believed before its last print is checked, and no
// memory is taken that its size does not cover.
inline std::string read(const std::string& path, Path& P) {
  P = Path();
  std::string why;
  long size = 0;
  FILE* f = open_regular(path, why, size);
  if (!f) return why;
  struct Close { FILE* f; ~Close() { fclose(f); } } close_it{f};
  const char* const other = "it is not a file of --save-start that this version reads";
  std::string head;
  auto line = [&](std::string& out) {
    out.clear();
    for (int c; (c = fgetc(f)) != EOF;) {
      head += (char)c;
      if (c == '\n') return true;
      out += (char)c;
      if (out.size() > (size_t)1 << 24) return false;
    }
    return false;
  };
  std::string t;
  if (!line(t) || t != "scone path 1") return other;
  if (!line(t)) return other;
  // whole numbers from p on, separated by blanks, at most `most`; false: something else stands there
  auto whole = [](const char*& p, size_t most, std::vector<long>& v) {
    for (errno = 0; *p && v.size() < most;) {
      char* e = nullptr;
      const long k = strtol(p, &e, 10);
      if (e == p || errno || k < 0) return false;
      v.push_back(k);
      for (p = e; *p == ' ';) ++p;
    }
    return true;
  };
  std::vector<long> v;
  const char* rest = t.c_str();
  if (!whole(rest, 4, v) || v.size() != 4 || v[0] < 1 || v[0] > INT_MAX || v[1] < 1 || v[2] < v[1]) return other;
  P.nvars = v[0]; P.nblk = v[1]; P.nnum = v[2];
  const long np = v[3];
  P.gap = strtod(rest, nullptr);
  if (!(P.gap > 0 && P.gap < 1)) return other;
  if (!line(t)) return other;
  for (size_t at = 0; at < t.size();) {   // <name> <iterations> ...
    const size_t e = t.find(' ', at);
    if (e == std::string::npos || e == at || P.work.size() == 1000) return other;
    P.work.push_back(t.substr(at, e - at));
    rest = t.c_str() + e + 1;
    if (!whole(rest, P.steps.size() + 1, P.steps) || P.steps.size() != P.work.size() || P.steps.back() > MOST_STEPS) return other;
    at = (size_t)(rest - t.c_str());
  }
  if (P.steps.empty()) return other;
  // (the binary part alone; every factor is below the size of the file before it is multiplied)
  if (P.nblk > size / 20 || P.nnum > size / 8 || np > size / 16 || (np > 0 && P.nnum > size / 16 / np) || (np > 0 && P.nvars > size / np)) return "it is not complete";
  P.points.resize((size_t)np);
  std::vector<char> slacks;   // per iterate: its slacks are kept
  long kept = 0;              // how many of them have theirs
  for (Point& p : P.points) {
    if (!line(t)) return "it is not complete";
    char* e = nullptr;
    p.mu = strtod(t.c_str(), &e);
    v.clear();
    while (*e == ' ') ++e;
    const char* counts = e;
    if (!whole(counts, 2, v) || *counts || v.size() != 2 || v[1] > 1) return "it is damaged";
    p.step = v[0];
    slacks.push_back((char)v[1]);
    kept += v[1];
    p.y.reserve((size_t)P.nvars);
    for (long k = 0; k < P.nvars; ++k) {
      if (!line(t)) return "it is not complete";
      p.y.emplace_back();
      if (mpfr_set_str(p.y.back().v, t.c_str(), 10, MPFR_RNDN) != 0 || !mpfr_number_p(p.y.back().v)) return "it holds a word that is no number";
    }
  }
  if (!line(t) || t != "binary") return "it is not complete";
  if (kept > 0 && P.nnum > size / 16 / (np + kept)) return "it is not complete";
  if (size != (long)head.size() + 8 + P.nblk * 20 + (np + kept) * P.nnum * 16 + 16) return "it is not complete";
  Sum sum;
  sum.add(head.data(), head.size());
  auto get = [&](void* p, size_t n, bool counted = true) {
    if (fread(p, 1, n, f) != n) return false;
    if (counted) sum.add(p, n);
    return true;
  };
  double one = 0;
  if (!get(&one, sizeof one)) return "it is not complete";
  if (one != 1.0) return "it was written by a machine with another order of bytes";
  P.print.resize((size_t)P.nblk);
  P.d.resize((size_t)P.nblk);
  if (!get(P.print.data(), P.print.size() * sizeof(BlockPrint)) || !get(P.d.data(), P.d.size() * sizeof(int32_t))) return "it is not complete";
  long numbers = 0;
  for (const int32_t d : P.d) {
    if (d < 1 || d > MOST_SIZE) return "it is damaged";
    numbers += pdim(d);
  }
  if (numbers != P.nnum) return "it is damaged";
  for (size_t i = 0; i < P.points.size(); ++i) {
    Point& p = P.points[i];
    p.x.resize((size_t)(2 * P.nnum));
    if (!get(p.x.data(), p.x.size() * sizeof(double))) return "it is not complete";
    if (!slacks[i]) continue;
    p.s.resize((size_t)(2 * P.nnum));
    if (!get(p.s.data(), p.s.size() * sizeof(double))) return "it is not complete";
  }
  BlockPrint all;
  if (!get(&all, sizeof all, false)) return "it is not complete";
  if (!(all == sum.value())) return "it is damaged";
  for (const Point& p : P.points)
    if (!(p.mu > 0) || !std::isfinite(p.mu) || p.step < 0 || p.step > MOST_STEPS) return "it is damaged";
  return "";
}

}   // namespace path_file
