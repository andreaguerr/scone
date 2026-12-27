#!/usr/bin/env python3
"""The tools that write the native format: tools/scone_write.py (from Python) and tools/pmp_to_cone.py
(from an SDPB matrix file), each with the solver behind it.

    python3 tests/writers.py [path/to/scone]          (default: build/scone)

Two groups of cases, all written to build/tests_writers/:

  writer     tools/scone_write.py passes its own cases; it writes the problems of examples/01_toy,
             03_two_particles_2d and 05_cancelling_basis again, number for number, and the solver finds
             their answers on what it wrote; the script of examples/05_cancelling_basis and the scripts
             of examples/06_write_your_own write the files of their folders, byte for byte; several
             objectives and a point are written in the layouts that
             --objectives and --eval-y read; the statements of docs/WRITING.md about the writer, each
             by a run: the Python lines, the file and the two bounds that the page prints, its table of
             records, what a refusal leaves behind, the three mistakes that cost digits (machine
             numbers, digits, an equality as two rows), what str() of an mpmath number prints; and, by
             their text, that the Mathematica scripts test what SconeWrite returns
  converter  tools/pmp_to_cone.py on the two matrix files of examples/ and on every small matrix file
             of tests/data: its own check (--check) passes, the converted file obeys the rules of the
             format (tools/check_cone.py), and the solver on the converted file is compared with the
             solver on the matrix file (below); what the tool decides exactly (a disc, a disc up to
             rounding, an equality, coupled channels, a Hermitian matrix in real form and each case
             of the order in which the records are tried), what it reads as scone --pmp reads it, and
             what it refuses, each with its message; a key that stands twice, a text that is no
             number, a sample scaling that cannot be read and a pole next to the sample point, each
             with what scone --pmp does on the same file; a file of several objectives, converted and
             solved from both inputs, and each kind of such file refused at its first line, with the
             words of scone, where it is given with the other kind of problem file; --check on a
             native file of version 2, refused as scone refuses it; the statements of docs/WRITING.md
             about the converter

The solver on a matrix file and on its converted file.  Where the run on the matrix file ends certified,
the run on the converted file must end certified too, and the two intervals [bound, upper bound] must
meet and agree to ten times the gap asked.  The other files of tests/data are there because the reader
of matrix files does not solve them: a constraint without interior, an infeasible file, a dependence of
1e-240.  For each of them the table MATRIX_FILES says what the two runs must do.

tools/check_cone.py needs python-flint.  Its cases run with the interpreter named by the environment
variable SCONE_CHECK_PYTHON, or with this one if it can import flint; otherwise they are skipped, and
the summary says so.  The cases of tools/SconeWrite.wl need Mathematica and are not part of this file:
tests/SconeWrite_test.wl.
"""
import contextlib
import io
import json
import os
import re
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction
from math import factorial

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCONE = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "build", "scone")
TOOLS = os.path.join(ROOT, "tools")
EXAMPLES = os.path.join(ROOT, "examples")
DATA = os.path.join(ROOT, "tests", "data")
OUT = os.path.join(ROOT, "build", "tests_writers")
CHECKER = os.path.join(TOOLS, "check_cone.py")
CONVERTER = os.path.join(TOOLS, "pmp_to_cone.py")
GAP = Fraction(1, 10 ** 12)      # the gap that scone asks of itself by default

sys.path.insert(0, TOOLS)
sys.dont_write_bytecode = True
import pmp_to_cone       # noqa: E402
import scone_write       # noqa: E402
from scone_write import Problem   # noqa: E402

# The small matrix files: folder under tests/data (or examples), name, and what the two runs must do.
#   both        both runs end certified, and the intervals agree; the optimum, where it is known exactly
#   native      the run on the matrix file does not end certified (exit status 1); the run on the converted
#               file does, at this optimum
#   infeasible  both runs end with exit status 3: it is proved that no y satisfies the constraints
#   precision   at the default precision both runs end with exit status 1; with --prec 900 both runs are
#               certified, and the two intervals meet
#   precision, converted file only
#               at the default precision both runs end with exit status 1; with --prec 900 the converted
#               file is certified at this optimum, and the matrix file is not solved (exit status 1)
MATRIX_FILES = [
    ("examples/02_toy_sdpb", "problem.json", "both", Fraction(13, 5)),
    ("examples/04_two_particles_2d_sdpb", "problem.json", "both", None),
    ("sdpb_ref", "medium.json", "both", None),
    ("sdpb_ref", "tiny.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_basis.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_const.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_e1.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_padded.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_scaled.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_equality.json", "native", Fraction(33, 5)),
    ("sdpb_ref", "tiny_singular.json", "both", Fraction(33, 5)),
    ("sdpb_ref", "tiny_infeasible.json", "infeasible", None),
    ("repro", "norm0013_K80_J100.json", "both", Fraction(-5)),
    ("repro", "norm0110_K0_J225.json", "precision", Fraction(-577)),
    ("repro", "norm_dropped_K240_S245.json", "precision", None),
    ("repro", "norm_flat_K240.json", "precision", None),
    ("repro", "norm_infeasible_K240.json", "precision", None),
    ("repro", "norm_two_K240.json", "precision", None),
    # a sampled polynomial problem whose normalization is a contraction of one of its blocks, which the reader of
    # matrix files takes for a bound on the unknowns; under the default, --metric all, the run over all rows
    # certifies it, or the run under --metric unitarity that follows it does (docs/SDPB.md); optimum -17/16
    ("writers", "normalized_block.json", "both", Fraction(-17, 16)),
]


def report(ok, name, what, out=""):
    print(f"{'ok  ' if ok else 'FAIL'} {name:56s} {what}")
    if not ok and out:
        print("\n".join("      " + ln for ln in out.strip().split("\n")[-12:]))
    return 0 if ok else 1


def run(cmd, cwd=None):
    res = subprocess.run(cmd, capture_output=True, cwd=cwd)
    return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")


def page():
    """the text of docs/WRITING.md, or None where the page is not next to the tests"""
    try:
        with open(os.path.join(ROOT, "docs", "WRITING.md")) as f:
            return f.read()
    except OSError:
        return None


def printed(text, lines):
    """does the page print these lines one after the other, each indented by four blanks"""
    return "".join("    " + line + "\n" for line in lines) in text


def indented_after(text, words):
    """the lines of the first block of the page that is indented by four blanks and stands behind the line that
    holds `words`, without their four blanks; no line if the page does not hold the words"""
    lines = text.split("\n")
    at = next((k for k, line in enumerate(lines) if words in line), len(lines)) + 1
    while at < len(lines) and not lines[at].startswith("    "):
        at += 1
    out = []
    while at < len(lines) and lines[at].startswith("    "):
        out.append(lines[at][4:])
        at += 1
    return out


def solve(option, path, name, more=()):
    """One run of the solver: exit status, the two numbers of out.txt as fractions (None where there is none),
    and everything it printed."""
    folder = os.path.join(OUT, name)
    code, out = run([SCONE, option, path, "--quiet", "--threads", "2", "--out", folder] + list(more))
    numbers = {}
    try:
        with open(os.path.join(folder, "out.txt")) as f:
            for line in f:
                m = re.match(r"(primalObjective|dualObjective) *= *([-+0-9.eE]+);", line)
                if m:
                    numbers[m.group(1)] = Fraction(Decimal(m.group(2)))
    except OSError:
        pass
    return code, numbers.get("dualObjective"), numbers.get("primalObjective"), out


def encloses(code, lower, upper, optimum, slack=GAP * 10):
    """a certified run whose two bounds enclose the optimum and lie within ten times the gap of it"""
    size = max(1, abs(optimum))
    return code == 0 and lower is not None and upper is not None and lower <= optimum <= upper and upper - lower <= slack * size


def near(code, lower, upper, answer, tol=Fraction(1, 10 ** 9)):
    """a certified run whose two bounds lie within 1e-9 of an answer that is known to ten digits"""
    size = max(1, abs(answer))
    return code == 0 and lower is not None and upper is not None and abs(lower - answer) <= tol * size and abs(upper - answer) <= tol * size


def show(x):
    return "none" if x is None else "%.15g" % float(x)


def bounds_of(folder):
    """the two numbers of folder/out.txt as fractions: (bound, upper bound); None where there is none"""
    numbers = {}
    try:
        with open(os.path.join(folder, "out.txt")) as f:
            for line in f:
                m = re.match(r"(primalObjective|dualObjective) *= *([-+0-9.eE]+);", line)
                if m:
                    numbers[m.group(1)] = Fraction(Decimal(m.group(2)))
    except OSError:
        pass
    return numbers.get("dualObjective"), numbers.get("primalObjective")


def agree(lo1, up1, lo2, up2):
    """two certified intervals meet, and their ends agree to ten times the gap asked"""
    if None in (lo1, up1, lo2, up2):
        return False
    size = max(1, abs(lo1))
    return max(lo1, lo2) <= min(up1, up2) and abs(lo1 - lo2) <= 10 * GAP * size and abs(up1 - up2) <= 10 * GAP * size


def records_of(path):
    """Line 1 and n of a native file, and its records as (letter, size, numbers as fractions): the comments are
    passed over, and the lines of a matrix record are joined.  The objective comes first, its numbers in the order
    of the file (the constant first); line 1 is compared too, so that a file of another version never agrees."""
    with open(path) as f:
        lines = [ln for ln in f.read().split("\n")[:-1]]
    head = (lines[0], int(lines[1].split()[1]))
    out, at = [("objective", 0, [Fraction(t) for t in lines[2].split()[1:]])], 3
    while at < len(lines):
        line = lines[at]
        at += 1
        if not line.strip() or line.startswith("#"):
            continue
        letter, rest = line[0], line[2:].split()
        if letter in "PHC":
            d = int(rest[0])
            count = d * (d + 1) // 2
            out.append((letter, d, [Fraction(t) for k in range(count) for t in lines[at + k].split()]))
            at += count
        else:
            out.append((letter, 0, [Fraction(t) for t in rest]))
    return head, out


def checker_python():
    py = os.environ.get("SCONE_CHECK_PYTHON") or sys.executable
    return py if subprocess.run([py, "-c", "import flint"], capture_output=True).returncode == 0 else None


def obeys(py, path):
    """tools/check_cone.py on the problem file alone: does the file obey the rules of the format?"""
    code, out = run([py, "-B", CHECKER, path])
    return code == 0 and "the file obeys the rules of the format" in out, out


# ---- the writer -------------------------------------------------------------------------------------------

def write_example_3(source, path):
    """The problem of examples/03_two_particles_2d read from its file and written again through the writer:
    the equalities as fractions, unitarity as texts, coupled channels as Decimals, the matrices as fractions."""
    with open(source) as f:
        lines = f.read().split("\n")[:-1]
    n = int(lines[1].split()[1])
    numbers = lines[2].split()[1:]          # the constant, then the n coefficients
    p = Problem(n)
    p.objective([Fraction(t) for t in numbers[1:]], Fraction(numbers[0]))
    at = 3
    while at < len(lines):
        line = lines[at]
        at += 1
        if line.startswith("#") or not line.strip():
            continue
        letter, rest = line[0], line[2:].split()
        if letter == "E":
            p.linear_equality(Fraction(rest[0]), [Fraction(t) for t in rest[1:]])
        elif letter == "U":
            p.unitarity([(rest[2 * k], rest[2 * k + 1]) for k in range(n)])
        elif letter in "PC":
            d = int(rest[0])
            triangle = []
            for i in range(d):
                row = []
                for j in range(i + 1):
                    t = lines[at].split()
                    at += 1
                    if letter == "P":
                        row.append((Fraction(t[0]), [Fraction(x) for x in t[1:]]))
                    else:
                        row.append(((Decimal(t[0]), Decimal(t[1])), [(Decimal(t[2 * k + 2]), Decimal(t[2 * k + 3])) for k in range(n)]))
                triangle.append(row)
            (p.symmetric_matrix if letter == "P" else p.coupled_channels)(triangle)
        else:
            raise ValueError("a record %s in example 3" % letter)
    p.write(path)


def write_example_5(path, n=50):
    """The problem of examples/05_cancelling_basis: |f(x)| <= 1 at the n + 1 points k / n for a polynomial of
    degree n, in exact fractions; maximise the leading coefficient."""
    p = Problem(n + 1)
    p.objective({"y%d" % (n + 1): 1})
    for k in range(n + 1):
        powers = [Fraction(k, n) ** j for j in range(n + 1)]
        p.linear_inequality(1, [-x for x in powers])
        p.linear_inequality(1, powers)
    p.write(path)


def writer(py):
    failed = total = 0
    code, out = run([sys.executable, "-B", os.path.join(TOOLS, "scone_write.py")])
    m = re.search(r"(\d+) of (\d+) cases passed", out)
    failed += report(code == 0 and m is not None and m.group(1) == m.group(2), "writer: tools/scone_write.py, its own cases",
                     m.group(0) if m else "exit %d" % code, out)
    total += 1

    # example 1, byte for byte
    path = os.path.join(OUT, "example_1.cone")
    scone_write.example_1().write(path)
    with open(path, "rb") as f, open(os.path.join(EXAMPLES, "01_toy", "problem.cone"), "rb") as g:
        failed += report(f.read() == g.read(), "writer: examples/01_toy/problem.cone", "the same bytes, comments included")
    total += 1
    code, lower, upper, out = solve("--cone", path, "example_1")
    failed += report(encloses(code, lower, upper, Fraction(13, 5)), "writer: example 1 solved", f"exit {code}   [{show(lower)}, {show(upper)}]   exact 13/5", out)
    total += 1

    # examples 3 and 5: the same numbers, record by record; the answers of examples/README.md
    for name, folder, make, answer in (("example 3", "03_two_particles_2d", write_example_3, Fraction("4.8391906773")),
                                       ("example 5", "05_cancelling_basis", None, Fraction(100 ** 50, factorial(50)))):
        source = os.path.join(EXAMPLES, folder, "problem.cone")
        path = os.path.join(OUT, name.replace(" ", "_") + ".cone")
        if make:
            make(source, path)
        else:
            write_example_5(path)
        mine, theirs = records_of(path), records_of(source)
        failed += report(mine == theirs, f"writer: examples/{folder}/problem.cone",
                         f"{len(mine[1]) - 1} records and the objective, {sum(len(r[2]) for r in mine[1])} numbers: the same, exactly")
        total += 1
        code, lower, upper, out = solve("--cone", path, name.replace(" ", "_"))
        failed += report(near(code, lower, upper, answer), f"writer: {name} solved", f"exit {code}   [{show(lower)}, {show(upper)}]   answer {show(answer)}", out)
        total += 1
        if py:
            ok, out = obeys(py, path)
            failed += report(ok, f"writer: {name}, tools/check_cone.py", "the file obeys the rules of the format", out)
            total += 1

    # the script of examples/05_cancelling_basis writes the problem.cone of its folder, byte for byte (no solver)
    made = subprocess.run([sys.executable, "-B", os.path.join(EXAMPLES, "05_cancelling_basis", "make_problem.py"), "50"], capture_output=True)
    with open(os.path.join(EXAMPLES, "05_cancelling_basis", "problem.cone"), "rb") as g:
        packaged = g.read()
    failed += report(made.returncode == 0 and made.stdout == packaged, "writer: examples/05_cancelling_basis/make_problem.py",
                     f"exit {made.returncode}   'python3 make_problem.py 50' writes the problem.cone of its folder, {len(packaged)} bytes",
                     made.stderr.decode("utf-8", "replace"))
    total += 1

    # the scripts of examples/06_write_your_own write the files of that folder
    folder = os.path.join(EXAMPLES, "06_write_your_own")
    for script, name, answer in (("write_problem.py", "problem.cone", Fraction(4, 5)), ("each_record.py", "each_record.cone", Fraction(28, 5))):
        with open(os.path.join(folder, script)) as f:
            text = f.read().replace('os.path.join(here, "%s")' % name, repr(os.path.join(OUT, "06_" + name)))
        code, out = run([sys.executable, "-B", "-c", "__file__ = %r\n%s" % (os.path.join(folder, script), text)])
        with open(os.path.join(folder, name), "rb") as g:
            packaged = g.read()
        try:
            with open(os.path.join(OUT, "06_" + name), "rb") as f:
                written = f.read()
        except OSError:
            written = None
        failed += report(code == 0 and written == packaged, f"writer: examples/06_write_your_own/{script}", f"writes the {name} of its folder", out)
        total += 1
        code, lower, upper, out = solve("--cone", os.path.join(folder, name), "06_" + name[:-5])
        failed += report(encloses(code, lower, upper, answer), f"writer: {name} solved", f"exit {code}   [{show(lower)}, {show(upper)}]   exact {answer}", out)
        total += 1

    # several objectives and a point: the three objectives of docs/OPTIONS.md on example 1
    p = scone_write.example_1()
    p.objective([0, 0, 0, -1], label="smallest_y4")
    p.objective({"y2": 1}, label="largest_y2")
    path, objectives = os.path.join(OUT, "three.cone"), os.path.join(OUT, "three_objectives.txt")
    p.write(path, objectives=objectives)
    code, out = run([SCONE, "--cone", path, "--objectives", objectives, "--quiet", "--threads", "2", "--out", os.path.join(OUT, "three")])
    got = []
    for label in ("obj0", "smallest_y4", "largest_y2"):
        try:
            with open(os.path.join(OUT, "three", label, "out.txt")) as f:
                got.append(Fraction(Decimal(re.search(r"dualObjective *= *([-+0-9.eE]+);", f.read()).group(1))))
        except (OSError, AttributeError):
            got.append(None)
    want = [Fraction(13, 5), Fraction(6, 5), Fraction(2, 5)]
    failed += report(code == 0 and all(g is not None and abs(g - w) < Fraction(1, 10 ** 10) for g, w in zip(got, want)),
                     "writer: three objectives, the file of --objectives", f"exit {code}   bounds {[show(g) for g in got]}   exact 13/5, 6/5, 2/5", out)
    total += 1
    ypath = os.path.join(OUT, "three_y.txt")
    p.write_y(ypath, [Fraction(1, 2), Fraction(3, 10), "0.2", Fraction(3, 2)])    # a point inside every constraint
    code, out = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"])
    failed += report(code == 0 and "this y satisfies every constraint of the file" in out, "writer: a point, the file of --eval-y", f"exit {code}", out)
    total += 1
    more = statements_of_the_page(folder)
    return failed + more[0], total + more[1]


def what_the_page_prints(folder, text):
    """What docs/WRITING.md prints of the writer, against the tools.  `folder`: examples/06_write_your_own."""
    failed = total = 0
    with open(os.path.join(folder, "problem.cone"), "rb") as f:
        packaged = f.read()
    lines = packaged.decode("utf-8").split("\n")[:-1]
    failed += report(printed(text, lines), "writer: docs/WRITING.md prints problem.cone", f"the {len(lines)} lines of examples/06_write_your_own/problem.cone")
    total += 1
    with open(os.path.join(folder, "write_problem.wl")) as f:
        lines = f.read().split("\n")[2:-1]
    failed += report(printed(text, lines), "writer: docs/WRITING.md prints write_problem.wl", f"the {len(lines)} lines of the script behind its two lines of comment")
    total += 1

    # the Python lines of the page, run as they stand in an empty folder, write that file
    lines = indented_after(text, "In Python (`examples/06_write_your_own/write_problem.py`)")
    work = os.path.join(OUT, "page_python")
    os.makedirs(work, exist_ok=True)
    if os.path.exists(os.path.join(work, "problem.cone")):
        os.remove(os.path.join(work, "problem.cone"))
    code, out = run([sys.executable, "-B", "-c", "import sys\nsys.path.insert(0, %r)\n%s\n" % (TOOLS, "\n".join(lines))], cwd=work)
    try:
        with open(os.path.join(work, "problem.cone"), "rb") as f:
            written = f.read()
    except OSError:
        written = None
    failed += report(code == 0 and written == packaged, "writer: the Python lines that docs/WRITING.md prints", f"exit {code}   the {len(lines)} lines write problem.cone, byte for byte", out)
    total += 1

    # the two bounds that the page prints, as far as it prints them, are those of a run; and the words of the verdict
    lines = indented_after(text, "with two bounds that enclose 4/5")
    code, lower, upper, out = solve("--cone", os.path.join(folder, "problem.cone"), "page_bounds")
    ran = {line.split("=")[0].strip(): line.strip() for line in out.split("\n") if "=" in line}
    same = len(lines) == 2 and all("..." in line and ran.get(line.split("=")[0].strip(), "").startswith(line.split("...")[0])
                                   and ran.get(line.split("=")[0].strip(), "").endswith(line.split("...")[1]) for line in lines)
    words = "optimal to the requested tolerance, certified at high precision"
    failed += report(encloses(code, lower, upper, Fraction(4, 5)) and same and words in out and words in " ".join(text.split()),
                     "writer: the two bounds that docs/WRITING.md prints", f"exit {code}   [{show(lower)}, {show(upper)}]   the digits of the page are those of the run, and its verdict", out)
    total += 1

    # the table of the eight records: the Python calls write the records of each_record.cone, in their order, and the
    # Mathematica calls are those of each_record.wl
    calls = re.findall(r"^\| `[A-Z][ 0-9]*` \|.*\| `(p\.[^`]*)` \| `(Scone[^`]*)` \|$", text, re.M)      # (the Python call, the Mathematica call) of each row
    p = Problem(10)
    p.objective({"y4": 1, "y5": 1, "y7": 1, "y8": 1, "y10": 1})
    names = {"p": p, "Fraction": Fraction, "half": Fraction(1, 2)}
    for python, _ in calls:
        exec(python, names)
    path = os.path.join(OUT, "page_table.cone")
    p.write(path)
    with open(os.path.join(folder, "each_record.wl")) as f:
        script = f.read()
    failed += report(len(calls) == 8 and records_of(path) == records_of(os.path.join(folder, "each_record.cone")) and all(mathematica in script for _, mathematica in calls),
                     "writer: the table of docs/WRITING.md", f"{len(calls)} rows: the Python calls write the records of each_record.cone; the Mathematica calls stand in each_record.wl")
    total += 1
    return failed, total


def a_refusal_leaves_the_old_file():
    """ "When a tool refuses": the message names the item, the exit status is 1, nothing is written, and a file of the
    same name that an earlier run wrote stays as it was.  The writer, in a script, and the converter."""
    failed = total = 0
    path = os.path.join(OUT, "refused_writer.cone")
    script = ("import sys\nsys.path.insert(0, %r)\nfrom scone_write import Problem\np = Problem(2)\np.objective([1, 0])\np.unitarity([1, (0, 1)])\n"
              "p.linear_inequality(\"0.4\", %%s)\np.write(%r)\n" % (TOOLS, path))
    code, out = run([sys.executable, "-B", "-c", script % "[0, -1]"])
    with open(path, "rb") as f:
        before = f.read()
    code2, out2 = run([sys.executable, "-B", "-c", script % "[0, -1, 5]"])          # a row of three numbers for two unknowns
    with open(path, "rb") as f:
        after = f.read()
    message = "the 2nd record (linear inequality): the row p has 3 numbers, and the problem has 2 unknowns"
    text = page()
    failed += report(code == 0 and code2 == 1 and message in out2 and "UseError" in out2 and after == before and (text is None or message in text.replace("\n", " ")),
                     "writer: after an error of use", f"exit {code2}; the message names the record; the file of the earlier run has its {len(before)} bytes", out2)
    total += 1
    source, path = os.path.join(OUT, "refused_converter.json"), os.path.join(OUT, "refused_converter.cone")
    with open(source, "w") as f:
        f.write(matrix_file(["0", "1", "1"], UNIT, [DISC]))
    code, out = run([sys.executable, "-B", CONVERTER, source, path])
    with open(path, "rb") as f:
        before = f.read()
    with open(source, "w") as f:
        f.write(HEAD + BLOCK % '["1"], ["1", "2"]' + "]}")                             # a polynomial of degree one
    code2, out2 = run([sys.executable, "-B", CONVERTER, source, path])
    with open(path, "rb") as f:
        after = f.read()
    failed += report(code == 0 and code2 == 1 and "Nothing is written." in out2 and after == before,
                     "converter: after a refusal", f"exit {code2}; the file of the earlier run has its {len(before)} bytes", out2)
    total += 1
    return failed, total


def three_mistakes():
    """ "Three mistakes that cost digits", the first two: a polynomial of degree 20 with |f(x)| <= 1 at x = 0, 1/20,
    ..., 1, whose leading coefficient is maximised.  The answer is 40^20 / 20!.  The rows from fractions, from floats,
    and from fractions written with 17 and with 8 digits."""
    failed = total = 0
    n, answer = 20, Fraction(40 ** 20, factorial(20))

    def poly(name, power, **more):
        """write the problem, with what the writer says to the error stream kept, and solve it"""
        p = Problem(n + 1, **more)
        p.objective({"y%d" % (n + 1): 1})
        for k in range(n + 1):
            powers = [power(k, j) for j in range(n + 1)]
            p.linear_inequality(1, [-x for x in powers])
            p.linear_inequality(1, powers)
        path = os.path.join(OUT, name + ".cone")
        said = io.StringIO()
        with contextlib.redirect_stderr(said):
            p.write(path)
        code, lower, upper, out = solve("--cone", path, name)
        return code, lower, upper, out, said.getvalue()

    def close(code, lower, upper, value, tol):
        return code == 0 and None not in (lower, upper) and abs(lower / value - 1) <= tol and abs(upper / value - 1) <= tol

    code, lower, upper, out, said = poly("mistakes_fractions", lambda k, j: Fraction(k, n) ** j)
    failed += report(encloses(code, lower, upper, answer) and said == "", "writer: the rows from fractions",
                     f"exit {code}   [{show(lower)}, {show(upper)}]   40^20 / 20! = {show(answer)}; the writer says nothing", out + said)
    total += 1
    code, lower, upper, out, said = poly("mistakes_floats", lambda k, j: (k / n) ** j)
    wrong = lower is not None and abs(lower / answer - 1) > Fraction(1, 10 ** 4)
    failed += report(close(code, lower, upper, Fraction("4.526e13"), Fraction(2, 1000)) and wrong and said.count("\n") == 1
                     and said.startswith("scone_write: 882 of the numbers given were machine numbers"),
                     "writer: the same rows computed in machine numbers", f"exit {code}   [{show(lower)}, {show(upper)}]   certified, and wrong in the third digit; one line counts 882 machine numbers", out + said)
    total += 1
    try:
        poly("mistakes_floats_refused", lambda k, j: (k / n) ** j, machine_numbers=False)
        refused = False
    except scone_write.UseError as bad:
        refused = "machine_numbers=False" in str(bad)
    failed += report(refused, "writer: machine numbers refused when asked", "Problem(n, machine_numbers=False) stops with an error of use")
    total += 1
    for digits, value, tol in ((17, Fraction("4.5197e13"), Fraction(1, 10 ** 4)), (8, Fraction("3.48e11"), Fraction(1, 100))):
        code, lower, upper, out, said = poly("mistakes_digits_%d" % digits, lambda k, j: Fraction(k, n) ** j, digits=digits)
        failed += report(close(code, lower, upper, value, tol) and said.count("\n") == 1 and "written rounded to %d significant digits" % digits in said,
                         f"writer: the rows from fractions with digits={digits}",
                         f"exit {code}   [{show(lower)}, {show(upper)}]   certified at {show(value)}, where the answer is {show(answer)}; one line counts the rounded numbers", out + said)
        total += 1
    return failed, total


def statements_of_the_page(folder):
    """Statements of docs/WRITING.md, each by a run.  `folder`: examples/06_write_your_own."""
    failed = total = 0
    text = page()
    if text is None:
        print("     (docs/WRITING.md is not next to the tests: what it prints was not compared)")
    else:
        failed, total = what_the_page_prints(folder, text)
    for more in (a_refusal_leaves_the_old_file(), three_mistakes()):
        failed, total = failed + more[0], total + more[1]

    # "An equality written as two rows that were rounded apart".  On the unit disc with y2 = y1 / 3 the largest y1 is
    # 3 / sqrt 10.  The rows 0.33333333 y1 - y2 >= 0 and -y1 + 3 y2 >= 0 leave, for y1 < 0, the y2 between y1 / 3 and
    # 0.33333333 y1: a thin wedge that lies inside the disc from its apex, the origin, to the circle.  The largest y1
    # in it is 0.
    def wedge(equality):
        p = Problem(2)
        p.objective([1, 0])
        p.disc(1, 0, [1, (0, 1)])
        if equality:
            p.linear_equality(0, [1, -3])
        else:
            p.linear_inequality(0, ["0.33333333", -1])
            p.linear_inequality(0, [-1, 3])
        return p

    path = os.path.join(OUT, "wedge_equality.cone")
    wedge(True).write(path)
    code, lower, upper, out = solve("--cone", path, "wedge_equality")
    failed += report(near(code, lower, upper, Fraction("0.94868329805051379960")), "writer: an equality as an E record",
                     f"exit {code}   [{show(lower)}, {show(upper)}]   3 / sqrt 10 = 0.948683298", out)
    total += 1
    path = os.path.join(OUT, "wedge_rows.cone")
    wedge(False).write(path)
    code, lower, upper, out = solve("--cone", path, "wedge_rows")
    failed += report(encloses(code, lower, upper, Fraction(0)), "writer: the same as two rows that were rounded apart",
                     f"exit {code}   [{show(lower)}, {show(upper)}]   the largest y1 of the wedge is 0, at its apex", out)
    total += 1
    inside = [Fraction(-1, 2), Fraction("-0.166666666")]            # a point of the wedge that is not its apex, inside the disc
    exact = Fraction("0.33333333") * inside[0] - inside[1] > 0 and -inside[0] + 3 * inside[1] > 0 and inside[0] ** 2 + inside[1] ** 2 < 1
    ypath = os.path.join(OUT, "wedge_rows_y.txt")
    wedge(False).write_y(ypath, inside)
    code, out = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"])
    failed += report(exact and code == 0 and "this y satisfies every constraint of the file" in out, "writer: the wedge holds points beside its apex",
                     f"exit {code}   y = (-1/2, -0.166666666) satisfies both rows and the disc: in fractions, and by --eval-y", out)
    total += 1

    # "Numbers printed with fewer digits than they were computed with": str() of an mpmath number prints as many
    # digits as mp.dps is at the moment of printing; the number itself, handed to the writer, is written with all.
    try:
        import mpmath
    except ImportError:
        mpmath = None
        print("     (mpmath is not installed: the two cases of its numbers were not run)")
    if mpmath:
        saved = mpmath.mp.dps
        try:
            mpmath.mp.dps = 50
            whole = str(mpmath.sqrt(2))                 # the precision set once for the script: 50 digits
            mpmath.mp.dps = 15
            with mpmath.workdps(50):
                x = mpmath.sqrt(2)                      # computed in a block of 50 digits ...
            after = str(x)                              # ... and printed after it, when mp.dps is 15 again
            advice = mpmath.mp.dps + 5                  # 20: not the digits that x was computed with
        finally:
            mpmath.mp.dps = saved

        def written_with(**more):
            p = Problem(1, **more)
            p.objective([1])
            p.linear_inequality(x, [-1])
            return p.text().split("\n")[3].split()[1]

        written = written_with()
        root2 = Fraction("1.41421356237309504880168872420969807856967187537694")

        def digits(number):
            return len(number.replace(".", "").lstrip("0"))

        ok = (digits(whole) == 50 and abs(Fraction(whole) - root2) < Fraction(1, 10 ** 48) and digits(after) <= 15
              and abs(Fraction(after) - root2) > Fraction(1, 10 ** 16) and abs(Fraction(written) - root2) < Fraction(1, 10 ** 49))
        failed += report(ok, "writer: str() of an mpmath number, and the number itself",
                         f"str() at mp.dps = 50: {digits(whole)} digits; after a block of 50 digits: {digits(after)}; the number handed to the writer: {digits(written)}")
        total += 1
        # "If you give digits, give the number of digits that the numbers were computed with: 50 here, where mp.dps + 5 is 20"
        fifty, twenty = written_with(digits=50), written_with(digits=advice)
        ok = (advice == 20 and digits(fifty) == 50 and abs(Fraction(fifty) - root2) < Fraction(1, 10 ** 48)
              and digits(twenty) == 20 and abs(Fraction(twenty) - root2) > Fraction(1, 10 ** 25))
        failed += report(ok, "writer: digits, after a block of 50 digits", f"digits=50 writes {digits(fifty)} digits of sqrt 2; digits=mp.dps + 5 is digits={advice} and writes {digits(twenty)}")
        total += 1

    # "In Mathematica an error of use does not stop the script": each .wl script of the example keeps what SconeWrite
    # returns and, in its last line, ends the kernel with exit status 1 unless that is the name of the file.
    for script, name in (("write_problem.wl", "problem.cone"), ("each_record.wl", "each_record.cone")):
        with open(os.path.join(folder, script)) as f:
            source = f.read()
        last = source.rstrip("\n").split("\n")[-1]
        ok = 'result = SconeWrite["%s"' % name in source and last.startswith('If[result =!= "%s", Exit[1]]' % name)
        failed += report(ok, f"writer: examples/06_write_your_own/{script}", "keeps what SconeWrite returns and tests it in its last line", last)
        total += 1
    return failed, total


# ---- the converter ----------------------------------------------------------------------------------------

def matrix_file(objective, normalization, blocks, keys=None):
    """the text of a matrix file; a block is a list of rows of entries, an entry the list of its constants"""
    def block(k, rows):
        one = {"polynomials": [[[[c] for c in entry] for entry in row] for row in rows]}
        one.update((keys or {}).get(k, {}))
        return one
    return json.dumps({"objective": objective, "normalization": normalization,
                       "PositiveMatrixWithPrefactorArray": [block(k, rows) for k, rows in enumerate(blocks)]})


def convert(name, text, more=()):
    """the converter on a matrix file given as text: exit status, what it printed, the records it wrote"""
    source, path = os.path.join(OUT, name + ".json"), os.path.join(OUT, name + ".cone")
    with open(source, "w") as f:
        f.write(text)
    if os.path.exists(path):
        os.remove(path)
    code, out = run([sys.executable, "-B", CONVERTER, source, path, "--check"] + list(more))
    try:
        with open(path) as f:
            lines = [ln for ln in f.read().split("\n")[:-1] if not ln.startswith("#")][3:]
    except OSError:
        lines = None
    return code, out, lines


UNIT = ["1", "0", "0"]
DISC = [[["1", "1", "0"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "-1", "0"]]]          # |y1 + i y2| <= 1
THIRD = "0." + "3" * 40
# what the tool decides: name, objective, normalization, blocks, the records that must be written, words of its summary
DECIDED = [
    ("a_disc", ["0", "1", "1"], UNIT, [DISC], ["D 1 0 0 1 0 0 1"], []),
    ("a_disc_with_a_radius_and_a_centre", ["0", "1", "0"], UNIT, [[[["1.75", "2", "0"], ["-0.5", "0", "3"]], [["-0.5", "0", "3"], ["0.25", "-2", "0"]]]],
     ["D 1 0.75 -0.5 2 0 0 3"], []),
    ("unitarity", ["0", "0", "1"], UNIT, [[[["2", "0", "-1"], ["0", "1", "0"]], [["0", "1", "0"], ["0", "0", "1"]]]], ["U 1 0 0 1"], []),
    ("a_disc_of_long_numbers", ["0", "1", "1"], UNIT, [[[["1", THIRD, "0"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "-" + THIRD, "0"]]]],
     ["D 1 0 0 %s 0 0 1" % THIRD], []),
    ("a_disc_up_to_rounding", ["0", "1", "1"], UNIT, [[[["1", THIRD, "0"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "-" + THIRD[:-1] + "4", "0"]]], [[["2", "-1", "-1"]]]],
     ["P 2", "1 %s 0" % THIRD, "0 0 1", "1 -%s4 0" % THIRD[:-1], "L 2 -1 -1"], ["block 0 (counting from 0) is a disc only up to the rounding of the file", "to 39 digits"]),
    ("a_matrix_that_is_no_disc", ["0", "1", "1"], UNIT, [[[["1", "1", "0"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "0", "-1"]]], [[["3", "-1", "-1"]]]],
     ["P 2", "1 1 0", "0 0 1", "1 0 -1", "L 3 -1 -1"], []),
    ("a_trace_that_is_not_positive", ["0", "1", "1"], UNIT, [[[["-1", "1", "0"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "-1", "0"]]], [[["3", "-1", "-1"]]]],
     ["P 2", "-1 1 0", "0 0 1", "1 -1 0", "L 3 -1 -1"], ["does not depend on the unknowns and is not positive"]),
    ("an_equality_with_a_factor", ["0", "1", "0"], UNIT, [DISC, [[["0", "1", "-1"]]], [[["0", "-2.50", "2.5"]]]], ["D 1 0 0 1 0 0 1", "E 0 1 -1"], []),
    ("an_equality_whose_second_row_stands_first", ["0", "1", "0"], UNIT, [[[["0", "-3", "3"]]], DISC, [[["0", "0.5", "-0.5"]]]], ["E 0 -3 3", "D 1 0 0 1 0 0 1"], []),
    ("two_rows_that_differ_in_the_constant", ["0", "1", "0"], UNIT, [DISC, [[["1", "1", "-1"]]], [[["1", "-1", "1"]]]], ["D 1 0 0 1 0 0 1", "L 1 1 -1", "L 1 -1 1"], []),
    ("rows_opposite_to_twelve_digits", ["0", "1", "0"], UNIT, [DISC, [[["0", "0.333333333333", "-1"]]], [[["0", "-0.333333333333", "1.000000000001"]]]],
     ["D 1 0 0 1 0 0 1", "L 0 0.333333333333 -1", "L 0 -0.333333333333 1.000000000001"], []),
    ("three_rows_one_equality", ["0", "1", "0"], UNIT, [DISC, [[["0", "1", "-1"]]], [[["0", "-1", "1"]]], [[["0", "2", "-2"]]]],
     ["D 1 0 0 1 0 0 1", "E 0 1 -1", "L 0 2 -2"], []),
    ("the_second_variable_is_fixed", ["1", "0", "1"], ["0", "1", "0"], [[[["1", "1", "0"], ["0", "0", "1"]], [["0", "0", "1"], ["-1", "1", "0"]]]], ["D 1 0 0 1 0 0 1"],
     ["the normalization fixes z_1 = 1"]),
    ("coupled_channels", ["0", "1", "1"], UNIT,
     [[[["1.5", "0", "0"], ["0", "1", "0"], ["0.25", "0", "0"], ["0", "0", "1"]], [["0", "1", "0"], ["1", "0", "0"], ["0", "0", "1"], ["0", "0", "0"]],
       [["0.25", "0", "0"], ["0", "0", "1"], ["0.5", "0", "0"], ["0", "-1", "0"]], [["0", "0", "1"], ["0", "0", "0"], ["0", "-1", "0"], ["1", "0", "0"]]]],
     ["C 2", "0.5 0.25 0 0 0 0", "0 0 1 0 0 1", "0 0 0 0 0 0"], []),
    ("four_rows_that_are_no_coupled_channels", ["0", "1", "1"], UNIT,
     [[[["1.5", "0", "0"], ["0", "1", "0"], ["0.25", "0", "0"], ["0", "0", "1"]], [["0", "1", "0"], ["1", "0", "0"], ["0", "0", "1"], ["0", "0", "0"]],
       [["0.25", "0", "0"], ["0", "0", "1"], ["0.5", "0", "0"], ["0", "-1", "0"]], [["0", "0", "1"], ["0", "0", "0"], ["0", "-1", "0"], ["2", "0", "0"]]]],
     ["P 4", "1.5 0 0", "0 1 0", "1 0 0", "0.25 0 0", "0 0 1", "0.5 0 0", "0 0 1", "0 0 0", "0 -1 0", "2 0 0"], []),
    # a normalization that is not a unit vector: every variable is an unknown, and the normalization is an equality
    ("a_disc_under_another_normalization", ["6", "-4", "5"], ["2", "-4", "1"],
     [[[["1", "-12", "3"]]], [[["3", "-4", "1"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "-4", "1"]]]],
     ["E -1 2 -4 1", "L 0 1 -12 3", "D 1 0 0 1 0 0 0 0 1"], ["the normalization is not a unit vector", "remove z_1"]),
    ("a_radius_that_does_not_end", ["0", "1", "1"], ["3", "0", "0"], [[[["1", "1", "0"], ["0", "0", "1"]], [["0", "0", "1"], ["1", "-1", "0"]]]],
     ["E -1 3 0 0", "P 2", "0 1 1 0", "0 0 0 1", "0 1 -1 0"], ["a number whose half has no decimal expansion that ends"]),
    ("an_equality_under_another_normalization", ["7", "5", "-5"], ["3", "1", "-5"],
     [[[["4", "3", "-15"]]], [[["-4", "-3", "15"]]], [[["4", "1", "-5"], ["0", "1", "0"]], [["0", "1", "0"], ["2", "1", "-5"]]]],
     ["E -1 3 1 -5", "E 0 4 3 -15", "D 1 0 0 1 0 0 1 0 0"], []),
]

# what is read as scone --pmp reads it: name, the text of the file, the records, words of the summary
BLOCK = '{"polynomials": [[[%s]]]}'
LENIENT = [
    ("numbers_without_quotes", '{"objective": [0, 1], "normalization": [1, 0], "PositiveMatrixWithPrefactorArray": [' + BLOCK % "[1.50], [-1]" + "]}", ["L 1.50 -1"], []),
    ("a_second_coefficient_that_is_zero", '{"objective": ["0", "1"], "normalization": ["1", "0"], "PositiveMatrixWithPrefactorArray": [' + BLOCK % '["2", "0.0"], ["-1", "0", "0e5"]' + "]}",
     ["L 2 -1"], []),
    ("an_empty_polynomial_and_a_number_alone", '{"objective": ["0", "1", "1"], "normalization": ["1", "0", "0"], "PositiveMatrixWithPrefactorArray": ['
     + BLOCK % '["2"], "-1", []' + "," + BLOCK % '["2"], [], ["-1"]' + "]}", ["L 2 -1 0", "L 2 0 -1"], []),
    ("the_blocks_before_the_objective", '{"PositiveMatrixWithPrefactorArray": [' + BLOCK % '["3"], ["-1"]' + '], "normalization": ["1", "0"], "objective": ["0", "1"], "other": {"a": [1, 2]}}',
     ["L 3 -1"], []),
    ("a_block_that_is_not_symmetric", '{"objective": ["0", "1"], "normalization": ["1", "0"], "PositiveMatrixWithPrefactorArray": [{"polynomials": '
     '[[[["2"], ["0"]], [["9"], ["9"]]], [[["0"], ["1"]], [["2"], ["0"]]]]}]}', ["D 2 0 0 0 1"], ["block 0 (counting from 0) is not symmetric", "its lower triangle is taken"]),
    ("a_prefactor_and_sample_scalings", '{"objective": ["0", "1"], "normalization": ["1", "0"], "PositiveMatrixWithPrefactorArray": ['
     '{"DampedRational": {"base": "0.0625", "constant": "2", "poles": ["-1"]}, "samplePoints": ["0.5"], "polynomials": [[[["3"], ["-1"]]]]}, '
     '{"sampleScalings": ["7"], "polynomials": [[[["0"], ["1"]]]]}]}', ["L 3 -1", "L 0 1"], []),
]

# what is refused: name, the text of the file, words of the one line
HEAD = '{"objective": ["0", "1"], "normalization": ["1", "0"], "PositiveMatrixWithPrefactorArray": ['
REFUSED = [
    ("a_polynomial_of_degree_one", HEAD + BLOCK % '["1"], ["1", "2"]' + "]}", ["block 0 (counting from 0), entry (0, 0), variable 1: a polynomial of degree 1 or more", "has to be sampled first"]),
    ("a_coefficient_of_1e-400", HEAD + BLOCK % '["1"], ["1", "1e-400"]' + "]}", ["a polynomial of degree 1 or more (its coefficient of degree 1 is '1e-400')"]),
    ("a_polynomial_of_degree_two", HEAD + BLOCK % '["1"], ["1", "0", "-3"]' + "]}", ["a polynomial of degree 2 or more"]),
    ("a_block_of_65_rows", HEAD + '{"polynomials": ' + json.dumps([[[["1"], ["1"]]] * 65] * 65) + "}]}", ["block 0 (counting from 0) has 65 rows", "at most 64"]),
    ("a_sample_scaling_that_is_negative", HEAD + '{"sampleScalings": ["-7"], "polynomials": [[[["3"], ["-1"]]]]}]}', ["block 0 (counting from 0): its sample scaling", "is not a positive number"]),
    ("a_prefactor_that_is_negative", HEAD + '{"prefactor": {"base": "1", "constant": "-2", "poles": []}, "polynomials": [[[["3"], ["-1"]]]]}]}', ["is not a positive number"]),
    ("no_normalization", '{"objective": ["0", "1"], "PositiveMatrixWithPrefactorArray": [' + BLOCK % '["1"], ["1"]' + "]}", ["no objective, or no normalization"]),
    ("a_normalization_of_zeros", '{"objective": ["0", "1"], "normalization": ["0", "0.0"], "PositiveMatrixWithPrefactorArray": [' + BLOCK % '["1"], ["1"]' + "]}",
     ["the normalization is a vector of zeros"]),
    ("lengths_that_differ", '{"objective": ["0", "1", "1"], "normalization": ["1", "0"], "PositiveMatrixWithPrefactorArray": [' + BLOCK % '["1"], ["1"]' + "]}",
     ["objective and normalization have different lengths, 3 and 2"]),
    ("no_blocks", '{"objective": ["0", "1"], "normalization": ["1", "0"]}', ["no PositiveMatrixWithPrefactorArray"]),
    ("a_block_without_polynomials", HEAD + '{"samplePoints": ["0"]}]}', ["block 0 (counting from 0) has no key \"polynomials\""]),
    ("an_entry_with_too_few_variables", HEAD + BLOCK % '["1"]' + "]}", ["block 0 (counting from 0), entry (0, 0): it holds 1 polynomials where one polynomial for each of the 2 variables"]),
    ("a_matrix_that_is_not_square", HEAD + '{"polynomials": [[[["1"], ["1"]], [["0"], ["1"]]]]}]}', ["its matrix is not square"]),
    ("a_fraction_for_a_number", HEAD + BLOCK % '["1/3"], ["1"]' + "]}", ["block 0 (counting from 0), entry (0, 0), variable 0: '1/3' is not a number"]),
    ("an_infinity", HEAD + BLOCK % '["inf"], ["1"]' + "]}", ["'inf' is not a number"]),
    ("text_that_is_not_json", HEAD + BLOCK % '["1"], ["1"]', ["is not JSON at character"]),
    ("nothing_besides_the_fixed_variable", '{"objective": ["1"], "normalization": ["1"], "PositiveMatrixWithPrefactorArray": [{"polynomials": [[[["1"]]]]}]}',
     ["no variable besides the one that the normalization fixes"]),
]

# ---- a key that stands twice, a text that is no number, a sample scaling that cannot be read ------------------
# Each file of the two tables below is also given to scone --pmp.  The rule: where scone --pmp refuses a file, or
# gives no result for it, the tool refuses it; where scone --pmp solves a file that says one thing only, the tool
# converts it, and the two runs agree.  The files are the unit disc |y1 + i y2| <= 1 with the objective y1 + y2,
# whose maximum is sqrt 2, and mostly a second block, the row 3 - y1 - y2 >= 0, which does not bind.
B = chr(92)             # a backslash: a number or a key written with an escape of JSON
ROOT2 = Fraction("1.41421356237309504880")
DISC_BLOCK = '{"polynomials": [[[["1"], ["1"], ["0"]], [["0"], ["0"], ["1"]]], [[["0"], ["0"], ["1"]], [["1"], ["-1"], ["0"]]]]}'
TWO_ROWS = '{"polynomials": [[[["0.5"], ["-1"], ["0"]]]]}, {"polynomials": [[[["0.5"], ["0"], ["-1"]]]]}'      # y1 <= 1/2 and y2 <= 1/2
ROW = '[[[["3"], ["-1"], ["-1"]]]]'
TOP = '"objective": ["0", "1", "1"], "normalization": ["1", "0", "0"]'
LIST = '"PositiveMatrixWithPrefactorArray": ['
ONE_ON_ONE = '{"base": "1", "constant": "1", "poles": []}'       # the prefactor 1


def keyed(keys):
    """the disc, and the row with further keys in its block"""
    return "{" + TOP + ", " + LIST + DISC_BLOCK + ", {" + keys + ', "polynomials": ' + ROW + "}]}"


def rowed(row):
    """the disc, and a 1 x 1 block whose three polynomials are given as text"""
    return "{" + TOP + ", " + LIST + DISC_BLOCK + ', {"polynomials": [[[' + row + "]]]}]}"


def poled(point, pole, constant):
    """the disc, and the row whose block has the prefactor constant / (x - pole) at the sample point x (None: no point)"""
    return keyed(('"samplePoints": ["%s"], ' % point if point is not None else "")
                 + '"prefactor": {"constant": "%s", "base": "1", "poles": ["%s"]}' % (constant, pole))


NO_LIST = "is not a list of decimal numbers with a first entry"
NO_PREFACTOR = "is not a prefactor of the form"
TWICE = 'the key "polynomials" stands twice in it'
MARGIN = "by 1e-16 to within 1e-22, where the sign of the factor x - pole is decided by a rounding"
# name, the text of the file, words of the one line of the tool, and what scone --pmp does with the file:
#   refuses    exit status 1, and its reader says why
#   no result  exit status 1, after "is not a result for the file as SDPB reads it"
#   solves     exit status 0, certified at sqrt 2.  The tool refuses such a file all the same: one that names a key
#              twice does not say which of the two is meant (scone --pmp takes the last), and for a pole within
#              1e-22 of 1e-16 above the sample point the sign that scone --pmp finds depends on its --prec
REFUSED_AS_SCONE = [
    ("the_list_of_blocks_twice", "{" + TOP + ", " + LIST + TWO_ROWS + "], " + LIST + DISC_BLOCK + "]}",
     ['the key "PositiveMatrixWithPrefactorArray" stands twice at the top of the file'], "solves"),
    ("the_list_of_blocks_twice_around_the_objective", "{" + LIST + TWO_ROWS + "], " + TOP + ", " + LIST + DISC_BLOCK + "]}",
     ['the key "PositiveMatrixWithPrefactorArray" stands twice at the top of the file'], "solves"),
    ("the_list_of_blocks_twice_before_the_objective", "{" + LIST + TWO_ROWS + "], " + LIST + DISC_BLOCK + "], " + TOP + "}",
     ['the key "PositiveMatrixWithPrefactorArray" stands twice at the top of the file'], "solves"),
    ("the_objective_twice", '{"objective": ["0", "1", "0"], "objective": ["0", "0", "1"], "normalization": ["1", "0", "0"], ' + LIST + DISC_BLOCK + "]}",
     ['the key "objective" stands twice at the top of the file'], "refuses"),
    ("the_normalization_twice", '{"objective": ["0", "1", "1"], "normalization": ["0", "1", "0"], "normalization": ["1", "0", "0"], ' + LIST + DISC_BLOCK + "]}",
     ['the key "normalization" stands twice at the top of the file'], "refuses"),
    ("an_empty_text_for_the_last_number", rowed('["3"], ["-1"], [""]'), ["block 1 (counting from 0), entry (0, 0), variable 2: '' is not a number"], "refuses"),
    ("an_empty_text_for_the_first_number", rowed('[""], ["-1"], ["-1"]'), ["block 1 (counting from 0), entry (0, 0), variable 0: '' is not a number"], "refuses"),
    ("an_empty_text_in_the_middle", rowed('["3"], [""], ["-1"]'), ["block 1 (counting from 0), entry (0, 0), variable 1: '' is not a number"], "refuses"),
    ("an_empty_text_under_another_normalization", '{"objective": ["0", "1", "1"], "normalization": ["2", "-4", "1"], ' + LIST
     + '{"polynomials": [[[["4"], ["-8"], [""]], [["0"], ["1"], ["0"]]], [[["0"], ["1"], ["0"]], [["0"], ["0"], ["2"]]]]}, {"polynomials": [[[["1"], ["-12"], ["3"]]]]}]}',
     ["block 0 (counting from 0), entry (0, 0), variable 2: '' is not a number"], "refuses"),
    ("a_blank_for_a_number", rowed('["3"], ["-1"], [" "]'), ["block 1 (counting from 0), entry (0, 0), variable 2: ' ' is not a number"], "refuses"),
    ("a_blank_behind_a_number", rowed('["3 "], ["-1"], ["-1"]'), ["block 1 (counting from 0), entry (0, 0), variable 0: '3 ' is not a number"], "refuses"),
    ("a_number_written_with_an_escape", rowed('["3"], ["-' + B + 'u0031"], ["-1"]'), ['block 1 (counting from 0): a backslash stands in its key "polynomials"'], "refuses"),
    ("a_number_of_the_objective_written_with_an_escape", '{"objective": ["0", "1", "' + B + 'u0031"], "normalization": ["1", "0", "0"], ' + LIST + DISC_BLOCK + "]}",
     ["objective: a backslash stands in it"], "refuses"),
    ("the_key_polynomials_written_with_an_escape", "{" + TOP + ", " + LIST + DISC_BLOCK + ', {"polynomi' + B + 'u0061ls": ' + ROW + "}]}",
     ['block 1 (counting from 0) has no key "polynomials"'], "refuses"),
    ("the_key_objective_written_with_an_escape", '{"objecti' + B + 'u0076e": ["0", "1", "1"], "normalization": ["1", "0", "0"], ' + LIST + DISC_BLOCK + "]}",
     ["the matrix file has no objective, or no normalization"], "refuses"),
    ("sample_scalings_that_are_a_text", keyed('"sampleScalings": "7"'), ['block 1 (counting from 0): its key "sampleScalings" ' + NO_LIST], "no result"),
    ("sample_scalings_with_a_second_entry_that_is_no_number", keyed('"sampleScalings": ["7", "x"]'), ['its key "sampleScalings" ' + NO_LIST], "no result"),
    ("sample_scalings_with_a_blank_in_front_of_a_number", keyed('"sampleScalings": [" 7"]'), ['its key "sampleScalings" ' + NO_LIST], "no result"),
    ("sample_scalings_written_with_an_escape", keyed('"sampleScalings": ["' + B + 'u0037"]'), ['its key "sampleScalings" ' + NO_LIST], "no result"),
    ("an_empty_list_of_sample_scalings", keyed('"sampleScalings": []'), ['its key "sampleScalings" ' + NO_LIST], "no result"),
    ("a_prefactor_that_is_null", keyed('"prefactor": null'), ['block 1 (counting from 0): its key "prefactor" ' + NO_PREFACTOR], "no result"),
    ("a_prefactor_that_is_a_text", keyed('"DampedRational": "1"'), ['its key "DampedRational" ' + NO_PREFACTOR], "no result"),
    ("a_prefactor_with_a_pole_that_is_no_number", keyed('"prefactor": {"base": "1", "constant": "1", "poles": ["x"]}'), ['its key "prefactor" ' + NO_PREFACTOR], "no result"),
    ("a_prefactor_with_a_key_written_with_an_escape", keyed('"prefactor": {"base": "1", "con' + B + 'u0073tant": "1", "poles": []}'), ['its key "prefactor" ' + NO_PREFACTOR], "no result"),
    ("sample_points_that_are_no_numbers_and_no_prefactor", keyed('"samplePoints": ["x"]'), ['block 1 (counting from 0): its key "samplePoints" ' + NO_LIST], "no result"),
    ("an_empty_list_of_sample_points_next_to_a_prefactor", keyed('"samplePoints": [], "DampedRational": ' + ONE_ON_ONE), ['its key "samplePoints" ' + NO_LIST], "no result"),
    ("the_prefactor_three_times_the_last_negative", keyed('"prefactor": ' + ONE_ON_ONE + ', "DampedRational": ' + ONE_ON_ONE + ', "prefactor": {"base": "1", "constant": "-1", "poles": []}'),
     ["block 1 (counting from 0): its sample scaling", "is not a positive number"], "no result"),
    ("a_prefactor_without_its_constant", keyed('"prefactor": {"base": "1", "poles": []}'), ["its sample scaling", "is not a positive number"], "no result"),
    # numbers beyond what scone holds: it reads 1e400000000 as an infinity and 1e-400000000 as zero, and 0.5^(1e10) is zero for it
    ("a_sample_scaling_that_scone_holds_as_an_infinity", keyed('"sampleScalings": ["1e400000000"]'), ["its sample scaling", "is not shown to be a positive number"], "no result"),
    ("a_sample_scaling_that_scone_holds_as_zero", keyed('"sampleScalings": ["1e-400000000"]'), ["its sample scaling", "is not shown to be a positive number"], "no result"),
    ("a_prefactor_that_scone_holds_as_zero", keyed('"prefactor": {"base": "0.5", "constant": "1", "poles": []}, "samplePoints": ["1e10"]'),
     ["its sample scaling", "is not shown to be a positive number"], "no result"),
    # the key "polynomials" twice in one block: scone --pmp reads both matrices and keeps the last; it refuses the file
    # if it cannot read the first, here a polynomial of degree one, 3 + x - y1 - y2, before the row 0.5 - y1 >= 0
    ("the_key_polynomials_twice_the_last_a_disc", "{" + TOP + ", " + LIST + '{"polynomials": [[[["0.5"], ["-1"], ["0"]]]], "polynomials": '
     + DISC_BLOCK[len('{"polynomials": '):] + "]}", ["block 0 (counting from 0): " + TWICE, "which of the two matrices is meant"], "solves"),
    ("the_key_polynomials_twice_the_first_of_degree_one", "{" + TOP + ", " + LIST + DISC_BLOCK
     + ', {"polynomials": [[[["3", "1"], ["-1"], ["-1"]]]], "polynomials": [[[["0.5"], ["-1"], ["0"]]]]}]}', ["block 1 (counting from 0): " + TWICE], "refuses"),
    # A pole next to the sample point.  A factor x - pole below 1e-16 in size counts as +1e-16.  At the point 3 with the
    # pole 3.0000000000000001 the factor is -1e-16 exactly, so with the constant -1 the scaling is positive; scone --pmp,
    # which rounds the two numbers to 768 bits, takes the factor for +1e-16 and gives no result.  1e-23 further up it
    # finds the factor negative, as the exact numbers say, and solves; the tool refuses both, inside its margin of 1e-22.
    ("a_pole_1e-16_above_the_sample_point", poled("3", "3.0000000000000001", "-1"),
     ["block 1 (counting from 0): its sample scaling", "is not shown to be a positive number: its pole 3.0000000000000001 lies above the sample point 3 " + MARGIN],
     "no result"),
    ("a_pole_inside_the_margin_above_the_sample_point", poled("3", "3.00000000000000010000001", "-1"), ["its pole 3.00000000000000010000001 lies above the sample point 3 " + MARGIN],
     "solves"),
    ("a_pole_inside_the_margin_below_1e-16_without_a_sample_point", poled(None, "0.9999999e-16", "1"), ["its pole 9.999999e-17 lies above the sample point 0 " + MARGIN], "solves"),
]

# name, the text of the file, the records that must be written; scone --pmp and scone --cone must both end certified at sqrt 2
DISC_AND_ROW = ["D 1 0 0 1 0 0 1", "L 3 -1 -1"]
READ_AS_SCONE = [
    ("sample_scalings_of_which_the_first_counts", keyed('"sampleScalings": ["7", "-3"]'), DISC_AND_ROW),
    ("sample_scalings_next_to_a_prefactor_that_is_then_not_read", keyed('"sampleScalings": ["2"], "prefactor": null'), DISC_AND_ROW),
    ("both_spellings_of_the_prefactor_the_last_positive", keyed('"prefactor": {"base": "1", "constant": "-1", "poles": []}, "DampedRational": ' + ONE_ON_ONE), DISC_AND_ROW),
    ("a_prefactor_with_two_poles_above_the_sample_point", keyed('"prefactor": {"base": "0.5", "constant": "2", "poles": ["1", "2"]}, "samplePoints": ["0.5"]'), DISC_AND_ROW),
    ("a_reduced_scaling_that_is_negative", keyed('"reducedSampleScalings": ["-7"]'), DISC_AND_ROW),
    ("sample_points_without_quotes_and_a_further_key_in_the_prefactor", keyed('"prefactor": {"base": "1", "constant": "1", "poles": [], "other": {"a": [1, "b"]}}, "samplePoints": [0.5, 2]'),
     DISC_AND_ROW),
    ("a_prefactor_at_a_large_sample_point", keyed('"prefactor": {"base": "0.5", "constant": "1", "poles": []}, "samplePoints": ["100000"]'), DISC_AND_ROW),
    ("an_escape_in_a_key_that_is_passed_over", keyed('"note": "a ' + B + '"quoted' + B + '" word"'), DISC_AND_ROW),
    ("a_key_written_with_an_escape_is_another_key", "{" + TOP + ', "objecti' + B + 'u0076e": ["9", "9", "9"], ' + LIST + DISC_BLOCK + ', {"polynomials": ' + ROW + "}]}", DISC_AND_ROW),
    ("blanks_in_front_of_a_number", rowed('["  3"], [" -1"], ["-1"]'), DISC_AND_ROW),
    # a pole next to the sample point, outside the margin of the tool: 2e-22 beyond 1e-16 above the point 3; and inside it
    # at the sample point 0, where nothing is subtracted and a pole of 1e-16 or more is not below 1e-16 for scone --pmp
    ("a_pole_outside_the_margin_above_the_sample_point", poled("3", "3.0000000000000001000002", "-1"), DISC_AND_ROW),
    ("a_pole_of_1e-16_without_a_sample_point", poled(None, "1e-16", "-1"), DISC_AND_ROW),
    ("a_pole_of_1e-16_at_the_sample_point_0", poled("0", "0.0000000000000001", "-0.5"), DISC_AND_ROW),
    ("a_pole_1e-16_below_the_sample_point", poled("3.0000000000000001", "3", "1"), DISC_AND_ROW),
]

# ---- a Hermitian matrix in real form, and the order in which the records are tried ------------------------------
# Four unknowns.  Two discs bound them: |y1 + i y2| <= 1 and |y3 + i y4| <= 1.  The Hermitian matrix
# M = [[y1, conj w], [w, y2]] with w = y3 + i y4 is positive semidefinite where |w|^2 <= y1 y2, and y1 y2 is at most
# 1/2 on the first disc: the largest y3 + y4 is 1, at y1 = y2 = 1 / sqrt 2 and y3 = y4 = 1/2.  SDPB has real matrices
# only, and its file holds M = A + i B as the block [[A, -B], [B, A]] of four rows, with A = [[y1, y3], [y3, y2]] and
# B = [[0, -y4], [y4, 0]].  An entry is the list of its five numbers, for z_0 (fixed at 1) and y1 ... y4.
def five(**numbers):
    """the five numbers of an entry: its constant c, and its coefficients of y1 ... y4"""
    return [numbers.get(name, "0") for name in ("c", "y1", "y2", "y3", "y4")]


O, Y1, Y2, Y3, Y4, MINUS_Y4 = five(), five(y1="1"), five(y2="1"), five(y3="1"), five(y4="1"), five(y4="-1")
DISC_12 = [[five(c="1", y1="1"), Y2], [Y2, five(c="1", y1="-1")]]
DISC_34 = [[five(c="1", y3="1"), Y4], [Y4, five(c="1", y3="-1")]]
REAL_FORM = [[Y1, Y3, O, Y4],
             [Y3, Y2, MINUS_Y4, O],
             [O, MINUS_Y4, Y1, Y3],
             [Y4, O, Y3, Y2]]
TWO_DISCS = ["D 1 0 0 1 0 0 1 0 0 0 0", "D 1 0 0 0 0 0 0 1 0 0 1"]
H_2 = ["H 2", "0 0 1 0 0 0 0 0 0 0", "0 0 0 0 0 0 1 0 0 1", "0 0 0 0 1 0 0 0 0 0"]             # M_00 = y1, M_10 = y3 + i y4, M_11 = y2
P_4 = ["P 4", "0 1 0 0 0", "0 0 0 1 0", "0 0 1 0 0", "0 0 0 0 0", "0 0 0 0 -1", "0 1 0 0 0", "0 0 0 0 1", "0 0 0 0 0", "0 0 0 1 0", "0 0 1 0 0"]
OBJECTIVE_34 = ["0", "0", "0", "1", "1"]
UNIT_5 = ["1", "0", "0", "0", "0"]


def changed(block, changes):
    """a copy of a block with some entries replaced: {(row, column): entry}"""
    rows = [list(row) for row in block]
    for (i, j), new in changes.items():
        rows[i][j] = new
    return rows


THIRD_16, THIRD_16_UP = "0.3333333333333333", "0.3333333333333334"
# name, objective, normalization, blocks, the records that must be written, words of the summary, the optimum where it
# is known exactly (None: the two runs are compared with each other), must scone count the same constraint rows for both
HERMITIAN = [
    ("a_hermitian_matrix_in_real_form", OBJECTIVE_34, UNIT_5, [DISC_12, DISC_34, REAL_FORM], TWO_DISCS + H_2, ["1 H (Hermitian matrix, from its real form)"], Fraction(1), True),
    # the example of the head of the tool, with one unknown: [[1, -i y1], [i y1, 1]] is positive semidefinite for |y1| <= 1
    ("the_example_of_the_tool", ["0", "1"], ["1", "0"],
     [[[["1", "0"], ["0", "0"], ["0", "0"], ["0", "1"]], [["0", "0"], ["1", "0"], ["0", "-1"], ["0", "0"]],
       [["0", "0"], ["0", "-1"], ["1", "0"], ["0", "0"]], [["0", "1"], ["0", "0"], ["0", "0"], ["1", "0"]]]],
     ["H 2", "1 0 0 0", "0 0 0 1", "1 0 0 0"], [], Fraction(1), False),
    # the same numbers in other notations are the same numbers: 1.0 for 1, -0 for 0, +1 and 1e0 against 1
    ("a_real_form_in_other_notations", OBJECTIVE_34, UNIT_5,
     [DISC_12, DISC_34, changed(REAL_FORM, {(2, 2): five(y1="1.0"), (3, 2): five(y3="1e0"), (3, 3): five(y2="+1"), (2, 0): five(c="-0", y4="0.0"), (2, 1): five(y4="-1.00"),
                                           (1, 2): five(y4="-1.00"), (2, 3): five(y3="1e0")})],
     TWO_DISCS + H_2, [], Fraction(1), True),
    # under a normalization that is not a unit vector, (2, 0, 0, 0, 0), every variable is an unknown; the constants of the discs are doubled
    ("a_real_form_under_another_normalization", OBJECTIVE_34, ["2", "0", "0", "0", "0"],
     [[[five(c="2", y1="1"), Y2], [Y2, five(c="2", y1="-1")]], [[five(c="2", y3="1"), Y4], [Y4, five(c="2", y3="-1")]], REAL_FORM],
     ["E -1 2 0 0 0 0", "D 1 0 0 0 0 1 0 0 1 0 0 0 0", "D 1 0 0 0 0 0 0 0 0 1 0 0 1",
      "H 2", "0 0 0 0 1 0 0 0 0 0 0 0", "0 0 0 0 0 0 0 0 1 0 0 1", "0 0 0 0 0 0 1 0 0 0 0 0"], ["the normalization is not a unit vector"], Fraction(1), False),
    # the order: a 2 x 2 block [[a, 0], [0, a]] is a real form with k = 1.  With a = 0.5 - y1 it is no disc, and is H 1;
    # the largest y1 + y2 on the unit disc with y1 <= 1/2 is 1/2 + sqrt(3)/2
    ("a_two_by_two_real_form_is_H_1", ["0", "1", "1"], UNIT, [DISC, [[["0.5", "-1", "0"], ["0", "0", "0"]], [["0", "0", "0"], ["0.5", "-1", "0"]]]],
     ["D 1 0 0 1 0 0 1", "H 1", "0.5 0 -1 0 0 0"], ["1 H (Hermitian matrix, from its real form)"], Fraction("1.3660254037844386467637"), True),
    # with a = 3, a positive constant, the same block is a disc of radius 3 with S = 0, and the disc is tried first
    ("a_two_by_two_real_form_that_is_a_disc", ["0", "1", "1"], UNIT, [DISC, [[["3", "0", "0"], ["0", "0", "0"]], [["0", "0", "0"], ["3", "0", "0"]]]],
     ["D 1 0 0 1 0 0 1", "D 3 0 0 0 0 0 0"], ["2 D (disc)"], ROOT2, False),
    # with a = -3 the sum of the diagonal is constant and not positive: no disc, and the real form is tried next
    ("a_two_by_two_real_form_whose_trace_is_negative", ["0", "1", "1"], UNIT, [DISC, [[["-3", "0", "0"], ["0", "0", "0"]], [["0", "0", "0"], ["-3", "0", "0"]]]],
     ["D 1 0 0 1 0 0 1", "H 1", "-3 0 0 0 0 0"], ["1 H (Hermitian matrix, from its real form)"], "infeasible", False),
    # the 4 x 4 unit matrix is both coupled channels (S = 0) and a real form (A = 1, B = 0): coupled channels are tried first
    ("the_unit_matrix_is_coupled_channels", ["0", "1", "1"], UNIT,
     [DISC, [[["1" if i == j else "0", "0", "0"] for j in range(4)] for i in range(4)]],
     ["D 1 0 0 1 0 0 1", "C 2", "0 0 0 0 0 0", "0 0 0 0 0 0", "0 0 0 0 0 0"], ["1 C (coupled channels)"], ROOT2, False),
    # the real form only up to rounding: the two diagonal quarters differ in the sixteenth digit of one number
    ("a_real_form_up_to_rounding", OBJECTIVE_34, UNIT_5,
     [DISC_12, DISC_34, changed(REAL_FORM, {(0, 0): five(y1=THIRD_16), (2, 2): five(y1=THIRD_16_UP)})],
     TWO_DISCS + ["P 4", "0 %s 0 0 0" % THIRD_16] + P_4[2:6] + ["0 %s 0 0 0" % THIRD_16_UP] + P_4[7:],
     ["block 2 (counting from 0) is the real form [[A, -B], [B, A]] of a Hermitian matrix only up to the rounding of the file", "agree to 15 digits",
      "between entries (0, 0) and (2, 2), at variable 1 of the file", "It is written as a matrix, P 4"], None, False),
    # A not symmetric: the upper left quarter, and the lower right one that repeats it, have y3 below the diagonal and
    # 2 y3 above it.  The block of the file is then not symmetric, and it is not written as H k
    ("a_block_whose_quarter_A_is_not_symmetric", OBJECTIVE_34, UNIT_5,
     [DISC_12, DISC_34, changed(REAL_FORM, {(0, 1): five(y3="2"), (2, 3): five(y3="2")})],
     TWO_DISCS + P_4, ["block 2 (counting from 0) is not symmetric (entries (0, 1) and (1, 0) differ)", "its lower triangle is taken"], None, False),
    # the two diagonal quarters differ: 2 y2 in the lower right one
    ("diagonal_quarters_that_differ", OBJECTIVE_34, UNIT_5, [DISC_12, DISC_34, changed(REAL_FORM, {(3, 3): five(y2="2")})],
     TWO_DISCS + P_4[:10] + ["0 0 2 0 0"], [], None, False),
    # B not antisymmetric: the lower left quarter is [[0, y4], [y4, 0]], symmetric
    ("a_quarter_B_that_is_symmetric", OBJECTIVE_34, UNIT_5,
     [DISC_12, DISC_34, changed(REAL_FORM, {(2, 1): Y4, (1, 2): Y4})],
     TWO_DISCS + P_4[:5] + ["0 0 0 0 1"] + P_4[6:], [], None, False),
    # B not antisymmetric: an entry on the diagonal of the lower left quarter that is not zero
    ("a_quarter_B_with_a_diagonal_that_is_not_zero", OBJECTIVE_34, UNIT_5,
     [DISC_12, DISC_34, changed(REAL_FORM, {(2, 0): five(y4="0.25"), (0, 2): five(y4="0.25")})],
     TWO_DISCS + P_4[:4] + ["0 0 0 0 0.25"] + P_4[5:], [], None, False),
]


def many_hermitian(count):
    """A matrix file with 12 unknowns: six discs |y_(2j-1) + i y_(2j)| <= 1, and `count` Hermitian 3 x 3 matrices in real
    form, 6 x 6 blocks.  Matrix b is c + sum_v y_v H_v with c = 0.05, 0.10 or 0.15 on its diagonal, so that it is positive
    definite at y = 0 and not on all of the discs: without the matrices the largest value of the objective would be
    1.7536, the sum of the lengths of its six pairs of coefficients.  A Hermitian 3 x 3 matrix has nine real entries: three on the
    diagonal, and the real and the imaginary parts of the three below it.  Entry q of matrix b has the coefficient 0.09
    at the unknown (q + b) mod 12 and -0.01, 0 or 0.01 at the others: nine rows of which each is largest in a column of
    its own, and therefore independent.  scone must then count 9 constraint rows for each of these blocks."""
    def number(b, q, v):
        return Fraction(9, 100) if v == (q + b) % 12 else Fraction((b + 2 * q + 3 * v) % 3 - 1, 100)

    def text(x):
        hundredths = abs(x.numerator * 100 // x.denominator)
        return "%s%d.%02d" % ("-" if x < 0 else "", hundredths // 100, hundredths % 100)

    blocks = []
    for j in range(6):
        a, b, c = ["0"] * 13, ["0"] * 13, ["0"] * 13
        a[0] = c[0] = "1"
        a[2 * j + 1], c[2 * j + 1], b[2 * j + 2] = "1", "-1", "1"
        blocks.append([[a, b], [b, c]])
    below = {(1, 0): 0, (2, 0): 1, (2, 1): 2}
    for b in range(count):
        re = [[None] * 3 for _ in range(3)]
        im = [[None] * 3 for _ in range(3)]
        for i in range(3):
            re[i][i] = [Fraction(1 + (b + i) % 3, 20)] + [number(b, i, v) for v in range(12)]
            im[i][i] = [Fraction(0)] * 13
        for (i, j), q in below.items():
            re[i][j] = re[j][i] = [Fraction(0)] + [number(b, 3 + q, v) for v in range(12)]
            im[i][j] = [Fraction(0)] + [number(b, 6 + q, v) for v in range(12)]
            im[j][i] = [-x for x in im[i][j]]
        full = [[None] * 6 for _ in range(6)]
        for i in range(3):
            for j in range(3):
                full[i][j] = full[3 + i][3 + j] = [text(x) for x in re[i][j]]
                full[3 + i][j] = [text(x) for x in im[i][j]]
                full[i][3 + j] = [text(-x) for x in im[i][j]]
        blocks.append(full)
    objective = ["0"] + [text(Fraction((5 * v) % 7 - 3, 10)) for v in range(12)]
    return matrix_file(objective, ["1"] + ["0"] * 12, blocks)


# line 1 of a file of --objectives: a list for a matrix file (--pmp), a list for a native file (--cone)
MATRIX_LIST = "scone-matrix-objectives 1\n"
NATIVE_LIST = "scone-objectives 3\n"


def several_objectives():
    """A file for --objectives of scone, written for the matrix file, is converted by --objectives IN OUT; scone then
    finds the same bounds from both inputs.  The file for the matrix file begins with "scone-matrix-objectives 1",
    the converted one with "scone-objectives 3", and each objective of the converted file is written as line 3 of
    the native file, its constant first.  Example 2 (z_0 is fixed: its number stays in front, where the constant
    stands, and only the first line changes), and a file whose normalization is not a unit vector (the constant 0 is
    put in front).  A file for the matrix file without that first line, or with another, is refused at line 1 with
    the words of scone --pmp; --check refuses a converted file without its first line with the words of scone --cone."""
    failed = total = 0

    def objectives(tag, source, given, want, answers):
        nonlocal failed, total
        before, after, cone = (os.path.join(OUT, tag + suffix) for suffix in ("_matrix.txt", "_native.txt", ".cone"))
        with open(before, "w") as f:
            f.write(given)
        code, out = run([sys.executable, "-B", CONVERTER, source, cone, "--objectives", before, after, "--check"])
        try:
            with open(after) as f:
                text = f.read()
        except OSError:
            text = None
        failed += report(code == 0 and text == want and out.count("no difference") == 2 and "the %d objectives of" % len(answers) in out,
                         f"converter: --objectives, {tag.replace('_', ' ')}", f"exit {code}   labels, comments and empty lines on their lines; --check compares both files", out)
        total += 1
        c1, out1 = run([SCONE, "--pmp", source, "--objectives", before, "--quiet", "--threads", "2", "--out", os.path.join(OUT, tag + "_matrix")])
        c2, out2 = run([SCONE, "--cone", cone, "--objectives", after, "--quiet", "--threads", "2", "--out", os.path.join(OUT, tag + "_native")])
        ok, said = c1 == 0 and c2 == 0, []
        for label, answer, exact in answers:
            lo1, up1 = bounds_of(os.path.join(OUT, tag + "_matrix", label))
            lo2, up2 = bounds_of(os.path.join(OUT, tag + "_native", label))
            inside = encloses if exact else near
            ok = ok and inside(c1, lo1, up1, answer) and inside(c2, lo2, up2, answer) and agree(lo1, up1, lo2, up2)
            said.append(f"{label} {show(lo1)} and {show(lo2)}")
        failed += report(ok, f"converter: --objectives, {tag.replace('_', ' ')}, the two runs", f"exit {c1} and {c2}   " + "; ".join(said), out1 + out2)
        total += 1

    example = os.path.join(EXAMPLES, "02_toy_sdpb", "problem.json")
    objectives("the_objectives_of_example_2", example,
               MATRIX_LIST + "largest_z4:    0 0 0 0 1\n# three more, after an empty line\n\nsmallest_z4:   0 0 0 0 -1\nlargest_z2:\t0 0 1 0 0\n2 0 1 0 0\n",
               NATIVE_LIST + "largest_z4: 0 0 0 0 1\n# three more, after an empty line\n\nsmallest_z4: 0 0 0 0 -1\nlargest_z2: 0 0 1 0 0\n2 0 1 0 0\n",
               (("largest_z4", Fraction(13, 5), True), ("smallest_z4", Fraction(6, 5), True), ("largest_z2", Fraction(2, 5), True), ("obj3", Fraction(12, 5), True)))
    # the normalization (2, 0, 0) fixes z_0 = 1/2; the block is the unit disc |z_1 + i z_2| <= 1 with its constants doubled
    other = os.path.join(OUT, "objectives_under_another_normalization.json")
    with open(other, "w") as f:
        f.write('{"objective": ["0", "1", "1"], "normalization": ["2", "0", "0"], ' + LIST
                + '{"polynomials": [[[["2"], ["1"], ["0"]], [["0"], ["0"], ["1"]]], [[["0"], ["0"], ["1"]], [["2"], ["-1"], ["0"]]]]}]}')
    objectives("objectives_under_another_normalization", other, MATRIX_LIST + "largest_sum: 0 1 1\nwith_z0: 4 1 0\n",
               NATIVE_LIST + "largest_sum: 0 0 1 1\nwith_z0: 0 4 1 0\n",
               (("largest_sum", ROOT2, False), ("with_z0", Fraction(3), True)))

    # without --objectives one line of the summary names it
    cone = os.path.join(OUT, "objectives_not_asked.cone")
    code, out = run([sys.executable, "-B", CONVERTER, example, cone])
    failed += report(code == 0 and "several objectives: a file for --objectives" in out and "--objectives IN OUT converts it" in out,
                     "converter: without --objectives, one line names it", f"exit {code}", out)
    total += 1
    # what is refused: the file of objectives is read before anything is written
    for name, given, more, status, words in (
            ("an_objective_with_too_few_numbers", MATRIX_LIST + "a: 0 0 0 0 1\nb: 0 0 0 1\n", None, 1, "line 3: this objective has 4 numbers, and it needs 5"),
            ("an_objective_with_text_that_is_no_number", MATRIX_LIST + "a: 0 0 x 0 1\n", None, 1, "line 2: 'x' is not a number"),
            ("a_file_without_an_objective", MATRIX_LIST + "# nothing\n\n", None, 1, "the file holds no objective"),
            ("a_file_of_its_first_line_alone", MATRIX_LIST, None, 1, "the file holds no objective"),
            ("one_file_named_for_both_files_of_objectives", MATRIX_LIST + "a: 0 0 0 0 1\n", "same", 2, "name one file"),
            ("the_matrix_file_named_as_the_file_to_write", MATRIX_LIST + "a: 0 0 0 0 1\n", "matrix", 2, "name one file"),
            ("one_name_behind_the_option", MATRIX_LIST + "a: 0 0 0 0 1\n", "one", 2, "an option without its value")):
        copy, before, after, cone = (os.path.join(OUT, name + suffix) for suffix in (".json", "_matrix.txt", "_native.txt", ".cone"))
        for old in (after, cone):
            if os.path.exists(old):
                os.remove(old)
        with open(before, "w") as f:
            f.write(given)
        with open(example, "rb") as f:
            kept = f.read()
        with open(copy, "wb") as f:               # (a copy of the matrix file: one of the cases names it as a file to write)
            f.write(kept)
        cmd = [sys.executable, "-B", CONVERTER, copy, cone, "--objectives", before, after]
        if more == "same":
            cmd[-1] = before
        elif more == "matrix":
            cmd[-1] = copy
        elif more == "one":
            cmd = cmd[:-1]
        code, out = run(cmd)
        with open(copy, "rb") as f:
            untouched = f.read() == kept
        failed += report(code == status and words in out and not os.path.exists(cone) and not os.path.exists(after) and untouched,
                         "converter refuses: " + name.replace("_", " "), f"exit {code}; nothing is written   {out.strip()[-100:]}", out)
        total += 1

    # A file whose line 1 is not the first line of a list for a matrix file is refused there, in the words of scone --pmp
    # on the same two files.  A list without a first line gives the tool no way to know whether it was
    # written for the matrix file, where adding the line is enough, or for a native file, where its constant stands
    # last, and it refuses both, as scone does.
    for name, given in (("a_list_without_its_first_line", "largest_z4: 0 0 0 0 1\n"),
                        ("a_list_for_a_native_file", NATIVE_LIST + "largest_y4: 0 0 0 0 1\n"),
                        ("a_first_line_of_another_version", "scone-matrix-objectives 2\nlargest_z4: 0 0 0 0 1\n"),
                        ("a_comment_before_the_first_line", "# the objectives\n" + MATRIX_LIST + "largest_z4: 0 0 0 0 1\n")):
        before, after, cone = (os.path.join(OUT, name + suffix) for suffix in ("_matrix.txt", "_native.txt", ".cone"))
        for old in (after, cone):
            if os.path.exists(old):
                os.remove(old)
        with open(before, "w") as f:
            f.write(given)
        code, out = run([sys.executable, "-B", CONVERTER, example, cone, "--objectives", before, after])
        c1, out1 = run([SCONE, "--pmp", example, "--objectives", before, "--quiet", "--threads", "2", "--out", os.path.join(OUT, name)])
        said = re.search(re.escape(before) + r", line 1: (.*)", out1)
        same = said is not None and ("%s: line 1: %s" % (before, said.group(1))) in out
        failed += report(code == 1 and c1 == 1 and same and out.count("\n") == 1 and "Nothing is written." in out and not os.path.exists(cone)
                         and not os.path.exists(after), "converter refuses at line 1: " + name.replace("_", " "),
                         f"exit {code}, scone --pmp exit {c1}; the words of scone; nothing is written   {out.strip()[-80:]}", out + out1)
        total += 1

    # --check reads the converted file as scone --cone reads it: without its first line the
    # file is refused, and the difference that --check prints is the line of scone on that file
    tag = "the_objectives_of_example_2"
    before, after, cone = (os.path.join(OUT, tag + suffix) for suffix in ("_matrix.txt", "_native.txt", ".cone"))
    old = os.path.join(OUT, tag + "_native_without_its_first_line.txt")
    try:
        with open(after) as f, open(old, "w") as g:
            g.write(f.read().split("\n", 1)[1])
        with open(example) as f:
            conversion, _ = pmp_to_cone.read(f.read())
        found, _ = pmp_to_cone.check_objectives(conversion, before, old, 3, 1)
    except OSError as bad:
        found = [str(bad)]
    c1, out1 = run([SCONE, "--cone", cone, "--objectives", old, "--quiet", "--threads", "2", "--out", os.path.join(OUT, tag + "_without_its_first_line")])
    said = re.search(re.escape(old) + r", line 1: .*", out1)
    failed += report(c1 == 1 and said is not None and found == [said.group(0)], "converter: --check on a converted file without its first line",
                     f"scone --cone exit {c1}; --check prints the line of scone   {found[0][-80:] if found else 'nothing found'}", out1)
    total += 1
    return failed, total


def rows_of(out):
    """the count of constraint rows that a report of scone gives; None where it gives none"""
    m = re.search(r"constraint rows (\d+)", out)
    return int(m.group(1)) if m else None


def hermitian(py):
    """A Hermitian matrix in real form is written as H k, and the order in which the records are tried: the tool, then
    both runs of the solver, which must agree; where the table says so, scone must count the same constraint rows for
    the matrix file and for the converted file."""
    failed = total = 0
    for name, objective, normalization, blocks, want, words, optimum, same_rows in HERMITIAN:
        code, out, lines = convert(name, matrix_file(objective, normalization, blocks))
        # a note is printed exactly where the table expects it, and "written as a matrix" only where a record P is
        notes = all((note in out) == any(note in w for w in words) for note in ("only up to the rounding", "is not symmetric"))
        notes = notes and ("written as a matrix" not in out or any(line.startswith("P ") for line in want))
        failed += report(code == 0 and lines == want and all(w in out for w in words) and "no difference" in out and notes, "converter decides: " + name.replace("_", " "),
                         f"exit {code}   {lines if lines != want else str(len(want)) + ' lines as expected'}", out)
        total += 1
        if py and lines is not None:
            ok, said = obeys(py, os.path.join(OUT, name + ".cone"))
            failed += report(ok, "converter: " + name.replace("_", " ") + ", tools/check_cone.py", "the converted file obeys the rules of the format", said)
            total += 1
        c1, lo1, up1, out1 = solve("--pmp", os.path.join(OUT, name + ".json"), name + "_matrix")
        c2, lo2, up2, out2 = solve("--cone", os.path.join(OUT, name + ".cone"), name + "_native")
        rows = (rows_of(out1), rows_of(out2))
        if optimum == "infeasible":
            ok, what = c1 == 3 and c2 == 3, f"both runs end with exit status 3, infeasible: exit {c1} and {c2}"
        else:
            ok = c1 == 0 and c2 == 0 and agree(lo1, up1, lo2, up2) and (optimum is None or (near(c1, lo1, up1, optimum) and near(c2, lo2, up2, optimum)))
            what = f"exit {c1} and {c2}   [{show(lo1)}, {show(up1)}] and [{show(lo2)}, {show(up2)}]" + ("" if optimum is None else f"   optimum {show(optimum)}")
        if same_rows:
            ok = ok and rows[0] is not None and rows[0] == rows[1]
        failed += report(ok, "converter: " + name.replace("_", " ") + ", the two runs", what + f"   constraint rows {rows[0]} and {rows[1]}", out1 + out2)
        total += 1

    # six discs and five Hermitian 3 x 3 matrices in real form: 12 + 5 x 9 = 57 constraint rows from both inputs
    count, name = 5, "five_hermitian_matrices_of_three_rows"
    code, out, lines = convert(name, many_hermitian(count))
    kinds = [line for line in (lines or []) if line[:2] in ("U ", "D ", "L ", "E ", "P ", "H ", "C ")]
    kinds = [line if line[0] in "PHC" else line[0] for line in kinds]
    failed += report(code == 0 and kinds == ["D"] * 6 + ["H 3"] * count and "no difference" in out and "%d H (Hermitian matrix, from its real form)" % count in out,
                     "converter decides: " + name.replace("_", " "), f"exit {code}   {len(kinds)} records: 6 D and {count} H 3", out)
    total += 1
    c1, lo1, up1, out1 = solve("--pmp", os.path.join(OUT, name + ".json"), name + "_matrix")
    c2, lo2, up2, out2 = solve("--cone", os.path.join(OUT, name + ".cone"), name + "_native")
    rows = (rows_of(out1), rows_of(out2))
    binds = up1 is not None and up1 < Fraction("1.75")          # (the matrices bind: the six discs alone allow 1.7536)
    failed += report(c1 == 0 and c2 == 0 and agree(lo1, up1, lo2, up2) and binds and rows == (12 + 9 * count, 12 + 9 * count),
                     "converter: " + name.replace("_", " ") + ", the two runs",
                     f"exit {c1} and {c2}   [{show(lo1)}, {show(up1)}] and [{show(lo2)}, {show(up2)}]   constraint rows {rows[0]} and {rows[1]}", out1 + out2)
    total += 1

    # --check compares a record H with its block: a changed digit in an entry, and an imaginary part on the diagonal
    source, path = os.path.join(OUT, "tampered_hermitian.json"), os.path.join(OUT, "tampered_hermitian.cone")
    data = matrix_file(OBJECTIVE_34, UNIT_5, [DISC_12, DISC_34, REAL_FORM])
    with open(source, "w") as f:
        f.write(data)
    conversion, places, _ = pmp_to_cone.convert(data, "tampered_hermitian.json", path, True)
    clean, compared = pmp_to_cone.check(data, places, conversion, path, 3, 1)
    with open(path) as f:
        text = f.read()
    at = text.split("\n").index("H 2") + 1
    for what, old, new in (("a changed digit in an entry", H_2[2], H_2[2] + ".000000000000000000000001"), ("an imaginary part on the diagonal", H_2[1], H_2[1][:-5] + "1 0 0")):
        with open(path, "w") as f:
            f.write(text.replace("\n" + old + "\n", "\n" + new + "\n"))
        found, _ = pmp_to_cone.check(data, places, conversion, path, 3, 1)
        failed += report(clean == [] and compared == 9 and text.count("\n" + old + "\n") == 1 and found
                         and all("block 2 of the matrix file and the record at line %d" % at in line for line in found),
                         "converter: --check on a record H finds " + what, found[0][:110] if found else "nothing found")
        total += 1
    return failed, total


def the_page_on_the_converter():
    """The statements of docs/WRITING.md about the converter, each by a run."""
    failed = total = 0
    text = page()
    example = os.path.join(EXAMPLES, "02_toy_sdpb", "problem.json")
    toy = os.path.join(OUT, "toy.cone")
    if text is None:
        print("     (docs/WRITING.md is not next to the tests: what it prints was not compared)")
    else:
        # the command of the page, as it stands there, run at the top of the package
        command = [line[4:] for line in text.split("\n") if line.startswith("    python3 tools/pmp_to_cone.py")]
        words = command[0].split() if command else []
        ok = words[:1] == ["python3"] and words[-2:] == ["toy.cone", "--check"]
        code, out = run([sys.executable, "-B"] + words[1:-2] + [toy, "--check"], cwd=ROOT) if ok else (None, "")
        try:
            with open(toy) as f, open(os.path.join(EXAMPLES, "01_toy", "problem.cone")) as g:
                same = [[ln for ln in h.read().split("\n") if not ln.startswith("#")] for h in (f, g)]
        except OSError:
            same = [None, 0]
        failed += report(ok and code == 0 and same[0] == same[1] and "no difference" in out, "converter: the command of docs/WRITING.md",
                         f"exit {code}   toy.cone holds the records of examples/01_toy/problem.cone; --check: no difference", out)
        total += 1
    # --help states the tests
    code, out = run([sys.executable, "-B", CONVERTER, "--help"])
    failed += report(code == 0 and "THE BLOCKS" in out and "is written as H k exactly when" in out and "A POLE NEXT TO THE SAMPLE POINT" in out,
                     "converter: --help states each test", f"exit {code}   {out.count(chr(10))} lines")
    total += 1

    # "Several objectives": a list for the matrix file and a list for the converted file differ by their first line, and
    # scone refuses each, given with the other kind of file, at that line, with exit status 1 and no result.  (Without the
    # first line, the line of the matrix file "maximise z_4" would read, with the converted file, as the constant objective 1.)
    code, out = run([sys.executable, "-B", CONVERTER, example, toy])
    for tag, option, problem, given in (
            ("toy_list_for_the_matrix_file", "--cone", toy, MATRIX_LIST + "largest_z4: 0 0 0 0 1\n"),
            ("toy_list_for_the_native_file", "--pmp", example, NATIVE_LIST + "largest_y4: 0 0 0 0 1\n"),
            ("toy_old_list_without_its_first_line", "--cone", toy, "largest_z4: 0 0 0 0 1\n")):
        path = os.path.join(OUT, tag + ".txt")
        with open(path, "w") as f:
            f.write(given)
        c1, out1 = run([SCONE, option, problem, "--objectives", path, "--quiet", "--threads", "2", "--out", os.path.join(OUT, tag)])
        label = given.split("\n")[-2].split(":")[0]
        lower, upper = bounds_of(os.path.join(OUT, tag, label))
        lines = given.split("\n")[:-1]
        words = "%s, line 1: %s" % (path, pmp_to_cone.list_refused(lines[0], option == "--cone", lines[1:]))       # (the words of scone)
        failed += report(code == 0 and c1 == 1 and words in out1 and lower is None and upper is None, "converter: " + tag.replace("_", " ") + ", given with " + option,
                         f"exit {c1}   refused at line 1, no result   {words[len(path) + 2:][:70]}", out1)
        total += 1

    # "A row far from the others": the unit disc and the row 2.5e155 - 1e155 y1 >= 0, which does not bind; maximise y1 + y2
    name = "a_row_far_from_the_others"
    code, out, lines = convert(name, matrix_file(["0", "1", "1"], UNIT, [DISC, [[["2.5e155", "-1e155", "0"]]]]))
    c1, lo1, up1, out1 = solve("--pmp", os.path.join(OUT, name + ".json"), name + "_matrix")
    c2, lo2, up2, out2 = solve("--cone", os.path.join(OUT, name + ".cone"), name + "_native")
    c4, lo4, up4, out4 = solve("--cone", os.path.join(OUT, name + ".cone"), name + "_native_no_weights", ["--row-weights", "off"])
    c3, lo3, up3, out3 = solve("--cone", os.path.join(OUT, name + ".cone"), name + "_native_unitarity", ["--metric", "unitarity"])
    failed += report(code == 0 and lines == ["D 1 0 0 1 0 0 1", "L 2.5e155 -1e155 0"] and near(c1, lo1, up1, ROOT2) and near(c2, lo2, up2, ROOT2)
                     and agree(lo1, up1, lo2, up2) and c4 == 1 and lo4 is None and "Write the constraints in comparable units" in out4
                     and near(c3, lo3, up3, ROOT2) and agree(lo1, up1, lo3, up3),
                     "converter: a row written 1e155 away from the others",
                     f"matrix file: exit {c1} [{show(lo1)}, {show(up1)}]   converted: exit {c2} [{show(lo2)}, {show(up2)}]; with --row-weights off: exit {c4}, refused; with --metric unitarity: exit {c3} [{show(lo3)}, {show(up3)}]", out1 + out2 + out3 + out4)
    total += 1

    # "Both inputs": the counts that the page gives are those of the table MATRIX_FILES
    kinds = [kind for _, _, kind, _ in MATRIX_FILES]
    counts = (len(kinds), kinds.count("both"), kinds.count("native"), kinds.count("infeasible"), sum(k.startswith("precision") for k in kinds), kinds.count("precision"))
    sentence = ("Of the nineteen small matrix files of the package, twelve are certified from both with intervals that agree; one is certified from the "
                "converted file only; one is proved from both to have no solution; five are solved from neither at the default precision: with `--prec 900` the five "
                "converted files are certified, and so are the five matrix files.")
    failed += report(counts == (19, 12, 1, 1, 5, 5) and (text is None or sentence in " ".join(text.split())), "converter: the counts of docs/WRITING.md",
                     "19 small matrix files: 12 certified from both, 1 from the converted file only, 1 without a solution from both, 5 at --prec 900, all 5 also as matrix files")
    total += 1
    return failed, total


def converter(py):
    failed = total = 0
    counts = {}
    for folder, name, kind, optimum in MATRIX_FILES:
        source = os.path.join(ROOT, folder, name) if folder.startswith("examples") else os.path.join(DATA, folder, name)
        label = "converter: " + (folder.split("/")[-1] if name == "problem.json" else name[:-5])
        tag = (folder.split("/")[-1] + "_" + name[:-5]).replace(".", "_")
        path = os.path.join(OUT, tag + ".cone")
        code, out = run([sys.executable, "-B", CONVERTER, source, path, "--check"])
        m = re.search(r"check: the objective and (\d+) blocks? against (\d+) records? at 3 random points .* no difference \((\d+) comparisons\)", out)
        failed += report(code == 0 and m is not None, label + ", --check", f"exit {code}   " + (f"{m.group(1)} blocks, {m.group(2)} records, {m.group(3)} comparisons" if m else "no line of the check"), out)
        total += 1
        counts[tag] = out
        if py:
            ok, out = obeys(py, path)
            failed += report(ok, label + ", tools/check_cone.py", "the converted file obeys the rules of the format", out)
            total += 1
        c1, lo1, up1, out1 = solve("--pmp", source, tag + "_matrix")
        c2, lo2, up2, out2 = solve("--cone", path, tag + "_native")
        both = f"matrix file: exit {c1} [{show(lo1)}, {show(up1)}]   converted: exit {c2} [{show(lo2)}, {show(up2)}]"
        if kind == "both":
            size = max(1, abs(lo1)) if lo1 is not None else 1
            ok = (c1 == 0 and c2 == 0 and None not in (lo1, up1, lo2, up2) and max(lo1, lo2) <= min(up1, up2)
                  and abs(lo1 - lo2) <= 10 * GAP * size and abs(up1 - up2) <= 10 * GAP * size and (optimum is None or (encloses(c1, lo1, up1, optimum) and encloses(c2, lo2, up2, optimum))))
            what = "both certified, the intervals agree" + ("" if optimum is None else f", and enclose {optimum}")
            # tiny_singular: its optimum lies where the slack of one block is exactly zero.  Where the arithmetic of the
            # machine brings the iteration onto that point (some machines do, Apple's arm64 builds among them), the run
            # on the matrix file ends there and no precision decides that block; the converted file is still certified
            # (docs/WRITING.md, "Both inputs").
            if (not ok and name == "tiny_singular.json" and c1 == 1 and up1 is None and "No precision decides a slack that is exactly zero" in out1
                    and encloses(c2, lo2, up2, optimum)):
                ok = True
                what += "; here the run on the matrix file ends on a slack that is exactly zero, which no precision decides (docs/WRITING.md)"
        elif kind == "native":
            ok = c1 == 1 and encloses(c2, lo2, up2, optimum)
            what = f"the converted file alone is certified, at {optimum}"
        elif kind == "infeasible":
            ok = c1 == c2 == 3 and "result: NO SOLUTION" in out1 and "result: NO SOLUTION" in out2
            what = "both are proved to have no solution"
        else:
            c3, lo3, up3, out3 = solve("--pmp", source, tag + "_matrix_900", ["--prec", "900"])
            c4, lo4, up4, out4 = solve("--cone", path, tag + "_native_900", ["--prec", "900"])
            if kind == "precision":
                matrix = c3 == 0 and None not in (lo3, up3, lo4, up4) and max(lo3, lo4) <= min(up3, up4)
            else:
                matrix = c3 == 1
            ok = c1 == 1 and c2 == 1 and c4 == 0 and None not in (lo4, up4) and matrix and (optimum is None or encloses(c4, lo4, up4, optimum))
            both += f"   --prec 900: matrix file exit {c3}, converted exit {c4} [{show(lo4)}, {show(up4)}]"
            what = ("neither is solved at the default precision; with --prec 900 the converted file is certified" + ("" if optimum is None else f" at {optimum}")
                    + (", and so is the matrix file" if kind == "precision" else ", and the matrix file is not"))
            out2 += out4
        failed += report(ok, label + ", the two runs", what + "\n" + " " * 62 + both, out1 + out2)
        total += 1

    # the converted example 2 has the records of example 1, and example 4 the kinds of example 3
    with open(os.path.join(OUT, "02_toy_sdpb_problem.cone")) as f, open(os.path.join(EXAMPLES, "01_toy", "problem.cone")) as g:
        mine, theirs = ([ln for ln in h.read().split("\n") if not ln.startswith("#")] for h in (f, g))
    # (and lines 1 to 3 as they are written by hand, so that the converter is not checked against example 1 alone: the
    # constant 0 first, then the coefficients of y1 ... y4)
    failed += report(mine == theirs and mine[:3] == ["scone-cone-problem 3", "n 4", "objective 0 0 0 0 1"], "converter: 02_toy_sdpb gives the records of 01_toy",
                     "line 3 and the five records, the same text; line 3 is \"objective 0 0 0 0 1\"")
    total += 1
    with open(os.path.join(OUT, "04_two_particles_2d_sdpb_problem.cone")) as f:
        kinds = [ln if ln[0] in "PC" else ln[0] for ln in f.read().split("\n") if ln[:2] in ("U ", "D ", "L ", "E ", "P ", "C ")]
    got = {k: kinds.count(k) for k in sorted(set(kinds))}
    failed += report(got == {"U": 30, "C 2": 15, "P 2": 2, "P 4": 1}, "converter: 04_two_particles_2d_sdpb gives the kinds of example 3", str(got))
    total += 1

    for name, objective, normalization, blocks, want, words in DECIDED:
        code, out, lines = convert(name, matrix_file(objective, normalization, blocks))
        failed += report(code == 0 and lines == want and all(w in out for w in words) and "no difference" in out, "converter decides: " + name.replace("_", " "),
                         f"exit {code}   {lines if lines != want else str(len(want)) + ' lines as expected'}", out)
        total += 1
    for name, text, want, words in LENIENT:
        code, out, lines = convert(name, text)
        failed += report(code == 0 and lines == want and all(w in out for w in words) and "no difference" in out, "converter reads: " + name.replace("_", " "),
                         f"exit {code}   {lines if lines != want else str(len(want)) + ' lines as expected'}", out)
        total += 1
    for name, text, words in REFUSED:
        code, out, lines = convert(name, text)
        failed += report(code == 1 and lines is None and all(w in out for w in words) and out.count("\n") == 1 and "Nothing is written." in out,
                         "converter refuses: " + name.replace("_", " "), f"exit {code}   {out.strip()[-90:]}", out)
        total += 1
    for name, args, words in (("no_file_names", [], "usage: python3 pmp_to_cone.py FILE.json OUT.cone"), ("an_unknown_option", ["a", "b", "--chek"], "unknown option '--chek'"),
                              ("a_file_that_is_not_there", [os.path.join(OUT, "not_there.json"), os.path.join(OUT, "x.cone")], "No such file")):
        code, out = run([sys.executable, "-B", CONVERTER] + args)
        failed += report(code == (1 if name == "a_file_that_is_not_there" else 2) and words in out, "converter refuses: " + name.replace("_", " "), f"exit {code}", out)
        total += 1

    # a key that stands twice, a text that is no number, a sample scaling that cannot be read: the tool, and scone --pmp
    says = {"refuses": ("PMP parse error", "PMP file"), "no result": ("is not a result for the file as SDPB reads it",)}
    for name, text, words, how in REFUSED_AS_SCONE:
        code, out, lines = convert(name, text)
        c1, lo1, up1, out1 = solve("--pmp", os.path.join(OUT, name + ".json"), name + "_matrix")
        scone = near(c1, lo1, up1, ROOT2) if how == "solves" else c1 == 1 and any(w in out1 for w in says[how])
        failed += report(code == 1 and lines is None and all(w in out for w in words) and out.count("\n") == 1 and "Nothing is written." in out and scone,
                         "converter refuses: " + name.replace("_", " "), f"exit {code}; scone --pmp {how}, exit {c1}   {out.strip()[-90:]}", out + out1)
        total += 1
    for name, text, want in READ_AS_SCONE:
        code, out, lines = convert(name, text)
        c1, lo1, up1, out1 = solve("--pmp", os.path.join(OUT, name + ".json"), name + "_matrix")
        c2, lo2, up2, out2 = solve("--cone", os.path.join(OUT, name + ".cone"), name + "_native")
        failed += report(code == 0 and lines == want and "no difference" in out and near(c1, lo1, up1, ROOT2) and near(c2, lo2, up2, ROOT2) and agree(lo1, up1, lo2, up2),
                         "converter reads: " + name.replace("_", " "),
                         f"exit {code}   {lines if lines != want else str(len(want)) + ' lines as expected'}; both runs certified at sqrt 2: exit {c1} and {c2}", out + out1 + out2)
        total += 1
    for more in (hermitian(py), several_objectives(), the_page_on_the_converter()):
        failed, total = failed + more[0], total + more[1]

    # --check finds a number that was changed in the converted file, and names the block and the line
    source, path = os.path.join(OUT, "tampered.json"), os.path.join(OUT, "tampered.cone")
    with open(source, "w") as f:
        f.write(matrix_file(["0", "1", "1"], UNIT, [DISC, [[["3", "-1", "-2"]]]]))
    with open(source) as f:
        data = f.read()
    conversion, places, _ = pmp_to_cone.convert(data, "tampered.json", path, True)
    clean, compared = pmp_to_cone.check(data, places, conversion, path, 3, 1)
    with open(path) as f:
        text = f.read()
    with open(path, "w") as f:
        f.write(text.replace("L 3 -1 -2", "L 3 -1 -2.000000000000000000000000000001"))
    found, _ = pmp_to_cone.check(data, places, conversion, path, 3, 1)
    failed += report(clean == [] and compared == 6 and found and all("block 1 of the matrix file and the record at line 10" in line for line in found),
                     "converter: --check finds a changed digit", found[0][:100] if found else "nothing found")
    total += 1
    # --check reads the native file in version 3 alone, as scone does.  The same problem in version 2 (line 1, and the
    # constant at the end of line 3) is refused, and the difference that --check prints is the line of scone on that
    # file; with line 1 changed alone, the constant of version 2 is read as the first number, and the objective differs
    lines = text.split("\n")
    version_2 = "\n".join(["scone-cone-problem 2", lines[1], "objective 1 1 0"] + lines[3:])
    for what, new in (("a file of version 2", version_2), ("a file of version 2 with line 1 changed alone", version_2.replace("problem 2\n", "problem 3\n", 1))):
        with open(path, "w") as f:
            f.write(new)
        found, _ = pmp_to_cone.check(data, places, conversion, path, 3, 1)
        if what == "a file of version 2":
            c1, out1 = run([SCONE, "--cone", path, "--quiet", "--threads", "2", "--out", os.path.join(OUT, "tampered_version_2")])
            said = re.search(re.escape(path) + r", line 1: .*", out1)
            ok, out1 = c1 == 1 and said is not None and found == [said.group(0)] and "this file is in version 2 of the cone format" in found[0], out1
        else:
            ok, out1 = len(found) == 1 and "the objective of the matrix file and line 3 of the native file differ" in found[0], ""
        failed += report(text.startswith("scone-cone-problem 3\nn 2\nobjective 0 1 1\n") and ok, "converter: --check on " + what,
                         found[0][-100:] if found else "nothing found", out1)
        total += 1
    # --no-comments
    code, out = run([sys.executable, "-B", CONVERTER, source, path, "--no-comments", "--check", "--points", "5", "--seed", "7"])
    with open(path) as f:
        text = f.read()
    failed += report(code == 0 and text == "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nL 3 -1 -2\n" and "at 5 random points" in out,
                     "converter: --no-comments, --points, --seed", f"exit {code}", out)
    total += 1
    return failed, total


def main():
    os.makedirs(OUT, exist_ok=True)
    py = checker_python()
    failed, total = writer(py)
    more = converter(py)
    failed, total = failed + more[0], total + more[1]
    print(f"\n{total - failed} of {total} cases passed")
    if not py:
        print("(the cases of tools/check_cone.py were not run: this python has no flint; set SCONE_CHECK_PYTHON to one that has)")
    print("(the cases of tools/SconeWrite.wl need Mathematica and are not part of this file: tests/SconeWrite_test.wl)")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
