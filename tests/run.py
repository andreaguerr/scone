#!/usr/bin/env python3
"""Small problems with known answers, one or more per kind of constraint of the native format,
and cases on the parts of the solver in which a mistake would go unnoticed (final check, reader, checker, elimination of
the equalities, records that say nothing, the stopping test and the precision ladder, files written
at very large or very small scales), one problem with enough rows for the blocked product of the
Schur complement to run on several threads (--schur; that product has its own test, with every entry
against exact sums: tests/syrk_selftest.sh), and the two routes of the change of variables (--ortho:
exact integer products modulo primes, or modified Gram-Schmidt) where they could differ.

    python3 tests/run.py [path/to/scone]          (default: build/scone)

The environment variable SCONE_TEST_ARGS holds options that are added to every solver command line,
before the options of the case itself (so a case that names an option keeps it):

    SCONE_TEST_ARGS="--ortho gs" python3 tests/run.py     the whole suite on Gram-Schmidt
    SCONE_TEST_ARGS="--schur dot" python3 tests/run.py    the whole suite with one dot product per entry
    SCONE_TEST_ARGS="--schur tiles" python3 tests/run.py  the whole suite without factors in machine numbers

The whole suite is meant to pass without SCONE_TEST_ARGS, with each of these values, with the first and the second together,
and with "--threads N" added; and with every build (Apple clang, and g++ or clang with -ffp-contract=off, which
do not fuse a*b + c in the old double-double arithmetic and take other paths to the same answers).  It is NOT
meant to pass with "--ortho fast": two cases of "refused", unused_variable and unused_variable_after_equality,
expect the message that names the variable, which Gram-Schmidt gives, and a forced fast route stops before
that with the reason of its own routine.

Five kinds of case, all written to build/tests/:

  solved     a problem is solved and the bound compared with the exact answer; the solver's
             own final check (every constraint re-evaluated from the file) must pass as well
  verdicts   a problem and a given y: what the final check says about that y (--eval-y)
  refused    a malformed file or command line, a problem that is infeasible, or one that the
             precision does not decide: the exit status and the message, with its line
  checker    tools/check_cone.py on a problem and a y: its verdict and its exit status
  routes     the same problem with --ortho gs and with --ortho fast (or auto): the same bound, the same
             cancellation depth, the same message and exit status where the file is refused; a y
             written by one route and evaluated by the other; what happens when the fast routine
             cannot certify its result, or the rule on the tolerances keeps it out

The cases on the reader and the final check (the label "reader:" stands in front of their names) are of these
kinds too; they are described where their lists stand, READER_... below.

So are the cases on the precision ladder and on the checker (CHECKER_... and ladder_and_checker below; the same
label).  Three of them are about the precision ladder and assert only what holds whatever the last bits of the
iterates are; they read the report, and one of them the iteration log.  The others, which need python-flint, put
tools/check_cone.py next to the solver: the same verdict from both at a given point, the same line and the same
words where neither reads a file, and every solution of the suite confirmed by the checker.

The checker needs python-flint.  Its cases run with the interpreter named by the environment
variable SCONE_CHECK_PYTHON, or with this one if it can import flint; otherwise they are
skipped, and the summary says so.

The groups after the first print a label in front of the names of their cases: "checker" (tools/check_cone.py on
a problem and a y), "format" (the cone format of scone 0.2.0, version 3 alone: files written by hand with their exact
optima, lists of objectives on them, and the files and lists that are refused at their line 1), "paper" (the files and
the commands of the paper's Appendix A, as printed: its example and its command for SDPB's input, in a folder of their
own), "scales" (the route of
the change of variables and the scales of a file), "signs and options"
(signs of small matrices, the command line, files of objectives, developer settings), "pairs" (two opposite
inequalities are an equality), "routes", "reader" (the reader, the final check, the precision ladder, the checker
next to the solver), "centring" (a centring that cannot succeed, the fallback start), "stopping rule" (the gap
without a distance), "certificate" (what decides that a run ends as solved), "file numbers" (what the readers do
to the numbers of the file), "sdpb folder" (the output folder in SDPB's layout), "the QR route", "command line",
"bounds" (the two printed bounds against optima that are known exactly) and "second attempt" (a matrix file whose
first run ends without a certificate after its reader took blocks for bounding that leave directions of the variables
unseen: the file is solved a second time, with no block taken for bounding).  That group reads every matrix file with
--metric unitarity, the inner product over the rows of the bounding blocks, behind which this second attempt comes.
Then comes "larger starts" (a path from the generic start that ends without a solved result after it has
shown the sign of a solution far from the start: the generic start is made again with a larger starting slack).
The group "several threads" follows (threads that end the program at the same moment inside the first change of
variables on a matrix file: the second attempt begins all the same; also under --metric unitarity).
Then "kept beyond" (the exact products of the change of variables kept beyond their first limit, with 72
bits or with 120, and the second attempt behind them).
Then comes "metric all" (the default reading of a matrix file whose reader takes some of its blocks for bounding
and not all: the inner product over all rows, the bounding blocks in the frame in which they bound the unknowns; and
behind a run on such a file that does not end with a certificate, the net: the same command line as --metric unitarity
runs it, with the second attempt of the group "second attempt" where that run makes one).
Then "matrix text" (how the text of a matrix file is cut into blocks by several threads: layouts, and the message for a
damaged text).
Then "weights" (--row-weights: the inner product over all rows in which each row has a weight of its own, the
default; the files on which it matters, those on which it must change nothing, and the run without weights behind one that
ends without a certificate).  The cases of the other groups about routes and refusals that this default avoids name
--row-weights off (WEIGHTS_OFF below).
Then "centred point" (--hot-start with a folder of the test versions before 1.0: the centring begins at the centred point of an
earlier run).
Then "hot start" (--save-start and --hot-start: the path goes on from an iterate of an earlier run's path, with the multipliers
and slacks it had there; the file of these iterates is read and written in this program too, without a line of the solver).
Then "direct" (--direct: the path from a generic start without a centring, the default, and the run of --direct off behind
it).  The cases of the other groups about that run name --direct off (DIRECT_OFF below).
The last group is "no solution" (exit status 3: multipliers that prove that no y satisfies the constraints; the claim checked in
exact arithmetic, and problems that have a solution by a hair, which must never end so).

A run on a matrix file can print more than one report, and its result is the last one ("the reports of one run",
below).

Four groups have cases on large files that are not part of the tests.  They run when an environment variable says
where the files are; otherwise the summary says in one line how many cases were not run:

    SCONE_TEST_PAIR_PROBLEM   the folder of a large problem with a pair of opposite inequalities (opposite_records)
    SCONE_SDPB_REF_PMP        the directories of three large matrix files (the comment above SDPB_REF)
    SCONE_TEST_MIXED9         the mixed-correlator matrix file on a grid of 9 points (the comment above several_threads;
                              the group "metric all" runs it in full under both values of --metric)

The group "larger starts" has 15 cases on one file of 4.5 MB, tests/data/larger_starts/far_solution.cone.  They
run when that file is there, or when SCONE_TEST_FAR_SOLUTION names the file in another place; otherwise the summary
says that they were not run.
"""
import math
from fractions import Fraction
import os
import random
import re
import shlex
import struct
import subprocess
import sys
from decimal import Decimal

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCONE = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "build", "scone")
CHECKER = os.path.join(ROOT, "tools", "check_cone.py")
OUT = os.path.join(ROOT, "build", "tests")
TEST_ARGS = shlex.split(os.environ.get("SCONE_TEST_ARGS", ""))

# --row-weights (scone 0.3.0): with the default, on, a file with rows of very different sizes takes few iterations and seldom
# needs Gram-Schmidt, exact products beyond their first limit, a factorisation through QR or a second attempt.  The cases
# about those parts, written for the versions before it, run without the weights: a case names WEIGHTS_OFF, or its whole
# group stands in without_weights().  The group "weights" has the default on the same files.
WEIGHTS_OFF = ["--row-weights", "off"]
# --direct (scone 1.0): with the default, on, a run from scratch begins with the direct start, and the run that this option's
# off names follows only where that fails.  A group that tests that second run (the centring, its path, the larger starts) names it.
DIRECT_OFF = ["--direct", "off"]


class without_weights:
    """TEST_ARGS begins with WEIGHTS_OFF inside this block (the list itself is changed: every command line adds it when it is made)"""
    def __enter__(self):
        TEST_ARGS[:0] = WEIGHTS_OFF

    def __exit__(self, *_):
        del TEST_ARGS[:len(WEIGHTS_OFF)]


class centring_first:
    """the same with DIRECT_OFF"""
    def __enter__(self):
        TEST_ARGS[:0] = DIRECT_OFF

    def __exit__(self, *_):
        del TEST_ARGS[:len(DIRECT_OFF)]


S2 = math.sqrt(2.0)
HEAD2 = "scone-cone-problem 3\nn 2\nobjective 0 1 -1\n"
BOX3 = "D 3 0 0 1 0 0 1\n"   # |y1 + i y2| <= 3, to keep the toy problems bounded

# ---- the cone format: version 3 alone (scone 0.2.0) ----
# Line 1 of every cone text of these tests is "scone-cone-problem 3", and line 3 "objective <constant> <v_1> ... <v_n>":
# the constant first, as every record writes its constants.  Versions 1 and 2, whose objective line ends with its
# constant, are refused at line 1 with message O, and a file whose line 1 is not "scone-cone-problem" and a number with
# message N.  The texts that test this keep such a line 1 on purpose: write() lets them through by their names
# (CONE_TEXTS_AS_WRITTEN, below DISC), and the last case of the suite fails on any other cone text whose line 1 is not
# that of version 3, so that no text is left behind on version 1 or 2, where a case that reads only the exit status
# would pass without testing anything.
MESSAGE_O = ("line 1: this file is in version %d of the cone format, whose objective line ends with its constant; this program reads version 3, "
             "where the constant comes first: objective <constant> <v_1> ... <v_n>. To update the file, write 3 on line 1 and move the last number of "
             "line 3 to its front: both, or the file states another problem.")
MESSAGE_N = ('line 1: not a scone cone problem: line 1 must be "scone-cone-problem 3" (the objective line is then objective <constant> <v_1> ... <v_n>); '
             "comments, lines that begin with #, can stand after the three header lines")
# The first line of a file of --objectives: for a cone problem (--cone), whose objectives are written as line 3 is,
# constant first; for a matrix file (--pmp), whose lines have one number for each variable of the file, in its order.
# Each kind of list is refused at line 1 with the other kind of file, and so is a list without its first line.
CONE_LIST = "scone-objectives 3\n"
PMP_LIST = "scone-matrix-objectives 1\n"


def replaced(text, old, new):
    """text.replace(old, new), where old must be in text.  str.replace returns the text unchanged, without a word, where
    old is not in it, and the case would then test the base text instead of its variant (a pattern written for the
    version-2 form of a cone text, for one)."""
    if old not in text:
        raise ValueError("tests/run.py: %r is not in the text %r" % (old, text[:80]))
    return text.replace(old, new)


def many_rows_problem(n=40, rows=1300):
    """20 unit discs, one on each pair of variables, and 1300 linear rows that are never active (10 + p.y
    with |p_k| <= 0.05, while |y_k| <= 1 on the discs): max sum y = 20 sqrt 2.  40 unknowns and 1340
    constraint rows: 42 blocks of 32 rows, three strips of columns and, on two threads, four tiles for
    the product of the Schur complement in double-double (src/syrk_tiles.hpp), which runs in parallel
    from 10^6 multiply-adds on (here 1340 * 40 * 41 / 2 = 1.1 * 10^6).
    With other numbers: n unknowns (n even, at most 190 so that no row can become active), n / 2 discs and
    `rows` linear rows; the optimum is (n / 2) sqrt 2."""
    rng = random.Random(20261129)
    lines = ["scone-cone-problem 3", "n %d" % n, "objective 0 " + " ".join(["1"] * n)]
    for k in range(n // 2):
        s = ["0 0"] * n
        s[2 * k], s[2 * k + 1] = "1 0", "0 1"
        lines.append("D 1 0 0 " + " ".join(s))
    for _ in range(rows):
        lines.append("L 10 " + " ".join("%.3f" % rng.uniform(-0.05, 0.05) for _ in range(n)))
    return "\n".join(lines) + "\n"


MANY_ROWS = many_rows_problem()

# ---- solved: name, exact optimum, text of the problem (None: both from EXACT), options, a text the output must contain ----
TOYS = [
    ("disc_shifted", 0.8,
     # max y1 on the disc |(y1 + i y2) - 0.3| <= 0.5
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\n"
     "D 0.5 -0.3 0 1 0 0 1\n"),
    ("disc_direction", S2,
     # max y1 + y2 on the unit disc
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\n"
     "D 1 0 0 1 0 0 1\n"),
    ("unitarity_elastic", 2.0,
     # |1 + i g.y| <= 1 with g = (1, i): g.y = y1 + i y2, max Im(g.y) = max y2 = 2
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\n"
     "U 1 0 0 1\n"),
    ("unitarity_as_disc", 2.0,
     # the same constraint written as a disc: |1 + i (y1 + i y2)| = |(1 - y2) + i y1| <= 1
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\n"
     "D 1 1 0 0 1 -1 0\n"),
    ("second_order_cone", 0.5,
     # 1 - y1 >= |y1 + i y2|, max y1
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\n"
     "Q 1 -1 0 0 0 1 0 0 1\n"),
    ("second_order_cone_slanted", 1.0 / 3.0 + 0.0,
     # 1 - y1 - y2 >= |y1 + i y2| and y2 >= 1/3, max y1: at y2 = 1/3, 2/3 - y1 >= sqrt(y1^2 + 1/9), y1 <= 1/4 (EXACT)
     None),
    ("symmetric_3x3", 1.0 / S2,
     # [[1, y, 0], [y, 1, y], [0, y, 1]] >= 0: eigenvalues 1, 1 +- sqrt(2) y
     "scone-cone-problem 3\nn 1\nobjective 0 1\n"
     "P 3\n1 0\n0 1\n1 0\n0 0\n0 1\n1 0\n"),
    ("hermitian_2x2", S2,
     # [[1, w], [conj w, 1]] >= 0 with w = y1 + i y2  <=>  |w| <= 1; max y1 + y2
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\n"
     "H 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0 0 0 0 0\n"),
    ("hermitian_3x3", 1.0 / S2,
     # the 3x3 matrix above with purely imaginary off-diagonal entries i y: same eigenvalues
     "scone-cone-problem 3\nn 1\nobjective 0 1\n"
     "H 3\n1 0 0 0\n0 0 0 1\n1 0 0 0\n0 0 0 0\n0 0 0 1\n1 0 0 0\n"),
    ("coupled_2_imag", math.sqrt(3.0) / 2.0,
     # S = [[1/2, w], [w, 1/2]], w = y1 + i y2: singular values |1/2 +- w|; max y2 = sqrt(3)/2
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\n"
     "C 2\n0.5 0 0 0 0 0\n0 0 1 0 0 1\n0.5 0 0 0 0 0\n"),
    ("coupled_2_real", 0.5,
     # the same S, max y1 = 1/2
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\n"
     "C 2\n0.5 0 0 0 0 0\n0 0 1 0 0 1\n0.5 0 0 0 0 0\n"),
    ("coupled_1_is_disc", 0.8,
     # C 1 is a disc: |S| <= 1 with S = -0.2 + y1 + i y2, max y1 = 1.2 (EXACT)
     None),
    ("equality", 0.8,
     # unit disc, y2 = 0.6 imposed as an equality: max y1 = 0.8
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\n"
     "D 1 0 0 1 0 0 1\nE -0.6 0 1\n"),
    ("equalities_dependent", 0.8,
     # three variables, y3 = y2, y2 = 0.6, and a third equality that follows from the two
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\n"
     "D 1 0 0 1 0 0 0.5 0 0.5\nE 0 0 1 -1\nE -0.6 0 1 0\nE -1.2 0 1 1\n"),
    ("equality_in_objective", 1.4,
     # max y1 + y3 with y3 = y2 and y2 = 0.6 on the unit disc of (y1, y2): 0.8 + 0.6
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\n"
     "D 1 0 0 1 0 0 1 0 0\nE 0 0 1 -1\nE -0.6 0 1 0\n"),
    ("linear_only", 3.0,
     # a small linear program: max y1 + y2 with 0 <= y1 <= 2 and 0 <= y2 <= 1
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\n"
     "L 2 -1 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n"),
    # An amplitude near threshold, S = 1 + i T with Re T = 1e-170 y1 and Im T = 1e-340 y2, as D, C 1 and Q: unitarity is
    # y1^2 <= 2 y2 to all the digits there are, so max y1 - y2 = 1/2 (a final check that formed 1 + tiny would lose the slack).
    ("threshold_disc", 0.5, HEAD2 + "D 1 1 0 0 1e-170 -1e-340 0\n" + BOX3),
    ("threshold_coupled_1", 0.5, HEAD2 + "C 1\n1 0 0 1e-170 -1e-340 0\n" + BOX3),
    ("threshold_cone", 0.5, HEAD2 + "Q 1 0 0 1 0 0 1e-170 -1e-340 0\n" + BOX3),
    # the same disc in units of 0.1, a number that is rounded when it is read: 0.1 - 0.1 is still zero
    ("threshold_disc_tenths", 0.5, HEAD2 + "D 0.1 0.1 0 0 1e-171 -1e-341 0\n" + BOX3),
    ("threshold_coupled_2", 1.5 + S2,
     # an elastic channel of order one (|1 + i (y1 + i y2)| <= 1: y1 + y2 <= 1 + sqrt 2) next to one near threshold
     "scone-cone-problem 3\nn 4\nobjective 0 1 1 1 -1\n"
     "C 2\n1 0 0 1 -1 0 0 0 0 0\n0 0 0 0 0 0 0 0 0 0\n1 0 0 0 0 0 0 1e-170 -1e-340 0\n"
     "D 3 0 0 0 0 0 0 1 0 0 1\n"),
    ("crlf_comments_blanks", 0.8,
     "scone-cone-problem 3\r\nn 2\r\nobjective 0 1 0\r\n# the disc\r\n\r\nD 0.5 -0.3 0 1 0 0 1\r\n \t \r\n# a row that is not active\r\nL 5 -1\t0\r\n"),

    # ---- the elimination of the equalities ----
    # An equality that follows from the others.  Its rounding residue (1/3 is not a binary number) must not be taken
    # for a contradiction ("this equality contradicts the others").
    ("equality_redundant_thirds", math.sqrt(851.0) / 30.0,
     # y1 = 3 y2, 3 y2 = 7 y3, y1 = 7 y3 (the sum of the two), y3 = 0.1; max y4 on y2^2 + y4^2 <= 1
     "scone-cone-problem 3\nn 4\nobjective 0 0 0 0 1\nD 1 0 0 0 0 1 0 0 0 0 1\n"
     "E 0 1 -3 0 0\nE 0 0 3 -7 0\nE 0 1 0 -7 0\nE -0.1 0 0 1 0\n",
     [], "line 7: this equality follows from the others"),
    ("equality_redundant_large_constant", 1.0,
     # 3 y1 = 1e40, 3 y1 + 3 y2 = 1e40 + 3, y2 = 1: the 3 that is left of 1e40 + 3 carries the rounding of 1e40 / 3
     "scone-cone-problem 3\nn 4\nobjective 0 0 0 1 0\nD 1 0 0 0 0 0 0 1 0 0 1\n"
     "E -1" + "0" * 40 + " 3 0 0 0\nE -1" + "0" * 39 + "3 3 3 0 0\nE -1 0 1 0 0\n"),
    ("equality_residue_in_a_used_row", math.sqrt(851.0) / 30.0 + 1.0 / S2,
     # as the first, with the residue in an equality that is itself used later
     "scone-cone-problem 3\nn 6\nobjective 0 0 0 0 1 0 1\nD 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0\nD 1 0 0 0 0 0 0 0 0 0 0 0 1 1 0\n"
     "E 0 1 -3 0 0 0 0\nE 0 0 3 -7 0 0 0\nE -0.7 0 0 7 0 0 0\nE 0 1 0 -7 0 1 -1\nE 0 0 0 0 0 1 -1\n"),
    # The residue of a redundant equality is no pivot: the second equality is the first plus 1e-40 (y2 - y3), the third
    # half their difference.
    ("equality_residue_is_no_pivot", 3.0 / 14.0 + math.sqrt(113.0) / 35.0 + 1.0 / math.sqrt(5.0),
     "scone-cone-problem 3\nn 6\nobjective 0 3e-1 -2e-1 7e-1 5e-1 1e-1 2e-1\n"
     "D 2 0 0 1 0 0 1 0 0 0 0 0 0 0 0\nD 2 0 0 0 0 0 0 1 0 0 1 0 0 0 0\nD 2 0 0 0 0 0 0 0 0 0 0 1 0 0 1\n"
     "E -5e-1 7e-1 3e-1 11e-1 9e-1 0 0\n"
     "E -5e-1 7e-1 3" + "0" * 38 + "1e-40 10" + "9" * 39 + "e-40 9e-1 0 0\n"
     "E 0 0 5e-41 -5e-41 0 0 0\n"),
    ("equality_variables_fixed_at_zero", 31.0 / 70.0 + 1.0 / math.sqrt(5.0),
     # the second equality has 3 + 1e-40 for y2: with the third, y2 = y3, it says y2 = y3 = 0, and the two must come out
     # as zeros: as rounding noise they satisfy y2 = y3 to no digit
     "scone-cone-problem 3\nn 6\nobjective 0 3e-1 -2e-1 7e-1 5e-1 1e-1 2e-1\n"
     "D 2 0 0 1 0 0 1 0 0 0 0 0 0 0 0\nD 2 0 0 0 0 0 0 1 0 0 1 0 0 0 0\nD 2 0 0 0 0 0 0 0 0 0 0 1 0 0 1\n"
     "E -5e-1 7e-1 3e-1 11e-1 9e-1 0 0\n"
     "E -5e-1 7e-1 3" + "0" * 39 + "1e-40 10" + "9" * 39 + "e-40 9e-1 0 0\n"
     "E 0 0 5e-41 -5e-41 0 0 0\n"),
    ("equality_residue_exact_data", 1.0,
     # the same with numbers that are all binary: the third equality is a tiny multiple of 3 y3 + 7 y4, which the first two leave
     "scone-cone-problem 3\nn 4\nobjective 0 0 0 1 0\nD 1 0 0 0 0 0 1 1 0 0 0\nE 0 3 7 5 11\n"
     "E 0 3" + "0" * 40 + " 7" + "0" * 40 + " 5" + "0" * 39 + "3 11" + "0" * 39 + "7\n"
     "E 0 0 0 320731765211063477536864376058177825457823625612605843755432499059247836918455643040459790427121333777904510498046875e-166"
     " 748374118825814780919350210802414926068255126429413635429342497804911619476396500427739510996616445481777191162109375e-166\n"),
    # Equalities in very different units: a coefficient far below the largest entry of its column is no noise.
    ("equality_units_chain", 1.5,
     # y1 = 0.5; y1 + 1e-60 y2 = 1; 1e60 y2 + 1e-60 y3 = 0; 1e60 (y3 + y4) = 0: y = (1/2, 5e59, -5e179, 5e179)
     "scone-cone-problem 3\nn 6\nobjective 0 1 0 0 0 1 0\nD 1 0 0 0 0 0 0 0 0 0 0 1 0 0 1\n"
     "E -0.5 1 0 0 0 0 0\nE -1 1 1e-60 0 0 0 0\nE 0 0 1e60 1e-60 0 0 0\nE 0 0 0 1e60 1e60 0 0\n"),
    ("equality_units_chain_fixes_objective", 1.0,
     # the same chain with constants that give y2 = y3 = y4 = 0; max y4 + y5 on y4^2 + y5^2 <= 1
     "scone-cone-problem 3\nn 5\nobjective 0 0 0 0 1 1\nD 1 0 0 0 0 0 0 0 0 1 0 0 1\n"
     "E -0.5 1 0 0 0 0\nE -0.5 1 1e-60 0 0 0\nE 0 0 1e60 1e-60 0 0\nE 0 0 0 1e60 1e60 0\n"),
    ("equality_units_row_1e202", math.sqrt(3.0) / 2.0,
     # y1 = 0.5, y1 + y2 = 1, 1e202 (y2 - y3) = 0: the "1" of the second line is no noise next to 1e202
     "scone-cone-problem 3\nn 4\nobjective 0 0 0 0 1\nD 1 0 0 0 0 0 0 1 0 0 1\nE -0.5 1 0 0 0\nE -1 1 1 0 0\nE 0 0 1e202 -1e202 0\n"),
    # Which variable an equality is solved for: solved for y1, the first one of its line, y1 + y2 + y3 = 1e20 would put
    # the feasible set 1e20 away from the origin.
    ("equality_defines_a_variable", S2,
     "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nE -1e20 1 1 1\n"),
    ("equality_weak_coefficient", S2,
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\nE -1 1e-20 1 0\n"),
    ("equality_pivot_units", (1.0 + math.sqrt(7.0)) / 4.0,
     "scone-cone-problem 3\nn 3\nobjective 0 0 0 1\nD 1 0 0 1 0 0 0 0 1\nE 0.3e60 1e-60 1e60 0\nE -0.2e-60 1e-60 1e-60 1e-60\n"),
    ("equality_pivot_random_units", 1.9430676489110187,
     # (the optimum: Newton on the optimality conditions of this file, 80 digits)
     "scone-cone-problem 3\nn 6\nobjective 0 894e-3 596e-3 942e-3 -407e-3 827e-3 699e-3\n"
     "D 1 0 0 1 0 0 1 0 0 0 0 0 0 0 0\nD 1 0 0 0 0 0 0 1 0 0 1 0 0 0 0\nD 1 0 0 0 0 0 0 0 0 0 0 1 0 0 1\n"
     "L 1 -415e-3 -483e-3 106e-3 -186e-3 -67e-3 -112e-3\nL 1 42e-3 -134e-3 -367e-3 243e-3 -304e-3 -227e-3\n"
     "L 1 -45e-3 -486e-3 -274e-3 135e-3 -35e-3 423e-3\n"
     "E -1259773313e-16 889e-13 0 0 773e-9 -901e-13 0\nE 4411699999999623250100156e-15 0 686e-12 281e8 0 685e-5 0\n"),
    # Two equalities that differ in the 100th digit are two equalities: y2 = y3 = 0.
    ("equalities_differ_in_100th_digit", 1.0,
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\nE 0 0 1 1\nE 0 0 1 1." + "0" * 99 + "1\n"),
    ("equalities_differ_in_9th_digit_128_bits", 1.0,
     # at --prec 128 a difference in the 9th digit is not dropped: two equalities, as above
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\nE 0 0 1 1\nE 0 0 1 1.000000001\n",
     ["--prec", "128", "--work", "dd"]),
    # The equalities fix every variable: the optimum is the objective at that point, where the point is feasible
    ("equalities_fix_every_variable", 0.3,
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -0.6 0 1\nE -0.3 1 0\n"),
    ("equalities_fix_a_point_on_the_edge", 0.28,
     # 0.28^2 + 0.96^2 = 1: the point is on the unit circle, which no rounded number can show
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -0.96 0 1\nE -0.28 1 0\n"),
    ("equalities_and_nothing_else", 2.0,
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nE -1 1 0\nE -2 0 1\n"),

    # ---- records that the equalities, or their own numbers, put on the boundary for every y ----
    ("inequality_repeats_an_equality", 1.0,
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7 0.8\n",
     ["--metric", "unitarity"], "certified at high precision"),
    ("inequality_is_three_times_an_equality", (math.sqrt(1.1172) - 0.06) / 1.16,
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE 0.1 0.3 0.7\nL 0.3 0.9 2.1\n"),
    ("inequality_nearly_repeats_an_equality", 1.0,
     # the inequality is the equality minus 1e-225 y2: with it, the half-plane y2 <= 0, which 1024 bits see (the optimum
     # of y1 + y2 is 1, not sqrt 2)
     "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7" + "0" * 223 + "1 0.8\n",
     ["--prec", "1024"]),
    ("matrix_entry_repeats_an_equality", 1.0,
     # [[E, 0], [0, 1 - y2]] with E the left-hand side of the equality: the first index goes, 1 - y2 >= 0 stays
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nP 2\n-0.8 -0.3 -0.7 0.8\n0 0 0 0\n1 0 -1 0\n"),
    # A block that the equalities make constant, on the boundary of its cone
    ("unitarity_pinned_to_the_circle", 2.0,
     # the equalities fix the first amplitude at 1 + i, that is S = i
     "scone-cone-problem 3\nn 4\nobjective 0 0 0 0 1\nU 1 0 0 1 0.5 0 0 0\nU 0 0 0 0 1 0 0 1\nE -1 1 0 0.5 0\nE -1 0 1 0 0\n"),
    ("disc_pinned_to_its_edge", 1.0,
     # (0.6, 0.8) is on the unit circle in the file, not in binary
     "scone-cone-problem 3\nn 3\nobjective 0 0 0 1\nD 1 0 0 1 0 0 1 0 0\nL 1 0 0 -1\nL 1 0 0 1\nE -0.6 1 0 0\nE -0.8 0 1 0\n"),
    ("linear_row_pinned_to_zero", 0.8,
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nL 0.6 0 -1\nE -0.6 0 1\n"),
    ("unitarity_fixed_to_zero", 121.0 / 425.0,
     # two equalities say that the amplitude of the second record vanishes
     "scone-cone-problem 3\nn 3\nobjective 0 0 1 0\nU 1 0 0 1 0 0\nU 0.3 0.2 0.1 -0.4 0.5 0.7\nE 0 0.3 0.1 0.5\nE 0 0.2 -0.4 0.7\n"),
    # Records that do not depend on y and hold with equality: 0 >= 0, |1| <= 1, |i| <= 1, a zero matrix
    ("constant_linear_zero", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nL 0 0 0\n"),
    ("constant_unitarity_zero", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nU 0 0 0 0\n"),
    ("constant_disc_on_its_edge", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nD 1 1 0 0 0 0 0\n"),
    ("constant_cone_zero", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nQ 0 0 0 0 0 0 0 0 0\n"),
    ("constant_matrix_zero", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nP 2\n0 0 0\n0 0 0\n0 0 0\n"),
    ("constant_channel_unitary", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nC 1\n0 1 0 0 0 0\n"),
    ("constant_matrix_singular_decimal", S2,
     # [[1, 0.3], [0.3, 0.09]]: rank one in the file, and of either sign once 0.3 and 0.09 are rounded
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nP 2\n1 0 0\n0.3 0 0\n0.09 0 0\n"),
    ("unitarity_zero_version_1", 1.0, "scone-cone-problem 3\nn 1\nobjective 0 1\nL 1 -1\nU 0 0\n"),
    # Blocks that vanish on a direction for every y and still depend on y
    ("closed_channel", 1.0 + S2,
     # C 2 with S = diag(1 + i (y1 + i y2), 1): the second channel is closed
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nC 2\n1 0 0 1 -1 0\n0 0 0 0 0 0\n1 0 0 0 0 0\n"),
    ("closed_channel_rotated", 1.0 + S2,
     # the same in the basis rotated by (0.6, 0.8): no entry of the matrix is zero, and the direction is one only to rounding
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nC 2\n1 0 0 0.36 -0.36 0\n0 0 0 0.48 -0.48 0\n1 0 0 0.64 -0.64 0\n"),
    ("zero_padded_symmetric", 0.8,
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 0.5 -0.3 0 1 0 0 1\nP 2\n1 0 1\n0 0 0\n0 0 0\n"),
    ("zero_padded_hermitian", 0.8,
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 0.5 -0.3 0 1 0 0 1\nH 2\n1 0 0 0 1 0\n0 0 0 0 0 0\n0 0 0 0 0 0\n"),
    ("cone_that_is_a_half_line", 1.0,
     # y1 >= |y1|
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nQ 0 1 0 0 0 1 0 0 0\n"),
    # Equalities in disguise: a zero on the diagonal for every y next to an entry that is not zero.
    # The entry is imposed as an equality and the report says so.
    ("equality_in_disguise", 1.0,
     # [[1, y1], [y1, 0]] holds only where y1 = 0
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nP 2\n1 0 0\n0 1 0\n0 0 0\n",
     [], "line 5: a diagonal entry of the matrix of this record is zero for every y"),
    ("unitarity_with_a_real_row", 1.0 / math.sqrt(5.0),
     # |1 + i (y1 + 0.5 y2)| <= 1 holds only where y1 + 0.5 y2 = 0
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nU 1 0 0.5 0\n"),
    ("disc_pinned_to_a_single_point", 0.0,
     # y1 = 1 leaves the one point (1, 0) of the unit disc: y2 = 0 is an equality in disguise
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 1 0 0 1 0 0 1\nE -1 1 0\n"),

    # ---- the stopping test ----
    # With rows written at a large scale the complementarity is tiny in units of the objective: the starting point must
    # not be reported as the optimum.
    ("rows_at_1e20_next_to_unitarity", 2.0 + 2.0 * S2,
     # the disc of radius 2 around (0, 2), y1 >= 0 and y2 >= y1 written at 1e20
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nU 0.5 0 0 0.5\nL 0 1e20 0\nL 0 -1e20 1e20\n"),
    ("disc_at_1e30_next_to_unitarity", S2,
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1e30 0 0 1e30 0 0 1e30\nU 0.5 0 0 0.5\n"),
    ("linear_rows_at_1e30_bootstrap_shape", 2.49165869485863545,
     # three unitarity rows of order one and three rows through the origin at 1e30 (the optimum: its optimality conditions, 60 digits)
     "scone-cone-problem 3\nn 3\nobjective 0 -0.308599 0.353697 0.521895\n"
     "U -0.244931 -0.004565 -0.050509 0.151593 0.288723 -0.406140\nU -0.471653 0.335765 -0.067233 0.262280 -0.497894 -0.054613\n"
     "U 0.221540 -0.271238 0.445271 0.401427 -0.469410 -0.474554\n"
     "L 0 -0.981590e30 0.762468e30 0.372968e30\nL 0 0.938081e30 0.451705e30 0.055259e30\nL 0 0.527402e30 0.878334e30 0.105719e30\n"),
    ("generic_start_is_not_the_optimum", 1.5,
     # 0 <= y <= 1.5 with the second row at 1e13, from the generic start
     "scone-cone-problem 3\nn 1\nobjective 0 1\nL 0 1\nL 1.5e13 -1e13\n", ["--no-center"]),
    # --feas, the tolerance of the residual of the multiplier equation under the rule "distance", which the case names: the
    # report says what was reached
    ("residual_tolerance_asked", S2,
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n", ["--gap-rule", "distance", "--feas", "1e-25"], "within --feas 1.0e-25"),
    # a centring that fails is tried at the next entry of --work before the generic start
    ("centring_at_the_next_precision", 1.5,
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e40 0 -1e40\n", WEIGHTS_OFF + DIRECT_OFF, "[mp192/dd] centred on the path"),
    # One row at 1e30 among rows of order one: the feasible set is 1e30 long in the solver's variables
    ("one_row_at_1e30", 3.0,
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e30 -1e30 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n"),
    # At 1e50 the residual needed is below the last digit of 192 bits: whether the mixed rung reports its target reached
    # or no progress depends on the last bits of its iterates; either way a higher entry takes over and solves the file.
    ("one_row_at_1e50_longer_ladder", 3.0,
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e50 -1e50 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n", ["--work", "dd,mp192/dd,mp320"]),

    # ---- the precision ladder ----
    # A linear program hidden in a coupled-channel block: optimum -2399/5960
    ("ladder_rung_becomes_feasible", -2399.0 / 5960.0,
     "scone-cone-problem 3\nn 3\nobjective 0 -2 1.5 1\nC 4\n"
     "-0.558315625 0.0421546875 -0.0671609375 0.1979 0.7696078125 0.55051875 0.67070625 -0.1779125\n"
     "-0.5047078125 0.352915625 0.224871875 0.1680453125 0.008978125 -1.3791359375 0.2337625 -0.75180625\n"
     "0.545153125 0.0565453125 -0.7135203125 0.71811875 0.5624359375 -0.572325 0.34489375 -0.8487875\n"
     "1.0227578125 0.881515625 -0.9669375 -0.3288984375 0.66534375 -0.0095546875 0.3655625 -0.30971875\n"
     "-0.437796875 -0.7672578125 0.2886171875 0.213859375 0.2435234375 -0.770484375 0.16803125 0.0120625\n"
     "-1.795546875 -0.1704296875 0.7668359375 0.570625 0.4001171875 0.23140625 0.58734375 -0.2871875\n"
     "-0.86101875 0.9505296875 0.4469484375 -0.20985 -1.4074078125 1.27126875 -0.17666875 -0.119725\n"
     "0.2419796875 -0.90163125 -0.405096875 -0.1249078125 -0.538615625 -1.6018390625 -0.00855 0.28656875\n"
     "0.4227578125 -0.17825 0.3236875 0.4550859375 0.37846875 0.8325546875 -0.414125 -0.06284375\n"
     "-0.693096875 -0.1503140625 0.8849640625 -0.3701 -1.2148921875 -0.56735625 -0.45716875 0.2359625\n",
     ["--work", "dd,mp512", "--gap", "1e-60"]),
    # Whether double-double stops in time, or goes on and gives back an earlier iterate, depends on the last bits of its
    # iterates; here the file is solved to a gap of 1e-25 either way.
    ("ladder_keeps_the_best_iterate", -0.58637357086766226668984189697195829346,
     # (the optimum: a log-barrier Newton solve at 60 digits)
     "scone-cone-problem 3\nn 5\nobjective -0.778 0.798 0.211 -0.286 0.189 0.619\n"
     "U -6.4764 6.2994 2.3887 -0.3879 -3.7196 -1.2481 1.9667 2.7126 4.5535 -4.6902\n"
     "U 9.25 -28.5205 -10.9202 36.3036 16.8294 -25.5455 10.9513 4.6909 -14.2718 36.6275\n"
     "U -0.3319 1.8011 -0.1867 4.6684 -0.3325 0.1972 6.2249 3.5911 6.0872 0.9859\n"
     "U -3.0826 1.8234 -1.7605 1.0743 -2.4683 -5.5283 -2.7178 -1.5855 -4.6519 0.4242\n"
     "U 15.5557 -8.6341 13.3803 3.1177 14.7863 -16.6058 -2.907 13.2909 10.5176 8.9643\n"
     "U 0.25 0 0 0.25 0 0 0 0 0 0\nU 0 0 0 0 0.25 0 0 0.25 0 0\nU 0 0.25 0 0 0 0 0 0 0.25 0\n",
     ["--gap", "1e-25"]),

    # ---- the metric of the norm-bounded blocks ----
    ("loose_disc_is_certified", 2.0,
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nD 1e60 0 0 1 0 0 1\n", ["--metric", "unitarity"], "certified at high precision"),
    ("loose_disc_1e155_is_certified", 2.0,
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nD 1e155 0 0 1 0 0 1\n", ["--metric", "unitarity"], "certified at high precision"),
    ("tight_disc_in_large_units_is_certified", 1.0,
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nD 1e200 0 0 1e200 0 0 1e200\n", ["--metric", "unitarity"], "certified at high precision"),
    ("disc_with_equality_is_certified", 1.6,
     # |y1 + i y2| <= 2 with y1 = 1.2
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 2 0 0 1 0 0 1\nE -1.2 1 0\n", ["--metric", "unitarity"], "certified at high precision"),

    # ---- files written at a very large or a very small scale ----
    # The unit disc as D, Q, P 2 and H 2, and a linear program, every number multiplied by 1e155 or 1e-300: the
    # constraints do not change.
    ("disc_at_1e155", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1e155 0e155 0e155 1e155 0e155 0e155 1e155\n",
     WEIGHTS_OFF, "a scale common to all constraints is removed"),
    ("cone_at_1e155", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nQ 1e155 0 0 0 0 1e155 0 0 1e155\n"),
    ("symmetric_at_1e155", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nP 2\n1e155 1e155 0\n0 0 1e155\n1e155 -1e155 0\n"),
    ("hermitian_at_1e155", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nH 2\n1e155 0 0 0 0 0\n0 0 1e155 0 0 1e155\n1e155 0 0 0 0 0\n"),
    ("hermitian_at_1e-300", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nH 2\n1e-300 0 0 0 0 0\n0 0 1e-300 0 0 1e-300\n1e-300 0 0 0 0 0\n"),
    ("disc_at_1e-300", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1e-300 0 0 1e-300 0 0 1e-300\n"),
    ("linear_program_at_1e300", 3.0, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e300 -1e300 0\nL 1e300 0 -1e300\nL 0 1e300 0\nL 0 0 1e300\n"),
    ("disc_at_1e155_mixed_rung", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1e155 0 0 1e155 0 0 1e155\n", ["--work", "mp192/dd"]),
    ("tight_disc_in_large_units", 1.0,
     # a unitarity record of order one next to the unit disc written at 1e60 (default metric)
     "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nD 1e60 0 0 1e60 0 0 1e60\n"),
    ("records_each_at_their_own_scale", S2,
     # every record multiplied by 1e300 or by 1e-300, two left as they are
     "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1e300 0 0 1e300 0 0 1e300\nU 0.5 0 0 0.5\nL 2e300 -1e300 0\n"
     "Q 3e-300 0 0 0 0 1e-300 0 0 1e-300\nP 2\n3e300 1e300 0\n0 0 1e300\n3e300 -1e300 0\n"
     "H 2\n3e-300 0 0 0 0 0\n0 0 1e-300 0 0 1e-300\n3e-300 0 0 0 0 0\n"
     "C 2\n0.1 0 0 0 0 0\n0 0 0.2 0 0 0.2\n0.1 0 0 0 0 0\nL 5e-300 0 -1e-300\n"),

    # ---- the product of the Schur complement in double-double (src/syrk_tiles.hpp, --schur) ----
    # The same problem with the blocked product (the default) and with one dot product per entry.
    ("schur_blocked_product", 20.0 * S2, MANY_ROWS),
    ("schur_dot_products", 20.0 * S2, MANY_ROWS, ["--schur", "dot"], "--schur dot: the Schur complement in double-double is formed by one dot product per entry"),
]

# the optimum and the text of the TOYS entries whose text is None
EXACT = {
    "second_order_cone_slanted": (0.25,
        "scone-cone-problem 3\nn 2\nobjective 0 1 0\n"
        "Q 1 -1 -1 0 0 1 0 0 1\nL -0.3333333333333333333333333333333333333333333333333333333333333333333333333333 0 1\n"),
    "coupled_1_is_disc": (1.2,
        "scone-cone-problem 3\nn 2\nobjective 0 1 0\n"
        "C 1\n-0.2 0 1 0 0 1\n"),
}

# ---- verdicts: name, problem, y, (violated, undecided, equalities not satisfied), extra options --
P1 = "scone-cone-problem 3\nn 1\nobjective 0 1\n"
VERDICTS = [
    # Matrix blocks whose entries differ by more than the working precision
    ("graded_P2_violated", P1 + "P 2\n1 0\n1e-232 0\n0 1\n", ["1e-470"], (1, 0, 0), []),        # det = 1e-470 - 1e-464
    ("graded_P2_scales", P1 + "P 2\n1e300 0\n2 0\n1e-300 0\n", ["1"], (1, 0, 0), []),            # det = 1 - 4
    ("graded_P2_definite", P1 + "P 2\n1e300 0\n0.5 0\n1e-300 0\n", ["1"], (0, 0, 0), []),        # det = 1 - 1/4: the control
    ("graded_P3_small_block", P1 + "P 3\n1 0\n0 0\n1e-240 0\n0 0\n2e-240 0\n1e-240 0\n", ["1"], (1, 0, 0), []),
    ("graded_H2_violated", P1 + "H 2\n1e300 0 0 0\n0 2 0 0\n1e-300 0 0 0\n", ["1"], (1, 0, 0), []),
    # singular but positive semidefinite, exactly: on the boundary is not outside
    ("singular_P2_exact", P1 + "P 2\n1 0\n1 0\n1 0\n", ["0.3"], (0, 0, 0), []),
    ("zero_padded_P2", P1 + "P 2\n1 1\n0 0\n0 0\n", ["0.3"], (0, 0, 0), []),
    ("zero_diagonal_P2", P1 + "P 2\n0 0\n1 0\n0 1\n", ["0"], (1, 0, 0), []),                     # [[0, 1], [1, 0]]
    # [[1, 0.1], [0.1, 0.01]] is singular in the file, but 0.1 and 0.01 are rounded when they are read.  The record says
    # nothing about y, so the check decides it on the decimal numbers, in fractions: it holds, with equality.
    ("singular_P2_decimal", P1 + "P 2\n1 0\n0.1 0\n0.01 0\n", ["0.3"], (0, 0, 0), []),
    # On the boundary of |1 + i (y1 + i y2)| <= 1.  At (1, 1) every number is exact and the constraint holds, with
    # equality.  At (0.6, 0.2) it holds as well, but 0.6 and 0.2 are rounded when y is read: undecided.
    ("on_the_boundary_exact", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\n", ["1", "1"], (0, 0, 0), []),
    ("on_the_boundary_rounded", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\n", ["0.6", "0.2"], (0, 1, 0), []),
    # near threshold the check must neither fail a feasible y (above) nor go blind: y1^2 <= 2 y2 is violated here
    ("threshold_disc_outside", HEAD2 + "D 1 1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.4"], (1, 0, 0), []),
    ("threshold_coupled_outside", HEAD2 + "C 1\n1 0 0 1e-240 -1e-480 0\n" + BOX3, ["1", "0.4"], (1, 0, 0), []),
    ("threshold_cone_outside", HEAD2 + "Q 1 0 0 1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.4"], (1, 0, 0), []),
    ("threshold_cone_inside", HEAD2 + "Q 1 0 0 1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.6"], (0, 0, 0), []),
    # A slack that 768 bits cannot see: S = y1 + 1e-170 i y2 - 1e-340 y3 at (1, 1, 0.6) has |S|^2 = 1 - 0.2e-340, but
    # 1 - 0.6e-340 rounds to 1: undecided, and decided at a higher precision.
    ("undecided_at_768_bits", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1e-170 -1e-340 0\n",
     ["1", "1", "0.6"], (0, 1, 0), []),
    ("decided_at_1536_bits", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1e-170 -1e-340 0\n",
     ["1", "1", "0.6"], (0, 0, 0), ["--prec", "1536"]),
    # equalities whose terms are below the range of a double: compared as doubles they would all be zero, and pass
    ("equality_tiny_units", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 10 0 0 1 0 0 1\nE 1e-330 -1e-330 0\n",
     ["5", "1"], (0, 0, 1), []),
    ("equality_tiny_units_holds", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 10 0 0 1 0 0 1\nE 1e-330 -1e-330 0\n",
     ["1", "1"], (0, 0, 0), []),
    ("equality_huge_units", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 10 0 0 1 0 0 1\nE 1e330 -1e330 0\n",
     ["5", "1"], (0, 0, 1), []),
    # --eval-y checks the components of the eliminated variables too: y2 = y3 - 0.25 fails here
    ("eval_y_checks_equalities", "scone-cone-problem 3\nn 3\nobjective 0 0 1 0\nD 1 0 0 1 0 0 1 0 0\nE 0.25 0 1 -1\n",
     ["0.5", "0.1", "99"], (0, 0, 1), []),
]

# ---- refused: name, file contents (bytes), exit status, what the message must contain -----------
DISC = b"scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n"
# DISC as scone 0.1 wrote it (version 2, the constant last), and the case unitarity_zero_version_1 of TOYS as it was
# written there (version 1): refused at line 1, with message O
OLD_DISC = b"scone-cone-problem 2\nn 2\nobjective 1 1 0\nD 1 0 0 1 0 0 1\n"
OLD_VERSION_1 = b"scone-cone-problem 1\nn 1\nobjective 1 0\nL 1 -1\nU 0 0\n"
# The cone texts that are written with a line 1 other than that of version 3, on purpose, by the names that write() is
# given (each case tests line 1: a version that is not 3, or a header of version 1 or 2); see MESSAGE_O above.
CONE_TEXTS_AS_WRITTEN = {"refused_version_then_junk.cone", "refused_version_fraction.cone", "refused_old_header_2.cone", "refused_old_header_1.cone",
                         "check_version_1_with_disc.cone", "reader_both_version_4.cone", "reader_both_old_header_2.cone",
                         "reader_both_old_header_2_crlf.cone", "reader_both_old_header_02.cone", "reader_both_old_header_1.cone",
                         "format_labels_problem.cone"}
P2 = b"3 1 0\n0 0 1\n3 -1 0\n"   # the entries of [[3 + y1, y2], [y2, 3 - y1]]
REFUSED = [
    # the version, n and the matrix sizes are whole numbers, digits alone
    ("size_fraction", DISC + b"P 2.9\n" + P2, 1, "line 5: matrix size must be between 1 and 64"),
    ("size_then_junk", DISC + b"P 2 junk 7\n" + P2, 1, "line 5: matrix size must be between 1 and 64"),
    ("size_exponent", DISC + b"P 1e1\n" + P2, 1, "line 5: matrix size must be between 1 and 64"),
    ("size_wraps_around", DISC + b"P 4294967298\n" + P2, 1, "line 5: matrix size must be between 1 and 64"),
    ("n_then_junk", DISC.replace(b"n 2\n", b"n 2 junk\n"), 1, "line 2: bad number of variables"),
    ("n_wraps_around", DISC.replace(b"n 2\n", b"n 4294967298\n"), 1, "line 2: bad number of variables"),
    ("n_then_nul", DISC.replace(b"n 2\n", b"n 2\x00 3 junk\n"), 1, "line 2: bad number of variables"),
    ("version_then_junk", replaced(DISC, b"problem 3\n", b"problem 3abc\n"), 1, "line 1: unknown version"),
    ("version_fraction", replaced(DISC, b"problem 3\n", b"problem 1.9\n"), 1, "line 1: unknown version"),
    # a file of version 2 or 1 (the objective line ends with its constant) is refused at line 1, with both edits that
    # update it, and so is a file whose line 1 is not the header
    ("old_header_2", OLD_DISC, 1, MESSAGE_O % 2),
    ("old_header_1", OLD_VERSION_1, 1, MESSAGE_O % 1),
    ("no_header", replaced(DISC, b"scone-cone-problem 3\n", b""), 1, MESSAGE_N),
    # a blank line inside a matrix record of a CR LF file is reported at its own line
    ("crlf_blank_in_matrix", (DISC + b"P 2\n3 1 0\n\n0 0 1\n3 -1 0\n").replace(b"\n", b"\r\n"), 1,
     "line 7: blank or comment line inside a matrix record"),
    ("blanks_in_matrix", DISC + b"P 2\n3 1 0\n \t\n0 0 1\n3 -1 0\n", 1, "line 7: blank or comment line inside a matrix record"),
    ("comment_in_matrix", DISC + b"P 2\n3 1 0\n# no\n0 0 1\n3 -1 0\n", 1, "line 7: blank or comment line inside a matrix record"),
    ("comment_before_header", b"# no\n" + DISC, 1, MESSAGE_N),
    ("comment_in_header", DISC.replace(b"n 2\n", b"# no\nn 2\n"), 1, "line 2: expected: n <number of variables>"),
    # tokens that MPFR takes and that are not decimal numbers
    ("nul_in_number", DISC + b"L 0.5\x00999 -1 0\n", 1, r"line 5: '0.5\x00999' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)"),
    ("at_exponent", DISC + b"L 1@1 -100 0\n", 1, "line 5: '1@1' is not a number"),
    ("exponent_underflows", DISC + b"L 1e-99999999999999999999 -1 0\n", 1, "line 5: a number outside the range of this program"),
    ("exponent_overflows", DISC + b"L 1e99999999999999999999 -1 0\n", 1, "line 5: a number outside the range of this program"),
    ("bare_cr_in_line", DISC + b"L 3 -1\r0\n", 1,
     r"line 5: '-1\x0d0' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7); and the line holds 2 entries where 3 numbers are expected"),
    ("form_feed_before_number", DISC + b"L \x0c3 -1 0\n", 1, r"line 5: '\x0c3' is not a number"),
    ("infinity", DISC + b"L inf -1 0\n", 1, "line 5: 'inf' is not a number"),
    ("empty_file", b"", 1, "the file is empty"),
    ("no_final_newline", DISC[:-1], 1, "the file must end with a newline"),
    ("radius_not_positive", DISC + b"D 0 0 0 1 0 0 1\n", 1, "line 5: the radius of a disc must be positive"),
    ("unused_variable_after_equality", b"scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nE -0.6 0 1 0\n", 1,
     "variable 3 of the file (counting from 1): no inequality constraint depends on it once the equalities are imposed"),
    ("unused_variable", b"scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\n", 1,
     "variable 3 of the file (counting from 1): no inequality constraint depends on it."),
    # Infeasible, and seen when the file is read (exit status 3)
    ("infeasible_constant_disc", DISC + b"D 1 1.5 0 0 0 0 0\n", 3,
     "line 5: this constraint does not depend on y, and it does not hold: the problem is infeasible"),
    ("infeasible_constant_matrix", DISC + b"P 2\n1 0 0\n2 0 0\n1 0 0\n", 3,
     "line 5: this constraint does not depend on y, and it does not hold: the problem is infeasible"),
    ("infeasible_through_equalities", b"scone-cone-problem 3\nn 3\nobjective 0 0 0 1\nD 1 0 0 1 0 0 1 0 0\nL 1 0 0 -1\nL 1 0 0 1\n"
     b"E -0.9 1 0 0\nE -0.8 0 1 0\n", 3,
     "line 4: this constraint does not depend on y once the equalities are imposed, and it does not hold: the problem is infeasible"),
    ("infeasible_fixed_point", b"scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -0.6 0 1\nE -3 1 0\n", 3,
     "line 4: the equalities fix every variable, and at that point this constraint does not hold: the problem is infeasible"),
    ("equalities_contradict", DISC + b"E -0.6 0 1\nE -0.7 0 1\n", 3, "line 6: this equality contradicts the others"),
    ("equalities_contradict_by_1e-45", b"scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\n"
     b"E 0 0 0.1 0.3\nE 1e-45 0 0.2 0.6\n", 3, "line 6: this equality contradicts the others"),
    ("equality_without_variable", DISC + b"E 1 0 0\n", 3, "line 5: this equality has no variable and a non-zero constant: the problem is infeasible"),
    # What 768 bits do not decide is refused, with the line and the precision that would do
    ("inequality_nearly_repeats_an_equality", b"scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\n"
     b"E -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7" + b"0" * 223 + b"1 0.8\n", 1,
     "line 6: once the equalities are substituted, the coefficients of this record cancel to within"),
    # [[1 + y2, 0.5], [0.5, 0]]: a zero on the diagonal next to a constant that is not zero
    ("infeasible_zero_diagonal", DISC + b"P 2\n1 0 1\n0.5 0 0\n0 0 0\n", 3,
     "line 5: a diagonal entry of the matrix of this record is zero for every y, and an entry of its row is a constant that is not zero"),
    ("no_constraint_is_left", b"scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 0 0 0\n", 1, "no inequality constraint depends on y"),
    # Two discs, one at 1e160: no factor common to all variables removes that, and the rows of the second are beyond the
    # range of the iteration.  The record is named.
    ("scales_too_far_apart", b"scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 0\nD 1e160 0 0 0 0 1e160 0\n", 1,
     "line 5: in the variables of the solver the rows of this constraint are 2^-532 times the size of its constants"),
]
# The advice of the report on ONE_ROW_1E50 under --gap-rule distance; under the default rule, the certificate, the
# default ladder solves that file (main(), "one_row_at_1e50").
ONE_ROW_AT_1E50_ADVICE = "A higher precision at the end of the ladder can: --work dd,mp192/dd,mp256"
# two malformed lines, parsed by different threads: the first one is reported, at every run
TWO_ERRORS = DISC + b"L 5 -1 0\n" * 3 + b"L 5 -1 x\n" + b"L 5 -1 0\n" * 36 + b"L 5 -1 x\n" + b"L 5 -1 0\n" * 4
# an equality on line 5 and an inequality on line 9, both malformed: the equalities are read last, the report is still line 5
TWO_KINDS = DISC + b"E 0 1 x\n" + b"L 5 -1 0\n" * 3 + b"L 5 -1 x\n"

# ---- checker: name, problem, y, exit status, what the output must contain, options ---------------------
CHECKS = [
    ("solved_disc", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n", ["0.5", "0.5"], 0,
     ["constraints violated      = 0 of 1"]),
    # its exit status follows what it finds
    ("outside_disc", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n", ["3", "4"], 1,
     ["constraints violated      = 1 of 1"]),
    # an equality missed by 70% is counted, with its size
    ("equality_missed", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -0.6 0 1\n", ["0.5", "0.1"], 1,
     ["equalities not satisfied  = 1 of 1", "largest 0.71"]),
    ("equality_held", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -0.6 0 1\n", ["0.5", "0.6"], 0,
     ["equalities not satisfied  = 0 of 1"]),
    # terms and squares beyond the range of Python floats
    ("equality_tiny_units", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -1e-330 2e-330 0\n", ["0.9", "0"], 1,
     ["equalities not satisfied  = 1 of 1", "largest 0.29"]),
    ("equality_huge_units", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE -1e310 2e310 0\n", ["0.9", "0"], 1,
     ["equalities not satisfied  = 1 of 1", "largest 0.29"]),
    ("tiny_radius", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1e-170 0 0 1e-170 0 0 1e-170\n", ["0.5", "0.5"], 0,
     ["constraints violated      = 0 of 1", "smallest relative slack   = 0.5000"]),
    # what the reader refuses
    ("radius_negative", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD -1 0 0 1 0 0 1\n", ["0.5", "0"], 2,
     ["line 4: the radius of a disc must be positive"]),
    ("hermitian_diagonal_complex", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nH 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0.75 0 0 0 0\n",
     ["0.5", "0"], 2, ["line 7: a diagonal entry of a Hermitian matrix must be real"]),
    # (a file of version 1, which held U and L records only: refused at line 1 as every file of version 1 is, its disc
    # unread)
    ("version_1_with_disc", "scone-cone-problem 1\nn 2\nobjective 1 0 0\nD 1 0 0 1 0 0 1\n", ["0.5", "0"], 2,
     [MESSAGE_O % 1]),
    ("comment_in_header", "scone-cone-problem 3\n# no\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\n", ["0.5", "0"], 2,
     ["line 2: expected: n <number of variables>"]),
    # [[0, 1], [1, 0]] has the eigenvalue -1
    ("zero_pivot", P1 + "P 2\n0 0\n1 0\n0 1\n", ["0"], 1, ["constraints violated      = 1 of 1"]),
    ("singular_exact", P1 + "P 2\n1 0\n1 0\n1 0\n", ["0.3"], 0, ["constraints violated      = 0 of 1"]),
    # near threshold: decided at 1000 bits
    ("threshold_disc_inside", HEAD2 + "D 1 1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.6"], 0, ["constraints violated      = 0 of 2"]),
    ("threshold_disc_outside", HEAD2 + "D 1 1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.4"], 1, ["constraints violated      = 1 of 2"]),
    ("threshold_disc_tenths", HEAD2 + "D 0.1 0.1 0 0 1e-171 -1e-341 0\n" + BOX3, ["1", "0.6"], 0, ["constraints violated      = 0 of 2"]),
    ("threshold_coupled_inside", HEAD2 + "C 1\n1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.6"], 0, ["constraints violated      = 0 of 2"]),
    ("threshold_cone_outside", HEAD2 + "Q 1 0 0 1 0 0 1e-170 -1e-340 0\n" + BOX3, ["1", "0.4"], 1, ["constraints violated      = 1 of 2"]),
    # 0.6 and 0.8 are not binary numbers: the ball of 1 - 0.36 - 0.64 contains zero, and the checker says so
    ("on_the_boundary", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\n", ["0.6", "0.2"], 3, ["undecided at 1000 bits    = 1"]),
    ("graded_P2_violated", P1 + "P 2\n1 0\n1e-232 0\n0 1\n", ["1e-470"], 1, ["constraints violated      = 1 of 1"]),
    # An inequality that repeats an equality, at a y that satisfies the equality to 40 digits: the inequality is then
    # violated by rounding.  Named with --boundary it is judged as the equality is.
    ("boundary_record_as_it_stands", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7 0.8\n",
     ["0.5", "0.2", "1.3624" + "9" * 36], 1, ["constraints violated      = 1 of 2", "equalities not satisfied  = 0 of 1"]),
    ("boundary_record_named", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7 0.8\n",
     ["0.5", "0.2", "1.3624" + "9" * 36], 0, ["constraints violated      = 0 of 2", "on the boundary (--boundary) = 1"], ["--boundary", "6"]),
    # the option does not excuse a record that is violated by more than rounding
    ("boundary_record_violated", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7 0.8\n",
     ["0.5", "0.2", "1.36"], 1, ["constraints violated      = 1 of 2"], ["--boundary", "6"]),
]


# ---- routes: the two ways of computing the change of variables (--ortho) ------------------------
def nearly_repeated_column(k):
    """|u1 + i u2| <= 1 and |u2 + i u3| <= 1, maximise u1 + u3 (the optimum is 2, at u = (1, 0, 1)), written in
    variables y with u1 = y1 + y3, u2 = y2, u3 = 1e-k y3.  The third column of the constraint rows is the first
    one up to 1e-k: a cancellation depth of 2^(3.32 k), and a solution of size 1e+k in the variables of the file."""
    return ("scone-cone-problem 3\nn 3\nobjective 0 1 0 1." + "0" * (k - 1) + "1\n"
            "D 1 0 0 1 0 0 1 1 0\nD 1 0 0 0 0 1 0 0 1e-%d\n" % k)


def decimal(num, d):
    """the decimal string of the integer num divided by 10^d, exactly"""
    t = str(abs(num)).rjust(d + 1, "0")
    return ("-" if num < 0 else "") + (t[:-d] + "." + t[-d:] if d else t)


def polynomial_on_a_grid():
    """The largest leading coefficient of a polynomial p of degree 40 with |p| <= 1 at the 41 points x_j = -1 + j / 20.
    The leading coefficient is the divided difference sum_j p(x_j) / prod_{i != j} (x_j - x_i), so the answer is
    sum_j 1 / prod_{i != j} |x_j - x_i| = 40^40 / 40!.  82 linear rows in the 41 coefficients of the monomials, whose
    columns cancel by 2^52: every number of the file is an exact decimal (x_j^k = (5 (j - 20))^k / 100^k)."""
    n = 40
    lines = ["scone-cone-problem 3", "n %d" % (n + 1), "objective 0 " + " ".join(["0"] * n + ["1"])]
    for j in range(n + 1):
        powers = [(5 * (j - 20)) ** k for k in range(n + 1)]
        lines.append("L 1 " + " ".join(decimal(-v, 2 * k) for k, v in enumerate(powers)))
        lines.append("L 1 " + " ".join(decimal(v, 2 * k) for k, v in enumerate(powers)))
    return "\n".join(lines) + "\n"


LADDER_RUNG = [t for t in TOYS if t[0] == "ladder_rung_becomes_feasible"][0][2]   # a linear program in a coupled-channel block
ONE_ROW_1E50 = "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e50 -1e50 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n"
BEST_ITERATE = [t for t in TOYS if t[0] == "ladder_keeps_the_best_iterate"][0]
# name, exact optimum, problem, options, and possibly a text: solved with --ortho gs and with --ortho fast.  Both
# must give the optimum, name their route in the report, print the same cancellation depth, and print the text.
ROUTES_SOLVED = [
    ("nearly_repeated_column_1e-90", 2.0, nearly_repeated_column(90), []),
    # a depth of 2^565: both routes still take it
    ("nearly_repeated_column_1e-170", 2.0, nearly_repeated_column(170), []),
    ("polynomial_on_a_grid", float(40 ** 40) / float(math.factorial(40)), polynomial_on_a_grid(), []),
    ("many_rows", 20.0 * S2, MANY_ROWS, []),
    # equalities: the columns are those of the free variables
    ("equalities", math.sqrt(851.0) / 30.0 + 1.0 / S2, [t for t in TOYS if t[0] == "equality_residue_in_a_used_row"][0][2], []),
    ("common_scale", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1e155 0e155 0e155 1e155 0e155 0e155 1e155\n", [],
     "a scale common to all constraints is removed: the solver's variables are divided by 2^514"),
    ("common_scale_small", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nH 2\n1e-300 0 0 0 0 0\n0 0 1e-300 0 0 1e-300\n1e-300 0 0 0 0 0\n", [],
     "a scale common to all constraints is removed: the solver's variables are divided by 2^-997"),
    # an entry of --work that iterates at 512 bits, more than the 261 the fast route certifies of each row, to a gap of
    # 1e-60: allowed by the rule on the tolerances (1e-60 is above 3e-67)
    ("iterating_at_512_bits", -2399.0 / 5960.0, LADDER_RUNG, ["--work", "dd,mp512", "--gap", "1e-60"]),
    # the two files of the cases on the precision ladder above: on either route the answer is the same
    ("one_row_at_1e50", 3.0, ONE_ROW_1E50, ["--work", "dd,mp192/dd,mp320"]),
    ("best_iterate", BEST_ITERATE[1], BEST_ITERATE[2], ["--gap", "1e-25"]),
    # a metric of norm-bounded blocks that happen to be all the blocks: the inner product is over all rows
    ("unitarity_metric_all_rows", 2.0, "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nD 1e60 0 0 1 0 0 1\n", ["--metric", "unitarity"]),
]
# The fast route computes with integers only: its T and Q (SCONE_ORTHO_HASH=1) hash the same on every machine, with
# every compiler and on any number of threads.  Replace a hash only after a deliberate change of the rows that the
# reader makes of a file, or of the arithmetic of src/ortho_modular.hpp.
ROUTES_HASHES = [
    ("polynomial_on_a_grid", "T 61f46d257dbdd13b, Q 489109890e8f7d7b"),
    ("many_rows", "T e4b38ad91e886022, Q 30e2cc303be0517b"),
    ("nearly_repeated_column_1e-170", "T d429118a8abf83fb, Q 5f4c3499d7c0da43"),
]
# name, file, options, message: refused with the same message by --ortho gs and --ortho auto (where the fast routine
# cannot certify and Gram-Schmidt names the variable); --ortho fast refuses with the reason of its own routine.
ROUTES_REFUSED = [
    # two rows, three unknowns
    ("fewer_rows_than_unknowns", "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 1 1\n", [],
     "variable 3 of the file (counting from 1) is linearly dependent on the previous ones: the problem is rank deficient at 768 bits (raise --prec)"),
    ("column_of_zeros", "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nD 2 0 0 1 0 0 1 0 0\n", [],
     "variable 3 of the file (counting from 1): no inequality constraint depends on it."),
    # six rows; the third column is the first one
    ("repeated_column", "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 1 0\nD 1 0 0 2 0 0 3 2 0\nD 1 0 0 0 1 1 0 0 1\n", [],
     "variable 3 of the file (counting from 1) is linearly dependent on the previous ones: the problem is rank deficient at 768 bits (raise --prec)"),
    # a depth of 2^698, beyond what Gram-Schmidt accepts at 768 bits (and beyond the range of the fast routine)
    ("nearly_repeated_column_1e-210", nearly_repeated_column(210), [],
     "variable 3 of the file (counting from 1) is linearly dependent on the previous ones: the problem is rank deficient at 768 bits (raise --prec)"),
    # a depth of 2^299 at 384 bits: within the range of the fast routine, which must leave it to the rank test all the same
    ("nearly_repeated_column_384_bits", nearly_repeated_column(90), ["--prec", "384"],
     "variable 3 of the file (counting from 1) is linearly dependent on the previous ones: the problem is rank deficient at 384 bits (raise --prec)"),
]


# ---- constants, records that do not depend on y, the solved form of the equalities ----
# The reader and the final check take these decisions on the decimal numbers of the file, in fractions; taken on the
# numbers rounded to --prec, they could give a wrong optimum with exit status 0 or a wrong verdict of infeasibility.
def nines(k):
    return "0." + "9" * k


DISC_TEXT = DISC.decode()
TINY_PIVOT = ("scone-cone-problem 3\nn 5\nobjective 0 0 0 0 0 1\nD 2 0 0 1 0 0 1 0 0 0 0 0 0\nD 2 0 0 0 0 0 0 1 0 0 1 0 0\n"
              "L 1 0 0 0 -1 -1\nL 1 0 0 0 0 1\nE -0.5 0.7 0.3 1.1 0 0\n")
EQ_AND_ROW = "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\n"
TWO_EQUALITIES_202 = "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\nE 0 0 1 1\nE 0 0 1 1." + "0" * 201 + "1\n"
# 0.3 y2 + 0.1 y3 = 0.1 and 0.6 y2 + 0.2 y3 = 0.2 + 1e-250
CONTRADICT_250 = "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\nE -0.1 0 0.3 0.1\nE -0.2" + "0" * 248 + "1 0 0.6 0.2\n"
NEARLY_SINGULAR = "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nP 2\n1 1 0\n0.3 0.3 0\n%s %s 0\n"   # (1 + y1) [[1, 0.3], [0.3, x]]
# name, exact optimum, problem, options, texts the output must contain
READER_SOLVED = [
    # A fixed part of the amplitude near threshold, S_0 = 1 - 3e-226 next to eta = 1: unitarity is y1^2 <= 6 + 2 y2 and
    # max y1 - y2 = 7/2.  As D, as C 1 and as Q.
    ("fixed_part_disc", 3.5, HEAD2 + "D 1 " + nines(225) + "7 0 0 1e-113 -1e-226 0\n" + BOX3, ["--metric", "unitarity"], ["certified at high precision"]),
    ("fixed_part_coupled_1", 3.5, HEAD2 + "C 1\n" + nines(225) + "7 0 0 1e-113 -1e-226 0\n" + BOX3, [], []),
    ("fixed_part_cone", 3.5, HEAD2 + "Q 1 0 0 " + nines(225) + "7 0 0 1e-113 -1e-226 0\n" + BOX3, [], []),
    # the same with S_0 = 1 - 1e-340, which rounds to 1 at 768 bits: y1^2 <= 2 + 2 y2, max y1 - y2 = 3/2 (with S_0 taken for 1 it would be 1/2)
    ("fixed_part_below_the_rounding", 1.5, HEAD2 + "D 1 " + nines(340) + " 0 0 1e-170 -1e-340 0\n" + BOX3, [], []),
    # |(1 - 1e-231) + 1e-115 i y1| <= 1 is y1^2 <= 1/5.  Were the constant 1e-231 taken for zero for every y,
    # y1 = 0 would be imposed as an equality in disguise: optimum 0.
    ("pole_231_nines", math.sqrt(0.2), "scone-cone-problem 3\nn 1\nobjective 0 1\nD 1 " + nines(231) + " 0 0 1e-115\n", [], []),
    # |(1 - 1e-250) + 1e-125 i y1| <= 1 is y1^2 <= 2, next to |y2| <= 1: max y1 + y2 = sqrt 2 + 1 (with the same zero
    # it would be 1).  The rows of the first disc are 2^415 times its constants.
    ("pole_250_nines_longer_ladder", 1.0 + S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 " + nines(250) + " 0 0 1e-125 0 0\nD 1 0 0 0 0 1 0\n",
     ["--metric", "unitarity", "--work", "dd,mp192/dd,mp576"], ["certified at high precision"]),
    # Two channels, the second nearly closed: S = [[(y1 + i y2) / 2, 1e-128], [1e-128, 1 - 1e-250]]; the largest singular
    # value is 1 where (1 - y1 / 2) 1e-250 = 1e-256, so max y1 = 2 - 2e-6 (with 1e-250 taken for zero: "infeasible").
    ("nearly_closed_channel", 2.0 - 2e-6,
     "scone-cone-problem 3\nn 2\nobjective 0 1 0\nC 2\n0 0 0.5 0 0 0.5\n1e-128 0 0 0 0 0\n" + nines(250) + " 0 0 0 0 0\n", [], []),
    # The second equality is three times the first plus 1e-250 y4: y4 = 0, and 1 - y4 - y5 >= 0 gives max y5 = 1, with a
    # pivot below the rounding of the rest of its line.
    ("pivot_below_the_rounding_of_its_line", 1.0, TINY_PIVOT + "E -1.5 2.1 0.9 3.3 1e-250 0\n", [], []),
    # 1e-220 y4 = 5e-221 is left of the second equality: y4 = 1/2, max y5 = 1/2
    ("constant_of_a_solved_equality", 0.5, TINY_PIVOT + "E -1.5" + "0" * 219 + "5 2.1 0.9 3.3 1e-220 0\n", [], []),
    # two equalities whose difference is 1e-240 y1 = 5e-241: y1 = 1/2 on the unit disc of (y1, y3), max y1 + y3 = 1/2 + sqrt(3)/2
    ("equalities_differ_by_1e-240", 0.5 + math.sqrt(3.0) / 2.0,
     "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 0 0 1\nE -0.1 0 0.3 0.7\nE -0.1" + "0" * 239 + "5 1e-240 0.3 0.7\n", [], []),
    # two equalities that differ in the 202nd digit are two equalities, y2 = y3 = 0: the optimum is 1 at 768 bits;
    # merged into one equality they would give sqrt 2 for 1
    ("equalities_differ_in_202nd_digit", 1.0, TWO_EQUALITIES_202, [], []),
    ("equalities_differ_in_240th_digit", 1.0, TWO_EQUALITIES_202.replace("0" * 201, "0" * 239), [], []),
    # An equality that defines a variable which is also in a loose inequality, 1e21 - y3 >= 0.  Were the first variable
    # of the line eliminated, the problem that is left would sit 1e20 from the origin.
    ("equality_defines_a_loose_variable", S2, "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nL 1e21 0 0 -1\nE -1e20 1 1 1\n", [], []),
    ("equality_defines_a_loose_variable_listed_first", S2, "scone-cone-problem 3\nn 3\nobjective 0 0 1 1\nD 1 0 0 0 0 1 0 0 1\nL 1e21 -1 0 0\nE -1e20 1 1 1\n", [], []),
    # Records that do not depend on y and hold by less than a rounding, or with equality: both the reader and the final
    # check must say that they hold.
    ("constant_matrix_definite_by_1e-240", S2, DISC_TEXT + "P 2\n1 0 0\n0.3 0 0\n0.09" + "0" * 237 + "1 0 0\n", [], ["1 record does not depend on y: it holds and is dropped (line 5)"]),
    ("constant_disc_inside_by_1e-300", S2, DISC_TEXT + "D 1 " + nines(300) + " 0 0 0 0 0\n", [], []),
    ("constant_channel_inside_by_1e-200", S2, DISC_TEXT + "C 1\n" + nines(200) + " 0 0 0 0 0\n", [], []),
    ("constant_cone_on_its_edge", S2, DISC_TEXT + "Q 0.5 0 0 0.3 0.4 0 0 0 0\n", [], []),
    # singular in decimal fractions, not in binary: [[1, 0.6 + 0.8 i], [0.6 - 0.8 i, 1]], and the one channel S = 0.6 + 0.8 i
    ("constant_hermitian_singular_decimal", S2, DISC_TEXT + "H 2\n1 0 0 0 0 0\n0.6 0.8 0 0 0 0\n1 0 0 0 0 0\n", [], []),
    ("constant_channel_unitary_decimal", S2, DISC_TEXT + "C 1\n0.6 0.8 0 0 0 0\n", [], []),
    # files written at the two ends of the range of the numbers
    ("disc_at_1e100000000", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\n" + "D 1X 0X 0X 1X 0X 0X 1X\n".replace("X", "e100000000"), [], []),
    ("disc_at_1e-100000000", S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\n" + "D 1X 0X 0X 1X 0X 0X 1X\n".replace("X", "e-100000000"), [], []),
]
# name, problem, exit status, text: infeasible by less than a rounding of 768 bits, or numbers outside the range
READER_REFUSED = [
    # [[1, 0.3], [0.3, 0.09 - 1e-240]] has the determinant -1e-240; the same once an equality fixes y3 = 1
    ("constant_matrix_indefinite_by_1e-240", DISC_TEXT + "P 2\n1 0 0\n0.3 0 0\n0.08" + "9" * 238 + " 0 0\n", 3,
     "line 5: this constraint does not depend on y, and it does not hold: the problem is infeasible"),
    ("matrix_indefinite_by_1e-240_through_an_equality",
     "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nE -1 0 0 1\nP 2\n1 0 0 0\n0.3 0 0 0\n0 0 0 0.08" + "9" * 238 + "\n", 3,
     "line 6: this constraint does not depend on y once the equalities are imposed, and it does not hold: the problem is infeasible"),
    # |1 + 1e-300 i| <= 1 as a disc, and |1 + 1e-200 i| <= 1 as one channel
    ("constant_disc_outside_by_1e-300", DISC_TEXT + "D 1 1 1e-300 0 0 0 0\n", 3,
     "line 5: this constraint does not depend on y, and it does not hold: the problem is infeasible"),
    ("constant_channel_outside_by_1e-200", DISC_TEXT + "C 1\n1 1e-200 0 0 0 0\n", 3,
     "line 5: this constraint does not depend on y, and it does not hold: the problem is infeasible"),
    # an inequality that is an equality of the file minus 1e-231: with the equality it says -1e-231 >= 0
    ("inequality_is_an_equality_minus_1e-231", EQ_AND_ROW + "L -0.8" + "0" * 229 + "1 -0.3 -0.7 0.8\n", 3,
     "line 6: this constraint does not depend on y once the equalities are imposed, and it does not hold: the problem is infeasible"),
    ("equalities_contradict_by_1e-250", CONTRADICT_250, 3, "line 6: this equality contradicts the others"),
    # numbers outside the range of the program
    ("number_above_the_range", "scone-cone-problem 3\nn 2\nobjective 0 1 1\n" + "D 1X 0X 0X 1X 0X 0X 1X\n".replace("X", "e100000001"), 1,
     "line 4: a number outside the range of this program: a number that is not zero must lie between 1e-100000000 and 1e+100000000 in size"),
    ("number_below_the_range", DISC_TEXT + "L 0.099e-99999999 1 0\n", 1, "line 5: a number outside the range of this program"),
    ("objective_outside_the_range", replaced(DISC_TEXT, "objective 0 1 1", "objective 0 1 1e-300000000"), 1, "line 3: a number outside the range of this program"),
]
# name, exact optimum, problem, the refusal at 768 bits: what the rounded numbers of the solve and of the final check
# cannot show is refused with the line and the --prec that would do, and with that --prec the problem is solved
READER_PRECISION = [
    # the inequality is the equality plus 1e-231 (1/2 - y1): with the equality, y1 <= 1/2 (dropped as "on the boundary" it would give 1)
    ("inequality_is_an_equality_plus_1e-231_of_a_row", 0.5, EQ_AND_ROW + "L -0.7" + "9" * 230 + "5 -0.3" + "0" * 229 + "1 -0.7 0.8\n",
     "line 6: once the equalities are substituted, the coefficients of this record cancel to within"),
    # the inequality is the equality plus 1e-231: it holds for every y, by 1e-231, which the final check at a rounded y cannot confirm
    ("inequality_is_an_equality_plus_1e-231", 1.0, EQ_AND_ROW + "L -0.7" + "9" * 230 + " -0.3 -0.7 0.8\n",
     "line 6: this constraint does not depend on y once the equalities are imposed, and it holds, but by so little that the final check cannot confirm it"),
    # (1 + y1) [[1, 0.3], [0.3, 0.09 + 1e-240]] is positive semidefinite where 1 + y1 >= 0: max y1 = 1 on the unit disc.  At
    # 768 bits the block is singular to rounding, and it is not in the file.
    ("block_nearly_singular_for_every_y", 1.0, NEARLY_SINGULAR % (("0.09" + "0" * 237 + "1",) * 2),
     "line 5: for every y the matrix of this record vanishes on a direction to within the rounding of 768 bits, but not exactly"),
]
# The same decisions when the equalities are eliminated in rounded numbers (SCONE_EXACT_WORK=0 stands for equalities that
# are too many, or too long, for fractions): nothing is concluded from a number that is zero only to rounding.
# name, problem, text of the refusal, exact optimum with the --prec the message gives (None: the message gives none)
READER_ROUNDED = [
    ("pivot_below_the_rounding_of_its_line", TINY_PIVOT + "E -1.5 2.1 0.9 3.3 1e-250 0\n",
     "line 9: solved for variable 4 with the other equalities, this equality gives its constant as zero to within", 1.0),
    ("constant_of_a_solved_equality", TINY_PIVOT + "E -1.5" + "0" * 219 + "5 2.1 0.9 3.3 1e-220 0\n",
     "line 9: solved for variable 4 with the other equalities, this equality gives its constant as 5.00e-01 with an error of up to", 0.5),
    ("equalities_differ_in_202nd_digit", TWO_EQUALITIES_202, "line 6: this equality does not follow from the others, but once they are used only", 1.0),
    # In the 240th digit, below the rounding of 768 bits, and a contradiction by 1e-250: of the second equality nothing
    # stands above the rounding.  Dropped, it would give sqrt 2 for 1, and an infeasible file would be accepted.
    ("equalities_differ_in_240th_digit", TWO_EQUALITIES_202.replace("0" * 201, "0" * 239),
     "line 6: once the other equalities are used, nothing of this equality stands above the rounding of 768 bits", None),
    ("equalities_contradict_by_1e-250", CONTRADICT_250,
     "line 6: once the other equalities are used, nothing of this equality stands above the rounding of 768 bits", None),
    # an inequality that repeats an equality vanishes exactly, which rounded numbers cannot tell from vanishing nearly
    ("inequality_repeats_an_equality", EQ_AND_ROW + "L -0.8 -0.3 -0.7 0.8\n",
     "line 6: once the equalities are substituted, some numbers of this record are not told from zero at --prec 768", None),
    ("disc_pinned_to_its_edge", "scone-cone-problem 3\nn 3\nobjective 0 0 0 1\nD 1 0 0 1 0 0 1 0 0\nL 1 0 0 -1\nL 1 0 0 1\nE -0.6 1 0 0\nE -0.8 0 1 0\n",
     "line 4: 768 bits do not decide whether the matrix of this record vanishes on a direction for every y once the equalities are imposed", None),
]
# problems of every kind of record, for the test of the reader on itself (SCONE_CHECK_FRACTIONS): the numbers of every
# block as the fractions give them against the rounded numbers
READER_FRACTIONS = ["unitarity_elastic", "disc_shifted", "linear_only", "second_order_cone_slanted", "symmetric_3x3", "hermitian_3x3", "coupled_2_imag",
                      "threshold_coupled_2", "ladder_rung_becomes_feasible", "equality_pivot_random_units", "equality_residue_in_a_used_row",
                      "matrix_entry_repeats_an_equality", "unitarity_fixed_to_zero", "closed_channel_rotated", "records_each_at_their_own_scale"]


# A cone text whose line 1 is "scone-cone-problem", blanks, a version of 1 to 18 digits and blanks (the reader's rule)
CONE_HEADER = re.compile(rb"scone-cone-problem [ \t]*([0-9]{1,18})[ \t]*")
CONE_TEXTS_OF_ANOTHER_VERSION = []   # (name, line 1) of each text that write() was given with another line 1 (the last case)


def write(name, data):
    data = data if isinstance(data, bytes) else data.encode()
    if data.startswith(b"scone-cone-problem") and name not in CONE_TEXTS_AS_WRITTEN:
        line = data.split(b"\n", 1)[0]
        line = line[:-1] if line.endswith(b"\r") else line
        m = CONE_HEADER.fullmatch(line)
        if not (m and int(m.group(1)) == 3):
            CONE_TEXTS_OF_ANOTHER_VERSION.append((name, line[:60].decode("utf-8", "replace")))
    path = os.path.join(OUT, name)
    with open(path, "wb") as f:
        f.write(data)
    return path


def write_y(name, y):
    return write(name, "%d 1\n%s\n" % (len(y), "\n".join(y)))


def run(cmd):
    res = subprocess.run(cmd, capture_output=True)
    return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")


def report(ok, name, what, out):
    print(f"{'ok  ' if ok else 'FAIL'} {name:32s} {what}")
    if not ok:
        print("\n".join("      " + ln for ln in out.strip().split("\n")[-14:]))
    return 0 if ok else 1


def solve(path, opts, out=None, env=None):
    """one solver run on a native file: exit status and everything it printed"""
    cmd = [SCONE, "--cone", path, "--quiet", "--threads", "2"] + (["--out", out] if out else []) + TEST_ARGS + opts
    res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None)
    return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")


def solved(code, out, exact):
    """exit status 0, the bound, no constraint violated or undecided"""
    m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
    feas = re.search(r"(\d+) of (\d+) constraints violated", out)
    return (code == 0 and m is not None and abs(float(m.group(1)) - exact) <= 1e-10 * max(1.0, abs(exact))
            and feas is not None and feas.group(1) == "0" and " undecided " not in out)


def read_file(path):
    with open(path, "rb") as f:
        return f.read()


# ---- the reports of one run -----------------------------------------------------------------------------------------
# A run on a matrix file can print more than one report, each after a NOTE that says "A second attempt follows" (the
# groups "second attempt" and "metric all").  The exit status and the files of --out and --outDir are those of the last
# attempt, and so is the result of the run (docs/SDPB.md): a case that holds a report against them reads the last report.
FOLLOWS = "A second attempt follows"
UNITARITY = ["--metric", "unitarity"]   # (for --pmp: the inner product over the rows of the bounding blocks)


def reports_of(out):
    """the text of a run cut at every line that contains "A second attempt follows" (a line that belongs to neither part):
    its reports in their order, the last one with whatever follows it (the standard error, where the two streams are
    read together)"""
    parts = [[]]
    for line in out.split("\n"):
        if FOLLOWS in line:
            parts.append([])
        else:
            parts[-1].append(line)
    return ["\n".join(p) for p in parts]


def last_report(out):
    """the report that set the exit status and wrote the files: the text after the last line that contains "A second attempt follows" (all of it without one)"""
    return reports_of(out)[-1]


# ---- which route computes the change of variables, and the scales of a file ----------------------------------
SCALES_THREE_DISCS = ("scone-cone-problem 3\nn 3\nobjective 0 1 1 1\nD 1 0 0 1 0 0.3 0.4 0 0\nD 1 0 0 0.2 0.1 1 0 0 0\n"
                         "D 1e%d 0 0 0 0 0 0 1e%d 0\n")
# |y1 + (0.3 + 0.4 i) y2| <= 1 and |(0.2 + 0.1 i) y1 + y2| <= 1 both hold with equality at the optimum of y1 + y2
# (their intersection, by Newton's method at 80 digits); the third disc, |y3| <= 1, adds one
SCALES_THREE_DISCS_OPTIMUM = 2.5418747977805617953296
SCALES_BOOTSTRAP_SHAPE = ("scone-cone-problem 3\nn 3\nobjective 0 -0.308599 0.353697 0.521895\n"
                      "U -0.244931 -0.004565 -0.050509 0.151593 0.288723 -0.406140\nU -0.471653 0.335765 -0.067233 0.262280 -0.497894 -0.054613\n"
                      "U 0.221540 -0.271238 0.445271 0.401427 -0.469410 -0.474554\n"
                      "L 0 -0.981590e%d 0.762468e%d 0.372968e%d\nL 0 0.938081e%d 0.451705e%d 0.055259e%d\nL 0 0.527402e%d 0.878334e%d 0.105719e%d\n")


def scales_many_rows_plus_one_variable(e, base=None, n=40):
    """The many-rows problem above (40 unknowns, 1340 rows, optimum 20 sqrt 2) with one more variable, which is in the
    objective and in one more record only: the disc |y41| <= 1 with every number multiplied by 10^e.  The optimum is one
    more.
    base, n: another problem of many_rows_problem() and the number of its unknowns."""
    out = []
    for i, line in enumerate((MANY_ROWS if base is None else base).rstrip("\n").split("\n")):
        if i == 0:
            out.append(line)
        elif i == 1:
            out.append("n %d" % (n + 1))
        elif i == 2:   # (the constant first: the coefficient of the new variable goes last)
            out.append(line + " 1")
        else:
            out.append(line + (" 0 0" if line.startswith("D ") else " 0"))
    out.append("D 1e%d 0 0 " % e + " ".join(["0 0"] * n) + " 1e%d 0" % e)
    return "\n".join(out) + "\n"


def scales_benchmark_like():
    """A file of the shape of the benchmark files: unitarity records and linear rows through the origin, all with numbers
    of order one.  12 unknowns, 30 U and 40 L records; y0 is strictly inside every one of them."""
    rng = random.Random(20261130)
    n = 12
    y0 = [rng.uniform(-1, 1) for _ in range(n)]
    norm = math.sqrt(sum(v * v for v in y0))
    y0 = [0.05 * v / norm for v in y0]
    lines = ["scone-cone-problem 3", "n %d" % n, "objective 0 " + " ".join("%.4f" % rng.uniform(-1, 1) for _ in range(n))]
    for _ in range(30):   # Im g has a component of 0.3 to 1 along y0, so that Im g.y0 > |g.y0|^2 / 2
        a = rng.uniform(0.3, 1.0)
        re = [rng.uniform(-1, 1) for _ in range(n)]
        im = [a * 20.0 * v + 0.3 * rng.uniform(-1, 1) for v in y0]
        if sum(x * v for x, v in zip(im, y0)) <= 0:
            im = [-x for x in im]
        lines.append("U " + " ".join("%.4f %.4f" % (r, m) for r, m in zip(re, im)))
    for _ in range(40):
        p = [rng.uniform(-1, 1) for _ in range(n)]
        if sum(x * v for x, v in zip(p, y0)) < 0:
            p = [-x for x in p]
        lines.append("L 0 " + " ".join("%.4f" % x for x in p))
    return "\n".join(lines) + "\n"


def route_and_scales():
    """The exact products of the change of variables are kept only where the scales of the file allow it; everywhere
    else Gram-Schmidt takes over by itself, with the behaviour of --ortho gs.  Every case names its route."""
    failed = total = 0
    because = "Gram-Schmidt because "

    # Three files whose scales are beyond what the exact products modulo primes are safe for: --ortho auto solves them, says
    # why Gram-Schmidt ran, and writes the y.txt of --ortho gs byte for byte.
    for name, exact, text, said in (
            ("rows_at_1e74_next_to_unitarity", 2.0 + 2.0 * S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nU 0.5 0 0 0.5\nL 0 1e74 0\nL 0 -1e74 1e74\n",
             [because + "the file as a whole is written too far from scale one for the exact products modulo primes",
              "the constants of every constraint are at least 2^247 times the size of the rows next to them (line 4 comes nearest to one)",
              "a scale common to all constraints is removed: the solver's variables are divided by 2^247"]),
            ("one_disc_at_1e40", SCALES_THREE_DISCS_OPTIMUM, SCALES_THREE_DISCS % (40, 40),
             [because + "line 6 stands too far from the other constraints for the exact products modulo primes",
              "its constants are 2^132 times the size of its rows, while the constants of line 4 are 2^0 times the size of its rows",
              "was discarded and the file read a second time"]),
            ("many_rows_plus_one_variable_at_1e35", 20.0 * S2 + 1.0, scales_many_rows_plus_one_variable(35),
             [because + "line 1324 stands too far from the other constraints for the exact products modulo primes",
              "its constants are 2^116 times the size of its rows"])):
        path = write("scales_" + name + ".cone", text)
        out_auto, out_gs = os.path.join(OUT, "scales_" + name + "_auto"), os.path.join(OUT, "scales_" + name + "_gs")
        auto = solve(path, ["--ortho", "auto"], out=out_auto)
        gs = solve(path, ["--ortho", "gs"], out=out_gs)
        ok = (solved(*auto, exact) and solved(*gs, exact) and GS_LINE in auto[1] and all(t in auto[1] for t in said) and because not in gs[1]
              and read_file(os.path.join(out_auto, "y.txt")) == read_file(os.path.join(out_gs, "y.txt")))
        failed += report(ok, "scales: " + name, f"exact {exact:.14g}; exits {auto[0]}, {gs[0]}   expected 0, 0, Gram-Schmidt with its reason, the same y.txt", auto[1] + gs[1])
        total += 1

    # --ortho fast keeps the exact products on such a file, and the report says what that means
    path = os.path.join(OUT, "scales_one_disc_at_1e40.cone")
    code, out = solve(path, ["--ortho", "fast"])
    note = "NOTE: the scales of this file are beyond what the exact products modulo primes are safe for, and --ortho fast keeps their result"
    ok = FAST_LINE in out and note in out and "line 6 stands too far from the other constraints" in out and (code != 0 or solved(code, out, SCALES_THREE_DISCS_OPTIMUM))
    failed += report(ok, "scales: the fast route when it is forced", f"exit {code}   expected the exact products, the note, and no wrong answer with exit status 0", out)
    total += 1

    # The same three discs with the third at 1e160: refused at once, with the record.
    path = write("scales_one_disc_at_1e160.cone", SCALES_THREE_DISCS % (160, 160))
    for route in ("auto", "gs"):
        code, out = solve(path, ["--ortho", route])
        want = "line 6: in the variables of the solver the rows of this constraint are 2^-532 times the size of its constants"
        ok = code == 1 and want in out and "outside the range of the iteration" in out and "path iterations" not in out and "result:" not in out
        failed += report(ok, "scales: one_disc_at_1e160, --ortho " + route, f"exit {code}   expected 1 and '{want}', before any iteration", out)
        total += 1

    # 0 <= y1 <= 2 with the upper bound written at 1e170, and 0 <= y2 <= 1: the maximum of y1 + y2 is 3.  The file is
    # refused, with the record, although y1 >= 0 has a row of unit size: that row does not say where y1 ends.
    path = write("scales_one_row_at_1e170.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e170 -1e170 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n")
    for route in ("auto", "gs"):
        code, out = solve(path, ["--ortho", route])
        want = "line 4: in the variables of the solver the rows of this constraint are 2^-566 times the size of its constants along one direction"
        ok = code == 1 and want in out and "outside the range of the iteration" in out and "path iterations" not in out and "result:" not in out
        failed += report(ok, "scales: one_row_at_1e170, --ortho " + route, f"exit {code}   expected 1 and '{want}', before any iteration", out)
        total += 1
    # Where that refusal begins: at rows 2^-511 of their constants, whose squares are no longer normal doubles.  The disc
    # y1^2 + y2^2 <= 2 y2 next to y2 <= 1.5 written at 1eK: solved at 1e150 (2^-499), refused with the record at 1e155 (2^-516).
    path = write("scales_disc_next_to_a_row_at_1e150.cone", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e150 0 -1e150\n")
    for route in ("auto", "gs"):
        code, out = solve(path, ["--ortho", route])
        ok = solved(code, out, 1.5) and "outside the range of the iteration" not in out
        failed += report(ok, "scales: disc_next_to_a_row_at_1e150, --ortho " + route, f"exit {code}   expected 0 and the optimum 1.5", out)
        total += 1
    path = write("scales_disc_next_to_a_row_at_1e155.cone", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e155 0 -1e155\n")
    code, out = solve(path, [])
    want = "line 5: in the variables of the solver the rows of this constraint are 2^-516 times the size of its constants along one direction"
    ok = code == 1 and want in out and "outside the range of the iteration" in out and "path iterations" not in out and "result:" not in out
    failed += report(ok, "scales: disc_next_to_a_row_at_1e155", f"exit {code}   expected 1 and '{want}', before any iteration", out)
    total += 1
    # The same kind of direction within the range of the iteration: five unitarity records of order one on four variables
    # and two rows through the origin written at 1e40.  The exact products are not kept, and the run is that of --ortho gs.
    path = write("scales_rows_at_1e40_on_two_of_four_variables.cone", "scone-cone-problem 3\nn 4\nobjective 0 0.960350 -0.763868 -0.163754 0.514282\n"
                 "U -0.105177 -0.451714 0.321274 -0.405870 0.082788 0.409704 -0.285302 -0.414053\n"
                 "U -0.081828 -0.259337 0.051047 -0.440889 0.065454 0.447450 0.130626 0.082997\n"
                 "U -0.438138 0.085541 -0.450411 -0.278918 0.056665 -0.366825 -0.080861 0.040686\n"
                 "U 0.070914 0.060257 0.182003 -0.396944 0.071204 -0.312129 -0.402569 0.212111\n"
                 "U 0.064368 0.119010 -0.003586 0.031720 0.277229 -0.034398 0.423441 -0.138418\n"
                 "L 0 0.588759e40 0.397989e40 -0.511807e40 0.148847e40\nL 0 0.050393e40 0.750275e40 0.458891e40 -0.424124e40\n")
    out_auto, out_gs = os.path.join(OUT, "scales_rows_at_1e40_auto"), os.path.join(OUT, "scales_rows_at_1e40_gs")
    auto = solve(path, ["--ortho", "auto"], out=out_auto)
    gs = solve(path, ["--ortho", "gs"], out=out_gs)
    said = "times the size of its constants along one direction, and no other constraint that has constants bounds that direction more closely"
    ok = (auto[0] == gs[0] and GS_LINE in auto[1] and because in auto[1] and said in auto[1]
          and read_file(os.path.join(out_auto, "y.txt")) == read_file(os.path.join(out_gs, "y.txt")))
    failed += report(ok, "scales: rows_at_1e40_on_two_of_four_variables", f"exits {auto[0]}, {gs[0]}   expected the same, Gram-Schmidt with its reason, the same y.txt", auto[1] + gs[1])
    total += 1

    # Files of the shape of the benchmark files stay on the exact products: unitarity records and rows through the
    # origin of order one, and the many-rows problem.  The answer is that of Gram-Schmidt.
    for name, text, exact in (("benchmark_like", scales_benchmark_like(), None), ("many_rows", MANY_ROWS, 20.0 * S2)):
        path = write("scales_" + name + ".cone", text)
        auto = solve(path, ["--ortho", "auto"])
        gs = solve(path, ["--ortho", "gs"])
        bounds = [re.search(r"bound: b\.y\s+=\s+(\S+)", o[1]) for o in (auto, gs)]
        ok = (auto[0] == 0 and gs[0] == 0 and FAST_LINE in auto[1] and because not in auto[1] and GS_LINE in gs[1] and all(bounds)
              and abs(float(bounds[0].group(1)) - float(bounds[1].group(1))) <= 1e-10 * max(1.0, abs(float(bounds[1].group(1))))
              and " 0 of " in auto[1] and (exact is None or solved(*auto, exact)))
        failed += report(ok, "scales: " + name + " stays on the exact products", f"exits {auto[0]}, {gs[0]}   expected 0, 0, the exact products by default, the same bound", auto[1] + gs[1])
        total += 1

    # The file is read a second time when Gram-Schmidt takes over, and nothing is said twice: no line of the output, the
    # iteration log apart, is there twice, nor the reader's note on the record of line 7, which it drops.
    path = write("scales_second_reading.cone", SCALES_THREE_DISCS % (40, 40) + "L 1 0 0 0\n")
    code, out = run([SCONE, "--cone", path, "--threads", "2"] + TEST_ARGS + ["--ortho", "auto"])
    said = [ln for ln in out.split("\n") if ln.strip() and not ln.startswith("[")]
    ok = (solved(code, out, SCALES_THREE_DISCS_OPTIMUM) and because in out and "the file read a second time" in out
          and len(said) == len(set(said)) and sum("line 7" in ln for ln in said) == 1)
    failed += report(ok, "scales: the second reading prints nothing", f"exit {code}   expected 0, and no line of the reader or of the report twice", out)
    total += 1

    # The scale common to all constraints is found whatever axes the change of variables has chosen, on every route: a
    # unitarity row next to a disc written at 1e300, and unitarity records next to rows through the origin at 1e100 or 1e74.
    for name, exact, text, shift in (
            ("generic_unitarity_row_next_to_a_disc_at_1e300", 1.0,
             "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 0.3 0.4 -0.2 0.5\nD 1e300 0e300 0e300 1e300 0e300 0e300 1e300\n", "2^996"),
            ("rows_at_1e100_next_to_unitarity", 2.0 + 2.0 * S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nU 0.5 0 0 0.5\nL 0 1e100 0\nL 0 -1e100 1e100\n", "2^333"),
            ("linear_rows_at_1e74_bootstrap_shape", 2.49165869485863545, SCALES_BOOTSTRAP_SHAPE % ((74,) * 9), "2^241")):
        path = write("scales_" + name + ".cone", text)
        res = [solve(path, ["--ortho", route]) for route in ("auto", "gs", "fast")]
        want = "a scale common to all constraints is removed: the solver's variables are divided by " + shift
        ok = all(solved(*r, exact) and want in r[1] for r in res) and GS_LINE in res[0][1] and FAST_LINE in res[2][1]
        failed += report(ok, "scales: " + name, f"exact {exact:.14g}; exits {[r[0] for r in res]}   expected 0 on every route and '{want}...'", "".join(r[1] for r in res))
        total += 1

    # What one factor cannot repair is still said: a row at 1e300 next to a unitarity record of order one leaves a
    # variable that the rank test cannot tell from the others at 768 bits, and the message names that possibility
    path = write("scales_column_lost_to_a_scale.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 0.3 0.4 -0.2 0.5\nL 2e300 -1e300 -1e300\n")
    code, out = solve(path, ["--ortho", "auto"])
    wants = ["variable 2 of the file (counting from 1) is linearly dependent on the previous ones: the problem is rank deficient at 768 bits (raise --prec)",
             "written at a scale that far below the rest: then write the constraints in comparable units"]
    failed += report(code == 1 and all(w in out for w in wants), "scales: a column lost to a scale", f"exit {code}   expected 1 and {wants}", out)
    total += 1

    # A disc written at 1e-300000000 or at 1e300000000, beyond the range of the solver: refused with the line and the
    # range, not called "linearly dependent" nor a file in which "no inequality constraint depends on" y.
    for name, e in (("disc_at_1e-300000000", -300000000), ("disc_at_1e300000000", 300000000)):
        path = write("scales_" + name + ".cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD " + " ".join(t + "e%d" % e for t in "1 0 0 1 0 0 1".split()) + "\n")
        for route in ("auto", "gs"):
            code, out = solve(path, ["--ortho", route])
            ok = (code == 1 and "line 4: " in out and any(t in out for t in ("beyond 2^+-500000000 (about 1e+-150000000)", "is not a number", "a number outside the range of this program"))
                  and not any(t in out for t in ("no inequality constraint depends on it", "linearly dependent", "internal error", "result:")))
            failed += report(ok, "scales: " + name + ", --ortho " + route, f"exit {code}   expected 1, line 4 and the range of the numbers of a file", out)
            total += 1
    # ... and at the two ends of the range that the format documents the unit disc is solved as at scale one
    for name, e in (("disc_at_1e-100000000", -100000000), ("disc_at_1e100000000", 100000000)):
        path = write("scales_" + name + ".cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD " + " ".join(t + "e%d" % e for t in "1 0 0 1 0 0 1".split()) + "\n")
        code, out = solve(path, ["--ortho", "auto"])
        failed += report(solved(code, out, S2) and "a scale common to all constraints is removed" in out, "scales: " + name, f"exit {code}   expected 0 and sqrt 2", out)
        total += 1
    return failed, total


# ---- signs of small matrices, the command line, objectives files, developer settings ----------------------------
def matrix_file(objective, blocks):
    """An SDPB matrix file of degree zero with the variables (y1, y2, 1): a block is a list of rows, an entry the three
    coefficients of y1, of y2 and of the constant."""
    cell = lambda entry: "[" + ", ".join('["%s"]' % c for c in entry) + "]"
    text = ", ".join('{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": [' +
                     ", ".join("[" + ", ".join(cell(e) for e in row) + "]" for row in b) + "]}" for b in blocks)
    return '{"objective": [%s], "normalization": ["0", "0", "1"], "PositiveMatrixWithPrefactorArray": [%s]}\n' % (
        ", ".join('"%s"' % c for c in objective), text)


DISC_BLOCK = [[("1", "0", "1"), ("0", "1", "0")], [("0", "1", "0"), ("-1", "0", "1")]]   # [[1 + y1, y2], [y2, 1 - y1]]: the unit disc
CONSTANT_BLOCK = lambda a, b, c: [[("0", "0", a), ("0", "0", b)], [("0", "0", b), ("0", "0", c)]]
# name, the second block of the file (the first is the unit disc; the objective is y1, the optimum 1), exit status, texts.
# The sign of a block is decided exactly: [[1e300, 2], [2, 1e-300]], of determinant -3, is not positive (infeasible, exit 3).
OPTIONS_MATRIX_FILES = [
    ("graded_indefinite_constant_block", CONSTANT_BLOCK("1e300", "2", "1e-300"), 3,
     ["block 1 (counting from 0): this block does not depend on the variables, and it is not positive semidefinite",
      "1 constant blocks dropped (1 of them NOT positive semidefinite: the problem is infeasible)"]),
    # the same block under the congruence diag(1e-150, 1e150), which is [[1, 2], [2, 1]]: always refused
    ("plain_indefinite_constant_block", CONSTANT_BLOCK("1", "2", "1"), 3,
     ["1 constant blocks dropped (1 of them NOT positive semidefinite: the problem is infeasible)"]),
    # determinant 3/4: positive definite at any grading
    ("graded_definite_constant_block", CONSTANT_BLOCK("1e300", "0.5", "1e-300"), 0,
     ["certified at high precision", "0 of 2 blocks violated", "relative to its largest diagonal entry: 7.500e-601, in block 1"]),
    # singular, exactly, with numbers that are binary fractions: on the boundary is not outside
    ("singular_binary_constant_block", CONSTANT_BLOCK("1", "0.5", "0.25"), 0, ["certified at high precision", "0 of 2 blocks violated"]),
    ("zero_constant_block", CONSTANT_BLOCK("0", "0", "0"), 0, ["certified at high precision", "0 of 2 blocks violated"]),
    # singular in the file, but 0.3 and 0.09 are rounded when they are read: the sign is that of the rounding, and the
    # run says that it cannot decide instead of dropping the block or calling the file infeasible
    ("singular_decimal_constant_block", CONSTANT_BLOCK("1", "0.3", "0.09"), 1,
     ["block 1 (counting from 0): this block does not depend on the variables, and 768 bits do not decide whether it is positive semidefinite",
      "Raise --prec"]),
]
# The final check of a matrix file at given points: the block [[1, 1e-232], [1e-232, y1]] has the determinant
# y1 - 1e-464.  name, y, what the check of the file says, what the solver's own representation says.
OPTIONS_GRADED_BLOCK = [[("0", "0", "1"), ("0", "0", "1e-232")], [("0", "0", "1e-232"), ("1", "0", "0")]]
OPTIONS_MATRIX_POINTS = [
    ("violated_below_the_grading", ["1e-470", "0"], "1 of 2 blocks violated", "1 of 2 blocks not positive semidefinite"),
    ("satisfied_above_it", ["1e-460", "0"], "0 of 2 blocks violated", "0 of 2 blocks not positive semidefinite"),
]
# A matrix file is read at degree zero: every coefficient of degree one and above must be zero.  The coefficient of
# degree one given to the first entry of the disc, exit status, text.
OPTIONS_DEGREE_ONE = [
    ("0", 0, "certified at high precision"), ("-0.0", 0, "certified at high precision"), ("0e5", 0, "certified at high precision"),
    ("1e-300", 1, "polynomial of degree > 0"), ("1e-400", 1, "polynomial of degree > 0"), ("abc", 1, "bad number 'abc'"),
]
# Numbers of the command line: option, value, what the one line of the message must say besides "bad value '<value>' of
# <option>".
OPTIONS_BAD_VALUES = [
    ("--gap", "abc", "the relative duality gap to reach is a number above 0 and below 1"),
    ("--gap", "inf", "above 0 and below 1"), ("--gap", "nan", "above 0 and below 1"), ("--gap", "0", "above 0 and below 1"),
    ("--gap", "1", "above 0 and below 1"), ("--gap", "-1e-12", "above 0 and below 1"), ("--gap", "1e-12x", "above 0 and below 1"),
    ("--gap", "0x1p-40", "above 0 and below 1"), ("--gap", "1e-400", "as the program holds it this number is zero"),
    ("--feas", "3", "the residual of the multiplier equation to reach, max |A^T x + b| / |b|, is a number above 0 and below 1"),
    ("--feas", "inf", "above 0 and below 1"), ("--feas", "1", "above 0 and below 1"), ("--feas", "abc", "above 0 and below 1"),
    ("--prec", "0", "the precision in bits of the data and of the final checks"), ("--prec", "-5", "is a whole number between 101 and 16777216"),
    ("--prec", "abc", "between 101 and 16777216"), ("--prec", "768abc", "between 101 and 16777216"), ("--prec", "100", "between 101 and 16777216"),
    ("--prec", "100000000000", "between 101 and 16777216"), ("--prec", "7.68e2", "between 101 and 16777216"),
    ("--maxit", "abc", "the limit on the iterations of one stage is a whole number between 1 and 1000000"), ("--maxit", "0", "between 1 and 1000000"),
    ("--threads", "0", "the number of OpenMP threads is a whole number between 1 and 4096"), ("--threads", "two", "between 1 and 4096"),
    ("--kappa", "abc", "a number above 0 and at most 1e6"), ("--kappa", "0", "a number above 0 and at most 1e6"),
    ("--rho", "-1", "the proximal weight of the path is a number from 0 to 1e6"), ("--rho", "x", "a number from 0 to 1e6"),
]
# the unit disc and the disc of radius 2 around (0, 2): max y1 + y2 = sqrt 2; max y1 - y2 = (sqrt 15 - 1) / 4, where the two circles meet
OPTIONS_OBJECTIVES_DISC = "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nU 0.5 0 0 0.5\n"
# name, the objectives file, exit status, texts (line 1 of each file is its first line, CONE_LIST: the lines that the
# messages name are those of the file)
OPTIONS_OBJECTIVES = [
    ("the_same_label_twice", b"scone-objectives 3\na: 0 1 1\na: 0 1 -1\n", 2, ["line 3: the label 'a' is that of line 2 already", "every label must be different"]),
    ("labels_that_differ_in_case", b"scone-objectives 3\na: 0 1 1\nb: 0 1 0\nA: 0 1 -1\n", 2,
     ["line 4: the label 'A' differs from 'a' of line 2 only in the case of its letters"]),
    ("a_label_and_the_name_of_a_line_without", b"scone-objectives 3\nobj1: 0 1 1\n0 1 -1\n", 2, ["line 3: the label 'obj1' is that of line 2 already"]),
    ("form_feed_between_numbers", b"scone-objectives 3\na: 0 1 1\nb: 0 1 \x0c-1\n", 1, ["line 3: a control character (code 12) in this line"]),
    ("carriage_return_between_numbers", b"scone-objectives 3\na: 0 1 1\nb: 0 1\r-1\n", 1, ["line 3: a control character (code 13) in this line"]),
    ("a_label_that_is_a_path", b"scone-objectives 3\na: 0 1 1\n../b: 0 1 -1\n", 1, ["line 3: the label '../b' cannot name a directory"]),
    ("a_word_among_the_numbers", b"scone-objectives 3\na: 0 1 1\nb: 0 1 x\n", 1, ["line 3: 'x' is not a number"]),
    ("too_few_numbers", b"scone-objectives 3\na: 0 1 1\nb: 1 -1\n", 1, ["line 3: objective 'b' has 2 numbers; it needs 3: the constant, then one coefficient"]),
]


def signs_commandline_advice():
    """Matrix files with constant blocks, graded blocks and coefficients of degree one, the numbers of the command line, objectives
    files and files of --eval-y, and the developer settings of the change of variables."""
    failed = total = 0
    pmp = lambda path, opts: run([SCONE, "--pmp", path, "--quiet", "--threads", "2"] + TEST_ARGS + opts)

    # ---- matrix files: a constant block, and the final check, are decided on the scale of the block ----
    for name, block, want_code, wants in OPTIONS_MATRIX_FILES:
        path = write("signs_options_" + name + ".json", matrix_file(["1", "0", "0"], [DISC_BLOCK, block]))
        code, out = pmp(path, [])
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        ok = code == want_code and all(w in out for w in wants) and (want_code != 0 or (m is not None and abs(float(m.group(1)) - 1.0) <= 1e-10))
        failed += report(ok, "signs and options: " + name, f"exit {code}   expected {want_code} and {wants}", out)
        total += 1
    for i, (high, want_code, want) in enumerate(OPTIONS_DEGREE_ONE):
        text = matrix_file(["1", "0", "0"], [DISC_BLOCK]).replace('[["1"]', '[["1", "%s"]' % high, 1)
        code, out = pmp(write("signs_options_degree_one_%d.json" % i, text), [])
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        ok = code == want_code and want in out and ((m is not None and abs(float(m.group(1)) - 1.0) <= 1e-10) if want_code == 0 else "result:" not in out)
        failed += report(ok, "signs and options: a coefficient of degree one, '%s'" % high, f"exit {code}   expected {want_code} and '{want}'", out)
        total += 1
    path = write("signs_options_graded_block.json", matrix_file(["1", "0", "0"], [DISC_BLOCK, OPTIONS_GRADED_BLOCK]))
    for name, y, file_says, solver_says in OPTIONS_MATRIX_POINTS:
        code, out = pmp(path, ["--eval-y", write_y("signs_options_graded_block_" + name + ".y.txt", y)])
        # (--eval-y ends with exit status 1 where the y violates a block, 0 where every block holds)
        want_code = 0 if file_says.startswith("0 of") else 1
        ok = code == want_code and file_says in out and "in the solver's own representation: " + solver_says in out
        failed += report(ok, "signs and options: graded block, " + name, f"exit {code}   expected {want_code}, '{file_says}' from the file and '{solver_says}' from the solver's data", out)
        total += 1
    # a graded block in a native file, at a point that violates it by 1e-500 of its scale: the check of the file sees it,
    # and so does the line on the solver's own representation
    path = write("signs_options_graded_native.cone", "scone-cone-problem 3\nn 1\nobjective 0 -1\nP 2\n1 0\n1e-250 0\n0 1\n")
    code, out = solve(path, ["--eval-y", write_y("signs_options_graded_native.y.txt", ["1e-600"])])
    ok = code == 1 and "1 of 1 constraints violated" in out and "in the solver's own representation: 1 of 1 blocks not positive semidefinite" in out and "-1.000e-500" in out
    failed += report(ok, "signs and options: graded block of a native file, the solver's view", f"exit {code}   expected 1, and 1 of 1 violated, twice, at -1.000e-500 of the scale", out)
    total += 1

    # A stage in multiprecision must not take "c + A y - s is zero as a double" for "s is c + A y": below 4.9e-324 it would
    # declare its target reached at a y that the file finds outside the cone.
    path = write("signs_options_slack_below_a_double.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 -1\nH 2\n1 0 0 0 0 0\n1 0 0 1e-170 -1e-340 0\n1 0 0 0 0 0\n" + BOX3)
    code, out = solve(path, ["--prec", "2048", "--work", "mp1536"])
    ok = code == 1 and "target reached" not in out and "result: NOT converged to the requested tolerance" in out and "1 of 2 constraints violated" in out
    failed += report(ok, "signs and options: no stage reaches its target at a y outside the cone", f"exit {code}   expected 1, NOT converged, and no 'target reached'", out)
    total += 1

    # ---- the numbers of the command line ----
    disc = write("signs_options_disc.cone", DISC)
    for option, value, meaning in OPTIONS_BAD_VALUES:
        code, out = solve(disc, ["--work", "dd", option, value])
        want = "bad value '%s' of %s: " % (value, option)
        ok = code == 2 and out.startswith(want) and meaning in out and out.count("\n") == 1
        failed += report(ok, "signs and options: %s %s" % (option, value), f"exit {code}   expected 2 and one line, '{want}... {meaning}'", out)
        total += 1
    # entries of --work that are refused
    for value in ("dd,mp192abc", "dd,mp192/dd/dd", "dd,mp+192", "dd,mp63", "dd,mp1024"):
        code, out = solve(disc, ["--work", value])
        want = "bad entry '%s' in --work" % value.split(",")[1]
        failed += report(code == 2 and want in out, "signs and options: --work " + value, f"exit {code}   expected 2 and '{want}'", out)
        total += 1
    # values at the ends of the ranges are taken: the smallest precision, and tolerances inside (0, 1)
    for name, opts in (("--prec 101", ["--prec", "101", "--work", "dd"]), ("--gap 0.01", ["--gap", "0.01"]), ("--feas 0.5", ["--feas", "0.5"])):
        code, out = solve(disc, opts)
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        ok = code == 0 and m is not None and abs(float(m.group(1)) - S2) <= 0.02 and " 0 of 1 constraints violated" in out
        failed += report(ok, "signs and options: " + name + " is taken", f"exit {code}   expected 0 and sqrt 2 to the gap asked", out)
        total += 1
    code, out = solve(disc, ["--ortho", "fast", "--gap", "2.96e-67"])
    want = "--ortho fast: --gap 2.96e-67 is below 2.97e-67 (2^-221)"
    failed += report(code == 2 and want in out, "signs and options: the tolerance and its limit are told apart", f"exit {code}   expected 2 and '{want}'", out)
    total += 1
    code, out = run([SCONE])
    missing = [o for o in ("--cone", "--pmp", "--metric", "--out", "--objectives", "--eval-y", "--dump-rows", "--work", "--prec", "--gap", "--feas", "--kappa",
                           "--rho", "--schur", "--ortho", "--verbose", "--threads", "--maxit", "--no-center", "--quiet") if " " + o + " " not in out]
    failed += report(code == 2 and not missing, "signs and options: the usage text lists every option", f"exit {code}   missing {missing}", out)
    total += 1

    # ---- objectives files and files of --eval-y ----
    path = write("signs_options_objectives.cone", OPTIONS_OBJECTIVES_DISC)
    for name, text, want_code, wants in OPTIONS_OBJECTIVES:
        outdir = os.path.join(OUT, "signs_options_objectives_" + name)
        code, out = solve(path, ["--objectives", write("signs_options_objectives_" + name + ".txt", text)], out=outdir)
        # (the folder of --out is made before the objectives are read: the test asks that it is empty, not that it is absent)
        ok = code == want_code and all(w in out for w in wants) and "result:" not in out and not (os.path.isdir(outdir) and os.listdir(outdir))
        failed += report(ok, "signs and options: objectives, " + name, f"exit {code}   expected {want_code} and {wants}, before anything is solved or written", out)
        total += 1
    outdir = os.path.join(OUT, "signs_options_objectives_crlf")
    code, out = solve(path, ["--objectives", write("signs_options_objectives_crlf.txt", b"scone-objectives 3\r\nplus: 0 1 1\r\n# the second\r\n\r\nminus:\t0 1\t-1\r\n")],
                      out=outdir)
    bounds = [float(x) for x in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
    exact = [S2, (math.sqrt(15.0) - 1.0) / 4.0]
    ok = (code == 0 and len(bounds) == 2 and all(abs(b - e) <= 1e-10 for b, e in zip(bounds, exact))
          and all(os.path.exists(os.path.join(outdir, lab, "y.txt")) for lab in ("plus", "minus")))
    failed += report(ok, "signs and options: objectives, CR LF, comments and tabs", f"bounds {bounds}   expected {exact}   exit {code}", out)
    total += 1
    for name, text, want_code, wants in (
            ("form_feed", b"2 1\n0.5\x0c0.5\n", 1, ["line 2: a control character (code 12) in this line"]),
            ("carriage_return", b"2 1\n0.5\r0.5\n", 1, ["line 2: a control character (code 13) in this line"]),
            ("a_number_too_many", b"2 1\n0.5\n0.5\n0.7\n", 1, ["line 4: a number after the 2 that line 1 announces"]),
            ("a_number_missing", b"2 1\n0.5\n", 1, ["holds 1 numbers after its first line, which announces 2"]),
            ("a_first_line_without_the_one", b"2 2\n0.5\n0.5\n", 1, ["line 1, must be \"<number of variables> 1\""]),
            ("crlf_tabs_and_one_line", b"2 1\r\n0.5\t0.5\r\n", 0, [" 0 of 1 constraints violated", "smallest relative slack 5.00e-01"])):
        code, out = solve(disc, ["--eval-y", write("signs_options_y_" + name + ".txt", text)])
        failed += report(code == want_code and all(w in out for w in wants), "signs and options: a file of --eval-y, " + name, f"exit {code}   expected {want_code} and {wants}", out)
        total += 1

    # ---- developer settings of the change of variables ----
    # ORTHO_ZETA, ORTHO_FY and ORTHO_SROWS change the bits of the exact products, hence their hashes; a run with any of
    # the nine ORTHO_ settings says so, in the report and on standard error.
    path = write("signs_options_developer.cone", MANY_ROWS)
    reference = dict(ROUTES_HASHES)["many_rows"]
    note = "NOTE: the change of variables was computed with developer settings (environment: "
    for name, env, opts, wants, same_hash in (
            ("ORTHO_ZETA changes the bits, and the run says so", {"ORTHO_ZETA": "6"}, ["--ortho", "fast"],
             [note + "ORTHO_ZETA=6): its hashes are then not the reference ones"], False),
            ("ORTHO_FY and ORTHO_VERBOSE", {"ORTHO_FY": "4", "ORTHO_VERBOSE": "1"}, ["--ortho", "fast"],
             [note + "ORTHO_VERBOSE=1, ORTHO_FY=4): its hashes are then not the reference ones"], False),
            ("ORTHO_MB is named and leaves the bits", {"ORTHO_MB": "64"}, ["--ortho", "fast"],
             [note + "ORTHO_MB=64).", "None of these is meant to change the bits that the exact products compute"], True),
            ("no setting, no note", {}, ["--ortho", "fast"], [], True),
            ("a setting that Gram-Schmidt does not read", {"ORTHO_ZETA": "6"}, ["--ortho", "gs"], [], None)):
        code, out = solve(path, opts, env=dict(env, SCONE_ORTHO_HASH="1"))
        m = re.search(r"\[hash\] change of variables by exact products modulo primes: (T \S+ Q \S+)", out)
        ok = (solved(code, out, 20.0 * S2) and all(w in out for w in wants) and out.count(note) == (2 if wants else 0)
              and (same_hash is None or (m is not None and (m.group(1) == reference) == same_hash)))
        failed += report(ok, "signs and options: " + name, f"exit {code}; hashes {m.group(1) if m else 'none'}   expected the note twice (report, standard error) where it is due", out)
        total += 1

    # ---- the advice of the failure report ----
    # One constraint written at 1eK makes the feasible set 1eK long in the solver's variables.  The ladder that the report
    # names adds an entry with more bits than every entry before it, and must solve the file.
    named = re.compile(r"A higher precision at the end of the ladder can: --work ((?:dd|mp[0-9]+(?:/dd)?)(?:,(?:dd|mp[0-9]+(?:/dd)?))*)(?: with --prec ([0-9]+))?\n")
    bits = lambda entry: 106 if entry.startswith("dd") else int(entry[2:].split("/")[0])
    for family, exact, text, solved_at, advised_at in (
            ("a_linear_program_with_one_row", 3.0, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e%d -1e%d 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n", 44, (50, 60, 100, 150)),
            ("unitarity_next_to_one_inactive_row", 1.0 + S2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nU 1 0 0 1\nL 2e%d -1e%d 0\n", 35, (40, 45, 100, 140))):
        path = write("signs_options_%s_at_1e%d.cone" % (family, solved_at), text % (solved_at, solved_at))
        code, out = solve(path, [])
        failed += report(solved(code, out, exact) and "A higher precision" not in out, "signs and options: %s at 1e%d" % (family, solved_at),
                         f"exit {code}   expected 0 and the optimum {exact:.14g} with the default ladder", out)
        total += 1
        for K in advised_at:
            # Under --gap-rule distance the default ladder does not solve the file, and the ladder that the report names
            # does; under the default rule, the certificate, the default ladder solves it.
            path = write("signs_options_%s_at_1e%d.cone" % (family, K), text % (K, K))
            code, out = solve(path, ["--gap-rule", "distance"])
            m = named.search(out)
            entries = m.group(1).split(",") if m else []
            longer = len(entries) == 3 and entries[:2] == ["dd", "mp192/dd"] and bits(entries[2]) > 192
            again = solve(path, ["--gap-rule", "distance", "--work", m.group(1)] + (["--prec", m.group(2)] if m.group(2) else [])) if m else (None, "")
            now = solve(path, [])
            ok = code == 1 and "the gap is missed by its residual term" in out and longer and solved(*again, exact) and solved(*now, exact) and "certified at high precision" in now[1]
            failed += report(ok, "signs and options: %s at 1e%d" % (family, K),
                             f"--gap-rule distance: exit {code} with the default ladder; the report names '{m.group(1) if m else ''}'; with it exit {again[0]}; default rule: exit {now[0]}"
                             f"   expected 1, a longer ladder, then 0 and {exact:.14g}; and 0 with the certificate under the default rule",
                             out + again[1] + now[1])
            total += 1
    # Where the multipliers are nowhere near their equation the report says so and names no ladder: a matrix block
    # written at 1e100 next to a unitarity record (the residual stays at 1.00e+00).
    path = write("signs_options_block_at_1e100.cone", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nP 2\n1e100 0 0\n-0.5e100 0 1e100\n1e100 0 0\n")
    code, out = solve(path, WEIGHTS_OFF)
    ok = (code == 1 and "why no certificate: eta = " in out and "|e| = 1.00e+00" in out and "its multipliers are not near a solution of their equation" in out
          and "A higher precision" not in out and "the gap is missed by its residual term" not in out and " 0 of 2 constraints violated" in out)
    failed += report(ok, "signs and options: no ladder is advised where the multipliers are far from their equation", f"exit {code}   expected 1, what the multipliers miss, and no ladder", out)
    total += 1
    return failed, total


GS_LINE, FAST_LINE = "change of variables by Gram-Schmidt at", "change of variables by exact products modulo primes"
NOT_CERTIFIED = "the exact products modulo primes could not certify their result"


# ---- two opposite inequalities are an equality ---------------------------------------------------------
# SDPB writes an equality as two inequalities, c + a.y >= 0 and -(c + a.y) >= 0: the feasible set has no interior.  Both
# readers read such a pair as the equality it states, deciding exactly, on the decimal numbers of the file.
PAIRS_Y1 = replaced(DISC_TEXT, "objective 0 1 1", "objective 0 1 0")   # max y1 on the unit disc: 1 without anything else
PAIRS_HALF = 1.0 / S2                                                 # with y1 = y2
PAIRS_SHIFTED = (-0.6 + math.sqrt(7.64)) / 4.0                        # with y1 - y2 = -0.3
PAIRS_STRIP = (1.0 + math.sqrt(7.0)) / 4.0                            # with 0 <= y1 - y2 <= 0.5
PAIRS_NOTE = "of opposite inequalities"
# M = t [[0.3, 0.1], [0.1, 0.7]] with t = 0.03 + 0.1 (y1 - y2), and -3 M: three entries, one equality
PAIRS_ONE_FORM = "P 2\n0.009 0.03 -0.03\n0.003 0.01 -0.01\n0.021 0.07 -0.07\nP 2\n-0.027 -0.09 0.09\n-0.009 -0.03 0.03\n-0.063 -0.21 0.21\n"
# a Hermitian M with M_00 = M_11 = y1 - y2 and M_10 = i (y1 - 0.5), and -2 M: y1 = y2 = 0.5
PAIRS_IMAGINARY = "H 2\n0 0 1 0 -1 0\n0 -0.5 0 1 0 0\n0 0 1 0 -1 0\nH 2\n0 0 -2 0 2 0\n0 1.0 0 -2 0 0\n0 0 -2 0 2 0\n"
# two opposite 2 x 2 matrices whose entries differ in their 250th digit, where 768 bits (231 digits)
# show nothing.  M = diag(y1 - y2, y1 - (1 + 1e-250) y2) and -M: y1 = y2 = 0, so that max y1 is 0, not 1 / sqrt 2.
PAIRS_ONE_250 = "1." + "0" * 249 + "1"
PAIRS_TWO_ENTRIES = "P 2\n0 1 -1\n0 0 0\n0 1 -%s\nP 2\n0 -1 1\n0 0 0\n0 -1 %s\n" % (PAIRS_ONE_250, PAIRS_ONE_250)
# M = diag(0.3 + y1 - y2, 0.3 + 1e-250 + y1 - y2) and -M: the two entries contradict each other, no y at all
PAIRS_C_250 = "0.3" + "0" * 248 + "1"
PAIRS_TWO_CONSTANTS = "P 2\n0.3 1 -1\n0 0 0\n%s 1 -1\nP 2\n-0.3 -1 1\n0 0 0\n-%s -1 1\n" % (PAIRS_C_250, PAIRS_C_250)
# name, exact optimum, the records after the disc, the lines that the note must name (None: there must be no note),
# options, environment
PAIRS_SOLVED = [
    # (the idiom: the same numbers with the other sign)
    ("pair", PAIRS_HALF, "L 0 1 -1\nL 0 -1 1\n", "lines 5 and 6", [], None),
    # one of the two multiplied by a positive number, and a constant: 0.03 + 0.1 (y1 - y2) >= 0, -0.09 - 0.3 (y1 - y2) >= 0
    ("pair_with_a_factor_and_a_constant", PAIRS_SHIFTED, "L 0.03 0.1 -0.1\nL -0.09 -0.3 0.3\n", "lines 5 and 6", [], None),
    # the same inequality in another notation: a matrix record of size one
    ("pair_L_and_P1", PAIRS_HALF, "P 1\n0 1 -1\nL 0 -2 2\n", "lines 5 and 7", [], None),
    ("pair_of_H1", PAIRS_HALF, "H 1\n0 0 1 0 -1 0\nH 1\n0 0 -2 0 2 0\n", "lines 5 and 7", [], None),
    # two opposite matrices: M >= 0 and -3 M >= 0 mean M = 0, every entry an equality
    ("pair_of_P2", PAIRS_HALF, "P 2\n0 1 -1\n0 0 0\n0 2 -2\nP 2\n0 -3 3\n0 0 0\n0 -6 6\n", "of opposite matrix records is read as equalities", [], None),
    ("pair_of_H2", PAIRS_HALF, "H 2\n0 0 1 0 -1 0\n0 0 0 1 0 -1\n0 0 1 0 -1 0\nH 2\n0 0 -1 0 1 0\n0 0 0 -1 0 1\n0 0 -1 0 1 0\n",
     "of opposite matrix records is read as equalities", [], None),
    # a third record that repeats one of the two, and a weaker bound on the same y1 - y2: as next to an E record
    ("pair_and_two_more_on_the_same_row", PAIRS_HALF, "L 0 1 -1\nL 0 -1 1\nL 0 2 -2\nL 5 -1 1\n", "lines 5 and 6", [], None),
    # the pair next to the E record that says the same: one of the two equalities is not used
    ("pair_next_to_its_equality", PAIRS_HALF, "E 0 1 -1\nL 0 1 -1\nL 0 -1 1\n", "lines 6 and 7", [], None),
    # the equalities eliminated in rounded numbers: the two records of the pair vanish by what the file says
    ("pair_in_rounded_numbers", PAIRS_SHIFTED, "L 0.03 0.1 -0.1\nL -0.09 -0.3 0.3\n", "lines 5 and 6", [], {"SCONE_EXACT_WORK": "0"}),
    # Numbers beyond the reach of the fractions (1e-30000): the pair is still found exactly, on integers times powers of
    # ten, although the equalities are then eliminated in rounded numbers.
    ("pair_beyond_the_reach_of_fractions", PAIRS_HALF, "L 0 1e-30000 -1e-30000\nL 0 -1e-30000 1e-30000\n", "lines 5 and 6", [], None),
    # opposite up to a constant of the harmless sign: a strip of positive width, an ordinary problem
    ("strip_between_two_opposite_rows", PAIRS_STRIP, "L 0 1 -1\nL 0.5 -1 1\n", None, [], None),
    # the same inequality twice: nothing is opposite
    ("same_inequality_twice", 1.0, "L 0 1 -1\nL 0 1 -1\n", None, [], None),
    # Two opposite matrices whose entries are multiples of one affine form (PAIRS_ONE_FORM), in numbers that are not binary
    # numbers: that the three entries repeat each other is read off the file, exactly, so one equality is eliminated.
    ("matrix_pair_of_one_form", PAIRS_SHIFTED, PAIRS_ONE_FORM, "of opposite matrix records is read as equalities", [], None),
    ("matrix_pair_of_one_form_in_rounded_numbers", PAIRS_SHIFTED, PAIRS_ONE_FORM, "of opposite matrix records is read as equalities", [],
     {"SCONE_EXACT_WORK": "0"}),
    # two entries that say two things, y1 = y2 and y1 = 0.5: both are used, in fractions and in rounded numbers
    ("matrix_pair_of_two_forms", 0.5, "P 2\n0 1 -1\n0 0 0\n-0.5 1 0\nP 2\n0 -1 1\n0 0 0\n0.5 -1 0\n", "of opposite matrix records is read as equalities", [], None),
    ("matrix_pair_of_two_forms_in_rounded_numbers", 0.5, "P 2\n0 1 -1\n0 0 0\n-0.5 1 0\nP 2\n0 -1 1\n0 0 0\n0.5 -1 0\n",
     "of opposite matrix records is read as equalities", [], {"SCONE_EXACT_WORK": "0"}),
    # A Hermitian pair in which the imaginary part of one entry alone says y1 = 0.5 (its real part is 0, and the diagonal
    # says y1 = y2): a reader that took the real part for it, or the wrong entry, would give 1 / sqrt 2.
    ("hermitian_pair_imaginary_part_alone", 0.5, PAIRS_IMAGINARY, "of opposite matrix records is read as equalities", [], None),
    ("hermitian_pair_imaginary_part_alone_in_rounded_numbers", 0.5, PAIRS_IMAGINARY, "of opposite matrix records is read as equalities", [],
     {"SCONE_EXACT_WORK": "0"}),
    # two pairs of inequalities that fix both variables: the one point there is
    ("pairs_that_fix_every_variable", 0.5, "L 0 1 -1\nL 0 -1 1\nL -0.5 1 0\nL 0.5 -1 0\n", "lines 5 and 6, 7 and 8", [], None),
]
# files that are infeasible, as the reader says at once (exit status 3): name, records, texts of the message
PAIRS_INFEASIBLE = [
    # opposite up to a constant of the wrong sign: y1 - y2 >= 0 and y1 - y2 <= -0.001
    ("opposite_rows_that_contradict", "L 0 1 -1\nL -0.001 -1 1\n", ["line 5: this inequality and the one of line 6 cannot both hold", "the problem is infeasible"]),
    # the equality of a pair against an E record: y1 = y2 and y1 = y2 - 1
    ("pair_against_an_equality", "E 1 1 -1\nL 0 1 -1\nL 0 -1 1\n",
     ["the equality that this inequality and the opposite one of line 7 state together contradicts the others", "the problem is infeasible"]),
    # two opposite matrices of which one entry is a constant other than zero
    ("opposite_matrices_with_a_constant", "P 2\n1 1 -1\n0 0 0\n0 1 -1\nP 2\n-1 -1 1\n0 0 0\n0 -1 1\n", ["the problem is infeasible"]),
    # two entries of two opposite matrices that contradict each other in their 250th digit: in fractions that is seen,
    # and the message names the entry by its line and says why it is an equality
    ("matrix_pair_entries_that_contradict", PAIRS_TWO_CONSTANTS,
     ["line 5: the equality of line 8 (an entry of the matrix of this record, which must be zero because the record of line 9 is the opposite matrix) "
      "contradicts the others (they leave of it: 0 = 1.00000e-250): the problem is infeasible"]),
    # the same message for an entry that is a constant: 1 + y1 - y2 = 0 next to y1 - y2 = 0
    ("matrix_pair_entry_names_its_line", "P 2\n0 1 -1\n0 0 0\n1 1 -1\nP 2\n0 -1 1\n0 0 0\n-1 -1 1\n",
     ["line 5: the equality of line 8 (an entry of the matrix of this record, which must be zero because the record of line 9 is the opposite matrix) "
      "contradicts the others", "the problem is infeasible"]),
    # two opposite inequalities that contradict each other, in numbers beyond the reach of the fractions (1e-30000): the
    # comparison is on integers times powers of ten, and the message comes without the two numbers that fractions would give
    ("opposite_rows_that_contradict_at_1e-30000", "L 0 1e-30000 -1e-30000\nL -1e-30003 -1e-30000 1e-30000\n",
     ["line 5: this inequality and the one of line 6 cannot both hold", "the problem is infeasible"]),
]


def opposite_records(py):
    """pairs of opposite inequalities in native files and in matrix files (see PAIRS_... above)"""
    failed = total = 0
    noted = lambda out: PAIRS_NOTE in out or "of opposite matrix records" in out

    def many_rows(kind):
        """20,000 inequalities on (y1, y2) next to the unit disc, none of them active (max y1 = 1), which all have the same
        signs and so reach the second step of the search.
          rounded   the rows 5 + y1 - c y2 >= 0 and 5 - y1 + c' y2 >= 0 with c, c' = 1 + k 1e-250: at 768 bits every c is
                    1, the rows are equal in their rounded form, and no two are opposite in the file
          nearly    the same with c, c' = 1 + k 1e-40: nearly opposite, and not opposite
          multiples 10,000 times 5 + y1 - y2 >= 0 and 10,000 times 5 - y1 + y2 >= 0: all multiples of one row, a strip"""
        lines = [PAIRS_Y1.rstrip("\n")]
        for k in range(10000):
            if kind == "multiples":
                lines += ["L 5 1 -1", "L 5 -1 1"]
            else:
                zeros = 249 if kind == "rounded" else 39
                lines += ["L 5 1 -1." + "0" * (zeros - 5) + "%05d1" % (2 * k), "L 5 -1 1." + "0" * (zeros - 5) + "%05d1" % (2 * k + 1)]
        return "\n".join(lines) + "\n"

    for name, exact, records, want_note, opts, env in PAIRS_SOLVED:
        path = write("pairs_" + name + ".cone", PAIRS_Y1 + records)
        outdir = os.path.join(OUT, "pairs_" + name)
        code, out = solve(path, opts, out=outdir, env=env)
        ok = solved(code, out, exact) and (want_note in out if want_note else not noted(out))
        what = f"exact {exact:.14g}   exit {code}   " + (f"expected the note with '{want_note}'" if want_note else "expected no note about opposite records")
        if ok and py:   # the y that is written, confirmed by tools/check_cone.py with the lines that the report names
            ccode, cout = check(py, boundary_lines(out), path, os.path.join(outdir, "y.txt"))
            ok = ccode == 0 and "undecided" not in cout
            what += f"; checker exit {ccode}"
            out += cout
        failed += report(ok, "pairs: " + name, what, out)
        total += 1

    for name, records, wants in PAIRS_INFEASIBLE:
        code, out = solve(write("pairs_" + name + ".cone", PAIRS_Y1 + records), [])
        failed += report(code == 3 and all(w in out for w in wants), "pairs: " + name, f"exit {code}   expected 3 and {wants}", out)
        total += 1

    # A pair among other equalities gives the problem of the same file with an E record in its place: the same bound and
    # the same y.txt, byte for byte.  Four unknowns on two discs; y1 = y3 + 0.1, the pair y2 = 2 y4 (the second record
    # is the first times -3), and 0.05 + 0.5 y2 + 0.3 y3 - y4 = 0: max y2 + y4 = sqrt(224) / 10.
    head = ("scone-cone-problem 3\nn 4\nobjective 0 0 1 0 1\nD 1 0 0 1 0 0 1 0 0 0 0\nD 1 0 0 0 0 0 0 1 0 0 1\nE -0.1 1 0 -1 0\n")
    last = "E 0.05 0 0.5 0.3 -1\n"
    results = []
    for form, middle in (("pair", "L 0 0 1 0 -2\nL 0 0 -3 0 6\n"), ("record", "E 0 0 1 0 -2\n")):
        outdir = os.path.join(OUT, "pairs_among_equalities_" + form)
        code, out = solve(write("pairs_among_equalities_%s.cone" % form, head + middle + last), [], out=outdir)
        try:
            ybytes = read_file(os.path.join(outdir, "y.txt"))
        except OSError:
            ybytes = None
        results.append((code, out, ybytes, re.search(r"bound: b\.y\s+=\s+(\S+)", out)))
    (code, out, ypair, bpair), (code2, out2, yrec, brec) = results
    ok = (solved(code, out, math.sqrt(224.0) / 10.0) and solved(code2, out2, math.sqrt(224.0) / 10.0) and "lines 7 and 8" in out and not noted(out2)
          and ypair is not None and ypair == yrec and bpair.group(1) == brec.group(1))
    failed += report(ok, "pairs: a pair among equalities, and the E record in its place", f"exits {code}, {code2}; the same y.txt: {ypair is not None and ypair == yrec}"
                     "   expected 0, 0, the optimum sqrt(224)/10 and the same bytes", out + out2)
    total += 1

    # Opposite only to the digits that were printed: y1 - y2 >= 0 and -y1 + (1 + 1e-43) y2 >= 0 are no pair.  The wedge
    # between them is 1e-43 wide: the run ends with 1 / sqrt 2 and exit status 0, or with exit status 1.
    code, out = solve(write("pairs_nearly_opposite.cone", PAIRS_Y1 + "L 0 1 -1\nL 0 -1 1." + "0" * 42 + "1\n"), [])
    ok = not noted(out) and (solved(code, out, PAIRS_HALF) if code == 0 else code == 1)
    failed += report(ok, "pairs: nearly_opposite_is_not_a_pair", f"exit {code}   expected no note about opposite records, and 1/sqrt 2 if the run ends with 0", out)
    total += 1

    # The search is linear in the records that share a signature: 20,000 of them are not compared two by two.  (Counted
    # by the reader itself, in its debug line: a time would depend on the load of the machine.)
    for kind, want_pairs in (("rounded", 0), ("nearly", 0), ("multiples", 0)):
        path = write("pairs_20000_rows_%s.cone" % kind, many_rows(kind))
        code, out = solve(path, [], env={"SCONE_DEBUG": "1"})
        m = re.search(r"search for pairs of opposite records: ([0-9.]+) s; (\d+) records share a signature with one of the other side, (\d+) were compared exactly, (\d+) pairs", out)
        ok = solved(code, out, 1.0) and m is not None and int(m.group(2)) == 20000 and int(m.group(3)) <= 20000 and int(m.group(4)) == want_pairs and float(m.group(1)) < 30.0
        failed += report(ok, "pairs: 20000 rows that share a signature, " + kind,
                         (f"search {m.group(1)} s, {m.group(2)} records reached the second step, {m.group(3)} exact comparisons, {m.group(4)} pairs" if m else "no debug line")
                         + f"   exit {code}   expected 20000 records, at most 20000 comparisons, {want_pairs} pairs and the optimum 1", out)
        total += 1
    # 10,000 times y1 - y2 >= 0 and 10,000 times -(y1 - y2) >= 0: one pair, and 19,998 records that repeat it
    path = write("pairs_20000_rows_one_pair.cone", PAIRS_Y1 + "L 0 1 -1\nL 0 -1 1\n" * 10000)
    code, out = solve(path, [], env={"SCONE_DEBUG": "1"})
    m = re.search(r"(\d+) were compared exactly, (\d+) pairs", out)
    ok = solved(code, out, PAIRS_HALF) and m is not None and int(m.group(1)) <= 20000 and m.group(2) == "1" and "lines 5 and 6" in out
    failed += report(ok, "pairs: 20000 rows that are one pair, repeated", f"exit {code}   expected one pair, at most 20000 exact comparisons, and 1/sqrt 2", out)
    total += 1

    # ---- pairs that only the fractions of the file decide ----
    # PAIRS_TWO_ENTRIES: in fractions y1 = y2 = 0 and max y1 is 0.  Where the equalities are eliminated in rounded numbers
    # the run must stop and name the entry, not take the two records for zero (that would give 1 / sqrt 2).
    code, out = solve(write("pairs_matrix_pair_entries_250.cone", PAIRS_Y1 + PAIRS_TWO_ENTRIES), [])
    ok = solved(code, out, 0.0) and "the equalities fix every variable" in out and "of opposite matrix records is read as equalities" in out
    failed += report(ok, "pairs: matrix pair, entries that differ in the 250th digit", f"exit {code}   expected 0, both variables fixed, and the bound 0", out)
    total += 1
    cannot_tell = ["rounded numbers cannot tell", "write the equalities that the two opposite records state as E records"]
    three = lambda text: text.replace("\n", " 0\n").replace("P 2 0\n", "P 2\n")   # the same records with a third variable
    head3 = "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nD 1 0 0 0 0 0 0 1 0\nE 0 0 0 1e-30000\n"
    entry8 = "line 5: once the other equalities are used, nothing of the equality of line 8 (an entry of the matrix of this record, which must be zero because the record of line 9 is the opposite matrix) stands above the rounding of"
    entry10 = "line 7: once the other equalities are used, nothing of the equality of line 10 (an entry of the matrix of this record, which must be zero because the record of line 11 is the opposite matrix) stands above the rounding of"
    for name, text, env, wants in (
            ("entries that differ in the 250th digit, in rounded numbers", PAIRS_Y1 + PAIRS_TWO_ENTRIES, {"SCONE_EXACT_WORK": "0"}, [entry8] + cannot_tell),
            # rounded numbers because an E record of the file has a number at 1e-30000, beyond the reach of the fractions
            ("entries that differ in the 250th digit, next to a number at 1e-30000", head3 + three(PAIRS_TWO_ENTRIES), None,
             [entry10, "a number of line 6 has a decimal exponent beyond 20000"] + cannot_tell),
            ("entries that contradict in the 250th digit, in rounded numbers", PAIRS_Y1 + PAIRS_TWO_CONSTANTS, {"SCONE_EXACT_WORK": "0"}, [entry8] + cannot_tell),
            ("entries that contradict in the 250th digit, next to a number at 1e-30000", head3 + three(PAIRS_TWO_CONSTANTS), None, [entry10] + cannot_tell),
            # an E record that says what the first entry says: that entry follows from it exactly, the other one is in doubt
            ("an E record and an entry that differs from it in the 250th digit, in rounded numbers", PAIRS_Y1 + "E 0 1 -1\n" + PAIRS_TWO_ENTRIES,
             {"SCONE_EXACT_WORK": "0"}, ["line 6: once the other equalities are used, nothing of the equality of line 9 (an entry of the matrix of this record"] + cannot_tell)):
        path = write("pairs_" + re.sub(r"[^a-z0-9]+", "_", name.lower()) + ".cone", text)
        code, out = solve(path, [], env=env)
        ok = code == 1 and all(w in out for w in wants) and "bound: b.y" not in out
        failed += report(ok, "pairs: matrix pair, " + name, f"exit {code}   expected 1 (never 0: the optimum of what is left is not that of the file) and {wants[1:]}", out)
        total += 1

    # The search is not quadratic on a file built against its key: 6,000 rows that share their signs, next to a row
    # without key (no_key) or all with one key (one_key), among which the one pair must be found.  The bound, 100 exact
    # comparisons for each record, leaves room for the sort routine of the C++ library, whose comparisons are counted.
    prime, rows = 2305843009213693951, 3000
    no_key = sum((["L 5 1 -1.%06d1" % (2 * k), "L 5 -1 1.%06d1" % (2 * k + 1)] for k in range(rows)), []) + ["L 5 %d -3" % prime, "L 0 %d -3" % prime, "L 0 -%d 6" % (2 * prime)]
    one_key = sum((["L 5 1 -%d" % (1 + k * prime), "L 5 -1 %d" % (1 + (k + rows) * prime)] for k in range(rows)), []) + ["L 0 1 -%d" % (1 + 2 * rows * prime), "L 0 -3 %d" % (3 + 6 * rows * prime)]
    for kind, lines, pair in (("no_key", no_key, "lines %d and %d" % (2 * rows + 6, 2 * rows + 7)), ("one_key", one_key, "lines %d and %d" % (2 * rows + 5, 2 * rows + 6))):
        path = write("pairs_6000_rows_%s.cone" % kind, PAIRS_Y1 + "\n".join(lines) + "\n")
        code, out = solve(path, ["--dump-rows", os.devnull], env={"SCONE_DEBUG": "1"})
        m = re.search(r"(\d+) records share a signature with one of the other side, (\d+) were compared exactly, (\d+) pairs", out)
        ok = (code == 0 and m is not None and int(m.group(1)) >= 2 * rows and int(m.group(2)) <= 100 * int(m.group(1)) and m.group(3) == "1"
              and "1 pair of opposite inequalities is read as an equality" in out and pair in out)
        failed += report(ok, "pairs: 6000 rows built against the key, " + kind,
                         (f"{m.group(1)} records reached the second step, {m.group(2)} exact comparisons, {m.group(3)} pairs" if m else "no debug line")
                         + f"   exit {code}   expected at most 100 comparisons for each record, and the pair of {pair}", out)
        total += 1

    # One variable: every inequality has the same signs, so all four reach the exact comparison.  y >= -1, y <= 1,
    # and the pair y >= 0.25, 0.75 - 3 y >= 0, which fixes y = 0.25.
    code, out = solve(write("pairs_one_variable.cone", "scone-cone-problem 3\nn 1\nobjective 0 1\nL 1 1\nL 1 -1\nL -0.25 1\nL 0.75 -3\n"), [])
    ok = solved(code, out, 0.25) and "lines 6 and 7" in out and "the equalities fix every variable" in out
    failed += report(ok, "pairs: one variable, and a pair that fixes it", f"exit {code}   expected 0, the pair of lines 6 and 7, and the bound 0.25", out)
    total += 1

    # ---- matrix files: two opposite 1 x 1 blocks ----
    pmp = lambda path, opts: run([SCONE, "--pmp", path, "--quiet", "--threads", "2"] + TEST_ARGS + opts)
    one = lambda a, b, c: [[(a, b, c)]]   # the 1 x 1 block a y1 + b y2 + c >= 0

    def matrix_solved(code, out, exact):
        # (the last report, which goes with the exit status: "the reports of one run", above)
        out = last_report(out)
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        feas = re.search(r"(\d+) of (\d+) blocks violated", out)
        return (code == 0 and m is not None and abs(float(m.group(1)) - exact) <= 1e-10 and feas is not None and feas.group(1) == "0"
                and " undecided " not in out)
    pair_note = "of opposite 1 x 1 blocks is read as an equality"
    for name, blocks, exact, wants in (
            ("pair", [one("1", "-1", "0"), one("-1", "1", "0")], PAIRS_HALF, [pair_note, "blocks 1 and 2"]),
            ("pair_with_a_factor_and_a_constant", [one("0.1", "-0.1", "0.03"), one("-0.3", "0.3", "-0.09")], PAIRS_SHIFTED, [pair_note, "blocks 1 and 2"]),
            # a third block that repeats one of the two, and a weaker bound: both go once the equality is imposed
            ("pair_and_two_more_on_the_same_row", [one("1", "-1", "0"), one("5", "0", "9"), one("-1", "1", "0"), one("2", "-2", "0"), one("-1", "1", "5")],
             PAIRS_HALF, [pair_note, "blocks 1 and 3"]),
            ("strip_between_two_opposite_blocks", [one("1", "-1", "0"), one("-1", "1", "0.5")], PAIRS_STRIP, None),
            ("same_block_twice", [one("1", "-1", "0"), one("1", "-1", "0")], 1.0, None)):
        path = write("pairs_matrix_" + name + ".json", matrix_file(["1", "0", "0"], [DISC_BLOCK] + blocks))
        code, out = pmp(path, ["--out", os.path.join(OUT, "pairs_matrix_" + name)])
        ok = matrix_solved(code, out, exact) and (all(w in out for w in wants) if wants else "opposite 1 x 1 blocks" not in out)
        failed += report(ok, "pairs: matrix file, " + name, f"exact {exact:.14g}   exit {code}   expected " + (str(wants) if wants else "no note about opposite blocks"), out)
        total += 1
    # the y of a matrix file is written in the variables of the file: the one that the equality eliminates is there
    ypath = os.path.join(OUT, "pairs_matrix_pair_with_a_factor_and_a_constant", "y.txt")
    try:
        ytext = read_file(ypath).decode().split()
    except OSError:
        ytext = []
    ok = len(ytext) == 4 and ytext[:2] == ["2", "1"] and abs(float(ytext[2]) - PAIRS_SHIFTED) <= 1e-9 and abs(float(ytext[3]) - float(ytext[2]) - 0.3) <= 1e-12
    failed += report(ok, "pairs: matrix file, y.txt in the variables of the file", f"{ytext[:1]} entries   expected y1 = {PAIRS_SHIFTED:.12g} and y2 = y1 + 0.3", " ".join(ytext))
    total += 1
    # ... and that y, given back with --eval-y, is checked with the two blocks judged as an equality
    path = os.path.join(OUT, "pairs_matrix_pair_with_a_factor_and_a_constant.json")
    code, out = pmp(path, ["--eval-y", ypath])
    ok = code == 0 and "with the blocks that the reader read as equalities" in out and out.count("0 of 3 blocks violated") >= 1 and "undecided" not in out.split("with the blocks that the reader read as equalities")[-1]
    failed += report(ok, "pairs: matrix file, --eval-y with the blocks of a pair", f"exit {code}   expected the check with the blocks that were read as equalities, nothing violated or undecided there", out)
    total += 1
    # opposite up to a constant of the wrong sign: infeasible, with both blocks
    path = write("pairs_matrix_contradiction.json", matrix_file(["1", "0", "0"], [DISC_BLOCK, one("1", "-1", "0"), one("-1", "1", "-0.001")]))
    code, out = pmp(path, [])
    wants = ["block 1 (counting from 0): this block and block 2 cannot both hold", "the problem is infeasible"]
    failed += report(code == 3 and all(w in out for w in wants), "pairs: matrix file, opposite blocks that contradict", f"exit {code}   expected 3 and {wants}", out)
    total += 1
    # a normalisation that is not a unit vector: the pair is recognised and named, and left as it stands
    text = matrix_file(["1", "0", "0"], [DISC_BLOCK, one("1", "-1", "0"), one("-1", "1", "0")]).replace('"normalization": ["0", "0", "1"]', '"normalization": ["0", "0", "2"]')
    code, out = pmp(write("pairs_matrix_other_normalisation.json", text), [])
    wants = ["1 pair of opposite 1 x 1 blocks, which states an equality", "blocks 1 and 2", "left as they stand, because the normalisation of this file is not a unit vector", "E records of the native format"]
    failed += report(code in (0, 1) and all(w in out for w in wants), "pairs: matrix file, pair under another normalisation", f"exit {code}   expected {wants}", out)
    total += 1

    # Two pairs that fix both variables, y1 = y2 and y1 = 0.5: the reader of matrix files does not take that case, says so,
    # and leaves the blocks as they stand.  (The one feasible point has y1 = 0.5: no other bound may come with exit status 0.)
    blocks = [one("1", "-1", "0"), one("-1", "1", "0"), one("1", "0", "-0.5"), one("-1", "0", "0.5")]
    code, out = pmp(write("pairs_matrix_every_variable_fixed.json", matrix_file(["1", "0", "0"], [DISC_BLOCK] + blocks)), [])
    wants = ["2 pairs of opposite 1 x 1 blocks, which state equalities", "left as they stand, because their equalities fix every variable of the file"]
    ok = all(w in out for w in wants) and (matrix_solved(code, out, 0.5) if code == 0 else code == 1)
    failed += report(ok, "pairs: matrix file, pairs that fix every variable", f"exit {code}   expected {wants}, and the bound 0.5 if the run ends with 0", out)
    total += 1

    # the normalisation fixes the first variable, z = (1, y1, y2): the constant of a block is its first number
    first = lambda c, a, b: [[(c, a, b)]]   # the 1 x 1 block c + a y1 + b y2 >= 0
    disc = [[("1", "1", "0"), ("0", "0", "1")], [("0", "0", "1"), ("1", "-1", "0")]]
    text = matrix_file(["0", "1", "0"], [disc, first("0.03", "0.1", "-0.1"), first("-0.09", "-0.3", "0.3")]).replace(
        '"normalization": ["0", "0", "1"]', '"normalization": ["1", "0", "0"]')
    code, out = pmp(write("pairs_matrix_normalised_variable_first.json", text), [])
    ok = matrix_solved(code, out, PAIRS_SHIFTED) and pair_note in out and "blocks 1 and 2" in out
    failed += report(ok, "pairs: matrix file, the normalised variable is the first", f"exact {PAIRS_SHIFTED:.14g}   exit {code}   expected the pair of blocks 1 and 2", out)
    total += 1
    # the two blocks of a pair 601 blocks apart: the reader takes the blocks of a matrix file 512 at a time
    blocks = [DISC_BLOCK, one("1", "-1", "0")] + [one("0", "1", "5")] * 600 + [one("-1", "1", "0")]
    code, out = pmp(write("pairs_matrix_pair_far_apart.json", matrix_file(["1", "0", "0"], blocks)), [])
    ok = matrix_solved(code, out, PAIRS_HALF) and pair_note in out and "blocks 1 and 602" in out
    failed += report(ok, "pairs: matrix file, the two blocks of a pair 601 blocks apart", f"exact {PAIRS_HALF:.14g}   exit {code}   expected the pair of blocks 1 and 602", out)
    total += 1
    # A block that fails.  "Once the equalities of the opposite blocks are imposed" is said of a block that the pair
    # y1 = y2 makes constant ([[y1 - y2 - 1, 0], [0, 1]]), and not of a block that never held a variable (-1 >= 0).
    clause = "once the equalities of the opposite blocks are imposed"
    made_constant = [[("1", "-1", "-1"), ("0", "0", "0")], [("0", "0", "0"), ("0", "0", "1")]]
    for name, block, with_clause in (("a block that the pair makes constant, and negative", made_constant, True),
                                     ("a block without variables that fails, next to a pair", one("0", "0", "-1"), False)):
        text = matrix_file(["1", "0", "0"], [DISC_BLOCK, block, one("1", "-1", "0"), one("-1", "1", "0")])
        code, out = pmp(write("pairs_matrix_" + re.sub(r"[^a-z0-9]+", "_", name) + ".json", text), [])
        ok = (code == 3 and "block 1 (counting from 0): this block does not depend on the variables" in out and "it is not positive semidefinite" in out
              and (clause in out) == with_clause)
        failed += report(ok, "pairs: matrix file, " + name, f"exit {code}   expected 3, block 1, and the words '{clause}' " + ("" if with_clause else "NOT ") + "in the message", out)
        total += 1

    # ---- a large problem that has such a pair, in three forms: the equality as an E record (problem_eq.cone), as two L
    # records (problem.cone), and the matrix file (pmp.json) ----
    # The files have 14 to 19 MB each and are not part of the tests: the two cases run when the environment variable
    # SCONE_TEST_PAIR_PROBLEM names the folder that holds them.  (problem.cone and problem_eq.cone in version 3 of the
    # format: a file of version 1 or 2 is refused at its line 1, and the cases fail.)
    folder = os.environ.get("SCONE_TEST_PAIR_PROBLEM", "")
    if folder and all(os.path.exists(os.path.join(folder, f)) for f in ("problem.cone", "problem_eq.cone", "pmp.json")):
        exact = -13.115658192654   # (the optimum to the gap asked, 1e-12)
        runs = {}
        for form, kind in (("problem_eq.cone", "--cone"), ("problem.cone", "--cone"), ("pmp.json", "--pmp")):
            outdir = os.path.join(OUT, "pairs_dual_" + form.split(".")[0])
            runs[form] = run([SCONE, kind, os.path.join(folder, form), "--out", outdir, "--quiet", "--threads", "2"] + TEST_ARGS) + (outdir,)
        bound = lambda out: (lambda m: float(m.group(1)) if m else float("nan"))(re.search(r"bound: b\.y\s+=\s+(\S+)", out))
        same_y = False
        try:
            same_y = read_file(os.path.join(runs["problem.cone"][2], "y.txt")) == read_file(os.path.join(runs["problem_eq.cone"][2], "y.txt"))
        except OSError:
            pass
        code, out, _ = runs["problem.cone"]
        ok = solved(code, out, exact) and "1 pair of opposite inequalities is read as an equality" in out and "lines 11140 and 11141" in out and same_y
        failed += report(ok, "pairs: a large problem with one pair, the pair as two L records", f"exit {code}, bound {bound(out):.15g}, y.txt the same bytes as with the E record: {same_y}", out)
        total += 1
        code, out, _ = runs["pmp.json"]
        ok = matrix_solved(code, out, exact) and "1 pair of opposite 1 x 1 blocks is read as an equality" in out and "blocks 9636 and 9637" in out
        failed += report(ok, "pairs: a large problem with one pair, the matrix file", f"exit {code}, bound {bound(out):.15g}   expected {exact:.13g} to 1e-10", out)
        total += 1
    else:
        NOT_RUN.append("(2 cases on a large problem with a pair of opposite inequalities were not run: its files are not part of this copy of the tests; "
                       + ("they were not found in the folder of SCONE_TEST_PAIR_PROBLEM)" if folder else "set SCONE_TEST_PAIR_PROBLEM to the folder that holds them)"))
    return failed, total


def routes():
    """the two routes of the change of variables: every case names its route, whatever SCONE_TEST_ARGS says"""
    failed = total = 0
    depth = lambda out: (re.search(r"cancellation depth of the basis ~ (\S+)", out) or [None, None])[1]

    for name, exact, text, opts, *said in ROUTES_SOLVED:
        path = write("route_" + name + ".cone", text)
        res = {}
        for route in ("gs", "fast"):
            res[route] = solve(path, opts + ["--ortho", route], out=os.path.join(OUT, "route_" + name + "_" + route))
        ok = (solved(*res["gs"], exact) and solved(*res["fast"], exact) and GS_LINE in res["gs"][1] and FAST_LINE in res["fast"][1]
              and depth(res["gs"][1]) is not None and depth(res["gs"][1]) == depth(res["fast"][1])
              and all(t in res["gs"][1] and t in res["fast"][1] for t in said))
        failed += report(ok, "routes: " + name, f"exact {exact:.14g}; depth {depth(res['gs'][1])} and {depth(res['fast'][1])}; exits {res['gs'][0]}, {res['fast'][0]}",
                         res["gs"][1] + res["fast"][1])
        total += 1
        # the y that one route has written, seen by the other: the same objective, the same verdict from the file,
        # the same size in the solver's variables and the same count of blocks in the solver's own representation
        views = {}
        for wrote in ("gs", "fast"):
            ypath = os.path.join(OUT, "route_" + name + "_" + wrote, "y.txt")
            for sees in ("gs", "fast"):
                code, out = solve(path, [o for o in opts if o != "--gap" and not o.startswith("1e-")] + ["--ortho", sees, "--eval-y", ypath])
                obj = re.findall(r"objective (?:of the file at this y: )?(\S+)", out)
                verdict = re.search(r"feasibility of y.*?: (\d+ of \d+) constraints violated", out)
                und = re.search(r"(\d+) undecided", out)
                norms = re.search(r"2-norm (\S+), largest component (\S+), median (\S+)", out)
                own = re.search(r"in the solver's own representation: (\d+ of \d+) blocks not positive semidefinite", out)
                views[wrote, sees] = (code, obj, verdict.group(1) if verdict else None, und.group(1) if und else "0",
                                      [float(x) for x in norms.groups()] if norms else None, own.group(1) if own else None, out)
        ok = True
        for wrote in ("gs", "fast"):
            a, b = views[wrote, "gs"], views[wrote, "fast"]
            ok = (ok and a[0] == 0 and b[0] == 0 and len(a[1]) == 2 and a[1] == b[1] and a[2] is not None and a[2] == b[2] and a[3] == b[3]
                  and a[4] is not None and b[4] is not None and all(abs(x - y) <= 1e-3 * abs(x) for x, y in zip(a[4], b[4]))
                  and a[5] is not None and a[5] == b[5] and a[2].startswith("0 of") and a[5].startswith("0 of"))
        failed += report(ok, "routes: " + name + ", --eval-y", "a y written by one route and seen by the other: objective, verdict, size, blocks",
                         "".join(v[6] for v in views.values()))
        total += 1

    for name, want in ROUTES_HASHES:
        path = os.path.join(OUT, "route_" + name + ".cone")
        got = []
        for threads in ("1", "4"):
            code, out = solve(path, ["--ortho", "fast", "--threads", threads], env={"SCONE_ORTHO_HASH": "1"})
            m = re.search(r"\[hash\] change of variables by exact products modulo primes: (T \S+ Q \S+)", out)
            got.append(m.group(1) if m else "no hash")
        failed += report(all(g == want for g in got), "routes: the same bits, " + name, f"hashes of T and Q on 1 and 4 threads: {got}   expected '{want}'", out)
        total += 1

    # two objectives over the same constraints, on each route
    disc = write("route_objectives.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 1 0\nD 1 0 0 0 0 1 0 0 1e-30\n")
    objs = write("route_objectives.txt", CONE_LIST + "first: 0 1 0 1." + "0" * 29 + "1\nsecond: 0.25 0 1 0\n")   # u1 + u3 -> 2;  1/4 + u2 -> 5/4
    for route, line in (("gs", GS_LINE), ("fast", FAST_LINE)):
        code, out = solve(disc, ["--ortho", route, "--objectives", objs], out=os.path.join(OUT, "route_objectives_" + route))
        bounds = [float(x) for x in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
        ok = (code == 0 and len(bounds) == 2 and abs(bounds[0] - 2.0) <= 1e-10 and abs(bounds[1] - 1.25) <= 1e-10 and line in out
              and out.count(" 0 of 2 constraints violated") == 2
              and all(os.path.exists(os.path.join(OUT, "route_objectives_" + route, lab, "y.txt")) for lab in ("first", "second")))
        failed += report(ok, "routes: two objectives, " + route, f"bounds {bounds}   expected [2, 1.25]   exit {code}", out)
        total += 1

    for name, text, opts, want in ROUTES_REFUSED:
        path = write("route_refused_" + name + ".cone", text)
        gs = solve(path, opts + ["--ortho", "gs"])
        auto = solve(path, opts + ["--ortho", "auto"])
        fast = solve(path, opts + ["--ortho", "fast"])
        ok = (gs[0] == 1 and auto[0] == 1 and want in gs[1] and want in auto[1]
              and fast[0] == 1 and "--ortho fast: " + NOT_CERTIFIED in fast[1] and want not in fast[1])
        failed += report(ok, "routes: refused, " + name, f"exits {gs[0]}, {auto[0]}, {fast[0]}   expected 1 and '{want[:60]}...'", gs[1] + auto[1] + fast[1])
        total += 1

    # The fast routine cannot certify, and the problem is solved all the same: a depth of 2^648, beyond its range and
    # within that of Gram-Schmidt at 768 bits.  The y is that of --ortho gs byte for byte: the attempt left the rows as they were.
    path = write("route_fallback.cone", nearly_repeated_column(195))
    out_auto, out_gs = os.path.join(OUT, "route_fallback_auto"), os.path.join(OUT, "route_fallback_gs")
    auto = solve(path, ["--ortho", "auto"], out=out_auto)
    gs = solve(path, ["--ortho", "gs"], out=out_gs)
    fast = solve(path, ["--ortho", "fast"])
    ok = (solved(*auto, 2.0) and solved(*gs, 2.0) and GS_LINE in auto[1] and "Gram-Schmidt because " + NOT_CERTIFIED in auto[1]
          and "Gram-Schmidt because" not in gs[1] and read_file(os.path.join(out_auto, "y.txt")) == read_file(os.path.join(out_gs, "y.txt"))
          and fast[0] == 1 and "--ortho fast: " + NOT_CERTIFIED in fast[1])
    failed += report(ok, "routes: beyond the range of the fast routine", f"exits {auto[0]}, {gs[0]}, {fast[0]}   expected 0, 0, 1, and the same y.txt", auto[1] + gs[1] + fast[1])
    total += 1
    # The same when the routine gives up at the last moment (ORTHO_FAIL_LATE), on 40 unknowns and 1340 rows.
    path = write("route_late.cone", MANY_ROWS)
    out_late, out_gs = os.path.join(OUT, "route_late_auto"), os.path.join(OUT, "route_late_gs")
    late = solve(path, ["--ortho", "auto"], out=out_late, env={"ORTHO_FAIL_LATE": "1"})
    gs = solve(path, ["--ortho", "gs"], out=out_gs)
    ok = (solved(*late, 20.0 * S2) and solved(*gs, 20.0 * S2) and "ORTHO_FAIL_LATE" in late[1] and GS_LINE in late[1]
          and read_file(os.path.join(out_late, "y.txt")) == read_file(os.path.join(out_gs, "y.txt")))
    failed += report(ok, "routes: the fast routine gives up at the end", f"exits {late[0]}, {gs[0]}   expected 0, 0 and the same y.txt", late[1] + gs[1])
    total += 1

    # The rule on the tolerances: the fast routine gives the rows to 2^-261 and is used down to a tolerance of 2^-221 = 3e-67.
    path = write("route_rule.cone", LADDER_RUNG)
    for name, opts, want_code, wants, exact in (
            ("gap 1e-75 goes to Gram-Schmidt", ["--ortho", "auto", "--work", "dd,mp640", "--gap", "1e-75"], 0,
             [GS_LINE, "Gram-Schmidt because --gap 1.0e-75 is below 3.0e-67 (2^-221)"], -2399.0 / 5960.0),
            ("gap 1e-60 stays on the fast route", ["--ortho", "auto", "--work", "dd,mp512", "--gap", "1e-60"], 0, [FAST_LINE], -2399.0 / 5960.0),
            # (--feas counts for the route under the rule that uses it, --gap-rule distance; under the default
            # rule it has no part, and the same options stay on the exact products)
            ("feas 1e-70 goes to Gram-Schmidt", ["--ortho", "auto", "--work", "dd,mp640", "--gap-rule", "distance", "--feas", "1e-70"], 0,
             [GS_LINE, "Gram-Schmidt because --feas 1.0e-70 is below 3.0e-67 (2^-221)"], -2399.0 / 5960.0),
            ("feas 1e-70 under the default rule stays on the fast route", ["--ortho", "auto", "--work", "dd,mp640", "--feas", "1e-70"], 0, [FAST_LINE], -2399.0 / 5960.0),
            ("fast is refused with gap 1e-75", ["--ortho", "fast", "--work", "dd,mp640", "--gap", "1e-75"], 2,
             ["--ortho fast: --gap 1.0e-75 is below 3.0e-67 (2^-221)", "Use --ortho gs"], None)):
        code, out = solve(path, opts)
        ok = code == want_code and all(w in out for w in wants) and (exact is None or solved(code, out, exact))
        failed += report(ok, "routes: " + name, f"exit {code}   expected {want_code} and {wants}", out)
        total += 1

    # A feasible set 1e30 long in the solver's variables at a gap of 1e-60: the forced fast route, which holds the rows to
    # 2^-261, ends with exit status 1 at the right bound, with the note and the remedy (--ortho gs, which solves it).
    path = write("route_margin.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e30 -1e30 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n")
    fast = solve(path, ["--ortho", "fast", "--work", "dd,mp192/dd,mp512", "--gap", "1e-60"])
    gs = solve(path, ["--ortho", "gs", "--work", "dd,mp192/dd,mp512", "--gap", "1e-60"])
    note = "NOTE: with the exact products of the change of variables the solver holds its rows to 2^-261"
    m = re.search(r"bound: b\.y\s+=\s+(\S+)", fast[1])
    ok = (fast[0] == 1 and m is not None and abs(float(m.group(1)) - 3.0) <= 1e-10 and note in fast[1] and "to 2^-160 only" in fast[1]
          and "--ortho gs holds them to the bits of --prec" in fast[1] and solved(*gs, 3.0) and "NOTE: with the exact products" not in gs[1])
    failed += report(ok, "routes: a solution that uses up the margin of the rule", f"exits {fast[0]}, {gs[0]}   expected 1 with the note and the remedy on the fast route, 0 with Gram-Schmidt", fast[1] + gs[1])
    total += 1

    # An inner product over a part of the rows (--metric unitarity next to a linear row) stays on Gram-Schmidt, and says so
    path = write("route_metric.cone", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5 0 -1\n")
    for name, opts, want_code, wants, exact in (
            ("a metric over a part of the rows", ["--ortho", "auto", "--metric", "unitarity"], 0,
             [GS_LINE, "Gram-Schmidt because the inner product is over 2 of the 3 constraint rows"], 1.5),
            ("fast is refused for such a metric", ["--ortho", "fast", "--metric", "unitarity"], 1,
             ["--ortho fast: the inner product is over 2 of the 3 constraint rows"], None),
            ("ortho_unknown_word", ["--ortho", "Fast"], 2, ["bad value 'Fast' of --ortho (auto | fast | gs)"], None),
            ("stage times with --verbose", ["--ortho", "fast", "--verbose"], 0, [FAST_LINE, "sketch+factor", "product", "total"], 1.5)):
        code, out = solve(path, opts)
        ok = code == want_code and all(w in out for w in wants) and (exact is None or solved(code, out, exact))
        failed += report(ok, "routes: " + name, f"exit {code}   expected {want_code} and {wants}", out)
        total += 1
    return failed, total


def reader_and_final_check(py):
    """the reader and the final check: the lists READER_... above, then the final check on its own (--eval-y), its
    error reports, and tools/check_cone.py on records that do not depend on y"""
    failed = total = 0

    for name, exact, text, opts, said in READER_SOLVED:
        path = write("reader_" + name + ".cone", text)
        code, out = solve(path, opts, out=os.path.join(OUT, "reader_" + name))
        eqs = re.search(r"equalities: (\d+) not satisfied", out)
        ok = solved(code, out, exact) and (eqs is None or eqs.group(1) == "0") and all(t in out for t in said)
        failed += report(ok, "reader: " + name, f"exact {exact:.14g}   exit {code}", out)
        total += 1

    for name, text, want_code, want_text in READER_REFUSED:
        path = write("reader_refused_" + name + ".cone", text)
        code, out = solve(path, [])
        failed += report(code == want_code and want_text in out, "reader: " + name, f"exit {code}   expected {want_code} and '{want_text}'", out)
        total += 1

    advised = lambda out: re.search(r"Raise --prec, to (\d+) or more", out)
    for name, exact, text, want_text in READER_PRECISION:
        path = write("reader_precision_" + name + ".cone", text)
        code, out = solve(path, [])
        m = advised(out)
        again = solve(path, ["--prec", m.group(1)]) if m else (None, "")
        ok = code == 1 and want_text in out and m is not None and solved(*again, exact)
        failed += report(ok, "reader: " + name, f"exit {code}, then with the --prec of the message ({m.group(1) if m else 'none'}) exit {again[0]}   "
                         f"expected 1 and '{want_text[:50]}...', then {exact:.14g}", out + again[1])
        total += 1

    rounded = {"SCONE_EXACT_WORK": "0"}
    note = "the equalities are eliminated in rounded numbers"
    for name, text, want_text, exact in READER_ROUNDED:
        path = write("reader_rounded_" + name + ".cone", text)
        code, out = solve(path, [], env=rounded)
        m = advised(out)
        again = solve(path, ["--prec", m.group(1)], env=rounded) if m else (None, "")
        ok = code == 1 and want_text in out and "ounded" in out and ((m is None) if exact is None else (m is not None and solved(*again, exact) and note in again[1]))
        failed += report(ok, "reader: in rounded numbers, " + name, f"exit {code}" + (f", then with the --prec of the message exit {again[0]}" if m else "")
                         + f"   expected 1 and '{want_text[:50]}...'" + ("" if exact is None else f", then {exact:.14g}"), out + again[1])
        total += 1
    # equalities that give the rounded numbers no trouble are eliminated by them, and the report says how
    name, exact, text = [t[:3] for t in TOYS if t[0] == "equality_pivot_random_units"][0]
    code, out = solve(write("reader_rounded_" + name + ".cone", text), [], env=rounded)
    failed += report(solved(code, out, exact) and note in out, "reader: in rounded numbers, " + name, f"exact {exact:.14g}   exit {code}", out)
    total += 1

    for name in READER_FRACTIONS:   # (the files were written by the first part of main(); --dump-rows stops after the reader)
        code, out = solve(os.path.join(OUT, name + ".cone"), ["--dump-rows", os.devnull], env={"SCONE_CHECK_FRACTIONS": "1"})
        m = re.search(r"\[check\] the fractions of (\d+) of (\d+) blocks against the rounded numbers: (\d+) numbers differ", out)
        ok = code == 0 and m is not None and int(m.group(1)) > 0 and m.group(1) == m.group(2) and m.group(3) == "0"
        failed += report(ok, "reader: fractions against rounded numbers, " + name, m.group(0) if m else "no line of the check", out)
        total += 1

    # the final check on its own (--eval-y): records without y, decided on the decimal numbers
    y2 = write_y("reader_y2.txt", ["0.33", "0.01"])
    for name, record, want in (
            ("matrix_indefinite_by_1e-240", "P 2\n1 0 0\n0.3 0 0\n0.08" + "9" * 238 + " 0 0\n", (1, 0, 0)),
            ("matrix_definite_by_1e-240", "P 2\n1 0 0\n0.3 0 0\n0.09" + "0" * 237 + "1 0 0\n", (0, 0, 0)),
            ("matrix_singular", "P 2\n1 0 0\n0.3 0 0\n0.09 0 0\n", (0, 0, 0)),
            ("disc_outside_by_1e-300", "D 1 1 1e-300 0 0 0 0\n", (1, 0, 0)),
            ("disc_inside_by_1e-300", "D 1 " + nines(300) + " 0 0 0 0 0\n", (0, 0, 0)),
            ("channel_outside_by_1e-200", "C 1\n1 1e-200 0 0 0 0\n", (1, 0, 0)),
            ("channel_unitary_decimal", "C 1\n0.6 0.8 0 0 0 0\n", (0, 0, 0)),
            ("hermitian_singular_decimal", "H 2\n1 0 0 0 0 0\n0.6 0.8 0 0 0 0\n1 0 0 0 0 0\n", (0, 0, 0)),
            ("cone_on_its_edge", "Q 0.5 0 0 0.3 0.4 0 0 0 0\n", (0, 0, 0)),
            ("cone_outside_by_1e-300", "Q 0.5 0 0 0.3 0.4" + "0" * 298 + "1 0 0 0 0\n", (1, 0, 0))):
        path = write("reader_verdict_" + name + ".cone", DISC_TEXT + record)
        code, out = run([SCONE, "--cone", path, "--eval-y", y2, "--quiet", "--threads", "2"] + TEST_ARGS)
        feas = re.search(r"(\d+) of (\d+) constraints violated", out)
        und = re.search(r"(\d+) undecided", out)
        got = (int(feas.group(1)) if feas else -1, int(und.group(1)) if und else 0, 0)
        failed += report(got == want, "reader: final check, " + name, f"violated, undecided, equalities not satisfied: {got}   expected {want}", out)
        total += 1

    # A file that cannot be read, met first by the final check (--eval-y): one message, that of the reader, with its line
    # and its exit status, at every run (an exit from inside the parallel loop of the check would give two).
    path = write("reader_two_errors.cone", TWO_ERRORS)
    outs = [run([SCONE, "--cone", path, "--eval-y", y2, "--quiet", "--threads", "4"] + TEST_ARGS) for _ in range(8)]
    ok = all(c == 1 and o.count(", line ") == 1 and "line 8: 'x' is not a number" in o for c, o in outs)
    failed += report(ok, "reader: --eval-y, two malformed lines", "8 runs, expected one message each time: \"line 8: 'x' is not a number\"", outs[0][1])
    total += 1
    y3 = write_y("reader_y3.txt", ["0.33", "0.01", "0.5"])
    for name, data, ypath, want in (
            ("number_before_structure", DISC + b"U 0.5 0 0 #.5\nL 1 0 0\nnan 0 1 0\n", y2, "line 5: '#.5' is not a number"),
            ("radius", DISC + b"D 0 0 0 1 0 0 1\n", y2, "line 5: the radius of a disc must be positive"),
            ("hermitian_diagonal", DISC + b"H 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0.75 0 0 0 0\n", y2, "line 8: a diagonal entry of a Hermitian matrix must be real"),
            ("objective", replaced(DISC, b"objective 0 1 1", b"objective 0 1 x"), y2, "line 3: the objective needs n + 1 numbers"),
            ("out_of_range", DISC + b"L 1e-300000000 1 0\n", y2, "line 5: a number outside the range of this program"),
            ("file_before_y", DISC + b"L 1 0 x\n", y3, "line 5: 'x' is not a number")):
        path = write("reader_evaly_" + name + ".cone", data)
        with_y = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"] + TEST_ARGS)
        reader = run([SCONE, "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS)
        ok = with_y[0] == 1 and reader[0] == 1 and want in with_y[1] and want in reader[1] and with_y[1].count(", line ") == 1
        failed += report(ok, "reader: --eval-y, " + name, f"exits {with_y[0]}, {reader[0]}   expected 1, 1 and '{want}' from both", with_y[1] + reader[1])
        total += 1
    code, out = run([SCONE, "--cone", write("reader_evaly_length.cone", DISC), "--eval-y", y3, "--quiet", "--threads", "2"] + TEST_ARGS)
    failed += report(code == 1 and "the solution has 3 entries, the file 2 variables" in out, "reader: --eval-y, a y of another length", f"exit {code}", out)
    total += 1

    # an equality missed by 1e-601 of its terms at --prec 4096 (tolerance 2^-2048 = 3e-617): the residual is printed, 1.0e-601, not 0.0e+00
    path = write("reader_residual.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 10 0 0 1 0 0 1\nE -1 3 0\n")
    ypath = write_y("reader_residual.y.txt", ["0." + "3" * 600 + "4", "0"])
    code, out = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"] + TEST_ARGS + ["--prec", "4096"])
    want = "1 equalities: 1 not satisfied; largest residual relative to its terms 1.0e-601"
    failed += report(want in out, "reader: residual of an equality below 1e-308", f"expected '{want}'", out)
    total += 1

    # tools/check_cone.py decides a record without y in exact arithmetic as well, and has the same range of numbers
    y = ["0.5", "0.5"]
    for name, record, want_code, want_texts in (() if not py else (
            ("matrix_singular", "P 2\n1 0 0\n0.3 0 0\n0.09 0 0\n", 0, ["constraints violated      = 0 of 2"]),
            ("matrix_indefinite_by_1e-400", "P 2\n1 0 0\n0.3 0 0\n0.08" + "9" * 398 + " 0 0\n", 1, ["constraints violated      = 1 of 2"]),
            ("matrix_definite_by_1e-400", "P 2\n1 0 0\n0.3 0 0\n0.09" + "0" * 397 + "1 0 0\n", 0, ["constraints violated      = 0 of 2"]),
            ("disc_inside_by_1e-400", "D 1 " + nines(400) + " 0 0 0 0 0\n", 0, ["constraints violated      = 0 of 2"]),
            ("disc_outside_by_1e-400", "D 1 1 1e-400 0 0 0 0\n", 1, ["constraints violated      = 1 of 2"]),
            ("hermitian_singular_decimal", "H 2\n1 0 0 0 0 0\n0.6 0.8 0 0 0 0\n1 0 0 0 0 0\n", 0, ["constraints violated      = 0 of 2"]),
            ("channel_unitary_decimal", "C 1\n0.6 0.8 0 0 0 0\n", 0, ["constraints violated      = 0 of 2"]),
            ("channel_outside_by_1e-400", "C 1\n0.6 0.8" + "0" * 398 + "1 0 0 0 0\n", 1, ["constraints violated      = 1 of 2"]),
            ("cone_on_its_edge", "Q 0.5 0 0 0.3 0.4 0 0 0 0\n", 0, ["constraints violated      = 0 of 2"]),
            ("cone_outside_by_1e-400", "Q 0.5 0 0 0.3 0.4" + "0" * 398 + "1 0 0 0 0\n", 1, ["constraints violated      = 1 of 2"]),
            ("number_outside_the_range", "L 1e100000001 1 0\n", 2, ["line 5: a number outside the range of this program"]),
            ("number_at_the_end_of_the_range", "L 9.9e100000000 1 0\n", 0, ["constraints violated      = 0 of 2"]))):
        path = write("reader_check_" + name + ".cone", DISC_TEXT + record)
        ypath = write_y("reader_check_" + name + ".y.txt", y)
        code, out = run([py, "-B", CHECKER, path, ypath])
        ok = code == want_code and all(t in out for t in want_texts) and "undecided" not in out
        failed += report(ok, "reader: checker, " + name, f"exit {code}   expected {want_code} and {want_texts}", out)
        total += 1
    return failed, total


# ---- the precision ladder, and tools/check_cone.py next to the solver ----
# The cases on the precision ladder assert only what holds on every path: a message that depends on the last bits of
# the double-double iterates may not come (with a compiler that does not fuse a*b+c, for one), the answer being right.
LADDER_ENTRY = r"(?:double|dd/double|dd|mp[0-9]+(?:/dd|/double)?)"
NAMED_LADDER = re.compile(r"--work (" + LADDER_ENTRY + r"(?:," + LADDER_ENTRY + r")*)(?: with --prec ([0-9]+))?")
BEST_ITERATE_OPTIMUM = "-0.58637357086766226668984189697195829346"   # the optimum of BEST_ITERATE, with all its digits

VAR_A = DISC_TEXT + "E 0 1 -1\nL 0 1 -1\n"                             # y1 = y2, and y1 - y2 >= 0
DISC_Y1 = replaced(DISC_TEXT, "objective 0 1 1", "objective 0 1 0")       # max y1 on the unit disc
ZERO_DIAGONAL = DISC_Y1 + "P 2\n1 0 0\n0 1 1\n0 0 0\n"                 # [[1, y1 + y2], [y1 + y2, 0]] holds only where y1 + y2 = 0
ZERO_DIAGONAL_H = DISC_Y1 + "H 2\n1 0 0 0 0 0\n0 0 1 1 1 1\n0 0 0 0 0 0\n"   # the same with the entry (1 + i) (y1 + y2)
THIRD = "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 10 0 0 1 0 0 1\nE -1 3 0\n"   # 3 y1 = 1
THRESHOLD_30000 = HEAD2 + "D 1e-30000 1e-30000 0 0 1e-30170 -1e-30340 0\n" + BOX3    # the disc of threshold_disc, written at 1e-30000
ROOT_HALF = "0.7071067811865"   # 1 / sqrt 2 cut short: (ROOT_HALF, -ROOT_HALF) lies inside the unit disc, and its two components add up to zero
# The checker and the final check of the solver on a problem and a y: name, problem, y, (violated, undecided) from both
CHECKER_SAME_VERDICT = [
    # The constants of D and Q are formed exactly whatever their scale
    ("threshold_disc_at_1e-30000_inside", THRESHOLD_30000, ["1", "0.6"], (0, 0)),
    ("threshold_disc_at_1e-30000_outside", THRESHOLD_30000, ["1", "0.4"], (1, 0)),
    ("threshold_cone_at_1e30000_inside", HEAD2 + "Q 1e30000 0 0 1e30000 0 0 1e29830 -1e29660 0\n" + BOX3, ["1", "0.6"], (0, 0)),
    ("threshold_cone_at_1e30000_outside", HEAD2 + "Q 1e30000 0 0 1e30000 0 0 1e29830 -1e29660 0\n" + BOX3, ["1", "0.4"], (1, 0)),
    # |1 + 1e-30000 i| <= 1 fails: two numbers that cancel, and a third far below them
    ("disc_outside_by_1e-60000", DISC_TEXT + "D 1 1 1e-30000 0 0 0 0\n", ["0.5", "0.5"], (1, 0)),
    # the same third number next to two that cancel in part, 1 and 1 -+ 1e-400: what they leave decides
    ("disc_inside_by_1e-400_next_to_1e-30000", DISC_TEXT + "D 1 0." + "9" * 400 + " 1e-30000 0 0 0 0\n", ["0.5", "0.5"], (0, 0)),
    ("disc_outside_by_1e-400_next_to_1e-30000", DISC_TEXT + "D 1 1." + "0" * 399 + "1 1e-30000 0 0 0 0\n", ["0.5", "0.5"], (1, 0)),
    # a constant matrix, singular in the file, written at 1e-20005
    ("constant_matrix_singular_at_1e-20005", DISC_TEXT + "P 2\n1e-20005 0 0\n0.3e-20005 0 0\n0.09e-20005 0 0\n", ["0.5", "0.5"], (0, 0)),
    # Numbers that Python does not convert unless told: more than 4300 digits
    ("mantissa_of_5000_digits_inside", DISC_TEXT + "D 1 0." + "9" * 5000 + " 0 0 0 0 0\n", ["0.5", "0.5"], (0, 0)),
    ("mantissa_of_5000_digits_outside", DISC_TEXT + "D 1 1." + "0" * 4999 + "1 0 0 0 0 0\n", ["0.5", "0.5"], (1, 0)),
    ("zero_with_an_exponent_of_5000_digits", DISC_TEXT + "L 0e" + "9" * 5000 + " 1 0\n", ["0.5", "0.5"], (0, 0)),
    ("zero_with_a_long_exponent_in_a_disc", DISC_TEXT + "D 1 0e-99999999999999999999 0 1 0 0 1\n", ["0.5", "0.5"], (0, 0)),
]
# Files that neither reads: name, file, entries of the y that is given, the line and the words that both must report
CHECKER_REFUSED = [
    # a file that begins with a comment: the message says what line 1 must be and where a comment can stand
    ("comment_before_line_1", b"# first\n" + DISC, 2, MESSAGE_N),
    ("no_header", replaced(DISC, b"scone-cone-problem 3\n", b""), 2, MESSAGE_N),
    # a file of version 2 or 1, the objective line with its constant last: refused at line 1 with both edits that update it
    ("old_header_2", OLD_DISC, 2, MESSAGE_O % 2),
    ("old_header_2_crlf", OLD_DISC.replace(b"\n", b"\r\n"), 2, MESSAGE_O % 2),
    ("old_header_02", replaced(OLD_DISC, b"problem 2\n", b"problem 02\n"), 2, MESSAGE_O % 2),
    ("old_header_1", OLD_VERSION_1, 1, MESSAGE_O % 1),
    ("exponent_of_5000_digits", DISC + b"L 1e" + b"9" * 5000 + b" 1 0\n", 2, "line 5: a number outside the range of this program"),
    # the first fault of a line is the one that is reported, as the solver meets it number by number
    ("out_of_range_before_malformed", DISC + b"L 1e999999999 x 0\n", 2, "line 5: a number outside the range of this program"),
    ("malformed_before_out_of_range", DISC + b"L x 1e999999999 0\n", 2, "line 5: 'x' is not a number"),
    ("out_of_range_and_one_number_too_many", DISC + b"L 1e999999999 1 0 0\n", 2, "line 5: a number outside the range of this program"),
    ("objective_malformed", replaced(DISC, b"objective 0 1 1", b"objective 0 1 x"), 2, "line 3: the objective needs n + 1 numbers"),
    ("version_4", replaced(DISC, b"problem 3\n", b"problem 4\n"), 2, "line 1: unknown version of the cone format (this program reads version 3)"),
    # the shape of a matrix record comes before its numbers
    ("blank_line_after_a_malformed_entry", DISC + b"P 2\n3 1 x\n\n0 0 1\n3 -1 0\n", 2, "line 7: blank or comment line inside a matrix record"),
    # a fault of the file comes before a y of another length
    ("file_before_a_y_of_another_length", DISC + b"L 1 0 x\n", 3, "line 5: 'x' is not a number"),
]
# tools/check_cone.py alone: name, problem, y, options, exit status, texts the output must contain
CHECKER_CHECKS = [
    # A y of 616 digits, as a run at --prec 2048 writes it: its equalities are asked to hold to 1e-308, which 1000 bits
    # do not resolve.  The working precision follows the digits of y; a miss by 3e-301 is still a miss.
    ("equality_at_616_digits", THIRD, ["0." + "3" * 616, "0"], [], 0, ["equalities not satisfied  = 0 of 1", "at 2111 bits"]),
    ("equality_missed_at_616_digits", THIRD, ["0." + "3" * 300 + "4" + "3" * 315, "0"], [], 1, ["equalities not satisfied  = 1 of 1"]),
    # An inequality that repeats an equality, at a y that satisfies the equality: two decimal numbers that are equal
    # have a difference of zero to rounding only.  Named with --boundary the record holds; a range of lines names it too.
    ("inequality_at_equal_decimals", VAR_A, ["0.7", "0.7"], [], 3, ["undecided at 1000 bits    = 1"]),
    ("inequality_at_equal_decimals_named", VAR_A, ["0.7", "0.7"], ["--boundary", "6"], 0, ["on the boundary (--boundary) = 1"]),
    ("inequality_at_equal_decimals_in_a_range", VAR_A, ["0.7", "0.7"], ["--boundary", "5-6"], 0, ["on the boundary (--boundary) = 1"]),
    # An equality in disguise through a zero on the diagonal: the entry next to it is zero to rounding at this y.  The
    # record is undecided as it stands, and on the boundary when --boundary names it.
    ("zero_diagonal_as_it_stands", ZERO_DIAGONAL, [ROOT_HALF, "-" + ROOT_HALF], [], 3, ["undecided at 1000 bits    = 1"]),
    ("zero_diagonal_named", ZERO_DIAGONAL, [ROOT_HALF, "-" + ROOT_HALF], ["--boundary", "5"], 0, ["constraints violated      = 0 of 2", "on the boundary (--boundary) = 1"]),
    ("zero_diagonal_hermitian_named", ZERO_DIAGONAL_H, [ROOT_HALF, "-" + ROOT_HALF], ["--boundary", "5"], 0, ["on the boundary (--boundary) = 1"]),
    # the option does not excuse an entry that is not zero to the tolerance of the equalities
    ("zero_diagonal_missed_by_1e-3", ZERO_DIAGONAL, ["0.7071", "-0.7061"], ["--boundary", "5"], 1, ["constraints violated      = 1 of 2"]),
]


def check(py, opts, path, ypath):
    """tools/check_cone.py on a problem and a y: exit status and everything it printed.  A run that has not ended
    after two minutes is stopped and counts as a failure (exit status None)."""
    try:
        res = subprocess.run([py, "-B", CHECKER] + opts + [path, ypath], capture_output=True, timeout=120)
    except subprocess.TimeoutExpired:
        return None, "tools/check_cone.py did not end within 120 s"
    return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")


def boundary_lines(out):
    """the lines that the report of a solve names for check_cone.py --boundary, as that option takes them: [] if none"""
    m = re.search(r"\(for check_cone\.py: --boundary\) (\S+)", out)
    return ["--boundary", m.group(1)] if m else []


def iteration_tables(out):
    """The iteration tables of a run without --quiet, one for each time an entry of --work ran, in the order of the run:
    [name of the entry, rows, iteration kept].  A row maps the names of the columns, as the header of the table has
    them, to the numbers of one iteration; `iteration kept` is the K of that entry's line "the iterate that is kept is
    that of iteration K", or None if there is no such line."""
    tables, columns = [], None
    for line in out.split("\n"):
        m = re.match(r"\[(\S+)\] +(.*)", line)
        if not m:
            continue
        name, fields = m.group(1), m.group(2).split()
        if fields[:2] == ["it", "mu"]:
            columns = fields
            tables.append([name, [], None])
        elif tables and tables[-1][0] == name and len(fields) == len(columns) and fields[0].isdigit():
            tables[-1][1].append(dict(zip(columns[1:-1], map(float, fields[1:-1]))))
        elif tables and tables[-1][0] == name:
            kept = re.match(r"the iterate that is kept is that of iteration ([0-9]+)", m.group(2))
            if kept:
                tables[-1][2] = int(kept.group(1))
    return tables


def handed_on(tables):
    """What an entry of --work hands to the next one, read off the iteration tables.  Two statements that hold whatever
    the last bits of the iterates are (Ipm::run in src/ipm.hpp):
      - the next entry starts from the last iterate of the entry before it or, if that entry says that it kept an
        earlier one, from that one: its first row repeats mu and the gap of that row;
      - an iterate that is kept is the best that its entry had, by the largest of the gap and of the two residuals,
        among all its iterates but the last, which the entry may have refused.
    Returns what is wrong, as sentences; an empty list if nothing is."""
    wrong = []
    merit = lambda row: max(row["cert.gap"], row["A^Tx+b"], row["c+Ay-s"])
    same = lambda a, b: abs(a - b) <= 0.11 * max(abs(a), abs(b))   # (numbers printed with two digits)
    for (name, rows, kept), (after, first, _) in zip(tables, tables[1:]):
        k = len(rows) - 1 if kept is None else kept
        if not first or not 0 <= k < len(rows):
            wrong.append(f"[{name}] has no iteration {k}, or [{after}] none at all")
        elif kept is not None and any(merit(rows[k]) > 1.11 * merit(row) for row in rows[:-1]):
            wrong.append(f"[{name}] kept iteration {k}, which is not its best")
        elif not all(same(rows[k][c], first[0][c]) for c in ("mu", "cert.gap")):
            wrong.append(f"[{after}] does not start from iteration {k} of [{name}]")
    return wrong


def ladder_and_checker(py):
    """the precision ladder stated by what holds on every path, then
    tools/check_cone.py against the solver (the lists CHECKER_... above)"""
    failed = total = 0

    # Under --gap-rule distance the default ladder does not solve the file with one row at 1e50, and the ladder that its
    # report names does (only the exit status and a ladder after the word --work are read of the report).
    path = write("reader_one_row_at_1e50.cone", ONE_ROW_1E50)
    code, out = solve(path, ["--gap-rule", "distance"])
    named = NAMED_LADDER.findall(out.split("result:")[-1])
    ladder, prec = named[-1] if named else ("", "")
    again = solve(path, ["--gap-rule", "distance", "--work", ladder] + (["--prec", prec] if prec else [])) if named else (None, "")
    failed += report(code == 1 and bool(named) and solved(*again, 3.0), "reader: the ladder that the report names",
                     f"exit {code} with the default ladder; the report names '{ladder}'; with it exit {again[0]}   expected 1, a ladder, then 0 and the bound 3",
                     out + again[1])
    total += 1
    # Under --gap-rule distance, on both routes: the iterate that double-double hands to the next entry (handed_on), and
    # the gap of 1e-25 reached by that entry.  Under the default rule double-double reaches it by itself (after the loop).
    path = write("reader_best_iterate.cone", BEST_ITERATE[2])
    for route in ("gs", "fast"):
        code, out = run([SCONE, "--cone", path, "--threads", "2"] + TEST_ARGS + ["--gap-rule", "distance", "--gap", "1e-25", "--ortho", route])
        tables = iteration_tables(out)
        wrong = handed_on(tables)
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        close = m is not None and abs(Decimal(m.group(1)) - Decimal(BEST_ITERATE_OPTIMUM)) <= Decimal("1e-24")
        ends = [f"[{t[0]}] ends at iteration {len(t[1]) - 1}" + (f" and keeps {t[2]}" if t[2] is not None else "") for t in tables[:-1]]
        ok = solved(code, out, BEST_ITERATE[1]) and close and len(tables) >= 2 and not wrong
        failed += report(ok, "reader: the iterate that a rung hands on, --ortho " + route,
                         f"exit {code}; {'; '.join(ends) or 'one entry only'}; {'; '.join(wrong) or 'the next entry starts from that iterate'}", out)
        total += 1
    code, out = solve(path, ["--gap", "1e-25"])
    m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
    close = m is not None and abs(Decimal(m.group(1)) - Decimal(BEST_ITERATE_OPTIMUM)) <= Decimal("1e-24")
    failed += report(solved(code, out, BEST_ITERATE[1]) and close and "certified at high precision" in out, "certificate: the gap of 1e-25 of that file under the default rule",
                     f"exit {code}   expected 0, the bound right to 1e-24, certified", out)
    total += 1
    if not py:
        return failed, total

    # ---- tools/check_cone.py and the solver ----
    for name, text, y, want in CHECKER_SAME_VERDICT:
        path = write("reader_same_" + name + ".cone", text)
        ypath = write_y("reader_same_" + name + ".y.txt", y)
        code, out = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"] + TEST_ARGS)
        first = out.split("  native cone problem")[0]   # the final check; what follows is the solver's view of the same y
        feas = re.search(r"(\d+) of (\d+) constraints violated", first)
        und = re.search(r"(\d+) undecided", first)
        solver = (int(feas.group(1)) if feas else -1, int(und.group(1)) if und else 0)
        ccode, cout = check(py, [], path, ypath)
        feas = re.search(r"constraints violated\s+= (\d+) of", cout)
        und = re.search(r"undecided at \d+ bits\s+= (\d+)", cout)
        checker = (int(feas.group(1)) if feas else -1, int(und.group(1)) if und else 0)
        ok = solver == want and checker == want and ccode == (1 if want[0] else 3 if want[1] else 0)
        failed += report(ok, "reader: solver and checker, " + name, f"violated, undecided: solver {solver}, checker {checker} (exit {ccode})   expected {want} from both",
                         first + cout)
        total += 1

    for name, data, entries, want in CHECKER_REFUSED:
        path = write("reader_both_" + name + ".cone", data)
        ypath = write_y("reader_both_y%d.txt" % entries, ["0.25"] * entries)
        code, out = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"] + TEST_ARGS)
        ccode, cout = check(py, [], path, ypath)
        ok = code == 1 and ccode == 2 and want in out and want in cout and "Traceback" not in cout
        failed += report(ok, "reader: refused by solver and checker, " + name, f"exits {code}, {ccode}   expected 1, 2 and '{want[:70]}' from both", out + cout)
        total += 1

    for name, text, y, opts, want_code, want_texts in CHECKER_CHECKS:
        path = write("reader_check2_" + name + ".cone", text)
        ypath = write_y("reader_check2_" + name + ".y.txt", y)
        code, out = check(py, opts, path, ypath)
        # ("undecided" may be said only by a case that waits for it)
        ok = code == want_code and all(t in out for t in want_texts) and (want_code == 3 or "undecided" not in out)
        failed += report(ok, "reader: checker, " + name, f"exit {code}   expected {want_code} and {want_texts}", out)
        total += 1
    # with the precision set by hand below what the y calls for, the report names the bits that decide, and they do
    path, ypath = os.path.join(OUT, "reader_check2_equality_at_616_digits.cone"), os.path.join(OUT, "reader_check2_equality_at_616_digits.y.txt")
    code, out = check(py, ["--bits", "1000"], path, ypath)
    m = re.search(r"--bits (\d+) decides", out)
    again = check(py, ["--bits", m.group(1)], path, ypath) if m else (None, "")
    ok = code == 3 and "equalities not satisfied  = 0 of 1, 1 undecided" in out and m is not None and again[0] == 0 and "undecided" not in again[1]
    failed += report(ok, "reader: checker, the bits that decide an equality", f"exit {code} with --bits 1000, then with the --bits of the message ({m.group(1) if m else 'none'})"
                     f" exit {again[0]}   expected 3, then 0", out + again[1])
    total += 1

    # A solution that the solver calls verified, checked by tools/check_cone.py: the y.txt of the solve, with the lines
    # that the report names for --boundary.  name, problem, options, the lines that the report must name (None: any).
    def confirmed(path, opts, outdir):
        code, out = solve(path, opts, out=outdir)
        lines = boundary_lines(out)
        ccode, cout = check(py, lines, path, os.path.join(outdir, "y.txt")) if code == 0 else (None, "")
        return code == 0 and ccode == 0 and "undecided" not in cout, lines, f"solver exit {code}, checker exit {ccode}", out + cout
    for name, text, opts, want_lines in (
            # y1 = y2 makes the record of line 6 an exact zero for the solver, which names it for the checker (--ortho gs:
            # on the other route the y of this small problem is a short binary number, exact in decimal as well)
            ("inequality_that_repeats_an_equality", VAR_A, ["--ortho", "gs"], "6"),
            ("inequality_that_repeats_an_equality_any_route", VAR_A, [], "6"),
            # fourteen such records, thirteen of them on consecutive lines: the list of the report is whole and writes a
            # run of lines as a range, which the checker takes
            ("fourteen_inequalities_that_repeat_an_equality", VAR_A + "L 0 1 -1\n" * 12 + "L 5 -1 0\nL 0 2 -2\n", ["--ortho", "gs"], "6-18,20"),
            ("zero_diagonal_next_to_a_sum", ZERO_DIAGONAL, ["--ortho", "gs"], "5"),
            ("zero_diagonal_next_to_a_sum_hermitian", ZERO_DIAGONAL_H, ["--ortho", "gs"], "5"),
            # three equalities at --prec 2048: the y has 616 digits
            ("three_equalities_at_2048_bits", [t for t in TOYS if t[0] == "equality_residue_is_no_pivot"][0][2], ["--prec", "2048"], None),
            ("threshold_disc_at_1e-30000", THRESHOLD_30000, [], None)):
        path = write("reader_solution_" + name + ".cone", text)
        ok, lines, what, out = confirmed(path, opts, os.path.join(OUT, "reader_solution_" + name))
        failed += report(ok and (want_lines is None or lines == ["--boundary", want_lines]), "reader: a solution and the checker, " + name,
                         f"{what}; lines named for --boundary: {lines[1] if lines else 'none'}   expected 0, 0" + (f" and {want_lines}" if want_lines else ""), out)
        total += 1
    # The same for every problem that the lists TOYS and READER_SOLVED solve, each with its options: one case, which
    # names the problems whose solution the checker does not confirm.
    left, count = [], 0
    for name, text, opts in [(t[0], t[2] if t[2] is not None else EXACT[t[0]][1], t[3] if len(t) > 3 else []) for t in TOYS] + \
                            [("reader_" + t[0], t[2], t[3]) for t in READER_SOLVED]:
        ok, lines, what, out = confirmed(write(name + ".cone", text), opts, os.path.join(OUT, name))   # (the file and the directory of the case itself)
        count += 1
        if not ok:
            left.append(f"{name} ({what})")
    failed += report(not left, "reader: the checker on every solution of the suite", f"{count} solutions, {len(left)} not confirmed" + (": " + "; ".join(left) if left else ""), "")
    total += 1
    return failed, total


def centring_and_fallback_start():
    """A centring that cannot succeed, and the bound of a path without a centred point.

    The fallback start (the generic start, after a centring that failed) can stop a few units from its origin in a
    feasible set 1eK units long, and that point must not be reported as the optimum (4e-17 for sqrt(3)/2).  The gap
    of such a path does not rest on the distance it travelled: the certificate decides.  And a centring that cannot
    succeed because the feasible set has no interior is not run to its limit at every entry of --work: it is
    stopped, with the lines that can hold only with equality, decided on the fractions of the file.

    Two opposite records are read as the equality they state, so a file with such a pair is solved by the reader,
    and a pair that contradicts itself is reported as infeasible when it is read: seven cases say so, and four
    cases keep the centring tested on what the reader does not take (see "a feasible set without interior"
    below)."""
    failed = total = 0
    # The cases below are stated in the words of the certificate.  What they assert: no wrong bound with exit status 0;
    # a file that is not solved ends with exit status 1 at a feasible point, with the reason.
    certified = "result: optimal to the requested tolerance, certified at high precision"
    no_certificate = "why no certificate"

    def bound_of(out):
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        return float(m.group(1)) if m else float("nan")

    # ---- the bound of a path without a centred point ----
    # The disc y1^2 + y2^2 <= 2 y2 next to y2 <= 0.5 written at 1eK; the maximum of y1 is sqrt(0.75).  Never exit
    # status 0 with another bound; where the file is not solved, y is feasible and the report says why no gap follows.
    exact = math.sqrt(0.75)
    for K in (27, 30, 45, 100, 150):
        path = write("centring_far_row_beside_%d.cone" % K, "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL 0.5e%d 0 -1e%d\n" % (K, K))
        code, out = solve(path, [])
        bound = bound_of(out)
        ok = (solved(code, out, exact) and certified in out) or (code == 1 and no_certificate in out and " 0 of 2 constraints violated" in out and bound <= exact * (1 + 1e-9))
        failed += report(ok, "centring: the fallback start next to a row at 1e%d" % K,
                         f"exit {code}, bound {bound:.6g}   expected the optimum {exact:.12g} with exit 0, or exit 1 at a feasible point with the reason", out)
        total += 1
    # The same disc with y2 <= 1.5 at 1eK and the objective y2: the optimum, 1.5, lies 1.5eK units from where the
    # fallback start begins, and is found and certified.
    for K in (60, 100, 150):
        path = write("centring_far_row_active_%d.cone" % K, "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e%d 0 -1e%d\n" % (K, K))
        code, out = solve(path, [])
        failed += report(solved(code, out, 1.5) and certified in out, "centring: an optimum 1.5e%d units from the fallback start" % K,
                         f"exit {code}, bound {bound_of(out):.14g}   expected 0, 1.5, and the certificate", out)
        total += 1
    # The feasible set does not end along y3, which the objective ignores: no multipliers inside the cone satisfy their
    # equation, and the run ends with exit status 1 at a feasible point whose bound is the optimum, with the reason.
    path = write("centring_a_direction_without_end_that_the_objective_ignores.cone", "scone-cone-problem 3\nn 3\nobjective 0 0 1 0\nD 1 0 0 1 0 0 1 0 0\nL 100 0 0 -1\n")
    code, out = solve(path, [])
    ok = (code == 1 and abs(bound_of(out) - 1.0) <= 1e-9 and bound_of(out) <= 1.0 + 1e-30 and " 0 of 2 constraints violated" in out and no_certificate in out
          and "a direction of the feasible set along which the objective does not" in out and "result: optimal" not in out)
    failed += report(ok, "centring: a direction without end that the objective ignores",
                     f"exit {code}, bound {bound_of(out):.14g}   expected 1 at a feasible point with the bound 1, and the reason", out)
    total += 1
    for name, text, opts, want, texts in (
            # an optimum that is not unique (y2 is free between two rows that are not active): solved, by multipliers that
            # the certificate has corrected
            ("an optimum that is not unique", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 0.3 0.4 -0.2 0.5\nL 1e10 -1e10 0e10\nL 1e10 0e10 -1e10\n"
             "L 1e10 1e10 0e10\nL 1e10 0e10 1e10\n", WEIGHTS_OFF, 1.0, [certified, "corrected for what these miss of their equation"]),
            ("no objective", "scone-cone-problem 3\nn 1\nobjective .701 .0\nL -0.508 0.180\n", [], 0.701,
             [certified + ": the objective does not depend on y, and y satisfies every constraint", "no multipliers are needed"]),
            ("the generic start asked for", "scone-cone-problem 3\nn 1\nobjective 0 1\nL 0 1\nL 1.5e13 -1e13\n", ["--no-center"], 1.5, [certified]),
            # a path from a centred point: the certificate under the default rule, and the estimate under --gap-rule distance
            ("a centred path under the default rule", DISC.decode(), [], S2, [certified, "certificate at 768 bits: eta = "]),
            ("a centred path keeps its estimate", DISC.decode(), ["--gap-rule", "distance"], S2, ["(twice its distance from the centred point)", "ESTIMATE of --gap-rule distance"])):
        path = write("centring_%s.cone" % name.replace(" ", "_"), text)
        code, out = solve(path, opts)
        ok = solved(code, out, want) and all(t in out for t in texts)
        failed += report(ok, "centring: " + name, f"exit {code}, bound {bound_of(out):.14g}   expected 0, {want:.14g} and {texts}", out)
        total += 1
    # a file of the shape of the benchmark files: the generic start reaches the bound of the centred path
    path = write("centring_benchmark_like.cone", scales_benchmark_like())
    code, out = solve(path, [])
    code2, out2 = solve(path, ["--no-center"])
    same = abs(bound_of(out) - bound_of(out2)) <= 1e-10 * max(1.0, abs(bound_of(out)))
    ok = code == 0 and code2 == 0 and same and certified in out and certified in out2 and " undecided " not in out + out2
    failed += report(ok, "centring: a benchmark-like file from the generic start", f"exits {code}, {code2}; bounds {bound_of(out):.14g}, {bound_of(out2):.14g}"
                     "   expected 0, 0 and the same bound, both with the certificate", out + out2)
    total += 1
    # A supremum that is not attained (-y1 over y1 y2 >= 1): the iterates run off along y2, and no gap is claimed.
    path = write("centring_supremum_not_attained.cone", "scone-cone-problem 3\nn 2\nobjective 0 -1 0\nP 2\n0 1 0\n1 0 0\n0 0 1\n")
    code, out = solve(path, [])
    bound = bound_of(out)
    ok = code == 1 and -1e-9 <= bound <= 0 and no_certificate in out and "result: optimal" not in out
    failed += report(ok, "centring: a supremum that is not attained", f"exit {code}, bound {bound:.3g}   expected 1, a bound just below the supremum 0, and the reason", out)
    total += 1

    # ---- a feasible set without interior ----
    disc = "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n"
    like = scales_benchmark_like()   # 12 unknowns, 70 records: rows added to it stand from line 74 on
    row = "0.31 -0.72 0.25 0.11 -0.43 0.58 -0.09 0.66 -0.37 0.21 0.05 -0.5"
    row2 = "-0.12 0.4 0.33 -0.61 0.07 0.19 -0.28 0.5 0.14 -0.45 0.36 0.02"
    minus = lambda t: t[1:] if t.startswith("-") else "-" + t
    # Files that state their equalities by two opposite records, which the reader takes for the equality they state: no
    # centring is stopped, and the file is solved (optimum None: no closed form, and the final check alone).
    for name, text, lines, want in (
            ("two opposite rows", disc + "L 0 1 -1\nL 0 -1 1\n", "lines 5 and 6", S2),
            ("two rows opposite up to a factor", disc + "L 0 1 -1\nL 0 -3 3\n", "lines 5 and 6", S2),
            # (y1 + 2 y2 = 0 on the unit disc: the maximum of y1 + y2 is 1 / sqrt 5)
            ("two rows opposite in the numbers as printed", disc + "L 0 0.333333333333 0.666666666666\nL 0 -1 -2\n", "lines 5 and 6", 1 / math.sqrt(5)),
            # (y1 = y2 = y3 = 0 and |y4| <= 1: the maximum of y1 + y4 is 1)
            ("two opposite matrix blocks", "scone-cone-problem 3\nn 4\nobjective 0 1 0 0 1\nD 1 0 0 0 0 0 0 0 0 1 0\n"
             "P 2\n0 1 0 0 0\n0 0 1 0 0\n0 0 0 1 0\nP 2\n0 -1 0 0 0\n0 0 -1 0 0\n0 0 0 -1 0\n", "lines 5 and 9", 1.0),
            # (all five variables equal, t: |t + i t| <= 1, and the maximum of 5 t is 5 / sqrt 2)
            ("four pairs of opposite rows", "scone-cone-problem 3\nn 5\nobjective 0 1 1 1 1 1\nD 1 0 0 1 0 0 1 0 0 0 0 0 0\nD 1 0 0 0 0 0 0 1 0 0 1 0 0\n"
             "D 1 0 0 0 0 0 0 0 0 0 0 1 0\n" + "".join("L 0 %s\nL 0 %s\n" % (" ".join("1" if k == i else "-1" if k == i + 1 else "0" for k in range(5)),
                                                                        " ".join("-1" if k == i else "1" if k == i + 1 else "0" for k in range(5))) for i in range(4)),
             "lines 7 and 8, 9 and 10, 11 and 12, 13 and 14", 5 / math.sqrt(2)),
            ("two opposite rows among seventy records", like + "L 0 " + row + "\nL 0 " + " ".join(minus(t) for t in row.split()) + "\n",
             "lines 74 and 75", None)):
        path = write("centring_%s.cone" % name.replace(" ", "_"), text)
        code, out = solve(path, [])
        ok = (code == 0 and "read as" in out and lines in out and "the centring was stopped" not in out and "can hold only with equality" not in out
              and (solved(code, out, want) if want is not None else (re.search(r" 0 of \d+ constraints violated", out) is not None and " undecided " not in out)))
        failed += report(ok, "centring: no interior, " + name + ", taken by the reader",
                         f"exit {code}   expected 0: the pair is read as an equality ('{lines}'), the file is solved and no centring is stopped", out)
        total += 1
    # What the reader does not take for equalities, and the centring stops: six files, among them a matrix
    # record, several combinations, many records.
    for name, text, lines, texts in (
            ("three rows whose sum vanishes", "scone-cone-problem 3\nn 3\nobjective 0 1 1 1\nD 1 0 0 1 0 0 1 0 0\nD 2 0 0 0 0 0 0 1 0\n"
             "L 0.3 1 -1 0\nL 0.2 0 1 -1\nL -0.5 -1 0 1\n", "Lines 6-8", []),
            ("a disc that touches a half plane", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 1 0 0 1 0 0 1\nL -1 1 0\n", "Lines 4 and 5", []),
            ("two rows opposite on an equality", "scone-cone-problem 3\nn 3\nobjective 0 1 1 0\nD 1 0 0 1 0 0 1 0 0\nE 0 1 0 -1\nL 0 1 -1 0\nL 0 0 1 -1\n",
             "Lines 6 and 7", ["that satisfies the equalities of the file (line 5)"]),
            # M >= 0 and -(J M J) >= 0, J exchanging the two indices of the matrix: M = 0, and not a pair for the reader,
            # which compares two matrix records entry by entry
            ("two opposite matrix blocks, the indices of one exchanged", "scone-cone-problem 3\nn 4\nobjective 0 1 0 0 1\nD 1 0 0 0 0 0 0 0 0 1 0\n"
             "P 2\n0 1 0 0 0\n0 0 1 0 0\n0 0 0 1 0\nP 2\n0 0 0 -1 0\n0 0 -1 0 0\n0 -1 0 0 0\n", "Lines 5 and 9", ["there are 2 separate combinations of this kind"]),
            # twice three rows whose sum vanishes: y1 = y2 = y3 and y4 = y5 = y3
            ("two triples of rows whose sums vanish", "scone-cone-problem 3\nn 5\nobjective 0 1 1 1 1 1\nD 1 0 0 1 0 0 1 0 0 0 0 0 0\nD 1 0 0 0 0 0 0 1 0 0 1 0 0\n"
             "D 1 0 0 0 0 0 0 0 0 0 0 1 0\nL 0 1 -1 0 0 0\nL 0 0 1 -1 0 0\nL 0 -1 0 1 0 0\nL 0 0 0 0 1 -1\nL 0 0 0 -2 0 2\nL 0 0 0 2 -1 -1\n",
             "Lines 7-12", ["there are 2 separate combinations of this kind"]),
            # three rows whose sum vanishes, after seventy records
            ("three rows whose sum vanishes among seventy records", like + "L 0 " + row + "\nL 0 " + row2 + "\nL 0 " +
             " ".join(str(-(Decimal(a) + Decimal(b))) for a, b in zip(row.split(), row2.split())) + "\n", "Lines 74-76", [])):
        path = write("centring_%s.cone" % name.replace(" ", "_").replace(",", ""), text)
        code, out = solve(path, [])
        # (the generic start is then tried; it ends within rounding of the feasible set, on either side of it, exit status 1)
        ok = (code == 1 and "the centring was stopped" in out and lines + " of the file can hold only with equality" in out
              and all(t in out for t in texts) and "] the centring failed" not in out and out.count("the centring was stopped") == 1
              and "constraints violated" in out)
        failed += report(ok, "centring: no interior, " + name,
                         f"exit {code}   expected 1, the centring stopped once and not tried again, and '{lines}'", out)
        total += 1
    # What is not such a set: a slab 1e-20 or 1e-34 wide, rows opposite only to the 34 digits printed, rows that contradict
    # each other, a record of which the reader has removed a direction.  want: the optimum (exit status 0), the exit status
    # of a run that does not solve the file, or a pair of the two (either).
    for name, text, want, texts in (
            ("a slab 1e-20 wide", disc + "L 0 1 -1\nL 1e-20 -1 1\n", S2, ["[dd] centred on the path"]),
            ("a slab 1e-34 wide", disc + "L 0 1 -1\nL 1e-34 -1 1\n", S2, ["[mp192/dd] centred on the path"]),
            # (A wedge about 1e-34 wide whose optimum, 0, is at its apex.  Whether 192 bits centre it depends on the last
            # bits of the arithmetic: exit status 0 with the optimum 0, or exit status 1, and no claim of equality.)
            ("rows opposite to 34 digits only", disc + "L 0 0.3333333333333333333333333333333333 0.6666666666666666666666666666666667\nL 0 -1 -2\n", (0.0, 1), []),
            # (the reader sees on the numbers of the file that the two rows cannot both hold, and the run ends at
            # once as infeasible, exit status 3)
            ("two rows that contradict each other", disc + "L -0.1 1 -1\nL 0 -1 1\n", 3,
             ["line 5: this inequality and the one of line 6 cannot both hold", "the problem is infeasible"]),
            # three rows whose sum is -0.1: no y satisfies them, the reader has no rule for three, and the centring must not
            # take them for constraints that hold with equality
            ("three rows that contradict each other", "scone-cone-problem 3\nn 3\nobjective 0 1 1 1\nD 1 0 0 1 0 0 1 0 0\nD 2 0 0 0 0 0 0 1 0\n"
             "L 0.3 1 -1 0\nL 0.2 0 1 -1\nL -0.6 -1 0 1\n", 1, []),
            # [[y2, 0], [0, 0]] vanishes on its second index for every y, and the reader keeps y2 >= 0 of it: one side of a
            # slab 1e-30 wide.  The record as the file has it "holds only with equality", on the index that was removed.
            ("a padded block that is one side of a slab", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nP 2\n0 0 1\n0 0 0\n0 0 0\nL 1e-30 0 -1\n",
             1.0, ["[dd] centred on the path"])):
        path = write("centring_%s.cone" % name.replace(" ", "_"), text)
        code, out = solve(path, WEIGHTS_OFF)
        ok = (("no interior" not in out and "can hold only with equality" not in out and all(t in out for t in texts))
              and (solved(code, out, want) if isinstance(want, float) else (solved(code, out, want[0]) or code == want[1]) if isinstance(want, tuple)
                   else code == want))
        failed += report(ok, "centring: not without interior, " + name,
                         f"exit {code}   expected {'0 and the optimum' if isinstance(want, float) else want}, and no such claim", out)
        total += 1
    # The iteration limit, reached with every digit the centring needed: not tried again at the next entry (where the
    # digits are missing it is: centring_at_the_next_precision).
    path = write("centring_limit.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL 0.5e30 0 -1e30\n")
    code, out = solve(path, WEIGHTS_OFF)
    ok = "[dd] the centring did not arrive within its 200 iterations" in out and "not for lack of digits" in out and "[mp192/dd] the centring" not in out
    failed += report(ok, "centring: the iteration limit of the centring is not repeated", f"exit {code}   expected one centring, stopped at its limit", out)
    total += 1
    return failed, total


# ---- the gap without a distance (--gap-rule metric, the default rule) ----
# The disc y1^2 + y2^2 <= 2 y2 cut by y2 <= 0.5, the second row written at 1eK: the maximum of y1 is sqrt(0.75), and in
# the solver's variables the feasible set is 0.5eK long.
STOPPING_SIDE = "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL 0.5e%d 0 -1e%d\n"
# The same disc in (y1, y2) and y3 >= 1, objective y1 - y3 + 3: the feasible set is unbounded along y3, where the
# objective gets worse; the maximum is 1 - 1 + 3 = 3.
STOPPING_UNBOUNDED = "scone-cone-problem 3\nn 3\nobjective 3 1 0 -1\nU 1 0 0 1 0 0\nL -1 0 0 1\n"
# y1 <= 1 and y2 >= 0, objective y1: the maximum, 1, is attained on a half line along y2, and no multipliers strictly
# inside the cone satisfy their equation.
STOPPING_FLAT = "scone-cone-problem 3\nn 2\nobjective 0 1 0\nL 1 -1 0\nL 0 0 1\n"
# name, exact optimum as a decimal number of 50 digits (or a formula of Decimal), problem
STOPPING_SQRT2 = Decimal(2).sqrt(__import__("decimal").Context(prec=50))
STOPPING_KNOWN = [
    # max y1 + y2 on the unit disc
    ("disc", STOPPING_SQRT2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n"),
    # |1 + i (y1 + i y2)| <= 1, max y1 + y2 = 1 + sqrt 2
    ("unitarity", 1 + STOPPING_SQRT2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nU 1 0 0 1\n"),
    # 0 <= y1 <= 2, 0 <= y2 <= 1, max y1 + y2
    ("linear_rows", Decimal(3), "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2 -1 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n"),
    # [[1, w], [conj w, 1]] >= 0 with w = y1 + i y2, max y1 + y2
    ("hermitian_2x2", STOPPING_SQRT2, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nH 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0 0 0 0 0\n"),
    # [[1, i y, 0], [-i y, 1, i y], [0, -i y, 1]] >= 0: eigenvalues 1, 1 +- sqrt(2) y; max y
    ("hermitian_3x3", 1 / STOPPING_SQRT2, "scone-cone-problem 3\nn 1\nobjective 0 1\nH 3\n1 0 0 0\n0 0 0 1\n1 0 0 0\n0 0 0 0\n0 0 0 1\n1 0 0 0\n"),
    # the same matrix, real symmetric
    ("symmetric_3x3", 1 / STOPPING_SQRT2, "scone-cone-problem 3\nn 1\nobjective 0 1\nP 3\n1 0\n0 1\n1 0\n0 0\n0 1\n1 0\n"),
    # |y1 + i y2| <= 2 with the equality y1 = 1.2: max y2 = 1.6
    ("disc_with_an_equality", Decimal("1.6"), "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 2 0 0 1 0 0 1\nE -1.2 1 0\n"),
    # the feasible set unbounded where the objective gets worse (above)
    ("unbounded_where_the_objective_worsens", Decimal(3), STOPPING_UNBOUNDED),
    # the far row of the first family at 1e30
    ("far_row_at_1e30", Decimal("0.75").sqrt(__import__("decimal").Context(prec=50)), STOPPING_SIDE % (30, 30)),
]


def gap_rule_metric():
    """--gap-rule metric: the residual of the multiplier equation is measured in the metric of the multipliers (rho), no
    distance to the optimum is estimated, and the final report rests on multipliers corrected at --prec bits.  What is
    asserted: no wrong bound with exit status 0 on the family that the rule "distance" got wrong; the bound of the report
    brackets the exact optimum and is not loose; Hermitian blocks, an equality, an unbounded direction; what the rule
    cannot do (a direction along which the objective is constant) ends with exit status 1; the judge is the evaluation
    at --prec bits, also when the test of the iteration is switched off; and --gap-rule distance is the solver as it was.
    Every case names its rule, whatever SCONE_TEST_ARGS says."""
    failed = total = 0
    metric = ["--gap-rule", "metric"]
    within = "certified at high precision: no point that satisfies the constraints has an objective above the upper bound"
    number = lambda label, out: (lambda m: Decimal(m.group(1)) if m else None)(re.search(label + r"\s+=\s+(\S+)", out))

    # ---- STOPPING_SIDE: solved, or not, and never a wrong bound ----
    exact = math.sqrt(0.75)
    for K, must_solve in ((27, False), (30, True), (40, False), (100, False), (154, False)):
        code, out = solve(write("stopping_far_row_at_1e%d.cone" % K, STOPPING_SIDE % (K, K)), metric)
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        right = solved(code, out, exact) and within in out
        ok = right if must_solve else (code != 0 or right)
        failed += report(ok, "stopping rule: a far row at 1e%d, rule metric" % K,
                         f"exit {code}, bound {float(m.group(1)) if m else float('nan'):.12g}   expected " +
                         ("0 and sqrt(0.75), certified" if must_solve else "sqrt(0.75) if the exit status is 0"), out)
        total += 1

    # ---- problems with a known optimum: the report brackets it, and its gap is not loose ----
    # (--gap 1e-9, so that the distance of the bound from the optimum is far above the rounding of the comparison)
    for name, optimum, text in STOPPING_KNOWN:
        code, out = solve(write("stopping_known_" + name + ".cone", text), metric + ["--gap", "1e-9"])
        lower, upper = number(r"bound: b\.y", out), number(r"upper bound on the optimum", out)
        ok, what = False, f"exit {code}"
        if code == 0 and lower is not None and upper is not None and "certified at high precision" in out and "the gap is an estimate" not in out:
            true_gap, certified_gap = optimum - lower, upper - lower
            ratio = float(certified_gap / true_gap) if true_gap > 0 else float("inf")
            # the bound holds on both sides (to the 40 digits of the report), and the certified gap is within a factor 20
            # of the true one
            ok = lower <= optimum + Decimal("1e-38") and optimum <= upper + Decimal("1e-38") and ratio <= 20.0
            what = f"exit 0; optimum - bound {float(true_gap):.3e}, upper bound - bound {float(certified_gap):.3e}, ratio {ratio:.2f}"
        failed += report(ok, "stopping rule: the certified gap of " + name, what + "   expected: bound <= optimum <= upper bound, ratio at most 20", out)
        total += 1

    # ---- a direction of the feasible set along which the objective is constant: no certificate, and no wrong answer ----
    code, out = solve(write("stopping_flat_direction.cone", STOPPING_FLAT), metric)
    m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
    ok = code == 1 and m is not None and float(m.group(1)) <= 1.0 + 1e-10 and "certified" not in out
    failed += report(ok, "stopping rule: an unbounded direction along which the objective is constant",
                     f"exit {code}, bound {float(m.group(1)) if m else float('nan'):.12g}   expected 1 and a bound that is not above 1", out)
    total += 1

    # ---- an objective that does not depend on y, on a feasible set that is unbounded (y1 >= 2.82...) ----
    # every feasible point is optimal, with multipliers that are zero: the rule must not wait for a rho below 1, which
    # no multipliers inside the cone have here
    code, out = solve(write("stopping_constant_objective.cone", "scone-cone-problem 3\nn 1\nobjective 0.701 0\nL -0.508 0.180\n"), metric)
    ok = (solved(code, out, 0.701) and "result: optimal to the requested tolerance, certified at high precision: the objective does not depend on y" in out
          and "every point that satisfies the constraints is optimal" in out)
    failed += report(ok, "stopping rule: an objective that does not depend on y", f"exit {code}   expected 0, the constant 0.701, certified", out)
    total += 1

    # ---- an objective that grows without bound: y1 <= 0, maximise -0.67 y1 ----
    # The iterates run out along the feasible set, and the gap is relative to the size of the objective.
    code, out = solve(write("stopping_unbounded_objective.cone", "scone-cone-problem 3\nn 1\nobjective -0.765 -0.670\nP 1\n0. -0.452\n"), metric)
    failed += report(code == 1 and "result: optimal" not in out, "stopping rule: an objective that grows without bound",
                     f"exit {code}   expected 1, and no result that says optimal", out)
    total += 1

    # ---- the judge is the evaluation at --prec bits ----
    # With the test of the iteration switched off (SCONE_GAP_RHO: every rho is accepted) the certificate at --prec bits
    # refuses the point and sends it on: the run never ends with exit status 0 and the wrong bound.
    code, out = solve(write("stopping_far_row_at_1e30.cone", STOPPING_SIDE % (30, 30)), metric + WEIGHTS_OFF, env={"SCONE_GAP_RHO": "1e300"})
    sent_on = "the certificate at 768 bits refuses this point: eta = " in out
    ok = sent_on and (code != 0 or solved(code, out, exact)) and "developer settings are in force" in out
    failed += report(ok, "stopping rule: a point accepted by the iteration alone is judged at --prec bits",
                     f"exit {code}; refused by the certificate: {sent_on}   expected: refused, and sqrt(0.75) if the exit status is 0", out)
    total += 1

    # ---- --feas has no part under the rule metric ----
    disc = write("stopping_disc.cone", STOPPING_KNOWN[0][2])
    code, out = solve(disc, metric + ["--feas", "1e-60", "--work", "dd"])
    failed += report(solved(code, out, S2) and "--feas" not in out.split("result:")[-1], "stopping rule: --feas is not used by the rule metric",
                     f"exit {code}   expected 0 and sqrt 2 with --feas 1e-60, which double-double cannot reach", out)
    total += 1

    # ---- at --prec 160 the certificate, which claims no distance, is evaluated as at any other precision, and holds ----
    code, out = solve(disc, metric + ["--prec", "160", "--work", "dd,mp128/dd"])
    failed += report(solved(code, out, S2) and "certificate at 160 bits: eta = " in out and within in out, "stopping rule: a --prec too low for the certificate",
                     f"exit {code} at --prec 160   expected 0 and sqrt 2, certified at 160 bits (the certificate claims no distance any more)", out)
    total += 1

    # ---- the rule distance is an estimate, and not the default ----
    # under the option the report has the wording of the estimate and calls it one; without it the certificate decides
    wording, default = True, True
    for name, optimum, text in STOPPING_KNOWN[:4]:
        path = write("stopping_known_" + name + ".cone", text)
        code, out = solve(path, ["--gap-rule", "distance"])
        wording = (wording and code == 0 and "ESTIMATE of --gap-rule distance" in out and "NOT a certificate" in out and "is an estimate and not a certificate" in out
                   and "within --feas" in out and "certificate at" not in out)
        if "--gap-rule" not in TEST_ARGS:
            code1, out1 = solve(path, [])
            default = default and code1 == 0 and "certificate at 768 bits: eta = " in out1 and "ESTIMATE" not in out1 and "--feas" not in out1.split("result:")[-1]
    failed += report(wording and default, "stopping rule: --gap-rule distance is the estimate as it was, and not the default",
                     f"wording of the estimate under the option: {wording}; the certificate without it: {default}", "")
    total += 1
    code, out = run([SCONE, "--cone", disc, "--threads", "2"] + TEST_ARGS + metric)
    code1, out1 = run([SCONE, "--cone", disc, "--threads", "2"] + TEST_ARGS + ["--gap-rule", "distance"])
    tables, tables1 = iteration_tables(out), iteration_tables(out1)
    ok = (code == 0 and code1 == 0 and bool(tables) and bool(tables1) and all("rho" in row for row in tables[-1][1]) and bool(tables[-1][1])
          and not any("rho" in row for row in tables1[-1][1]) and tables[-1][1][-1]["rho"] <= 0.5)
    failed += report(ok, "stopping rule: the iteration table shows rho under the rule metric only", f"exits {code}, {code1}", out + out1)
    total += 1

    # ---- the command line ----
    code, out = run([SCONE])
    failed += report(code == 2 and " --gap-rule " in out, "stopping rule: the usage text lists --gap-rule", f"exit {code}", out)
    total += 1
    code, out = solve(disc, ["--gap-rule", "Metric"])
    failed += report(code == 2 and "bad value 'Metric' of --gap-rule (metric, which is also named certificate | distance)" in out, "stopping rule: --gap-rule with another word",
                     f"exit {code}   expected 2 and the two words it takes", out)
    total += 1
    return failed, total


def certificate_decimal(q):
    """the exact decimal string of a fraction whose denominator divides a power of ten"""
    q, k = Fraction(q), 0
    while (q * 10 ** k).denominator != 1:
        k += 1
    num = (q * 10 ** k).numerator
    digits = str(abs(num)).rjust(k + 1, "0")
    return ("-" if num < 0 else "") + (digits[:-k] + "." + digits[-k:] if k else digits)


def certificate_long_rectangle(a, b, K, L):
    """maximise (w + eps u).y over |w.y| <= 1, |u.y| <= 10^L, with w = (a, b), u = (-b, a), eps = 10^-K: a rectangle
    10^L long that is not along the axes, optimum 1 + 10^(L - K) exactly (at w.y = 1, u.y = 10^L)"""
    eps, d = Fraction(1, 10 ** K), certificate_decimal
    return ("scone-cone-problem 3\nn 2\nobjective 0 %s %s\nL 1 %s %s\nL 1 %s %s\nL 1e%d %s %s\nL 1e%d %s %s\n"
            % (d(a - eps * b), d(b + eps * a), d(-a), d(-b), d(a), d(b), L, d(-b), d(a), L, d(b), d(-a)))


def certificate_slope(a, b, K, c3="0", disc=False):
    """maximise (w + eps u).y over |w.y| <= 1 and c3 + u.y >= 0: the objective grows by eps |u|^2 for every unit along u"""
    eps, d = Fraction(1, 10 ** K), certificate_decimal
    return ("scone-cone-problem 3\nn 2\nobjective 0 %s %s\nL 1 %s %s\nL 1 %s %s\nL %s %s %s\n" % (d(a - eps * b), d(b + eps * a), d(-a), d(-b), d(a), d(b), c3, d(-b), d(a))
            + ("U %s 0 %s 0\n" % (d(Fraction(a, 10)), d(Fraction(b, 10))) if disc else ""))


def certificate_offset(m, e):
    """maximise y2 over the disc |y - (K, 0)| <= 1 cut by y1 >= K + 0.6, with K = m 10^e: optimum 0.8 exactly (a
    feasible set far from the origin)"""
    K = m * 10 ** e
    return ("scone-cone-problem 3\nn 2\nobjective 0 0 1\nP 3\n1 0 0\n-%d 1 0\n1 0 0\n0 0 0\n0 0 1\n1 0 0\nP 2\n-%s 1 0\n1 0 0\n1 0 0\n"
            % (K, certificate_decimal(Fraction(K) - Fraction(4, 10))))


def certificate_verdicts():
    """One certificate decides the verdict (src/main.cpp, "the certificate"; docs/CERTIFICATE.md).  A run ends with
    exit status 0 only if y satisfies the file and multipliers inside the cone are exhibited at --prec bits with
    eta = |e| / (sigma lam) <= 1/2; no distance and no size of the feasible set enters.

    The cases are problems on which a rule that estimates a distance gives a wrong verdict, each with the verdict
    that is right: bounded problems that such a rule reports "optimal, certified" with a bound wrong by 2 to 100
    orders of magnitude (long rectangles, with default options); objectives that grow without bound with a small
    slope, under the default options, under --gap-rule distance, and under ladders of three entries; the turned
    disc, the needle and a random needle at --prec 256 to 320; a developer setting that moves the limit of the
    entries to 1 and above; and what the certificate cannot reach by its nature: a direction of the feasible set
    along which the objective is constant, an optimum that is not attained, an optimum on a face that is too long
    for the precision.  Then what an entry of --work hands on, and the line of the report that the paper quotes."""
    failed = total = 0
    certified = "result: optimal to the requested tolerance, certified at high precision"

    def numbers(out):
        out = out[max(out.rfind("\nscone "), 0):]   # the last report, where a second attempt followed the first
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        u = re.search(r"upper bound on the optimum\s+=\s+([-+0-9.eE]+)\s", out)
        return (Decimal(m.group(1)) if m else None), (Decimal(u.group(1)) if u else None)

    def verdict(code, out, optimum):
        """'right': exit 0 and bound <= optimum <= upper bound, the bound within 1e-9; 'none': no exit 0, and no result
        that says optimal; 'WRONG' otherwise.  optimum None: the objective grows without bound, every exit 0 is wrong."""
        if code != 0:
            return "none" if "result: optimal" not in out else "WRONG"
        lower, upper = numbers(out)
        if optimum is None or lower is None or upper is None:
            return "WRONG"
        scale = max(Decimal(1), 2 * abs(optimum))
        return "right" if lower <= optimum + Decimal("1e-30") * scale and upper >= optimum - Decimal("1e-30") * scale and optimum - lower <= Decimal("1e-9") * scale else "WRONG"

    def case(name, text, opts, optimum, want, env=None, texts=()):
        nonlocal failed, total
        code, out = solve(write("certificate_" + re.sub(r"[^A-Za-z0-9]+", "_", name) + ".cone", text), opts, env=env)
        got = verdict(code, out, optimum)
        ok = got in want and all(t in out for t in texts) and (got != "right" or certified in out)
        failed += report(ok, "certificate: " + name, f"exit {code}: {got}   expected {' or '.join(want)}" + (f" and {list(texts)}" if texts else ""), out)
        total += 1
        return code, out

    # ---- bounded, with the optimum 100001, 1e10 or 1e100 far along a long rectangle: never a wrong verdict ----
    for a, b, K, L in ((5, 1, 195, 200), (4, 3, 250, 260), (1, 1, 400, 500), (2, 1, 190, 200)):
        case("a rectangle 1e%d long that is not along the axes, slope 1e-%d (%d, %d)" % (L, K, a, b), certificate_long_rectangle(a, b, K, L), [],
             Decimal(1) + Decimal(10) ** (L - K), ("none", "right"))
    case("the long rectangle at --prec 448", certificate_long_rectangle(5, 1, 130, 140), ["--prec", "448"], Decimal(1) + Decimal(10) ** 10, ("none", "right"))

    # ---- objectives that grow without bound, with a small slope ----
    for K in (20, 100, 250):
        case("an objective that grows with the slope 1e-%d" % K, certificate_slope(1, 1, K), [], None, ("none",))
        case("an objective that grows with the slope 1e-%d, rule distance" % K, certificate_slope(1, 1, K), ["--gap-rule", "distance"], None, ("none",))
    case("an objective that grows with the slope 1e-250, next to a disc", certificate_slope(4, 3, 250, "1", True), [], None, ("none",))
    # ladders of three entries, with the centring and from the generic start
    for work in ("dd,mp192/dd,mp768/dd", "dd,mp192/dd,mp448"):
        case("the slope 1e-300 under --work %s, generic start" % work, certificate_slope(5, 1, 300), ["--work", work, "--no-center"], None, ("none",))
        case("the slope 1e-100 under --work %s, centred" % work, certificate_slope(7, 3, 100, "1"), ["--work", work], None, ("none",))
    # three variables: |(p - q) + i v| <= 1, p + q >= 0, objective (p - q) + 1e-80 (p + q); then with the entries' limit
    # on rho moved by SCONE_GAP_RHO: the limit of the certificate is a constant, and no setting turns its refusal into a verdict
    slow_disc = "scone-cone-problem 3\nn 3\nobjective 0 %s %s 0\nD 1 0 0 1 0 -1 0 0 1\nL 0 1 1 0\n" % (
        certificate_decimal(1 + Fraction(1, 10 ** 80)), certificate_decimal(-1 + Fraction(1, 10 ** 80)))
    case("a slowly growing objective next to a disc", slow_disc, [], None, ("none",))
    for limit in ("1", "1.001", "5", "1e300"):
        case("the same with the entries' limit on rho at %s" % limit, slow_disc, [], None, ("none",), env={"SCONE_GAP_RHO": limit},
             texts=("developer settings are in force",))

    # ---- the turned disc, the needle, a random needle at --prec 256 to 320: never a wrong verdict ----
    # the disc y1^2 + y2^2 <= 2 y2 cut by y2 <= 0.5, in the variables p = y1 + 1e148 y2, q = 1e148 y2 - y1: maximum of y1 = sqrt(0.75)
    turned = "scone-cone-problem 3\nn 2\nobjective 0 0.5 -0.5\nU 0.5 0.5e-148 -0.5 0.5e-148\nL 0.5e148 -0.5 -0.5\n"
    for prec in ("256", "288", "320", "768"):
        case("the turned disc at --prec " + prec, turned, ["--prec", prec], Decimal(3).sqrt() / 2, ("none", "right"))
    # maximise u over w 2e-124 >= u^2, w <= 0.5e124, with u = (y1 - y2) / 2, w = (y1 + y2) / 2: optimum 1
    needle = "scone-cone-problem 3\nn 2\nobjective 0 0.5 -0.5\nP 2\n0 0.5 0.5\n0 0.5 -0.5\n2e-124 0 0\nL 0.5e124 -0.5 -0.5\n"
    for opts in (["--prec", "256"], ["--prec", "280"], ["--prec", "256", "--ortho", "gs"], []):
        case("the needle with " + (" ".join(opts) or "default options"), needle, opts, Decimal(1), ("none", "right"))
    random_needle = "scone-cone-problem 3\nn 2\nobjective 0 0.5 -0.5\nP 2\n0 0.5 0.5\n0 0.5 -0.5\n1.7e-95 0 0\nL 2e99 -0.5 -0.5\n"
    case("a random needle at --prec 256", random_needle, ["--prec", "256"], (Decimal("1.7e-95") * Decimal("2e99")).sqrt(), ("none", "right"))

    # ---- what the certificate cannot reach, by its nature: exit status 1, the right bound, the reason ----
    def refused(name, text, optimum, reason):
        nonlocal failed, total
        code, out = solve(write("certificate_" + re.sub(r"[^A-Za-z0-9]+", "_", name) + ".cone", text), [])
        lower, _ = numbers(out)
        feasible = re.search(r" 0 of \d+ constraints violated", out) is not None and " undecided " not in out
        ok = (code == 1 and "result: optimal" not in out and lower is not None and lower <= optimum + Decimal("1e-30") and optimum - lower <= Decimal("1e-9")
              and feasible and "upper bound on the optimum         = none" in out and "why no certificate" in out and reason in out)
        failed += report(ok, "certificate: " + name, f"exit {code}, bound {lower}   expected 1 at a feasible y with the bound {optimum} to 1e-9, no upper bound, and the reason", out)
        total += 1
    structural = "a direction of the feasible set along which the objective does not\n    change, an optimum that is not attained, or an optimum on a face that is very long"
    # maximise y1 over y1 <= 1, y2 >= 0: the maximum is attained along a half line
    refused("a direction of the feasible set along which the objective is constant", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nL 1 -1 0\nL 0 0 1\n", Decimal(1), structural)
    # maximise -y1 over y1 y2 >= 1 (and 0 <= y3 <= 1): the supremum 0 is not attained
    refused("an optimum that is not attained", "scone-cone-problem 3\nn 3\nobjective 0 -1 0 0\nP 2\n0 1 0 0\n1 0 0 0\n0 0 1 0\nL 0 0 0 1\nL 1 0 0 -1\n", Decimal(0), structural)
    # p, q >= 0 and p + 1e-50 q <= 1 in the variables p = y1 - y2, q = y1 + y2, maximise p: multipliers inside the cone
    # exist, of very different sizes, and the run certifies the optimum 1.
    case("an optimum on a face that is very long, with multipliers of very different sizes",
         "scone-cone-problem 3\nn 2\nobjective 0 1 -1\nL 0 1 -1\nL 0 1 1\nL 1 -%s %s\n" % (
             certificate_decimal(1 + Fraction(1, 10 ** 50)), certificate_decimal(1 - Fraction(1, 10 ** 50))), [], Decimal(1), ("right",))
    # A face 1eK long whose ends balance (0 <= p + q <= 1eK, 0 <= p - q <= 1, maximise p - q: the maximum 1): certified
    # where --prec resolves its multipliers (1e50, 1e150); beyond that (1e250) no wrong verdict.
    for K, want in ((50, ("right",)), (150, ("right",)), (250, ("none", "right"))):
        case("a face 1e%d long whose ends balance" % K, "scone-cone-problem 3\nn 2\nobjective 0 1 -1\nL 1e%d -1 -1\nL 0 1 1\nL 1 -1 1\nL 0 1 -1\n" % K, [], Decimal(1), want)

    # ---- a feasible set far from the origin: the disc |y - (K, 0)| <= 1 cut by y1 >= K + 0.6, maximise y2 (0.8) ----
    # The way to the verdict depends on the last digits of the 192-bit entry; the case asserts what holds on each: the
    # optimum 0.8, certified.
    for m, e in ((3, 18), (1, 20), (1, 43), (1, 44), (3, 45)):
        case("the disc at the distance %de%d from the origin" % (m, e), certificate_offset(m, e), [], Decimal("0.8"), ("right",))

    # ---- what an entry of --work hands on, and the report ----
    # An entry that says "target reached" stops at the point that it offers: the b.y of the report is the b.y of the last
    # row of its table, moved by nothing that shows in the digits of the table, and the y that is written is feasible.
    for name, text in (("disc", DISC.decode()), ("benchmark-like", scales_benchmark_like())):
        code, out = run([SCONE, "--cone", write("certificate_hand_on_%s.cone" % name, text), "--threads", "2"] + TEST_ARGS)
        tables = iteration_tables(out)
        lower, upper = numbers(out)
        last = tables[-1][1][-1]["b.y"] if tables and tables[-1][1] else None
        line = re.search(r"certificate at 768 bits: eta = (\S+) \(limit 0\.5\), lam = (\S+), sigma = (\S+), \|e\| = (\S+), (\d+) correction solves? \(", out)
        ok = (code == 0 and certified in out and "target reached" in out and last is not None and lower is not None
              and abs(float(lower) - last) <= 1e-12 * max(1.0, abs(last)) and line is not None and float(line.group(1)) <= 0.5 and float(line.group(2)) > 0
              and float(line.group(3)) > 0 and upper is not None and upper >= lower and "No distance to the optimum" in out and " 0 of " in out)
        failed += report(ok, "certificate: the point that an entry offers is the point of the report (%s)" % name,
                         f"exit {code}; b.y of the last row {last}, of the report {lower}; the line of the certificate: {line.group(0)[:-2] if line else 'none'}", out)
        total += 1
    code, out = run([SCONE])
    ok = code == 2 and "metric (the default): a certificate at --prec bits" in out and "only with --gap-rule distance" in out and "[metric]" in out
    failed += report(ok, "certificate: the usage text names the default rule and what --feas does", f"exit {code}", out)
    total += 1
    return failed, total


def numbers_of_the_file():
    """The numbers of the file and the numbers that the readers hand on.  The certificate is a statement about the
    problem as the readers hand it on, and the readers do things to the numbers of the file: a line of --objectives
    is reduced through the equalities, an elimination can leave a row with 68 known bits, the block reduction of a
    matrix file can drop an entry.  If these are not counted, a run ends "certified" with a bound that a feasible
    point exceeds.  The readers hand their bounds on (HiProblem::err_row, err_ent, c_err, b_err), and the
    certificate counts them.  Every case here states the verdict that is right: the optimum, or no solution.  Then
    cases on the driver (a path without an anchor, an entry that the driver adds to the default ladder, a
    multiplier of a constraint that is far from active, the result line and the reason of a run without certificate)."""
    failed = total = 0
    certified = "result: optimal to the requested tolerance, certified at high precision"

    def brackets(out):
        """the pairs (bound, upper bound or None) of the objectives of a report, in their order"""
        pairs = []
        for part in re.split(r"\nresult: ", "\n" + out)[1:]:
            m = re.search(r"bound: b\.y\s+=\s+(\S+)", part)
            u = re.search(r"upper bound on the optimum\s+=\s+([-+0-9.eE]+)\s", part)
            pairs.append((part.split("\n")[0], Decimal(m.group(1)) if m else None, Decimal(u.group(1)) if u else None))
        return pairs

    def judge(code, out, optima):
        """per objective: 'right' (a result that says optimal, with bound <= optimum <= upper bound and the bound within 1e-9),
        'none' (no result that says optimal), 'WRONG' (optimal, and the optimum outside); and the exit status must be 0
        exactly when every objective is right.  Of a run with more than one report (a matrix file that the default reads
        over all rows and does not certify is followed by the run under --metric unitarity: "the reports of one run",
        above) these are the verdicts of the last report, which goes with the exit status; and a report before it that
        calls an objective optimal with the optimum outside its bounds adds 'WRONG in an earlier report'."""
        def verdicts(text):
            got = []
            for (line, lower, upper), optimum in zip(brackets(text), optima):
                if not line.startswith("optimal") and "it is the optimum" not in line:
                    got.append("none")
                    continue
                if "it is the optimum" in line:
                    upper = lower
                scale = max(Decimal(1), 2 * abs(optimum))
                fine = (lower is not None and upper is not None and lower <= optimum + Decimal("1e-30") * scale and upper >= optimum - Decimal("1e-30") * scale
                        and optimum - lower <= Decimal("1e-9") * scale)
                got.append("right" if fine else "WRONG")
            return got
        parts = reports_of(out)
        got = verdicts(parts[-1])
        if len(got) != len(optima) or (code == 0) != all(g == "right" for g in got):
            got.append("WRONG exit status %d" % code)
        if any(v == "WRONG" for part in parts[:-1] for v in verdicts(part)):
            got.append("WRONG in an earlier report")
        return got

    def case(name, cmd, optima, want, env=None, texts=(), absent=()):
        nonlocal failed, total
        res = subprocess.run([SCONE] + cmd + ["--quiet", "--threads", "2"] + TEST_ARGS, capture_output=True, env=dict(os.environ, **env) if env else None)
        code, out = res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")
        got = judge(code, out, optima)
        ok = (len(got) == len(want) and all(g in w for g, w in zip(got, want)) and all(t in out for t in texts) and not any(t in out for t in absent))
        failed += report(ok, "file numbers: " + name, f"exit {code}: {', '.join(got)}   expected {want}" + (f" and {list(texts)}" if texts else ""), out)
        total += 1
        return code, out

    R, N = ("right",), ("none",)
    one = lambda k: "1" + "0" * k
    # ---- an objective reduced through the equalities ----
    # E y1 + y2 = 0, 0 <= y2 <= 1, |y3| <= 1: on the feasible set 1e300 y1 + (1e300 + 1e60) y2 + y3 is 1e60 y2 + y3,
    # optimum 1e60 + 1.  Reduced in numbers rounded to 768 bits (1e300 2^-768 is 6e68) the coefficient 1e60 would be lost.
    box = write("file_numbers_box_eq.cone", "scone-cone-problem 3\nn 3\nobjective 0 0 0 1\nE 0 1 1 0\nL 0 0 1 0\nL 1 0 -1 0\nL 1 0 0 -1\nL 1 0 0 1\n")
    # (the numbers of an objective of three variables, the constant first: 0, then 10^k, 10^k + add, 1)
    line = lambda k, add: "0 %s %s 1" % (one(k), str(10 ** k + Fraction(add)) if Fraction(add).denominator == 1 else certificate_decimal(10 ** k + Fraction(add)))
    objs = write("file_numbers_obj_K300.txt", CONE_LIST + "cancel: " + line(300, 10 ** 60) + "\nplain: 0 0 0 1\n")
    case("a line of --objectives whose numbers cancel on the equalities (1e300, 1e60 left)", ["--cone", box, "--objectives", objs],
         [Decimal(10) ** 60 + 1, Decimal(1)], [R, R])
    case("the same at --prec 1100", ["--cone", box, "--objectives", objs, "--prec", "1100"], [Decimal(10) ** 60 + 1, Decimal(1)], [R, R])
    # a coefficient of 41 digits at --prec 128, and one of which less than one bit was known (2.06 left of 1e230)
    case("the same with 100000 left of 1e45, at --prec 128", ["--cone", box, "--objectives", write("file_numbers_obj_K45.txt", CONE_LIST + "cancel: " + line(45, 10 ** 5) + "\n"),
         "--prec", "128", "--work", "dd"], [Decimal(100001)], [R])
    case("the same with 2.06 left of 1e230", ["--cone", box, "--objectives", write("file_numbers_obj_K230.txt", CONE_LIST + "noisy: " + line(230, Fraction(206, 100)) + "\n")],
         [Decimal("3.06")], [R])
    # The same objective in the problem file: right in fractions; with the equalities eliminated in rounded numbers (the
    # developer setting, or a number beyond 1e20000 in another equality) no certificate, and the report says what is missing.
    main_obj = write("file_numbers_box_eq_mainobj.cone", "scone-cone-problem 3\nn 3\nobjective " + line(300, 10 ** 60) + "\nE 0 1 1 0\nL 0 0 1 0\nL 1 0 -1 0\nL 1 0 0 -1\nL 1 0 0 1\n")
    case("the same objective in the problem file, in fractions", ["--cone", main_obj], [Decimal(10) ** 60 + 1], [R])
    case("the same with the equalities eliminated in rounded numbers", ["--cone", main_obj], [Decimal(10) ** 60 + 1], [N], env={"SCONE_EXACT_WORK": "0"},
         texts=("developer settings are in force (environment: SCONE_EXACT_WORK=0)", "what the objective vector can differ by from the objective of the file",
                "A higher --prec holds more of them: --prec"))
    far = write("file_numbers_box_eq_mainobj_rounded.cone", "scone-cone-problem 3\nn 5\nobjective " + line(300, 10 ** 60) + " 0 0\nE 0 1 1 0 0 0\n"
                "E 0 0 0 0 1e25000 -1e25000\nL 0 0 1 0 0 0\nL 1 0 -1 0 0 0\nL 1 0 0 -1 0 0\nL 1 0 0 1 0 0\nL 1 0 0 0 -1 0\nL 1 0 0 0 1 0\n")
    case("the same next to an equality with a number at 1e25000", ["--cone", far], [Decimal(10) ** 60 + 1], [N],
         texts=("the equalities are eliminated in rounded numbers", "what the objective vector can differ by from the objective of the file"))
    # every variable fixed by the equalities: y = (5, 1), and the value of 1e300 y1 - (5e300 - 1e60) y2 is 1e60
    fixed = write("file_numbers_fixed.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nE -5 1 0\nE -1 0 1\nL 0 1 0\n")
    fixed_obj = write("file_numbers_obj_fixed.txt", CONE_LIST + "cancel: 0 %s -%s\n" % (one(300), 5 * 10 ** 300 - 10 ** 60))
    case("the equalities fix every variable, and the objective cancels there", ["--cone", fixed, "--objectives", fixed_obj], [Decimal(10) ** 60], [R])
    case("the same in rounded numbers", ["--cone", fixed, "--objectives", fixed_obj], [Decimal(10) ** 60], [N], env={"SCONE_EXACT_WORK": "0"},
         texts=("NOT known", "known to within"))

    # ---- a row that an elimination leaves with 68 known bits ----
    # maximise y3 - (1 + 4e-23) y2 with E y1 + y2 = 0, k copies of 1 + 1e209 y1 + (1e209 + 1 + 5e-23) y2 - y3 >= 0,
    # 0 <= y2 <= 1e25 and y3 >= -1: on the equality the row says y3 <= 1 + (1 + 5e-23) y2, and the optimum is 101.
    def rowflip(k):
        row = "L 1 %s %s -1\n" % (one(209), certificate_decimal(10 ** 209 + 1 + Fraction(5, 10 ** 23)))
        return "scone-cone-problem 3\nn 3\nobjective 0 0 -%s 1\nE 0 1 1 0\n" % certificate_decimal(1 + Fraction(4, 10 ** 23)) + row * k + "L 0 0 1 0\nL 1e25 0 -1 0\nL 1 0 0 1\n"
    for k in (1, 8, 60):
        case("a row with 68 known bits after the equality, %d cop%s" % (k, "y" if k == 1 else "ies"), ["--cone", write("file_numbers_rowflip_k%d.cone" % k, rowflip(k))],
             [Decimal(101)], [N + R])
    case("the same with sixty copies at --prec 1024", ["--cone", write("file_numbers_rowflip_k60.cone", rowflip(60)), "--prec", "1024"], [Decimal(101)], [R])
    code, out = solve(write("file_numbers_rowflip_k60.cone", rowflip(60)), [])
    ok = code == 1 and "What they miss is what the numbers that the reader hands on can differ from the numbers of the file" in out and "A higher --prec holds more of it: --prec" in out
    failed += report(ok, "file numbers: the report of that run names the reader and a --prec", f"exit {code}", out)
    total += 1

    # ---- matrix files: what the block reduction drops ----
    # [[1 + y1, y1 + 1e-K y2], [., 1 + y1]] >= 0, -2e(K+5) <= y2 <= -1e(K+5), y1 <= 1e6, maximise -y1: optimum -49999.5
    # (|y1 - 1e5| <= 1 + y1 at the upper end of y2).  With K = 80 the reduction takes the entry y1 + 1e-80 y2 for a
    # multiple of y1, and the report says so.
    def rank_file(K):
        pre = '{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": '
        blocks = ['[[[["1"], ["0"], ["1"]], [["1"], ["1e-%d"], ["0"]]], [[["1"], ["1e-%d"], ["0"]], [["1"], ["0"], ["1"]]]]' % (K, K),
                  '[[[["0"], ["1"], ["2e%d"]]]]' % (K + 5), '[[[["0"], ["-1"], ["-1e%d"]]]]' % (K + 5), '[[[["-1"], ["0"], ["1e6"]]]]']
        return '{"objective": ["-1", "0", "0"], "normalization": ["0", "0", "1"], "PositiveMatrixWithPrefactorArray": [' + ", ".join(pre + b + "}" for b in blocks) + "]}\n"
    case("a matrix file whose block reduction drops an entry (1e-80)", ["--pmp", write("file_numbers_rank_eps80.json", rank_file(80))], [Decimal("-49999.5")], [N + R],
         texts=("taken for dependent on it", "the native format (--cone) keeps every row"))
    case("the same at --prec 1024", ["--pmp", write("file_numbers_rank_eps80.json", rank_file(80)), "--prec", "1024"], [Decimal("-49999.5")], [N + R])
    case("the same file with 1e-70, which the reduction keeps", ["--pmp", write("file_numbers_rank_eps70.json", rank_file(70))], [Decimal("-49999.5")], [R])
    # a random file (two variables at 1e-38 and 1e51, a Hermitian block of size 2 as a real 4 x 4 and a block of size 3)
    x0226 = ('{"objective": ["-3e-37", "-6e51", "0"], "normalization": ["0", "0", "1"], "PositiveMatrixWithPrefactorArray": [{"prefactor": {"base": "1", "constant": "1", "poles": []}, '
             '"polynomials": [[[["5e-38"], ["-3e51"], ["0"]], [["0"], ["2e51"], ["6"]], [["0"], ["0"], ["0"]], [["-4e-38"], ["-1e51"], ["-1e1"]]], [[["0"], ["2e51"], ["6"]], '
             '[["5e-38"], ["-1e51"], ["25"]], [["4e-38"], ["1e51"], ["1e1"]], [["0"], ["0"], ["0"]]], [[["0"], ["0"], ["0"]], [["4e-38"], ["1e51"], ["1e1"]], [["5e-38"], ["-3e51"], ["0"]], '
             '[["0"], ["2e51"], ["6"]]], [[["-4e-38"], ["-1e51"], ["-1e1"]], [["0"], ["0"], ["0"]], [["0"], ["2e51"], ["6"]], [["5e-38"], ["-1e51"], ["25"]]]]}, '
             '{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": [[[["4e-38"], ["3e51"], ["1e1"]], [["0"], ["1e51"], ["2"]], [["2e-38"], ["-2e51"], ["-2"]]], '
             '[[["0"], ["1e51"], ["2"]], [["3e-38"], ["0"], ["5"]], [["-1e-38"], ["2e51"], ["3"]]], [[["2e-38"], ["-2e51"], ["-2"]], [["-1e-38"], ["2e51"], ["3"]], [["3e-38"], ["1e51"], ["5"]]]]}]}\n')
    case("a random matrix file with variables at 1e-38 and 1e51", ["--pmp", write("file_numbers_x0226.json", x0226)], [Decimal(42)], [N + R])
    case("the native file of the same problem", ["--cone", write("file_numbers_x0226.cone", "scone-cone-problem 3\nn 2\nobjective 0 -3e-37 -6e51\nH 2\n0 0 5e-38 0 -3e51 0\n"
         "6 -1e1 0 -4e-38 2e51 -1e51\n25 0 5e-38 0 -1e51 0\nP 3\n1e1 4e-38 3e51\n2 0 1e51\n5 3e-38 0\n-2 2e-38 -2e51\n3 -1e-38 2e51\n5 3e-38 1e51\n")], [Decimal(42)], [N + R])
    # a normalisation that is not a unit vector: variables (z0, z1, z2), K z0 + K z1 = 1, the objective K z0 + (K + 0.01) z1
    # + z2, which is 1 + 0.01 z1 + z2 there, 0 <= z1 <= 1, |z2| <= 1: optimum 2.01.  With K = 1e230 the 0.01 is below the
    # rounding of 768 bits, and the certificate must not pass on the bound 2.
    def norm_file(K):
        pre = '{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": '
        rows = ['[[[["0"], ["1"], ["0"]]]]', '[[[["%s"], ["%s"], ["0"]]]]' % (K, K - 1), '[[[["%s"], ["%s"], ["1"]]]]' % (K, K), '[[[["%s"], ["%s"], ["-1"]]]]' % (K, K)]
        return ('{"objective": ["%s", "%s.01", "1"], "normalization": ["%s", "%s", "0"], "PositiveMatrixWithPrefactorArray": [' % (K, K, K, K)
                + ", ".join(pre + r + "}" for r in rows) + "]}\n")
    case("a matrix file whose normalisation leaves 0.01 of 1e230 in the objective", ["--pmp", write("file_numbers_norm_K230.json", norm_file(10 ** 230))], [Decimal("2.01")], [N + R])
    case("the same with 1000 in the place of 1e230", ["--pmp", write("file_numbers_norm_control.json", norm_file(1000))], [Decimal("2.01")], [R])

    # ---- a path from the generic start has an anchor ----
    # two matrix blocks of size 3, the optimum 295 at a point where both are singular
    plain = ("scone-cone-problem 3\nn 2\nobjective 0 -315 2e1\nP 3\n197 2 -1\n0 1 -1\n3 4 -1\n111 -1 0\n-1 -1 0\n69 2 3\nH 3\n1 0 2 0 -3 0\n6 0 0 -1 2 1\n"
             "13 0 5 0 0 0\n0 -3 -1 0 1 -1\n-1 -5 1 0 -2 -1\n7 0 6 0 -1 0\n")
    case("two matrix blocks from the generic start (--direct off --no-center)", ["--cone", write("file_numbers_x0097.cone", plain), "--direct", "off", "--no-center"], [Decimal(295)], [R],
         texts=("towards the deepest feasible point of the path",))
    case("the same with the direct start", ["--cone", write("file_numbers_x0097.cone", plain)], [Decimal(295)], [R])
    case("the same with the centring", ["--cone", write("file_numbers_x0097.cone", plain), "--direct", "off"], [Decimal(295)], [R])

    # ---- one more entry on the default ladder; a ladder that was given is the user's ----
    # |y| <= 1 and |y - (2 - 1e-57)| <= 1 as two blocks of size 2: y between 1 - 1e-57 and 1, maximum 1.  A ladder
    # given by --work gets no entry added.
    thin = write("file_numbers_thin57.cone", "scone-cone-problem 3\nn 1\nobjective 0 1\nP 2\n1 0\n0 1\n1 0\nP 2\n1 0\n-1." + "9" * 57 + " 1\n1 0\n")
    case("a feasible set 1e-57 wide, default ladder", ["--cone", thin], [Decimal(1)], [N + R])
    code, out = solve(thin, ["--work", "dd,mp192/dd"])
    ok = "One more entry is added to the ladder" not in out and (code == 0 or "--work dd,mp192/dd,mp" in out or "why no certificate" in out)
    failed += report(ok, "file numbers: a ladder that is given with --work is not added to", f"exit {code}", out)
    total += 1

    # ---- a constraint that is far from active ----
    # the unit disc and one row that holds by 1e100000000: with every block at its own weight the certificate holds
    case("a disc next to a row that holds by 1e100000000", ["--cone", write("file_numbers_edge_in.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\nL 1e100000000 1 0\n")],
         [Decimal(2).sqrt()], [R], texts=("eta is |e| / mu here",))
    # A small multiplier that the certificate needs: maximise y1 - 1e-K y2 with |y1| <= 1 and y2 >= -1 (optimum 1 + 1e-K,
    # multipliers (1, 0, 1e-K)).  The exact products hand the rows on to 2^-261 = 3e-79 of their size: K = 40 is
    # certified, K = 100 is not, and the report names --ortho gs, which certifies it.
    small = lambda k: write("file_numbers_small_multiplier_K%d.cone" % k, "scone-cone-problem 3\nn 2\nobjective 0 1 -1e-%d\nL 1 -1 0\nL 1 1 0\nL 1 0 1\n" % k)
    tiny = lambda k: 1 + Decimal(10) ** -k
    case("a multiplier of 1e-40 that the certificate needs", ["--cone", small(40)], [tiny(40)], [R])
    # (SCONE_TEST_ARGS="--ortho gs" holds the rows at --prec in every case: certified there.  The pair is looked for, not
    # the word gs alone, which SCONE_TEST_ARGS="--qr gs" has too)
    on_gs = any(x == "--ortho" and y == "gs" for x, y in zip(TEST_ARGS, TEST_ARGS[1:]))
    case("a multiplier of 1e-100, below what the rows of the exact products are known to", ["--cone", small(100)], [tiny(100)], [R] if on_gs else [N],
         texts=() if on_gs else ("result: NOT solved: no certificate.  y satisfies every constraint", "--ortho gs holds them to the bits of --prec"))
    case("the same with the rows held at --prec (--ortho gs)", ["--cone", small(100), "--ortho", "gs"], [tiny(100)], [R])

    # ---- the result line and the reason of a run without certificate ----
    # an objective that grows without bound: both checks of the report pass, and the result line does not say that the
    # checks failed; the reason names the possibility that there is no bound
    code, out = solve(write("file_numbers_slope.cone", certificate_slope(1, 1, 20)), [])
    ok = (code == 1 and "result: NOT solved: no certificate.  y satisfies every constraint" in out and "checks FAILED" not in out
          and "the objective may have no bound along a direction of the feasible set" in out and "why no certificate" in out)
    failed += report(ok, "file numbers: an objective without bound: the result line and the hint", f"exit {code}", out)
    total += 1
    # a false optimum (the disc cut by a row written at 1e100, generic start after a centring that fails): the report does
    # not say that the problem has no multipliers inside the cone, it names both possibilities
    code, out = solve(write("file_numbers_side_K100.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL 0.5e100 0 -1e100\n"), [])
    wrong = code == 0 and not solved(code, out, 0.75 ** 0.5)
    ok = not wrong and (code == 0 or ("That is what the problem itself produces" not in out or "rho = 1 to six digits" in out))
    failed += report(ok, "file numbers: a false optimum is not called a problem without certificate", f"exit {code}", out)
    total += 1
    return failed, total

def version_of_the_tree():
    """The version that the build hands to the program: the first line of the file VERSION at the top of the tree, read as
    the Makefile reads it; "unreleased" where there is no such file."""
    try:
        with open(os.path.join(ROOT, "VERSION")) as f:
            version = "".join(ch for ch in f.readline() if ch.isascii() and (ch.isalnum() or ch in ".+-"))
    except OSError:
        version = ""
    return version or "unreleased"


def command_line(py):
    """The command line and the messages: --help, -h and --version, the version in the first line of every report, an
    option written as --name=VALUE, the folder of --out tested before any work, the exit status of --eval-y, the default
    ladder where --prec is below the 192 bits of its second entry, a problem that the centring shows to be infeasible,
    the messages about a line whose numbers cannot be read, the second name of the default value of --gap-rule, and
    (with python-flint) tools/check_solution.py.  Each with a case that must work and one that must be refused."""
    failed = total = 0
    version = version_of_the_tree()
    certified = "result: optimal to the requested tolerance, certified at high precision"

    def call(args):
        res = subprocess.run([SCONE] + args, capture_output=True)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    def verdict(ok, name, what, out):
        nonlocal failed, total
        failed += report(ok, "command line: " + name, what, out)
        total += 1

    def bracket(out):
        """b.y and the upper bound of a report (None where the report gives none)"""
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        u = re.search(r"upper bound on the optimum\s+=\s+([-+0-9.eE]+)\s", out)
        return (Decimal(m.group(1)) if m else None, Decimal(u.group(1)) if u else None)

    def right(code, out, optimum):
        """The verdict of a run is right: exit status 0 with the words of the certificate and b.y <= optimum <= upper
        bound; or exit status 1 without the word optimal, and then every bound that the report gives is a bound (b.y
        from below where y satisfies the constraints, the upper bound from above where one is printed)."""
        lower, upper = bracket(out)
        slack = Decimal("1e-30") * max(Decimal(1), abs(optimum))
        if code == 0:
            return certified in out and lower is not None and upper is not None and lower <= optimum + slack and upper >= optimum - slack
        feasible = re.search(r" 0 of \d+ constraints violated", out) is not None and " undecided " not in out
        return (code == 1 and "result: optimal" not in out and (upper is None or upper >= optimum - slack)
                and (lower is None or not feasible or lower <= optimum + slack))

    disc = write("command_line_disc.cone", DISC)
    root2 = Decimal(2).sqrt()

    # ---- --help, -h, --version, and the version in the first line of a report ----
    code, usage, err = call(["--help"])
    verdict(code == 0 and usage.startswith("usage: scone --cone FILE") and err == "", "--help prints the usage text on the standard output",
          f"exit {code}, {len(usage)} characters on the standard output, {len(err)} on the standard error   expected 0, the text, nothing", usage + err)
    code, out, err = call(["-h"])
    verdict(code == 0 and out == usage and err == "", "-h does the same", f"exit {code}   expected 0 and the same text", out + err)
    code, out, err = call([])
    verdict(code == 2 and out == "" and err == usage, "without arguments the usage text goes to the standard error",
          f"exit {code}, {len(out)} characters on the standard output   expected 2 and the text on the standard error only", out + err)
    options = ("--cone", "--pmp", "--help", "--version", "--metric", "--out", "--objectives", "--eval-y", "--prec", "--work", "--gap", "--feas", "--gap-rule",
               "--threads", "--maxit", "--no-center", "--kappa", "--rho", "--schur", "--ortho", "--verbose", "--quiet", "--dump-rows",
               "--outDir", "--writeSolution", "--qr")
    missing = [o for o in options if "\n  " + o + " " not in usage and " scone " + o + " " not in usage]
    verdict(not missing and "(also -o DIR" in usage, "the usage text lists every option at the start of a line", f"missing {missing}", usage)
    # (the two options that scone shares with SDPB are also read in SDPB's form, with '=': the text says so, and the
    # message about --name=VALUE is not given for them)
    code, out, err = call(["--cone", disc, "--outDir=" + os.path.join(OUT, "command_line_outdir_unused"), "--writeSolution=y", "--quiet", "--threads", "2"] + TEST_ARGS)
    verdict(code == 0 and "unknown option" not in err and err.startswith("NOTE: --outDir is for a matrix file (--pmp): nothing is written to '%s' for a native file. " % os.path.join(OUT, "command_line_outdir_unused"))
            and "--outDir=DIR" in usage, "--outDir=DIR and --writeSolution=LIST are read in SDPB's form",
            f"exit {code}   expected 0 and a sentence of the usage text that says so", out + err)
    words = re.findall(r"earlier|formerly|used to|times (?:slow|fast)er|per cent", usage)
    verdict(not words, "the usage text gives no number about speed and no history", f"found {words}", usage)
    code, out, err = call(["--version"])
    verdict(code == 0 and out == "scone %s\n" % version and err == "", "--version",
          f"exit {code}, '{out.strip()}'   expected 0 and 'scone {version}' (the first line of the file VERSION; the Makefile hands it to the compiler)", out + err)
    code, out = solve(disc, [])
    verdict(code == 0 and out.startswith("scone %s: %s\n" % (version, disc)), "the first line of a report names the version",
          f"exit {code}   expected 'scone {version}: FILE' as the first line", out)
    matrix = write("command_line_disc.json", matrix_file(["1", "0", "0"], [DISC_BLOCK]))
    code, out = run([SCONE, "--pmp", matrix, "--quiet", "--threads", "2"] + TEST_ARGS)
    verdict(code == 0 and out.startswith("scone %s: %s\n" % (version, matrix)), "the same for a matrix file", f"exit {code}", out)

    # ---- an option written as --name=VALUE ----
    for arg, want in (("--gap=1e-15", "unknown option '--gap=1e-15': the value of an option is the next word, as in --gap 1e-15\n"),
                      ("--cone=" + disc, "unknown option '--cone=%s': the value of an option is the next word, as in --cone %s\n" % (disc, disc)),
                      ("--gap=", "unknown option '--gap=': the value of an option is the next word, as in --gap VALUE\n"),
                      ("--quiet=1", "unknown option '--quiet=1': --quiet takes no value\n"),
                      ("--nosuch=3", "unknown option '--nosuch=3': there is no option --nosuch (scone --help lists the options), and the value of an option "
                                     "is the next word, not what follows '='\n")):
        code, out, err = call(["--cone", disc, arg])
        verdict(code == 2 and err == want and out == "", "an option with '=', " + arg.replace(disc, "FILE"), f"exit {code}   expected 2 and the one line '{want.strip()[:80]}'", out + err)
    # (a word that does not start with "--" is a word like the others, with or without '=': a file name, for instance)
    code, out, err = call(["--cone", disc, "problem=3.cone"])
    verdict(code == 2 and err == "unknown option 'problem=3.cone' (scone --help lists the options)\n" and out == "", "a word with '=' that is not written as an option",
            f"exit {code}   expected 2 and one line with the word on the standard error", out + err)
    code, out, err = call(["--cone", disc, "--nosuch"])
    verdict(code == 2 and err == "unknown option '--nosuch' (scone --help lists the options)\n" and out == "", "an unknown option without '='",
          f"exit {code}   expected 2 and one line with the option on the standard error", out + err)
    code, out, err = call(["--cone", disc, "--dualityGapThreshold", "1e-15"])
    verdict(code == 2 and err == "unknown option '--dualityGapThreshold': SDPB's --dualityGapThreshold is --gap X here (scone --help lists the options)\n" and out == "",
            "an option of SDPB is answered with its counterpart", f"exit {code}   expected 2 and one line that names --gap", out + err)
    code, out, err = call(["--cone", disc, "--precision=768"])
    verdict(code == 2 and err.count("\n") == 1 and "SDPB's --precision has no counterpart" in err and out == "",
            "the same for SDPB's form --name=VALUE", f"exit {code}   expected 2 and one line that says that --precision has no counterpart", out + err)
    code, out = solve(disc, ["--gap", "1e-15"])
    verdict(solved(code, out, S2) and certified in out, "the value as the next word, --gap 1e-15", f"exit {code}   expected 0 and sqrt 2", out)

    # ---- a run that ends NOT converged at a y that violates constraints names the two readings ----
    # Two unit discs that do not meet, under --direct off (the default proves that there is no solution: group no_solution): the
    # paragraph "why no certificate" says that the problem may have no solution, and
    # that multipliers which pass the certificate show nothing without a y that satisfies the constraints.
    code, out = solve(write("command_line_two_discs.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nD 1 -3 0 1 0 0 1\n"), DIRECT_OFF)
    readings = ("statement about a y that does.  Either the problem has no solution, or the iteration stopped before it reached one: the lines\n"
                "    above say where it stopped.\n")
    passing = "    (The multipliers of this point do pass the certificate; nothing follows from that without a y that satisfies the constraints.)\n"
    verdict(code == 1 and "result: NOT converged" in out and readings in out and ("do pass the certificate" not in out or readings + passing in out),
            "two discs that do not meet: the report names the two readings", f"exit {code}   expected 1, NOT converged, and the sentence that the problem may have no solution", out)

    # ---- --cone and --pmp together: a run reads one problem file ----
    both = "--cone and --pmp are both given ('%s' and '%s'): a run reads one problem file. Give one of the two.\n" % (disc, matrix)
    for name, args in (("--cone before --pmp", ["--cone", disc, "--pmp", matrix]), ("--pmp before --cone", ["--pmp", matrix, "--cone", disc])):
        code, out, err = call(args + ["--quiet", "--threads", "2"] + TEST_ARGS)
        verdict(code == 2 and err == both and out == "", "--cone and --pmp together are refused, " + name, f"exit {code}   expected 2 and one line that names the two files", out + err)

    # ---- --out DIR: the folder is made, and tested for writing, before any work ----
    for name, folder, reason in (("in a folder that is not there", os.path.join(OUT, "command_line_no_such_folder", "results"), "No such file or directory"),
                                 ("where a file stands", disc, "Not a directory")):
        code, out, err = call(["--cone", disc, "--out", folder, "--quiet", "--threads", "2"] + TEST_ARGS)
        want = "cannot write %s/out.txt: %s\n" % (folder, reason)
        verdict(code == 5 and err == want and out == "", "--out " + name, f"exit {code}   expected 5, before any work, and '{want.strip()[-70:]}'", out + err)
    folder = os.path.join(OUT, "command_line_out")
    for f in ("out.txt", "y.txt"):
        if os.path.exists(os.path.join(folder, f)):
            os.chmod(os.path.join(folder, f), 0o644)
            os.remove(os.path.join(folder, f))
    code, out = solve(disc, [], out=folder)
    verdict(code == 0 and sorted(os.listdir(folder)) == ["out.txt", "y.txt"], "--out makes the folder and leaves nothing but the two files",
          f"exit {code}, files {sorted(os.listdir(folder)) if os.path.isdir(folder) else None}   expected 0 and out.txt, y.txt", out)
    # An out.txt that is there from an earlier run is emptied when a run starts, as SDPB does: a run that is refused,
    # found infeasible or stopped must not leave the words of the earlier run behind.
    earlier = read_file(os.path.join(folder, "out.txt"))
    code, out = solve(write("command_line_refused.cone", DISC + b"L 1 x 0\n"), [], out=folder)
    before = read_file(os.path.join(folder, "out.txt"))
    verdict(code == 1 and "result:" not in out and earlier != b"" and before == b"" and sorted(os.listdir(folder)) == ["out.txt", "y.txt"],
          "--out, a run that is refused leaves the out.txt of an earlier run empty", f"exit {code}   expected 1 and an empty out.txt", out)
    if os.geteuid() != 0:   # (the administrator may write a file whatever its permissions)
        os.chmod(os.path.join(folder, "out.txt"), 0o444)
        code, out, err = call(["--cone", disc, "--out", folder, "--quiet", "--threads", "2"] + TEST_ARGS)
        want = "cannot write %s/out.txt: Permission denied\n" % folder
        verdict(code == 5 and err == want and out == "" and read_file(os.path.join(folder, "out.txt")) == before, "--out where out.txt cannot be written",
              f"exit {code}   expected 5, before any work, and '{want.strip()[-70:]}'", out + err)
        os.chmod(os.path.join(folder, "out.txt"), 0o644)
    folder = os.path.join(OUT, "command_line_out_not_made")
    code, out = solve(disc, ["--eval-y", os.path.join(OUT, "command_line_out", "y.txt")], out=folder)
    verdict(code == 0 and not os.path.exists(folder), "--out with --eval-y makes no folder", f"exit {code}   expected 0 and no folder", out)

    # ---- --eval-y: exit status 0 where the y satisfies every constraint, 1 where one is violated or undecided ----
    unit = "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\n"
    pinned = "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE -0.8 -0.3 -0.7 0.8\nL -0.8 -0.3 -0.7 0.8\n"
    fixed = "scone-cone-problem 3\nn 2\nobjective 0 0 1\nE -1 1 0\nE -2 0 1\n"
    for name, text, y, want_code, want in (
            ("a y inside", DISC.decode(), ["0.5", "0.5"], 0, "--eval-y: this y satisfies every constraint of the file (exit status 0)"),
            ("a y outside", DISC.decode(), ["3", "4"], 1, "--eval-y: this y is NOT shown to satisfy every constraint of the file"),
            ("a y on the boundary to the last digit, undecided", unit, ["0.6", "0.2"], 1, "--eval-y: this y is NOT shown to satisfy"),
            ("a y on the boundary exactly", unit, ["1", "1"], 0, "(exit status 0)"),
            ("a y that misses an equality", pinned, ["0.5", "0.5", "0.5"], 1, "--eval-y: this y is NOT shown to satisfy"),
            ("the one point that the equalities leave", fixed, ["1", "2"], 0, "there is no solver's view of this problem\n  --eval-y: this y satisfies every constraint"),
            ("another point than the one the equalities leave", fixed, ["1", "3"], 1, "--eval-y: this y is NOT shown to satisfy")):
        path = write("command_line_eval_%s.cone" % name.replace(" ", "_").replace(",", ""), text)
        code, out = solve(path, ["--eval-y", write_y("command_line_eval_%s.y.txt" % name.replace(" ", "_").replace(",", ""), y)])
        verdict(code == want_code and want in out, "--eval-y, " + name, f"exit {code}   expected {want_code} and '{want.strip()[:60]}'", out)
    # the y.txt of a run that ended as solved passes, also where a record is an equality in disguise: tested as it
    # stands that record is undecided, and the check that counts is the one of the solver, which judges it as an equality
    path = write("command_line_eval_pinned.cone", pinned)
    folder = os.path.join(OUT, "command_line_eval_pinned")
    code, out = solve(path, [], out=folder)
    code2, out2 = solve(path, ["--eval-y", os.path.join(folder, "y.txt")])
    ok = (code == 0 and code2 == 0 and "with the records that the reader found on the boundary of their cone for every y" in out2
          and "with those that the reader read as equalities judged as equalities (exit status 0)" in out2)
    verdict(ok, "--eval-y, the y.txt of a solved run with an equality in disguise", f"exits {code}, {code2}   expected 0, 0 and the check with that record as an equality", out2)
    graded = write("command_line_eval_matrix.json", matrix_file(["1", "0", "0"], [DISC_BLOCK]))
    for name, y, want_code in (("inside", ["0.5", "0.5"], 0), ("outside", ["3", "4"], 1)):
        code, out = run([SCONE, "--pmp", graded, "--quiet", "--threads", "2", "--eval-y", write_y("command_line_eval_matrix_%s.y.txt" % name, y)] + TEST_ARGS)
        verdict(code == want_code and ("(exit status %d)" % want_code) in out, "--eval-y, a matrix file, a y " + name, f"exit {code}   expected {want_code}", out)

    # ---- the default ladder follows --prec where --prec is below the 192 bits of its second entry ----
    for prec, ladder in (("160", "dd,mp160/dd"), ("128", "dd,mp128/dd"), ("107", "dd,mp107/dd"), ("106", "dd"), ("101", "dd")):
        code, out = solve(disc, ["--prec", prec])
        lower, upper = bracket(out)
        ok = (code == 0 and certified in out and ("the precision ladder is %s (the default, dd,mp192/dd, has an entry of more bits than --prec)" % ladder) in out
              and ("certificate at %s bits: eta = " % prec) in out and lower is not None and upper is not None and lower <= root2 <= upper)
        verdict(ok, "--prec %s without --work: the ladder is %s" % (prec, ladder), f"exit {code}, bounds {lower}, {upper}   expected 0, the ladder, and sqrt 2 between the bounds", out)
    code, out = solve(disc, ["--prec", "192"])
    verdict(code == 0 and certified in out and "the precision ladder is" not in out, "--prec 192 without --work: the default ladder, and no note", f"exit {code}", out)
    code, out = solve(disc, ["--prec", "128", "--work", "dd,mp192/dd"])
    verdict(code == 2 and "bad entry 'mp192/dd' in --work" in out and "between 64 and --prec, which is 128" in out, "--prec 128 with a ladder given that has 192 bits",
          f"exit {code}   expected 2: a ladder that is given is not changed", out)
    code, out = solve(disc, ["--prec", "100"])
    verdict(code == 2 and "bad value '100' of --prec" in out, "--prec 100 is below the range", f"exit {code}   expected 2", out)
    # The verdict at --prec bits is that of the certificate: a row at 1e40 next to a unitarity record (optimum 3/2), a
    # linear program with one row at 1e30 (optimum 3), and an objective constant along a half-line (y1 <= 1, y2 >= 0:
    # optimum 1, no certificate exists), which must not end as solved.
    row40 = write("command_line_row_at_1e40.cone", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e40 0 -1e40\n")
    row30 = write("command_line_row_at_1e30.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e30 -1e30 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n")
    half = write("command_line_half_line.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nL 1 -1 0\nL 0 0 1\n")
    for name, path, optimum in (("a row at 1e40 next to a unitarity record", row40, Decimal("1.5")), ("a linear program with a row at 1e30", row30, Decimal(3))):
        for prec in ("128", "160"):
            code, out = solve(path, ["--prec", prec] + WEIGHTS_OFF)
            lower, upper = bracket(out)
            ok = right(code, out, optimum) and ("the precision ladder is dd,mp%s/dd" % prec) in out and (name.startswith("a linear") or ("[mp%s/dd]" % prec) in out)
            verdict(ok, "--prec %s, %s: the verdict is right" % (prec, name),
                  f"exit {code}, bounds {lower}, {upper}   expected the optimum {optimum} between the bounds that are given, and exit status 0 only with the certificate", out)
    for prec in ("128", "160"):
        code, out = solve(half, ["--prec", prec])
        lower, upper = bracket(out)
        verdict(code == 1 and "result: NOT solved: no certificate" in out and upper is None and lower is not None and lower <= Decimal(1) + Decimal("1e-30"),
              "--prec %s, an objective that is constant along a half-line: no certificate" % prec, f"exit {code}, bounds {lower}, {upper}   expected 1 and no upper bound", out)

    # ---- an infeasible problem that the centring meets: reported as infeasible where the numbers of the file prove it ----
    # The unit disc and y1 >= 2: (1 + y1) / 2 + 3 (1 - y1) / 2 + (y1 - 2) is zero for every y, with positive weights on a
    # disc whose matrix has the trace 2 for every y, so no y satisfies both lines.
    for name, text, lines in (
            ("the unit disc and y1 >= 2", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nL -2 1 0\n", "Lines 4 and 5 of the file cannot hold together"),
            ("the unit disc and y1 >= 1 + 1e-30", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 1 0 0 1 0 0 1\nL -1.000000000000000000000000000001 1 0\n",
             "Lines 4 and 5 of the file cannot hold together"),
            ("a unitarity record and Im g.y >= 3", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL -3 0 1\n", "Lines 4 and 5 of the file cannot hold together"),
            ("a disc, an equality and a row", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE 0 1 0 -1\nL -2 0 0 1\n",
             "Lines 4 and 6 of the file cannot hold together with the equalities of the file (line 5)")):
        path = write("command_line_infeasible_%s.cone" % name.replace(" ", "_").replace(",", "").replace(">=", "ge").replace("+", "plus"), text)
        code, out = solve(path, DIRECT_OFF)   # (with the direct start the multipliers can prove it first: the group "no solution")
        ok = (code == 3 and ("%s, line 4: %s" % (path, lines)) in out and "No y satisfies these constraints: the problem is infeasible" in out
              and "result:" not in out and "Write these constraints as equalities" not in out)
        verdict(ok, "infeasible, " + name, f"exit {code}   expected 3 and '{lines}'", out)
    # The disc and y1 >= 1 touch in one point: the two hold only with equality, the weight of the disc is singular, and
    # nothing says that the problem is infeasible (it is not).  The advice stays, with the sentence that covers both cases.
    for name, text in (("the unit disc and y1 >= 1", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 1 0 0 1 0 0 1\nL -1 1 0\n"),
                       ("a unitarity record and Im g.y >= 2", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL -2 0 1\n")):
        code, out = solve(write("command_line_touching_%s.cone" % name.replace(" ", "_").replace(">=", "ge"), text), [])
        ok = (code == 1 and "Lines 4 and 5 of the file can hold only with equality" in out and "Write these constraints as equalities" in out
              and "If these constraints cannot all be zero together, the problem has no solution." in out and "infeasible" not in out)
        verdict(ok, "not infeasible, " + name + ": the advice, and the sentence about a problem without solution", f"exit {code}   expected 1 and the advice", out)

    # ---- messages ----
    # (a) a certificate that holds short of the gap asked: its upper bound is proved, and the report says so
    code, out = solve(disc, ["--maxit", "2"])
    lower, upper = bracket(out)
    ok = (code == 1 and "result: NOT solved to the requested tolerance: the certificate holds, and its upper bound is not within the gap asked" in out
          and "is proved; it is not within the gap asked" in out and "for what it is worth" not in out and lower is not None and upper is not None and lower <= root2 <= upper)
    verdict(ok, "a certificate short of the gap: the upper bound is called proved, and it is one", f"exit {code}, bounds {lower}, {upper}   expected 1 and sqrt 2 between them", out)
    # (b) a line whose numbers cannot be read: the counts, or the word that is no number; the checker says the same
    y2 = write_y("command_line_y2.txt", ["0.5", "0.5"])
    for name, data, want in (
            ("a number missing", DISC + b"L 1 0\n", "line 5: expected 3 numbers, found 2"),
            ("a number too many", DISC + b"L 1 0 0 0\n", "line 5: expected 3 numbers, found 4"),
            ("a fraction", DISC + b"L 1/3 0 1\n", "line 5: '1/3' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)"),
            ("an exponent as Mathematica writes it", DISC + b"L 1*^-3 0 1\n", "line 5: '1*^-3' is not a number"),
            ("a minus sign that is not ASCII", DISC + b"L \xe2\x88\x921 0 1\n", r"line 5: '\xe2\x88\x921' is not a number"),
            ("a word, and a number missing", DISC + b"L x 0\n", "line 5: 'x' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7); and the line holds 2 entries where 3 numbers are expected"),
            ("a word of 100 letters", DISC + b"L " + b"z" * 100 + b" 0 1\n", "line 5: '" + "z" * 40 + "...' is not a number"),
            ("an entry line of a matrix record", DISC + b"P 2\n1 0 0\n0 0\n1 0 0\n", "line 7: expected 3 numbers, found 2"),
            ("an equality", DISC + b"E 0 1\n", "line 5: expected 3 numbers, found 2"),
            ("the objective, a number missing", replaced(DISC, b"objective 0 1 1", b"objective 0 1"), "line 3: the objective needs n + 1 numbers: expected 3 numbers, found 2"),
            ("the objective, a word", replaced(DISC, b"objective 0 1 1", b"objective 0 1 x"), "line 3: the objective needs n + 1 numbers: 'x' is not a number")):
        path = write("command_line_numbers_%s.cone" % name.replace(" ", "_").replace(",", ""), data)
        code, out = solve(path, [])
        ccode, cout = check(py, [], path, y2) if py else (2, want)
        ok = code == 1 and want in out and "result:" not in out and ccode == 2 and want in cout and "Traceback" not in cout
        verdict(ok, "numbers of a line, " + name, f"exits {code}, {ccode}   expected 1{', 2' if py else ''} and '{want[:70]}'" + (" from the solver and from the checker" if py else ""), out + cout)

    if py:   # (the checker reads the y file with the same words: one number on a line)
        code, out = check(py, [], disc, write("command_line_y_two_words.txt", "2 1\n0.5 abc\n0.5\n"))
        want = "line 2: 'abc' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7); and the line holds 2 entries where 1 number is expected"
        verdict(code == 2 and want in out and "Traceback" not in out, "numbers of a line, a y file of the checker with two words on a line", f"exit {code}   expected 2 and '{want[:70]}'", out)

    # ---- --gap-rule certificate: a second name of the default value ----
    code, out = solve(disc, ["--gap-rule", "certificate"], out=os.path.join(OUT, "command_line_rule_certificate"))
    code2, out2 = solve(disc, ["--gap-rule", "metric"], out=os.path.join(OUT, "command_line_rule_metric"))
    same = [read_file(os.path.join(OUT, "command_line_rule_" + w, "y.txt")) for w in ("certificate", "metric")]
    ok = code == 0 and code2 == 0 and certified in out and bracket(out) == bracket(out2) and same[0] == same[1] and "--gap-rule distance" not in out
    verdict(ok, "--gap-rule certificate is --gap-rule metric", f"exits {code}, {code2}   expected 0, 0, the same bounds and the same y.txt", out)
    code, out = solve(disc, ["--gap-rule", "Certificate"])
    verdict(code == 2 and "bad value 'Certificate' of --gap-rule (metric, which is also named certificate | distance)" in out and out.count("\n") == 1,
          "--gap-rule with a word that is neither name", f"exit {code}   expected 2 and one line", out)

    # ---- tools/check_solution.py: decided on the balls, with the exit statuses of tools/check_cone.py ----
    if py:
        tool = os.path.join(ROOT, "tools", "check_solution.py")
        pair = write("command_line_check_pair.json", matrix_file(["1", "0", "0"], [DISC_BLOCK, [[("0", "1", "-0.6")]], [[("0", "-3", "1.8")]]]))
        folder = os.path.join(OUT, "command_line_check_pair")
        code, out = run([SCONE, "--pmp", pair, "--out", folder, "--quiet", "--threads", "2"] + TEST_ARGS)
        lower, upper = bracket(out)
        ok = code == 0 and lower is not None and upper is not None and lower <= Decimal("0.8") <= upper
        verdict(ok, "a matrix file with an equality stated by two opposite blocks is solved", f"exit {code}, bounds {lower}, {upper}   expected 0 and 0.8 between them", out)
        solution = os.path.join(folder, "y.txt")
        for name, args, want_code, wants in (
                ("the y of the solver", [pair, solution], 0, ["blocks not PSD         = 0 of 1", "equalities not satisfied = 0 of 1", "2 of these are 1 x 1 blocks that state an equality"]),
                ("a y outside the disc", [pair, write_y("command_line_check_outside.y.txt", ["3", "0.6"])], 1, ["blocks not PSD         = 1 of 1", "equalities not satisfied = 0 of 1"]),
                ("a y that misses the equality", [pair, write_y("command_line_check_missed.y.txt", ["0.5", "0.601"])], 1, ["blocks not PSD         = 0 of 1", "equalities not satisfied = 1 of 1"]),
                # 0.8 and 0.6 are not binary fractions: on the circle, to the last digit of the balls, the sign is not decided
                ("a y on the circle to the last digit", [pair, write_y("command_line_check_circle.y.txt", ["0.8", "0.6"])], 3, ["blocks undecided       = 1", "blocks not PSD         = 0 of 1"]),
                # 1 and 0 are exact: the block is singular, exactly, and that is not a violation
                ("a y on the circle exactly", [matrix, write_y("command_line_check_exact.y.txt", ["1", "0"])], 0, ["blocks not PSD         = 0 of 1"]),
                ("two y files, one of them outside", [matrix, write_y("command_line_check_in.y.txt", ["0.5", "0.5"]), write_y("command_line_check_out.y.txt", ["3", "4"])], 1,
                 ["blocks not PSD         = 0 of 1", "blocks not PSD         = 1 of 1"]),
                ("a y of another length", [matrix, write_y("command_line_check_long.y.txt", ["0.5", "0.5", "0.5"])], 2, ["3 numbers, and the file has 2 variables"]),
                ("a file that is not there", [os.path.join(OUT, "command_line_no_such_file.json"), solution], 2, ["No such file or directory"]),
                ("no y file", [matrix], 2, ["check_solution.py problem.json y1.txt"])):
            code, out = run([py, "-B", tool] + args)
            verdict(code == want_code and all(w in out for w in wants) and "Traceback" not in out, "tools/check_solution.py, " + name,
                  f"exit {code}   expected {want_code} and {wants}", out)
    return failed, total


# ---- the QR route of the factorisation, its fast routine, the solver's check, the fallback ------------------------
def fast_qr_route():
    """Near the optimum the Schur complement is too ill-conditioned for a Cholesky factorisation in double-double, and
    the solver takes the triangular factor from the scaled rows themselves (docs/HOW_IT_WORKS.md, on the factorisation inside an iteration).  With
    --qr fast, the default, a fast routine computes it (src/qr_precond.hpp) where the rows are many and tall enough
    (64 unknowns, 4 rows for each); the solver checks the factor (src/qr_check.hpp) and takes the Gram-Schmidt loop
    where the routine gives no factor or the check refuses it, and after three such calls in a row it does not ask
    the routine again in that run of the entry.  With --qr gs, and for all other rows, the loop computes every
    factor, as it did before the routine existed.

    Three small files of the suite that take that route, one tall and two with a handful of rows, each solved with
    --qr fast, with --qr gs, and with each of the four faults of the developer setting SCONE_QR_FAULT (every call of
    the routine counts as "no factor"; one row of its factor multiplied by 1 + 2^-20; by 2; the factor made wrong at
    order one along a direction that the first version of the check could not see).  With a fault every factor is
    the loop's, so the run must write the y.txt of --qr gs byte for byte, and its report must say who computed the
    factors; on the two small files the routine is not asked and --qr fast itself must write that y.txt.  Then the
    cases on single points: a file at the edge of the precision ladder on which the default and --qr gs could end
    with different verdicts; a file whose centrings fail, for the count of the factorisations; and two statements
    of the README, on what the check refuses and on memory.
    (The self-test of the routine and of the check, on matrices with a reference at 640 bits: tests/qr_selftest.sh.)"""
    failed = total = 0
    fast_line = re.compile(r"(\d+) factorisations through QR in \S+ s: (\d+) by the fast routine; (\d+) by the Gram-Schmidt loop because the routine gave no factor, "
                           r"(\d+) because the check refused its factor")
    loop_line = re.compile(r"(\d+) factorisations through QR in \S+ s, all by the Gram-Schmidt loop \(([^)]*)\)")
    gs_says = "--qr gs: where the factorisation goes through QR, the triangular factor is computed by the Gram-Schmidt loop, not by the fast routine"
    fast_says = "--qr fast: where the factorisation goes through QR in double-double, the triangular factor is asked of the fast routine first"
    # The route that is the default is named in the usage text; the report says the route only where the option asks for
    # the other one.  Every case below names its route, so that it holds whichever of the two is the default.
    default_route = re.search(r"--qr WHICH.*?\[(fast|gs)\]", run([SCONE])[1], re.S)
    default_route = default_route.group(1) if default_route else None
    said_as_it_should = lambda out, route: (gs_says in out) == (route == "gs" != default_route) and (fast_says in out) == (route == "fast" != default_route)
    not_asked = "the fast routine is asked from 64 unknowns and 4 rows for each"
    debug_line = re.compile(r"\[debug\] QR \d+ x \d+, rho \S+: fast routine ([^,]+), check (\S+), allowed (\S+), condition (\S+); loop (gave a factor|gave no factor), check (\S+),")

    def counts(out):   # over the lines of a run: factorisations through QR, by the routine, no factor, refused
        rows = [[int(x) for x in m] for m in fast_line.findall(out)]
        return tuple(sum(r[i] for r in rows) for i in range(4)) if rows else None

    def by_the_loop(out, why):   # factorisations in the lines "all by the Gram-Schmidt loop (why ...)"
        return sum(int(k) for k, w in loop_line.findall(out) if w.startswith(why))

    def through_qr(out):   # every factorisation through QR that the report counts, whoever computed it
        c = counts(out)
        return (c[0] if c else 0) + sum(int(k) for k, _ in loop_line.findall(out))

    def bound(out):
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        return float(m.group(1)) if m else float("nan")

    for name, exact, text, tall in (
            # 81 unknowns and 2682 rows, one variable bounded by a record written at 1e35: the routine is asked (from 64 unknowns on)
            ("many_rows_plus_one_variable_at_1e35", 40.0 * S2 + 1.0, scales_many_rows_plus_one_variable(35, many_rows_problem(80, 2600), 80), True),
            # two unknowns, the factorisation in double-double under iterates in double-double: 4 rows, left to the loop
            ("one_row_at_1e30", 3.0, "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e30 -1e30 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n", False),
            # two unknowns, the factorisation in double-double under iterates of 192 bits: 3 rows, left to the loop
            ("row_at_1e40_next_to_unitarity", 1.5, "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e40 0 -1e40\n", False)):
        path = write("qr_route_" + name + ".cone", text)
        outdir = lambda tag: os.path.join(OUT, "qr_route_" + name + "_" + tag)
        y = lambda tag: read_file(os.path.join(outdir(tag), "y.txt"))
        fast = solve(path, ["--qr", "fast"], out=outdir("fast"))
        gs = solve(path, ["--qr", "gs"], out=outdir("gs"))
        cf = counts(fast[1])
        ng = by_the_loop(gs[1], "--qr gs")
        if tall:
            ok = solved(*fast, exact) and cf is not None and cf[0] > 0 and cf[0] == cf[1] + cf[2] + cf[3] and cf[1] > 0 and said_as_it_should(fast[1], "fast")
            failed += report(ok, "the QR route: " + name + ", --qr fast", f"exit {fast[0]}; through QR, by the routine, no factor, refused: {cf}   expected a solution "
                             "and counts that add up, with factors of the routine", fast[1])
        else:
            # the routine is not asked for so few rows: the report says so, and the run is that of --qr gs
            nl = by_the_loop(fast[1], not_asked)
            same = fast[0] == 0 and gs[0] == 0 and y("fast") == y("gs")
            ok = solved(*fast, exact) and cf is None and nl > 0 and nl == ng and same and said_as_it_should(fast[1], "fast")
            failed += report(ok, "the QR route: " + name + ", --qr fast", f"exit {fast[0]}; {nl} factorisations through QR left to the loop for their size; y.txt "
                             f"{'as' if same else 'NOT as'} that of --qr gs   expected a solution, the y.txt of --qr gs and the reason in the report", fast[1])
        ok = (solved(*gs, exact) and ng > 0 and said_as_it_should(gs[1], "gs") and counts(gs[1]) is None and abs(bound(gs[1]) - bound(fast[1])) <= 1e-11 * max(1.0, abs(exact)))
        failed += report(ok, "the QR route: " + name + ", --qr gs", f"exit {gs[0]}; {ng} factorisations through QR; bounds {bound(gs[1]):.15g} and {bound(fast[1]):.15g}"
                         "   expected a solution, the two lines of the report, and the bound of --qr fast", gs[1])
        total += 2
        # (under the faults row, gross and blind the check refuses every factor that the routine returns, and the routine
        # gives none for some of the calls: the two counts add up to all)
        spoilt = lambda c: c[0] == ng and c[1] == 0 and c[2] + c[3] == ng and c[3] > 0
        for fault, want in (("false", lambda c: c == (ng, 0, ng, 0)), ("row", spoilt), ("gross", spoilt), ("blind", spoilt)):
            code, out = solve(path, ["--qr", "fast"], out=outdir(fault), env={"SCONE_QR_FAULT": fault})
            c = counts(out)
            note = "NOTE: developer settings are in force (environment: SCONE_QR_FAULT=" + fault + ")"
            same = code == 0 and os.path.exists(os.path.join(outdir(fault), "y.txt")) and y(fault) == y("gs")
            # (where the routine is not asked there is nothing for a fault to spoil: the lines are those of the loop)
            ok = solved(code, out, exact) and same and note in out and (c is not None and want(c) if tall else c is None and by_the_loop(out, not_asked) == ng)
            failed += report(ok, f"the QR route: {name}, fault '{fault}'", f"exit {code}; through QR, by the routine, no factor, refused: {c}; y.txt {'as' if same else 'NOT as'} "
                             f"that of --qr gs   expected the y.txt of --qr gs, {ng} factorisations, none by the routine, and the note", out)
            total += 1
        # The answer does not depend on the number of threads, nor on SCONE_DEBUG, and there are as many lines of the check
        # under SCONE_DEBUG as factorisations that the report counts, those of a centring that failed included.
        one = solve(path, ["--qr", "fast", "--threads", "1"], out=outdir("threads1"))
        four = solve(path, ["--qr", "fast", "--threads", "4"], out=outdir("threads4"))
        dbg = solve(path, ["--qr", "fast"], out=outdir("debug"), env={"SCONE_DEBUG": "1"})
        lines = debug_line.findall(dbg[1])
        cd, nq = counts(dbg[1]), through_qr(dbg[1])
        # (the vectors of the check: every factorisation of a stage has its own, numbered from 0 in the order of the calls)
        drawn = {}
        for tag, k in re.findall(r"^(\[\S+\]) \[debug\] QR \d+ x \d+, .* \(vectors of factorisation (\d+) of this stage\)$", dbg[1], re.M):
            drawn.setdefault(tag, []).append(int(k))
        fresh = sum(len(v) for v in drawn.values()) == len(lines) and all(v == list(range(len(v))) for v in drawn.values())
        ok = (one[0] == 0 and four[0] == 0 and dbg[0] == 0 and y("threads1") == y("fast") and y("threads4") == y("fast") and y("debug") == y("fast")
              and nq > 0 and len(lines) == nq and sum(ln[0] == "accepted" for ln in lines) == (cd[1] if cd else 0) and (cd is not None) == tall and fresh
              and all(ln[4] == "gave a factor" and ln[5].startswith("2^")
                      and ((ln[1].startswith("2^") or (ln[0], ln[1]) in (("no factor", "-"), ("not asked again", "-"))) if tall else ln[0] == "not tried")
                      for ln in lines))
        failed += report(ok, "the QR route: " + name + ", threads and SCONE_DEBUG", f"exits {one[0]}, {four[0]}, {dbg[0]}; {len(lines)} lines of the check for {nq} "
                         f"factorisations in the report, by the routine {cd}; vectors of their own for each: {'yes' if fresh else 'NO'}"
                         "   expected the same y.txt on 1, 2 and 4 threads and with SCONE_DEBUG, and one line of the check per factorisation, each with its own vectors", dbg[1])
        total += 1

    # Under SCONE_QR_FAULT=false (every call counts as no factor) a run of an entry asks the routine three times at most;
    # the report says for how many factorisations it was not asked, and SCONE_DEBUG shows the same number.
    path = os.path.join(OUT, "qr_route_many_rows_plus_one_variable_at_1e35.cone")
    code, out = solve(path, ["--qr", "fast"], env={"SCONE_QR_FAULT": "false", "SCONE_DEBUG": "1"})
    per_run = [(int(a), int(b), int(c), int(d) if d else 0) for a, b, c, d in re.findall(
        r"(\d+) factorisations through QR in \S+ s: \d+ by the fast routine; (\d+) by the Gram-Schmidt loop because the routine gave no factor, (\d+) because the check refused its "
        r"factor(?: \(for (\d+) of those without a factor the routine was not asked: it had given none that was taken 3 times in a row\))?", out)]
    shown = [ln[0] for ln in debug_line.findall(out)]
    ok = (code == 0 and per_run and all(a == b and c == 0 and b - d == min(b, 3) for a, b, c, d in per_run) and sum(d for _, _, _, d in per_run) > 0
          and shown.count("not asked again") == sum(d for _, _, _, d in per_run) and shown.count("no factor") == sum(b - d for _, b, _, d in per_run))
    failed += report(ok, "the QR route: the routine is not asked again after three calls in vain", f"exit {code}; per run (through QR, no factor, refused, not asked): {per_run}; "
                     f"lines of SCONE_DEBUG: {shown.count('no factor')} 'no factor', {shown.count('not asked again')} 'not asked again'"
                     "   expected three calls at most in a run of an entry, and the rest not asked", out)
    total += 1

    # 41 unknowns, below the 64 from which the solver asks the routine: left to the loop, and the run is that of --qr gs.
    path41 = write("qr_route_many_rows_41_unknowns.cone", scales_many_rows_plus_one_variable(35))
    runs41 = {}
    for tag in ("fast", "gs"):
        out_dir = os.path.join(OUT, "qr_route_many_rows_41_unknowns_" + tag)
        code, out = solve(path41, ["--qr", tag], out=out_dir)
        runs41[tag] = (code, out, read_file(os.path.join(out_dir, "y.txt")) if os.path.exists(os.path.join(out_dir, "y.txt")) else None)
    nl = by_the_loop(runs41["fast"][1], not_asked)
    ok = (solved(runs41["fast"][0], runs41["fast"][1], 20.0 * S2 + 1.0) and counts(runs41["fast"][1]) is None and nl > 0 and nl == by_the_loop(runs41["gs"][1], "--qr gs")
          and runs41["fast"][2] is not None and runs41["fast"][2] == runs41["gs"][2])
    failed += report(ok, "the QR route: 41 unknowns are left to the loop", f"exit {runs41['fast'][0]}; {nl} factorisations through QR left to the loop for their size; y.txt "
                     f"{'as' if runs41['fast'][2] == runs41['gs'][2] else 'NOT as'} that of --qr gs   expected a solution, the reason in the report and the y.txt of --qr gs", runs41["fast"][1])
    total += 1

    # At the edge of what the precision ladder solves (one row written 1e46 above the others, two unknowns) the last bits
    # decide the verdict; on 4 rows the routine is not asked, so the default and --qr gs end the same, whatever the end.
    path = write("qr_route_one_row_at_1e46.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 2e46 -1e46 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n")
    runs = {}
    for tag in ("fast", "gs"):
        out_dir = os.path.join(OUT, "qr_route_one_row_at_1e46_" + tag)
        if os.path.exists(os.path.join(out_dir, "y.txt")):
            os.remove(os.path.join(out_dir, "y.txt"))
        code, out = solve(path, ["--qr", tag], out=out_dir)
        verdict = re.search(r"^result: (.*)$", out, re.M)
        ypath = os.path.join(out_dir, "y.txt")
        runs[tag] = (code, verdict.group(1) if verdict else None, read_file(ypath) if os.path.exists(ypath) else None, out)
    ok = runs["fast"][:3] == runs["gs"][:3] and runs["fast"][1] is not None and counts(runs["fast"][3]) is None
    failed += report(ok, "the QR route: one_row_at_1e46, the default ends as --qr gs", f"exits {runs['fast'][0]} and {runs['gs'][0]}; verdicts '{runs['fast'][1]}' and "
                     f"'{runs['gs'][1]}'; y.txt {'the same' if runs['fast'][2] == runs['gs'][2] else 'NOT the same'}   expected one verdict and one y.txt", runs["fast"][3])
    total += 1

    # A unitarity record next to one row at 0.5e30, whose centring fails: the factorisations of a failed centring are
    # counted with it and none is passed over (as many as lines of the check under SCONE_DEBUG), and a generic start has
    # no more than its iterations and two.
    path = write("qr_route_row_at_0.5e30_next_to_unitarity.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL 0.5e30 0 -1e30\n")
    code, out = solve(path, ["--qr", "fast"], env={"SCONE_DEBUG": "1"})
    n_lines, n_report = len(debug_line.findall(out)), through_qr(out)
    text_lines = out.split("\n")
    generic = []   # (iterations of a generic start, the factorisations through QR that the report gives it)
    for i, ln in enumerate(text_lines):
        m = re.match(r"(\[\S+\]) generic start[^:]*: .* after (\d+) iterations", ln)
        if m:
            for nxt in text_lines[i + 1:i + 6]:
                k = re.match(re.escape(m.group(1)) + r"   (\d+) factorisations through QR", nxt)
                if k:
                    generic.append((int(m.group(2)), int(k.group(1))))
                    break
    # (a centring that does not give a centred point is reported in one of four ways, by its reason)
    failed_centrings = len(re.findall(r"the centring failed at this precision|the centring did not arrive within its|the centring was stopped|there is no central path of the objective", out))
    with_them = len(re.findall(r"in that centring: \d+ factorisations through QR", out))
    # (a generic start factorises once for its starting point, once for every iteration, and once more for the test of the
    # iterate at which it stops, which is made in the metric of the multipliers and needs the factor)
    ok = code == 0 and n_report > 0 and n_lines == n_report and all(k <= it + 2 for it, k in generic) and with_them <= failed_centrings
    failed += report(ok, "the QR route: a centring that fails keeps its count", f"exit {code}; {n_lines} lines of the check, {n_report} factorisations in the report; "
                     f"{failed_centrings} centrings failed, {with_them} lines for them; generic starts (iterations, factorisations): {generic}"
                     "   expected the two numbers equal, and a generic start with no more factorisations than iterations plus two", out)
    total += 1

    # The default route is the one that the usage text names: without the option the run is that of the option with that
    # word, to the byte of y.txt, and its report does not say the route.
    path = os.path.join(OUT, "qr_route_many_rows_plus_one_variable_at_1e35.cone")
    plain_dir = os.path.join(OUT, "qr_route_many_rows_default")
    code, out = solve(path, [], out=plain_dir)
    named = os.path.join(OUT, "qr_route_many_rows_plus_one_variable_at_1e35_" + (default_route or "fast"), "y.txt")
    ok = (default_route in ("fast", "gs") and code == 0 and gs_says not in out and fast_says not in out and (counts(out) is not None) == (default_route == "fast")
          and os.path.exists(named) and read_file(os.path.join(plain_dir, "y.txt")) == read_file(named))
    failed += report(ok, "the route of --qr without the option", f"exit {code}; the usage text names '{default_route}' as the default; y.txt {'is' if ok else 'IS NOT'} that of "
                     f"--qr {default_route}   expected the run of that route and no line about the route", out)
    total += 1

    # On the tall file at gaps that the default ladder does not reach (entries are added), and from the generic start: under
    # a fault the run is that of --qr gs (exit status, result line, entries added, y.txt); with the routine's own factors
    # every stage's line adds up and the bound is never above the known optimum, 40 sqrt(2) + 1.
    exact = 40.0 * S2 + 1.0
    result_line = lambda out: (re.search(r"^result: (.*)$", out, re.M) or [None, None])[1]
    added = lambda out: re.findall(r"One more entry is added to the ladder, (mp\d+)", out)
    for name, opts, want_added in (("a gap of 1e-45: entries are added to the ladder", ["--gap", "1e-45"], True),
                                   ("the generic start at a gap of 1e-30", ["--no-center", "--gap", "1e-30"], False)):
        tag = "qr_route_many_rows_" + ("added" if want_added else "generic")
        runs = {}
        for which, route, env in (("gs", "gs", None), ("gross", "fast", {"SCONE_QR_FAULT": "gross"}), ("blind", "fast", {"SCONE_QR_FAULT": "blind"}), ("fast", "fast", None)):
            out_dir = os.path.join(OUT, tag + "_" + which)
            if os.path.exists(os.path.join(out_dir, "y.txt")):
                os.remove(os.path.join(out_dir, "y.txt"))
            code, out = solve(path, ["--qr", route] + opts, out=out_dir, env=env)
            ypath = os.path.join(out_dir, "y.txt")
            runs[which] = (code, result_line(out), added(out), read_file(ypath) if os.path.exists(ypath) else None, out)
        gs = runs["gs"]
        same = all(runs[w][:4] == gs[:4] for w in ("gross", "blind"))
        refused = all((counts(runs[w][4]) or (0, 1))[1] == 0 and (counts(runs[w][4]) or (0, 0, 0, 0))[3] > 0 for w in ("gross", "blind"))
        # (an entry that the driver adds factorises in multiprecision: its line gives that as the reason, with either route)
        in_added = [w for k, w in loop_line.findall(runs["gross"][4])]
        said = not want_added or "the fast routine is for a factorisation in double-double" in in_added
        cf = counts(runs["fast"][4])
        fast_ok = (runs["fast"][0] in (0, 1) and runs["fast"][1] is not None and cf is not None and cf[0] == cf[1] + cf[2] + cf[3] and cf[1] > 0
                   and bound(runs["fast"][4]) <= exact * (1 + 1e-12) and (runs["fast"][0] != 0 or solved(runs["fast"][0], runs["fast"][4], exact)))
        ok = gs[0] in (0, 1) and gs[3] is not None and same and refused and said and fast_ok and (bool(gs[2]) or not want_added) and bound(gs[4]) <= exact * (1 + 1e-12)
        failed += report(ok, "the QR route, " + name, f"--qr gs: exit {gs[0]}, entries added {gs[2]}; with the faults 'gross' and 'blind': "
                         f"{'the same run' if same else 'ANOTHER RUN'}, every factor of the routine refused: {refused}; --qr fast: exit {runs['fast'][0]}, "
                         f"entries added {runs['fast'][2]}, counts {cf}   expected the run of --qr gs under the faults, and no bound above the optimum", runs["gross"][4])
        total += 1

    # Two untrue sentences that a README.md describing the routine (one that names src/qr_precond.hpp) must not have: that
    # the check refuses every factor worse than the loop's, and that no copy of the rows is kept.  Another README.md next
    # to the tests, or none, has nothing to check.
    try:
        with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as f:
            readme = " ".join(f.read().split())
    except OSError:
        readme = None
    gone = ["the check refuses every one", "no copy of them is kept"]
    there = ["does not refuse every factor that is worse than the loop's", "one more copy of the rows"]

    def statements(text):
        """of a text that describes the routine: the untrue sentences that it still has, and the statements that it lacks;
        None for a text that does not describe the routine, and for no text"""
        if text is None or "qr_precond.hpp" not in text:
            return None
        return [t for t in gone if t in text], [t for t in there if t not in text]

    found = statements(readme)
    failed += report(found is None or found == ([], []), "the QR route: the README on what the check refuses, and on memory",
                     ("no README.md next to the tests that describes the routine: nothing to check" if found is None else f"still there: {found[0]}; not there: {found[1]}")
                     + "   expected the two untrue sentences gone and the two statements that replace them", "")
    total += 1
    # the rule of that case on four texts: only a text that names the routine is asked for the statements
    texts = ((None, None), ("A solver for cone programmes. Its options are listed below.", None),
             ("src/qr_precond.hpp: the check " + there[0] + "; with --rho the routine works on " + there[1], ([], [])),
             ("src/qr_precond.hpp works in place, and " + gone[1], ([gone[1]], there)))
    got = [statements(text) for text, _ in texts]
    failed += report(got == [want for _, want in texts], "the QR route: which README is asked for the two statements",
                     f"no text, a text that does not name the routine, one that names it and has both, one that has an untrue sentence: {got}"
                     "   expected nothing to check in the first two, nothing wrong in the third, and the fourth caught", "")
    total += 1

    # the option and the developer setting: a word that is not one of theirs ends the run, and the usage text has the option
    disc = write("qr_route_disc.cone", DISC)
    for name, opts, env, want in (("qr_unknown_word", ["--qr", "Fast"], None, "bad value 'Fast' of --qr (fast | gs)"),
                                  ("fault_unknown_word", [], {"SCONE_QR_FAULT": "nonsense"},
                                   "bad value 'nonsense' of the developer setting SCONE_QR_FAULT (false | row | gross | blind)")):
        code, out = solve(disc, opts, env=env)
        failed += report(code == 2 and want in out and "result:" not in out, "the QR route: " + name, f"exit {code}   expected 2 and '{want}'", out)
        total += 1
    code, out = run([SCONE])
    failed += report(code == 2 and " --qr " in out, "the QR route: the usage text has --qr", f"exit {code}", out)
    total += 1
    return failed, total


REPRO = os.path.join(ROOT, "tests", "data", "repro")


def bounds_at_the_border():
    """Files on which a build of the solver printed a bound that the file does not have, or a sentence that is not true
    (tests/data/repro; each was found by a deliberate search for such failures, and its optimum is known exactly,
    without the solver).  What they have in common is a number that the solver knows to far fewer digits than --prec holds: a
    coefficient or an objective that is what an elimination leaves of much larger terms, a normalisation of a matrix
    file that is not a unit vector, a y so large that the products of b.y cancel.

    What is asked of every run is a statement about the two numbers that the report prints, compared exactly as
    decimal fractions with the known optimum: a printed upper bound is never below it, and where the report says that
    y satisfies every constraint the printed b.y is never above it.  A run may end with exit status 1; it may not
    print a bound that is not one.  Then the single sentences: what the driver says when it adds an entry to the
    ladder, which part of an allowance the report names, a file that has a feasible point and was called infeasible,
    the last digit of a printed bound, the objective that --eval-y prints."""
    failed = total = 0
    F = Fraction

    def frac(text):
        try:
            return F(Decimal(text))
        except Exception:
            return None

    def numbers(out):
        lo = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        up = re.search(r"upper bound on the optimum\s+=\s+(\S+)", out)
        res = re.search(r"^result: (.*)$", out, re.M)
        return (frac(lo.group(1)) if lo else None), (frac(up.group(1)) if up else None), (res.group(1) if res else "")

    def sound(code, out, lowest, highest):
        """the optimum is known to lie in [lowest, highest]: is every printed bound one?  (and the words of the judgement)
        Every report of the run is judged (a matrix file that the default reads over all rows and does not certify is
        followed by the run under --metric unitarity: "the reports of one run", above), each by its own words, and the
        last one also by the exit status of the run, which is its own."""
        parts = reports_of(out)
        for k, part in enumerate(parts):
            lo, up, words = numbers(part)
            last = k == len(parts) - 1
            where = "" if len(parts) == 1 else " (in report %d of %d)" % (k + 1, len(parts))
            claims_below = (code == 0 if last else words.startswith("optimal")) or "bound from below" in words or "the certificate holds" in words
            if last and code == 0 and lo is None:
                return False, "exit 0 without a bound" + where
            if up is not None and up < lowest:
                return False, f"the printed upper bound {float(up):.17g} is below {float(lowest):.17g}" + where
            if claims_below and lo is not None and lo > highest:
                return False, f"the printed b.y {float(lo):.17g} is above {float(highest):.17g}" + where
        lo, up, _ = numbers(parts[-1])
        return True, (f"exit {code}; b.y {('%.17g' % float(lo)) if lo is not None else '-'}, upper bound {('%.17g' % float(up)) if up is not None else 'none'}"
                      + (f" (of the last of {len(parts)} reports; the bounds of every report hold)" if len(parts) > 1 else ""))

    def run_file(name, opts, env=None, out=None):
        path = os.path.join(REPRO, name)
        cmd = [SCONE, "--pmp" if name.endswith(".json") else "--cone", path, "--quiet", "--threads", "2"] + (["--out", out] if out else []) + TEST_ARGS + opts
        res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    root = F(10000005, 10000000)          # sqrt(1.000001) = 1.00000049999987... is below this
    rounded = {"SCONE_EXACT_WORK": "0"}   # (the developer setting that makes the reader eliminate in rounded numbers)
    # name, options, environment, the optimum lies between these two, exit status that is asked for (None: either)
    cases = [
        # A row of a block that the solver holds as zero, with the bound that the reader gave it (its one coefficient is
        # not above that bound): a certificate that left such a row out, bound and all, would certify these four below a
        # feasible value.
        ("zerorow_K230.cone", [], None, F(10000004, 10000000), root, None),
        ("zerorow_Q_K230.cone", [], None, F(10000008, 10000000), F(1000001, 1000000), None),
        ("zerorow_farblock_K230.cone", [], None, F(10000004, 10000000), root, None),
        ("zerorow_fuzz_b4_0015.cone", [], None, F(8001, 1000), F(8001, 1000), None),
        ("partrow_K230.cone", [], None, F(1), F(2), 1),   # (the control: the row is not zero as held, and the run ends without certificate)
        # The bound from below: b.y printed as evaluated, without the allowance that the upper bound carries for the same
        # quantity, would give a printed interval above the optimum, or a number far above it called a bound from below.
        ("lb29_M216_s9.cone", [], None, F(2), F(2), None),
        ("lb19_M216_s5.cone", [], None, F(2), F(2), None),
        ("lb13_M224_s7.cone", ["--gap", "1e-4"], None, F(2), F(2), None),
        ("lb13_M223_s24.cone", ["--gap", "8e-6"], None, F(2), F(2), None),
        ("lb13_M219_s3.cone", ["--gap", "5e-10"], None, F(2), F(2), None),
        ("lb13_M221_s7.cone", [], None, F(2), F(2), None),
        ("lb13_M300_s7.cone", [], None, F(2), F(2), None),
        ("lb13_M300_s7_nofar.cone", [], None, F(2), F(2), 0),          # (the same problem with its equalities solved in fractions: solved)
        ("lb13_M300_s7_nofar.cone", [], rounded, F(2), F(2), None),    # (and with the equalities eliminated in rounded numbers)
        ("lowbound_K747.cone", ["--gap", "4e-6"], None, F(299999957, 100000000), F(299999957, 100000000), None),
        ("lowbound_K747.cone", [], None, F(299999957, 100000000), F(299999957, 100000000), None),
        ("active_block_lam.cone", ["--gap", "1e-4"], None, F(299999957, 100000000), F(299999957, 100000000), None),
        ("eqfar0033_k15_o100_J100_c100.cone", [], None, F(74), F(74), None),
        ("eqfar0112_k134_o230_J100_c100.cone", [], None, F(-1687, 5), F(-1687, 5), None),
        ("eqfar0082_k50_o230_J100_c0.cone", [], None, F(10 ** 30 + 91), F(10 ** 30 + 91), None),
        # a matrix file whose objective is -5 times its normalisation: the objective is -5 at every point
        ("norm0013_K80_J100.json", [], None, F(-5), F(-5), None),
        # the last digit of a printed bound: printed to nearest, the upper bound 0.333...3 would be below 1/3
        ("third.cone", ["--gap", "1e-40", "--work", "dd,mp768"], None, F(1, 3), F(1, 3), 0),
        ("twothirds.cone", ["--gap", "1e-45", "--work", "dd,mp768"], None, F(2, 3), F(2, 3), 0),
    ]
    kept = {}
    for name, opts, env, lowest, highest, want_code in cases:
        code, out = run_file(name, opts, env)
        kept[(name, tuple(opts), bool(env))] = (code, out)
        ok, what = sound(code, out, lowest, highest)
        ok = ok and code in (0, 1) and (want_code is None or code == want_code)
        label = name + (" " + " ".join(opts) if opts else "") + (" (rounded elimination)" if env else "")
        failed += report(ok, "bounds: " + label, what + (f"   expected exit status {want_code}" if want_code is not None else "") +
                         "   expected no printed bound that the file does not have", out)
        total += 1

    # The feasible points of the first four files satisfy every constraint of their file, by --eval-y at 2048 bits (where
    # the reader can tell their small coefficients from zero): no upper bound may lie below their objectives.
    for name, point, value in (("zerorow_K230.cone", "zerorow_y_feasible.txt", F(10000004, 10000000)),
                               ("zerorow_Q_K230.cone", "zerorow_Q_y_feasible.txt", F(10000008, 10000000)),
                               ("zerorow_farblock_K230.cone", "zerorow_farblock_y_feasible.txt", F(10000004, 10000000)),
                               ("zerorow_fuzz_b4_0015.cone", "zerorow_fuzz_b4_0015_y.txt", F(8000999, 1000000))):
        code, out = run_file(name, ["--eval-y", os.path.join(REPRO, point), "--prec", "2048"])
        m = re.search(r"objective of the file at this y: (\S+)", out)
        shown = frac(m.group(1)) if m else None
        ok = code == 0 and "this y satisfies every constraint of the file" in out and shown is not None and shown >= value
        failed += report(ok, "bounds: the feasible point of " + name, f"exit {code}; objective there {m.group(1) if m else None}"
                         f"   expected exit status 0 and an objective of at least {float(value):.9g}", out)
        total += 1

    # An objective that does not depend on y has the same value at every y: nothing is subtracted from it for the rounding
    # of y, at 256 bits as at the default precision, and the run ends as solved with both bounds at the value.
    for opts in (["--prec", "256"], []):
        code, out = run_file("flat_scales.cone", opts)
        lo, up, words = numbers(out)
        failed += report(code == 0 and "the objective does not depend on y" in words and lo == 0 and up == 0,
                         "bounds: an objective that does not depend on y" + (", " + " ".join(opts) if opts else ""),
                         f"exit {code}; b.y {lo}, upper bound {up}   expected exit status 0 and both bounds 0", out)
        total += 1

    code, out = kept[("third.cone", ("--gap", "1e-40", "--work", "dd,mp768"), False)]
    lo, up, _ = numbers(out)
    failed += report(code == 0 and up is not None and lo is not None and up >= F(1, 3) >= lo and up - lo <= F(1, 10 ** 38),
                     "bounds: 1/3 lies between the two printed numbers", f"exit {code}", out)
    total += 1

    # Where an allowance, and not the complementarity, misses the gap (lowbound_K747.cone, default options): no entry is
    # added to the ladder, the reason that is given is the objective, and the hint is --prec, not --ortho gs.
    code, out = kept[("lowbound_K747.cone", (), False)]
    ok = (code == 1 and "One more entry is added to the ladder" not in out and "came to the end of its digits" not in out
          and "what the solver holds of the objective against the objective of the file" in out and "A higher --prec holds more of it: --prec " in out
          and "--ortho gs holds them" not in out)
    failed += report(ok, "bounds: an allowance that misses the gap adds no entry, and the hint is --prec", f"exit {code}", out)
    total += 1
    hint = re.search(r"A higher --prec holds more of it: --prec (\d+)", out)
    if hint:   # (the precision that the report names does solve the file)
        code2, out2 = run_file("lowbound_K747.cone", ["--prec", hint.group(1)])
        ok2, what2 = sound(code2, out2, F(299999957, 100000000), F(299999957, 100000000))
        failed += report(ok2 and code2 == 0, "bounds: the --prec that the report names solves the file", what2 + f"   (--prec {hint.group(1)})   expected exit status 0", out2)
        total += 1
    # the block with the smallest eigenvalue of its multiplier is not called "a constraint that is far from active" where
    # the check of the same report lists it as saturated
    code, out = kept[("active_block_lam.cone", ("--gap", "1e-4"), False)]
    failed += report(code in (0, 1) and "lam is that of" not in out, "bounds: the sentence on lam does not call a saturated block far from active", f"exit {code}", out)
    total += 1

    # --eval-y: the objective of the file at a y, with the digits that the rounding of the evaluation leaves.  The y is
    # the one that a run of the file writes; the value is computed here in fractions from the numbers of the file.
    out_dir = os.path.join(OUT, "bounds_lowbound_K747")
    code, out = run_file("lowbound_K747.cone", ["--gap", "4e-6"], out=out_dir)
    ypath = os.path.join(out_dir, "y.txt")
    ok, what = False, f"exit {code}; no y.txt"
    if os.path.exists(ypath):
        with open(os.path.join(REPRO, "lowbound_K747.cone")) as f:
            obj = [F(Decimal(t)) for t in f.read().split("\n")[2].split()[1:]]
        with open(ypath) as f:
            y = [F(Decimal(t)) for t in f.read().split()[2:]]
        exact = obj[0] + sum(c * v for c, v in zip(obj[1:], y))   # (line 3: the constant, then the coefficients)
        code, out = run_file("lowbound_K747.cone", ["--eval-y", ypath])
        m = re.search(r"objective of the file at this y: (\S+)(?:\s+\(known to within (\S+) only)?", out)
        shown, within = (frac(m.group(1)) if m else None), (frac(m.group(2)) if m and m.group(2) else F(0))
        # (without a bound in the line, every digit that is printed must be right)
        tol = within if within else abs(exact) / 10 ** 23
        ok = shown is not None and within is not None and abs(shown - exact) <= tol
        what = f"exit {code}; printed {m.group(1) if m else None}, known to within {m.group(2) if m and m.group(2) else 'its last digit'}; in fractions {float(exact):.17g}"
    failed += report(ok, "bounds: --eval-y prints the objective with the digits that it has", what + "   expected the exact value within what is printed", out)
    total += 1

    # ---- a matrix file whose normalisation is not a unit vector ----
    # A coefficient is e_k - n_k (e_i / n_i) there, computed in fractions from the decimal numbers of the file: where the
    # two terms nearly cancel the block still depends on the variables, and a file with a feasible point is not infeasible.
    for name, opts, never in (("norm_infeasible_K240.json", [], "the problem is infeasible"),
                              ("norm0110_K0_J225.json", ["--prec", "512"], "the problem is infeasible"),
                              ("norm_flat_K240.json", [], "no inequality constraint depends on it"),
                              ("norm_dropped_K240_S245.json", [], "the problem is infeasible"),
                              ("norm_two_K240.json", [], "the problem is infeasible")):
        code, out = run_file(name, opts)
        failed += report(code in (0, 1) and never not in out, "bounds: " + name + (" " + " ".join(opts) if opts else ""),
                         f"exit {code}   expected 0 or 1 and no '{never}': the file has a feasible point, and every block depends on its variables", out)
        total += 1
    return failed, total


# ---- the second attempt on a matrix file ----------------------------------------------------------------------------
# A matrix file with the variables (y1, ..., yN, 1): `normalization` fixes the last one to 1 unless it is given.  A block
# is a list of rows, an entry the coefficients of y1, ..., yN and of the constant.
def second_file(objective, blocks, normalization=None):
    cell = lambda entry: "[" + ", ".join('["%s"]' % c for c in entry) + "]"
    text = ", ".join('{"polynomials": [' + ", ".join("[" + ", ".join(cell(e) for e in row) + "]" for row in b) + "]}" for b in blocks)
    nrm = normalization or ["0"] * (len(objective) - 1) + ["1"]
    return '{"objective": [%s], "normalization": [%s], "PositiveMatrixWithPrefactorArray": [%s]}\n' % (
        ", ".join('"%s"' % c for c in objective), ", ".join('"%s"' % c for c in nrm), text)


# The disc of radius R on y1 and y2, [[R + R y1, R y2], [R y2, R - R y1]], in a file with n variables besides the
# constant: its diagonal entries add up to a constant exactly, so the reader takes it for a bounding block, of 2 rows.
SECOND_DISC = lambda n, R="1": [[(R, "0") + ("0",) * (n - 2) + (R,), ("0", R) + ("0",) * (n - 1)],
                                [("0", R) + ("0",) * (n - 1), ("-" + R, "0") + ("0",) * (n - 2) + (R,)]]
SECOND_ROW = lambda *coefficients: [[tuple(coefficients)]]   # a 1 x 1 block
SECOND_VARIABLE = "SCONE_NO_BOUNDING"   # the internal variable of the second attempt; set by hand, a developer setting
# What the program says of the blocks that its reader took for bounding, where their rows are fewer than the variables:
# how many rows, and how many directions (independent combinations of the variables) they leave unseen at the least.
SECOND_SEEN = ("NOTE: the reader took 1 block of this file for a bounding block (one that bounds the unknowns, as a unitarity disc does); it has %d rows, which "
               "leave at least %d of the %d directions (independent combinations of the unknowns) unseen: %d rows see %d directions at most.")
# The NOTE that stands between the two reports: what was seen, how the first attempt ended, and what follows.
SECOND_FOLLOWS = ("A second attempt follows: the same command line from the start, with no block taken for bounding and the inner product of the change of "
                  "variables over all rows. Everything below this NOTE, to the end of the output of this run, is the report of that second attempt.")
SECOND_NOTE = (SECOND_SEEN + " The run above relied on that reading and %s, possibly because of it: what it advises (to raise --prec, for one) need not apply. "
               + SECOND_FOLLOWS)
SECOND_ENDED, SECOND_STOPPED = "ended without a certificate", "stopped in its change of variables"
# the third line of the second report
SECOND_HEAD = ("  NOTE: this is the second attempt on this file. The first attempt, whose report stands above, did not end with a certificate after its reader had "
               "taken blocks for bounding (the NOTE before this report says which, and what they see). In this attempt no block is taken for bounding, and the "
               "inner product of the change of variables is over all rows")
# The NOTE after the report of a run with several objectives of which some ended with an upper bound and some without.
SECOND_NOT_AGAIN = (SECOND_SEEN + " An objective above that ended without an upper bound may have ended so because of that reading: what is advised there (to "
                    "raise --prec, for one) need not apply. The file is not solved a second time in this run, because %d of its %d objectives ended with an "
                    "upper bound established, which stands as it is reported. In a run on the other objectives alone the file is solved a second time, with "
                    "no block taken for bounding and the inner product of the change of variables over all rows, if none of them ends with an upper bound "
                    "established there.")
# the head line of a report under the variable when it was set by hand
SECOND_DEVELOPER = ("  NOTE: the developer setting SCONE_NO_BOUNDING is in force (environment: SCONE_NO_BOUNDING=%s): no block of the file is taken for bounding, "
                    "the inner product of the change of variables is over all rows, and no second attempt is made: this run is not the solver as the README "
                    "describes it")
SECOND_NOT_STARTED = "NOTE: a second attempt on this file, with no block taken for bounding, could not be started: "
# How that line ends when the executable is not as it was at the start (the same device, inode, size and time of
# change, a regular file); the path stands in front of it.
SECOND_NOT_AS_STARTED = (" is not found as it was when the program was started (a regular file with the same device, inode, size and time of change). "
                         "The run ends as it stands above.")
# the third line of a report under the developer setting that takes the second attempt (and the larger starts) away
SECOND_ONE_ATTEMPT = "  NOTE: the developer setting SCONE_ONE_ATTEMPT is in force (environment: SCONE_ONE_ATTEMPT=1): "


def second_attempt():
    """The reader of a matrix file takes a block for bounding by a test on the numbers of the block, and the change of
    variables then takes its inner product from the rows of the bounding blocks.  A block can pass that test and bound
    nothing.  tests/data/repro/bounding_seed1_K6.json is such a file: its normalisation is a quadratic form of one 2 x 2
    block, v^T M v, as in the mixed-correlator problem of the conformal bootstrap; the three entries of that block are
    then dependent up to the rounding of the file in its 80th digit, and the test takes the block for bounding by a margin
    below that rounding.  The block sees 2 of the 4 directions (independent combinations) of the variables, and a run
    that relies on it ends without a certificate at any --prec from 522 bits on (the mixed-correlator problem itself
    stopped in the change of variables, with the advice to raise --prec).  bounding_seed6_K6.json is the same
    construction with other random numbers: there the rounding has the other sign, the block is not taken for bounding,
    and the run is solved.  The optimum of both is -17/16 (tests/data/repro/README.txt has the proof).

    What the program does about it cannot take a result away.  It runs as it always did.  Only if that run, the first
    attempt, ends with exit status 1 without an upper bound for any objective, on a matrix file whose bounding blocks
    leave directions unseen, does the program start itself again on the same command line (a new process image, with one
    environment variable more), and in that second attempt the reader takes no block for bounding: the inner product is
    over all rows, as for a matrix file without bounding blocks.  The standard output then holds the first report, one
    NOTE, and the second report; the exit status and the files of --out and --outDir are those of the second attempt.

    The cases.  The file that shows it, under several options: the NOTE with its numbers, once; the second report, which
    says at its head what it is and is the report of a run under the variable, word for word but for the times; -17/16
    between its two bounds, compared as exact fractions.  The ways in which a program is started (a relative path,
    through PATH, through a symbolic link, from another directory with relative paths, argv[0] another word) and the
    places to which its output goes (a file, a pipe, one file for both streams): nothing lost, nothing twice.  First
    attempts that end inside the change of variables.  Second attempts that end without a certificate as well, and one
    that ends before it writes: every out.txt is then empty.  Several objectives: all without an upper bound, and some
    with and some without, where no second attempt is made and one NOTE says so.  --eval-y.  The variable set by hand.
    A second attempt that cannot be started, where the run must end as it did before.  Input that cannot be read a
    second time as the first attempt read it (a file that is replaced or written again during the run, objectives or
    the y of --eval-y through a named pipe, objectives on the standard input), and --gap-rule distance: no second
    attempt, and the run is the run that it always was.  And runs that must stay one
    attempt, as they always were: blocks that see every direction; discs that are discs exactly and do not see every
    direction; three hand-made files on which two earlier forms of this repair, which decided while the file was read
    which blocks to rely on, each lost a certificate, and the four files on which the first of them did; a file that
    this repair does not reach (a false bounding block next to a true one, which together see every direction); a
    native file.

    Every command line of this group that names --pmp names --metric unitarity as well, after SCONE_TEST_ARGS: the group
    tests the reading of the reader of a matrix file over the rows of its bounding blocks and the second attempt behind
    it, which that value keeps statement for statement (src/main.cpp, the comment "UNDER --metric all ..., AND THE
    NET").  Under the default, --metric all, a file with blocks of both kinds is read over all rows, its bounding blocks
    in their own frame, and a run on it that does not end with a certificate is followed by the same command line as
    --metric unitarity runs it, this group's second attempt included where that run makes one: the group "metric all"
    tests that, on the files of this group."""
    import time
    failed = total = 0
    F = Fraction

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "second attempt: " + name, what, out)
        total += 1

    def start(cmd, env=None, cwd=None, executable=None):
        """exit status, standard output, standard error"""
        res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None, cwd=cwd, executable=executable)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    def pmp(path, opts=[], quiet=True, env=None, cwd=None, exe=SCONE):
        # (--metric unitarity: the reading that this group tests; see the end of the docstring)
        return start([exe, "--pmp", path] + (["--quiet"] if quiet else []) + ["--threads", "2"] + TEST_ARGS + UNITARITY + opts, env=env, cwd=cwd)

    first_line = lambda ln: re.match(r"^scone \S+: ", ln) is not None   # the line with which every report begins
    count_reports = lambda out: sum(first_line(ln) for ln in out.split("\n"))

    def cut(out, note):
        """The standard output of a run with a second attempt, cut at the NOTE: the first report and the second one.
        (None, None) if it is not of that form: two reports, of which the first begins the output; between them the one
        line `note`; the announcement and the head line of the second report once each, the latter as its third line."""
        lines = out.split("\n")
        heads = [i for i, ln in enumerate(lines) if first_line(ln)]
        if len(heads) != 2 or heads[0] != 0 or heads[1] < 2 or lines[heads[1] - 1] != note:
            return None, None
        if out.count(SECOND_FOLLOWS) != 1 or out.count(SECOND_HEAD) != 1 or out.count("NOTE: the reader took ") != 1:
            return None, None
        if len(lines) < heads[1] + 3 or lines[heads[1] + 2] != SECOND_HEAD:
            return None, None
        return "\n".join(lines[:heads[1] - 1]), "\n".join(lines[heads[1]:])

    def alone(out):
        """the standard output is one report, and nothing in it is of a second attempt or of the variable"""
        return count_reports(out) == 1 and first_line(out.split("\n")[0]) and "NOTE: the reader took " not in out and "second attempt" not in out and SECOND_VARIABLE not in out

    def bounds(rep):
        """the printed bounds of a report as exact fractions, in their order: every b.y, every upper bound (None for one that is not a number)"""
        frac = lambda t: F(Decimal(t)) if re.match(r"^[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?$", t) else None
        return ([frac(t) for t in re.findall(r"(?m)^\s*bound: b\.y\s+=\s+(\S+)", rep)],
                [frac(t) for t in re.findall(r"(?m)^\s*upper bound on the optimum\s+=\s+(\S+)", rep)])

    words = "result: optimal to the requested tolerance, certified at high precision"

    def certified(rep, optima, slack=F(0)):
        """the report has one result for each optimum, in their order, each of them certified, with its optimum between its two printed bounds"""
        lo, up = bounds(rep)
        results = re.findall(r"(?m)^result: .*$", rep)
        return (len(results) == len(optima) and all(r.startswith(words) for r in results) and len(lo) == len(up) == len(optima)
                and all(l is not None and u is not None and l <= o + slack and u >= o - slack and u - l <= F(1, 10 ** 9) * max(F(1), abs(o))
                        for l, u, o in zip(lo, up, optima)))

    def said(rep):
        lo, up = bounds(rep or "")
        show = lambda v: ("%.17g" % float(v)) if v is not None else "none"
        return "b.y %s, upper bound %s" % (", ".join(show(v) for v in lo) or "-", ", ".join(show(v) for v in up) or "-")

    mask = lambda text: re.sub(r"\d+\.\d+(?=s\b)", "T", sdpb_mask(text))   # (also the last column of the iteration tables)
    without_line = lambda text, k: "\n".join(ln for i, ln in enumerate(text.split("\n")) if i != k)
    not_bounding, bounding = "metric from 0 bounding blocks (0 rows)", "metric from 1 bounding blocks (2 rows)"

    # ---- the file that shows it ----
    # (the numbers of the two files are rounded in their 80th digit, and so is their optimum, -17/16: to within 1e-60 here)
    optimum, slack = F(-17, 16), F(1, 10 ** 60)
    seed1, seed6 = os.path.join(REPRO, "bounding_seed1_K6.json"), os.path.join(REPRO, "bounding_seed6_K6.json")
    note1 = SECOND_NOTE % (2, 2, 4, 2, 2, SECOND_ENDED)
    first_default = second_default = None
    for name, opts in (("default options", []), ("--prec 1536", ["--prec", "1536"]), ("--ortho gs", ["--ortho", "gs"]), ("--no-center", ["--no-center"]),
                       ("--work dd,mp256", ["--work", "dd,mp256"])):
        code, out, err = pmp(seed1, opts)
        first, second = cut(out, note1)
        ok = (code == 0 and first is not None and bounding in first and first.count("\nresult: ") == 1 and words not in first and not_bounding in second
              and certified(second, [optimum], slack))
        if not opts and ok:
            first_default, second_default = first, second
        case(ok, "a block that bounds nothing: the file is solved in a second attempt, " + name,
             f"exit {code}; second report: {said(second)}   expected 0, one NOTE between two reports, -17/16 between the two bounds of the second", out + err)
    # The second report is the report of a run in which no block is taken for bounding (the variable set by hand: one
    # attempt, which says so in its third line), but for that line and the times.
    code, out, err = pmp(seed1, env={SECOND_VARIABLE: "1"})
    lines = out.split("\n")
    ok = (code == 0 and count_reports(out) == 1 and len(lines) > 2 and lines[2] == SECOND_DEVELOPER % "1" and "NOTE: the reader took " not in out
          and SECOND_FOLLOWS not in out and not_bounding in out and certified(out, [optimum], slack))
    case(ok, "the variable set by hand: one attempt, no block taken for bounding", f"exit {code}; {said(out)}   expected 0, one report that names the developer setting", out + err)
    case(ok and second_default is not None and mask(without_line(second_default, 2)) == mask(without_line(out, 2)),
         "the second report is the report of such a run", "expected the same lines but for the third one and the times", (second_default or "") + out)
    # One attempt (the developer setting SCONE_ONE_ATTEMPT): one report, which says so in its third line and is, but for
    # that line and the times, the first report of the run above, with exit status 1.
    code, out, err = pmp(seed1, env={"SCONE_ONE_ATTEMPT": "1"})
    lines = out.split("\n")
    ok = (code == 1 and count_reports(out) == 1 and len(lines) > 2 and lines[2].startswith(SECOND_ONE_ATTEMPT) and "NOTE: the reader took " not in out
          and "second attempt" not in out and bounding in out and words not in out and out.count("\nresult: ") == 1 and SECOND_VARIABLE not in out)
    case(ok, "one attempt (SCONE_ONE_ATTEMPT): no second attempt, and the run says so", f"exit {code}; {said(out)}   expected 1, one report that names the developer setting", out + err)
    case(ok and first_default is not None and mask(first_default) == mask(without_line(out, 2).rstrip("\n")),
         "that one attempt is the first attempt of a run without the setting", "expected the same lines but for the third one and the times", (first_default or "") + out)
    # ... and the variable of the second attempt is not read under that setting: with both in the environment blocks are
    # taken for bounding, and the line of the setting says that the variable is not read
    code, out, err = pmp(seed1, env={"SCONE_ONE_ATTEMPT": "1", SECOND_VARIABLE: "1"})
    lines = out.split("\n")
    ok = (code == 1 and count_reports(out) == 1 and len(lines) > 2 and lines[2].startswith(SECOND_ONE_ATTEMPT)
          and "(%s, which is in the environment too, is not read)" % SECOND_VARIABLE in lines[2] and "NOTE: the reader took " not in out and bounding in out
          and words not in out and "the developer setting SCONE_NO_BOUNDING is in force" not in out)
    case(ok, "one attempt, and the variable set by hand is not read", f"exit {code}; {said(out)}   expected 1, one report, a block taken for bounding", out + err)
    # with the iteration log: the lines of each report but those of the log stand once in it, and the reader has
    # reported once in each attempt
    code, out, err = pmp(seed1, quiet=False)
    first, second = cut(out, note1)
    once = lambda rep: (lambda lines: len(lines) == len(set(lines)))([ln for ln in rep.split("\n") if ln.strip() and not ln.startswith("[")])
    ok = code == 0 and first is not None and once(first) and once(second) and err.count("read 21 blocks") == 2 and certified(second, [optimum], slack)
    case(ok, "with the iteration log, nothing is said twice in a report", f"exit {code}   expected 0, and the reader's line once on the standard error in each attempt", out + err)
    # the first attempt ends inside the change of variables (--ortho fast cannot be used with the inner product over a part of the rows):
    # the NOTE says so, and the second attempt, in which the inner product is over all rows, has the route that was asked for
    code, out, err = pmp(seed1, ["--ortho", "fast"])
    first, second = cut(out, SECOND_NOTE % (2, 2, 4, 2, 2, SECOND_STOPPED))
    ok = (code == 0 and first is not None and "result:" not in first and "preconditioning" not in first
          and err.count("--ortho fast: the inner product is over 2 of the 34 constraint rows (those of the norm-bounded blocks)") == 1
          and "change of variables by exact products modulo primes" in second and certified(second, [optimum], slack))
    case(ok, "a first attempt that stops in the change of variables (--ortho fast)", f"exit {code}; second report: {said(second)}   expected 0 and -17/16 between the two bounds", out + err)
    # the two output places: after the second attempt both hold its result, and --eval-y on the y that it wrote is one attempt
    out_dir, folder = os.path.join(OUT, "second_out"), os.path.join(OUT, "second_folder")
    for d in (out_dir, folder):
        shutil.rmtree(d, ignore_errors=True)
    code, out, err = pmp(seed1, ["--out", out_dir, "--outDir", folder])
    first, second = cut(out, note1)
    files = [os.path.join(out_dir, "out.txt"), os.path.join(out_dir, "y.txt"), os.path.join(folder, "out.txt"), os.path.join(folder, "y.txt"),
             os.path.join(folder, "c_minus_By", "c_minus_By.json")]
    texts = [read_file(p).decode() if os.path.exists(p) else "" for p in (files[0], files[2])]
    ok = (code == 0 and first is not None and certified(second, [optimum], slack) and all(os.path.exists(p) for p in files)
          and all(t.startswith('terminateReason = "found primal-dual optimal solution";') for t in texts)
          and first.count("  wrote ") == 2 and second.count("  wrote ") == 2)
    case(ok, "the files of --out and --outDir are those of the second attempt", f"exit {code}   expected 0, and SDPB's words for an optimum in both out.txt", out + err)
    ypath = os.path.join(out_dir, "y.txt")
    code, out, err = pmp(seed1, ["--eval-y", ypath]) if ok else (None, "", "the run that writes y.txt did not end as asked")
    case(code == 0 and alone(out) and out.count("  --eval-y: this y satisfies every constraint of the file (exit status 0)") == 1 and " 0 of 21 blocks violated" in out,
         "--eval-y on the y that the second attempt wrote: one attempt", f"exit {code}   expected 0 and the verdict", out + err)
    code, out, err = pmp(seed1, ["--eval-y", ypath, "--ortho", "fast"]) if ok else (None, "", "the run that writes y.txt did not end as asked")
    first, second = cut(out, SECOND_NOTE % (2, 2, 4, 2, 2, SECOND_STOPPED))
    case(code == 0 and first is not None and "--eval-y: this y" not in first and second.count("  --eval-y: this y satisfies every constraint of the file (exit status 0)") == 1,
         "--eval-y, and a first attempt that stops in the change of variables", f"exit {code}   expected 0 and the verdict in the second report", out + err)
    # --eval-y with a y that violates a constraint: a verdict, which no reading of the blocks changes: one attempt
    code, out, err = pmp(seed1, ["--eval-y", write_y("second_origin.y.txt", ["0"] * 4)])
    case(code == 1 and alone(out) and "--eval-y: this y is NOT shown to satisfy every constraint of the file" in out,
         "--eval-y with a y that violates a constraint: its verdict stands", f"exit {code}   expected 1 and one report", out + err)
    code, out, err = pmp(seed6)
    case(code == 0 and alone(out) and not_bounding in out and certified(out, [optimum], slack),
         "the twin file, whose block is not taken for bounding: one attempt", f"exit {code}; {said(out)}   expected 0 and -17/16 between the two bounds", out + err)
    # The file with its false block (block 6) written twice: four bounding rows for four variables, so Gram-Schmidt counts
    # the directions, and the NOTE gives its count, which depends on its threshold (the two blocks hold the same two rows).
    text = read_file(seed1).decode().split("\n")
    at = [i for i, ln in enumerate(text) if ln.startswith('{"polynomials"')][6]
    twice = write("second_seed1_block6_twice.json", "\n".join(text[:at] + [text[at].rstrip(",") + ","] + text[at:]))
    code, out, err = pmp(twice)
    counted = re.search(r"(?m)^NOTE: the reader took 2 blocks of this file for bounding blocks \(blocks that bound the unknowns, as a unitarity disc does\); they have "
                        r"4 rows, and Gram-Schmidt at 768 bits, run over these rows, counted [1-4] of the 4 directions \(independent combinations of the unknowns\) "
                        r"as unseen by them \(of such a direction these rows keep no more than 2\^-576 of its size once the directions before it are taken out\)\. "
                        r"The run above relied on that reading and ended without a certificate, possibly because of it: .*$", out)
    first, second = cut(out, counted.group(0)) if counted else (None, None)
    case(code == 0 and first is not None and "metric from 2 bounding blocks (4 rows)" in first and certified(second, [optimum], slack),
         "the false block written twice: what Gram-Schmidt counted, as a count", f"exit {code}; second report: {said(second)}   expected 0 and -17/16 between the two bounds", out + err)

    # ---- the ways in which the program is started, and where its output goes ----
    exe = os.path.abspath(SCONE)
    ways = os.path.join(OUT, "second_ways")
    shutil.rmtree(ways, ignore_errors=True)
    os.makedirs(os.path.join(ways, "bin"))
    os.makedirs(os.path.join(ways, "elsewhere", "deep"))
    os.symlink(exe, os.path.join(ways, "bin", "linked-solver"))
    os.symlink(os.path.join("bin", "linked-solver"), os.path.join(ways, "link-to-a-link"))
    shutil.copy(seed1, os.path.join(ways, "elsewhere", "toy.json"))
    path_abs = dict(PATH=os.path.join(ways, "bin") + os.pathsep + os.environ.get("PATH", ""))
    path_rel = dict(PATH="bin" + os.pathsep + os.environ.get("PATH", ""))
    deep = os.path.join(ways, "elsewhere", "deep")
    args = ["--quiet", "--threads", "2"] + TEST_ARGS + UNITARITY
    for name, cmd, env, cwd, executable in (
            ("a relative path", [os.path.relpath(exe, ways), "--pmp", seed1] + args, None, ways, None),
            ("through PATH", ["linked-solver", "--pmp", seed1] + args, path_abs, ways, None),
            ("through a relative entry of PATH", ["linked-solver", "--pmp", seed1] + args, path_rel, ways, None),
            ("a symbolic link", [os.path.join(ways, "bin", "linked-solver"), "--pmp", seed1] + args, None, None, None),
            ("a link to a link, by a relative path", ["./link-to-a-link", "--pmp", seed1] + args, None, ways, None),
            ("argv[0] is another word than the executable", ["not-the-solver", "--pmp", seed1] + args, None, ways, exe),
            ("another directory, relative paths of input and output", [os.path.relpath(exe, deep), "--pmp", "../toy.json", "--out", "results", "--outDir", "folder"] + args, None, deep, None)):
        code, out, err = start(cmd, env=env, cwd=cwd, executable=executable)
        first, second = cut(out, note1)
        ok = code == 0 and first is not None and certified(second, [optimum], slack)
        if "results" in cmd:
            ok = ok and all(os.path.exists(os.path.join(deep, d, "out.txt")) and read_file(os.path.join(deep, d, "out.txt")).startswith(b'terminateReason = "found primal-dual optimal solution";')
                            for d in ("results", "folder"))
        case(ok, "started: " + name,
             f"exit {code}; second report: {said(second)}   expected 0, the two reports and -17/16 between the two bounds of the second", out + err)
    # The standard output into a pipe (the runs above), into a file, appended to a file that has text, and into one file
    # with the standard error: the same text each time, times apart, whole and once.
    code, piped, piped_err = pmp(seed1, quiet=False)
    cmd = [SCONE, "--pmp", seed1, "--threads", "2"] + TEST_ARGS + UNITARITY
    in_file, appended, both = (os.path.join(ways, n) for n in ("stdout.txt", "appended.txt", "both.txt"))
    with open(in_file, "wb") as so, open(os.path.join(ways, "stderr.txt"), "wb") as se:
        code_file = subprocess.run(cmd, stdout=so, stderr=se).returncode
    with open(appended, "wb") as so:
        so.write(b"the text of an earlier run\n")
    with open(appended, "ab") as so, open(os.path.join(ways, "stderr2.txt"), "wb") as se:
        code_appended = subprocess.run(cmd, stdout=so, stderr=se).returncode
    with open(both, "wb") as so:
        code_both = subprocess.run(cmd, stdout=so, stderr=subprocess.STDOUT).returncode
    text_file, text_appended, text_both = (read_file(p).decode("utf-8", "replace") for p in (in_file, appended, both))
    ok = (code == 0 and code_file == 0 and cut(piped, note1)[0] is not None and mask(text_file) == mask(piped)
          and mask(read_file(os.path.join(ways, "stderr.txt")).decode()) == mask(piped_err))
    case(ok, "the standard output into a file is what a pipe receives", f"exits {code}, {code_file}   expected 0, 0 and the same text but for the times", text_file[-2000:])
    case(code_appended == 0 and mask(text_appended) == "the text of an earlier run\n" + mask(piped),
         "the standard output appended to a file that has text", f"exit {code_appended}   expected 0, the text that was there and then the same text", text_appended[-2000:])
    # (in one file the lines of the standard error stand among those of the standard output, each whole: without them the text is that of the pipe)
    err_lines = [ln for ln in piped_err.split("\n") if ln]
    kept, taken = [], 0
    for ln in text_both.split("\n"):
        if ln in err_lines:
            taken += 1
        else:
            kept.append(ln)
    case(code_both == 0 and mask("\n".join(kept)) == mask(piped) and taken == len(err_lines),
         "the standard output and the standard error into one file", f"exit {code_both}; {taken} lines of the standard error   expected 0, {len(err_lines)} such lines, "
         "and without them the same text", text_both[-2000:])

    # ---- a second attempt that does not end with a certificate either ----
    # The unit disc on y1 and y2, -2 <= y3 <= 2, and y4 >= -2, maximise y1 + y2 + y3 (sqrt 2 + 2): no end along y4 and no
    # certificate whatever the reader takes for bounding, so both attempts end with exit status 1, and there is no third.
    root2 = Decimal(2).sqrt()
    flat = [SECOND_ROW("0", "0", "-1", "0", "2"), SECOND_ROW("0", "0", "1", "0", "2"), SECOND_ROW("0", "0", "0", "1", "2")]
    flat_file = write("second_flat_direction.json", second_file(["1", "1", "1", "0", "0"], [SECOND_DISC(4)] + flat))
    for d in (out_dir, folder):
        shutil.rmtree(d, ignore_errors=True)
    code, out, err = pmp(flat_file, ["--out", out_dir, "--outDir", folder])
    first, second = cut(out, note1)
    no_certificate = "result: NOT solved: no certificate."
    lows = bounds(out)[0]
    ok = (code == 1 and first is not None and first.count(no_certificate) == 1 and second.count(no_certificate) == 1 and out.count("\nresult: ") == 2
          and len(lows) == 2 and all(v is not None and v <= F(root2) + 2 + F(1, 10 ** 9) for v in lows)
          and all(read_file(os.path.join(d, "out.txt")).startswith(b'terminateReason = "not converged: no certificate, no upper bound is established";') for d in (out_dir, folder)))
    case(ok, "a problem without a certificate: two attempts, and no third", f"exit {code}; {said(out)}   expected 1, two reports, and no b.y above sqrt 2 + 2", out + err)
    # under the variable there is one attempt, whatever its end
    code, out, err = pmp(flat_file, env={SECOND_VARIABLE: "1"})
    case(code == 1 and count_reports(out) == 1 and SECOND_FOLLOWS not in out and out.count(no_certificate) == 1 and out.split("\n")[2] == SECOND_DEVELOPER % "1",
         "the variable set by hand: one attempt, also where it ends without a certificate", f"exit {code}   expected 1 and one report", out + err)
    forged = "1:e:1:2:6:4:0:768"
    code, out, err = pmp(flat_file, env={SECOND_VARIABLE: forged})
    case(code == 1 and count_reports(out) == 1 and "NOTE: the reader took " not in out and out.split("\n")[2] == SECOND_DEVELOPER % forged,
         "the variable with the number of another process is the developer setting", f"exit {code}   expected 1, one report, and no NOTE of a second attempt", out + err)
    # The same file with the disc at radius 1e150: the second attempt, over all rows, is refused before it solves (outside
    # the range of the iteration), and every out.txt is then empty: the words of the first attempt do not stand for it.
    far_file = write("second_flat_direction_radius_1e150.json", second_file(["1", "1", "1", "0", "0"], [SECOND_DISC(4, "1e150")] + flat))
    for d in (out_dir, folder):
        shutil.rmtree(d, ignore_errors=True)
    code, out, err = pmp(far_file, ["--out", out_dir, "--outDir", folder])
    first, second = cut(out, note1)
    ok = (code == 1 and first is not None and first.count(no_certificate) == 1 and first.count("  wrote ") == 2 and "result:" not in second and "  wrote " not in second
          and "outside the range of the iteration" in err
          and all(os.path.exists(os.path.join(d, "out.txt")) and os.path.getsize(os.path.join(d, "out.txt")) == 0 for d in (out_dir, folder)))
    case(ok, "a second attempt that ends before it writes leaves every out.txt empty", f"exit {code}   expected 1, the refusal of the second attempt, and two empty out.txt", out + err)

    # ---- several objectives ----
    # Both without an upper bound in the first attempt, both certified in the second: the objective of the toy, and half of it.
    numbers = json.loads(read_file(seed1).decode())["objective"]
    halves = [format(Decimal(v) * Decimal("0.5"), "f") for v in numbers]
    objs = write("second_two_objectives.txt", PMP_LIST + "whole: " + " ".join(numbers) + "\nhalf: " + " ".join(halves) + "\n")
    for d in (out_dir, folder):
        shutil.rmtree(d, ignore_errors=True)
    code, out, err = pmp(seed1, ["--objectives", objs, "--out", out_dir, "--outDir", folder])
    first, second = cut(out, note1)
    ok = (code == 0 and first is not None and first.count("\nresult: ") == 2 and words not in first and certified(second, [optimum, optimum / 2], slack)
          and all(read_file(os.path.join(d, label, "out.txt")).startswith(b'terminateReason = "found primal-dual optimal solution";')
                  for d in (out_dir, folder) for label in ("whole", "half")))
    case(ok, "two objectives, both without an upper bound: both are solved in the second attempt", f"exit {code}; second report: {said(second)}   expected 0, -17/16 and -17/32", out + err)
    # One with an upper bound and one without: y1 + y2 + y3 - y4 (optimum sqrt 2 + 4) is certified, y1 + y2 + y3 is not;
    # the certificate stands, no second attempt is made, and the report gets one NOTE.
    objs = write("second_bounded_and_flat.txt", PMP_LIST + "bounded: 1 1 1 -1 0\nflat: 1 1 1 0 0\n")
    for d in (out_dir, folder):
        shutil.rmtree(d, ignore_errors=True)
    code, out, err = pmp(flat_file, ["--objectives", objs, "--out", out_dir, "--outDir", folder])
    lines = out.rstrip("\n").split("\n")
    lo, up = bounds(out)
    ok = (code == 1 and count_reports(out) == 1 and lines[-1] == SECOND_NOT_AGAIN % (2, 2, 4, 2, 2, 1, 2) and out.count("NOTE: the reader took ") == 1
          and SECOND_FOLLOWS not in out and out.count("\nresult: ") == 2 and out.count(words) == 1 and out.count(no_certificate) == 1
          and len(lo) == 2 and len(up) == 2 and lo[0] is not None and up[0] is not None and lo[0] <= F(root2) + 4 + F(1, 10 ** 20) and up[0] >= F(root2) + 4 - F(1, 10 ** 20)
          and all(read_file(os.path.join(d, "bounded", "out.txt")).startswith(b'terminateReason = "found primal-dual optimal solution";') for d in (out_dir, folder))
          and all(read_file(os.path.join(d, "flat", "out.txt")).startswith(b'terminateReason = "not converged: no certificate') for d in (out_dir, folder)))
    case(ok, "two objectives, one certified and one not: no second attempt, and one NOTE", f"exit {code}; {said(out)}   expected 1, one report, and the certificate of the first objective as it is", out + err)
    # the objective without an upper bound in a run of its own: the second attempt is made, as that NOTE says
    objs = write("second_flat_alone.txt", PMP_LIST + "flat: 1 1 1 0 0\n")
    code, out, err = pmp(flat_file, ["--objectives", objs])
    first, second = cut(out, note1)
    case(code == 1 and first is not None and out.count(no_certificate) == 2, "the objective without an upper bound, in a run of its own: two attempts",
         f"exit {code}   expected 1 and two reports", out + err)

    # ---- a second attempt that cannot be started ----
    # The executable is a copy, which is removed, touched or made not executable while the first attempt is at work: one
    # report, exit status 1, and one line on the standard error.  `held` makes the change while the program cannot have
    # ended: its report, twenty objectives without an upper bound, is longer than the pipe that the test does not yet read.
    import select
    MANY = 20
    many = write("second_twenty_objectives.txt", PMP_LIST + "".join("o%d: %s\n" % (k, " ".join(format(Decimal(v) * k, "f") for v in numbers)) for k in range(1, MANY + 1)))
    many_optima = [optimum * k for k in range(1, MANY + 1)]
    longer_than_a_pipe = 2 * 65536

    def held(cmd, change, stdin=None):
        """Starts the program with its standard output in a pipe, waits until the first bytes of the report can be read,
        calls change() and reads the output only then: exit status, standard output, standard error, and whether the
        program was still at work when change() had returned (it is, when its report is longer than a pipe holds)."""
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=stdin)
        arrived = bool(select.select([proc.stdout], [], [], 120.0)[0])
        if arrived:
            change()
        at_work = arrived and proc.poll() is None
        if not arrived:
            proc.kill()
        out, err = (t.decode("utf-8", "replace") for t in proc.communicate())
        return proc.returncode, out, err, at_work and len(out.encode()) > longer_than_a_pipe

    with open(exe, "rb") as f:
        magic = f.read(4)
    binary = magic in (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xfe\xed\xfa\xce", b"\xca\xfe\xba\xbe")
    many_args = ["--objectives", many, "--quiet", "--threads", "2"] + TEST_ARGS + UNITARITY
    if not binary:
        # (a script that stands in for the solver holds the report back until the run has ended, and may read the standard input itself)
        NOT_RUN.append("(7 cases of the group \"second attempt\" were not run, which change the executable or an input file while the first attempt is at work, "
                       "or give the objectives in a file on the standard input: the solver is started through a script)")
    else:
        def touch_it(p):
            st = os.stat(p)
            os.utime(p, (st.st_atime, st.st_mtime + 7))

        for name, change, want in (("the executable is removed", lambda p: os.remove(p), SECOND_NOT_AS_STARTED),
                                   ("the executable gets another time of change, and is the same file", touch_it, SECOND_NOT_AS_STARTED),
                                   ("the executable may no longer be executed", lambda p: os.chmod(p, 0o644), ": Permission denied. The run ends as it stands above.")):
            copy = os.path.join(ways, "copy-of-the-solver")
            if os.path.lexists(copy):
                os.remove(copy)
            shutil.copy2(exe, copy)
            code, out, err, at_work = held([copy, "--pmp", seed1] + many_args, lambda: change(copy))
            ok = (at_work and code == 1 and count_reports(out) == 1 and "NOTE: the reader took " not in out and out.count(no_certificate) == MANY
                  and err.count(SECOND_NOT_STARTED) == 1 and err.rstrip("\n").endswith(want) and err.count("\n") == 1)
            case(ok, "a second attempt that cannot be started: " + name,
                 f"exit {code}; the change was made while the first attempt was at work: {at_work}   expected 1, one report, and one line on the standard error", out[-3000:] + err)
            if os.path.lexists(copy):
                os.remove(copy)

    # ---- input that cannot be read a second time as the first attempt read it: no second attempt ----
    # A second attempt opens every input file again: it is made only if each (the matrix file, the file of --objectives,
    # the file of --eval-y) is a regular file, still the one that was there when the run began, and read from its
    # beginning by a reader that opens it now.  Otherwise the run is one attempt, and nothing is said.
    def as_it_always_was(code, out, err, results, said=""):
        """one report with that many results and no certificate among them, exit status 1, and on the standard error what the run always said there"""
        return code == 1 and alone(out) and out.count("\nresult: ") == results and words not in out and "NOTE" not in err and "second attempt" not in err and err == said

    if binary:
        # (the control: the same command with nothing changed makes its second attempt, and certifies the twenty objectives)
        code, out, err, at_work = held([SCONE, "--pmp", seed1] + many_args, lambda: None)
        first, second = cut(out, note1)
        case(at_work and code == 0 and first is not None and first.count(no_certificate) == MANY and certified(second, many_optima, slack * MANY),
             "twenty objectives, all without an upper bound, and nothing changed meanwhile: the second attempt is made",
             f"exit {code}   expected 0, two reports, and the twenty optima between the bounds of the second", out[-3000:] + err)

        # the matrix file is replaced by a copy of itself (another file with the same bytes) while the first attempt is at work
        replaced = os.path.join(ways, "replaced.json")
        shutil.copy(seed1, replaced)

        def replace_it():
            shutil.copy(seed1, replaced + ".new")
            os.replace(replaced + ".new", replaced)

        code, out, err, at_work = held([SCONE, "--pmp", replaced] + many_args, replace_it)
        case(at_work and as_it_always_was(code, out, err, MANY) and out.count(no_certificate) == MANY,
             "the matrix file is replaced by a copy of itself during the run: no second attempt",
             f"exit {code}; the change was made while the first attempt was at work: {at_work}   expected 1, one report, nothing on the standard error", out[-3000:] + err)
        # the file of --objectives gets another time of change while the first attempt is at work
        rewritten = os.path.join(ways, "rewritten_objectives.txt")
        shutil.copy(many, rewritten)

        def write_it_again():
            st = os.stat(rewritten)
            os.utime(rewritten, (st.st_atime, st.st_mtime + 7))

        code, out, err, at_work = held([SCONE, "--pmp", seed1, "--objectives", rewritten, "--quiet", "--threads", "2"] + TEST_ARGS + UNITARITY, write_it_again)
        case(at_work and as_it_always_was(code, out, err, MANY) and out.count(no_certificate) == MANY,
             "the file of --objectives is written again during the run: no second attempt",
             f"exit {code}; the change was made while the first attempt was at work: {at_work}   expected 1, one report, nothing on the standard error", out[-3000:] + err)

    def through_a_pipe(option, text, opts):
        """The run whose file of `option` is a named pipe, into which the test writes `text` once and which it then
        closes: exit status, standard output, standard error; the exit status is None if the run had not ended two
        minutes after that (it is then ended here)."""
        fifo = os.path.join(ways, "input.fifo")
        if os.path.lexists(fifo):
            os.remove(fifo)
        os.mkfifo(fifo)
        proc = subprocess.Popen([SCONE, "--pmp", seed1, option, fifo, "--quiet", "--threads", "2"] + TEST_ARGS + UNITARITY + opts, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        # (the pipe can be opened for writing when the program has opened it for reading.  Tried every hundredth of a
        # second, for two minutes at most and while the program runs, so that nothing waits for ever.)
        pipe, waited = None, 0.0
        while pipe is None and proc.poll() is None and waited < 120.0:
            try:
                pipe = os.open(fifo, os.O_WRONLY | os.O_NONBLOCK)
            except OSError:
                time.sleep(0.01)
                waited += 0.01
        if pipe is not None:
            os.set_blocking(pipe, True)
            os.write(pipe, text.encode())
            os.close(pipe)
        ended = True
        try:
            out, err = proc.communicate(timeout=120.0 if pipe is not None else 1.0)
        except subprocess.TimeoutExpired:
            ended = False
            proc.kill()
            out, err = proc.communicate()
        os.remove(fifo)
        return (proc.returncode if ended and pipe is not None else None), out.decode("utf-8", "replace"), err.decode("utf-8", "replace")

    if not hasattr(os, "mkfifo"):
        NOT_RUN.append("(2 cases of the group \"second attempt\" on input that comes through a named pipe were not run: this system has no named pipes)")
    else:
        # the objectives through a named pipe: a second attempt would wait at the pipe for a writer that does not come
        code, out, err = through_a_pipe("--objectives", PMP_LIST + "only: " + " ".join(numbers) + "\n", [])
        case(code is not None and as_it_always_was(code, out, err, 1) and out.count(no_certificate) == 1,
             "the objectives come through a named pipe: no second attempt, and the run ends",
             f"exit {code} (None: the run did not end)   expected 1, one report, nothing on the standard error", out[-3000:] + err)
        # the y of --eval-y through a named pipe, and a first attempt that stops in its change of variables (--ortho fast)
        # (the y is the origin: the first attempt reads it, checks it against the file, and stops before it gives a verdict)
        code, out, err = through_a_pipe("--eval-y", "4 1\n0\n0\n0\n0\n", ["--ortho", "fast"])
        case(code == 1 and alone(out) and "result:" not in out and "--eval-y: this y" not in out and "NOTE" not in err and "second attempt" not in err
             and err.count("--ortho fast: the inner product is over 2 of the 34 constraint rows (those of the norm-bounded blocks)") == 1,
             "the y of --eval-y comes through a named pipe, and the first attempt stops in the change of variables: no second attempt",
             f"exit {code} (None: the run did not end)   expected 1, one report, and on the standard error the one line of the change of variables", out[-3000:] + err)
    # The objectives on the standard input.  From a pipe: /dev/stdin is no regular file, and no second attempt is made.
    one_objective = PMP_LIST + "only: " + " ".join(numbers) + "\n"
    stdin_args = [SCONE, "--pmp", seed1, "--objectives", "/dev/stdin", "--quiet", "--threads", "2"] + TEST_ARGS + UNITARITY
    res = subprocess.run(stdin_args, input=one_objective.encode(), capture_output=True)
    code, out, err = res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")
    case(as_it_always_was(code, out, err, 1) and out.count(no_certificate) == 1, "the objectives on the standard input, from a pipe: no second attempt",
         f"exit {code}   expected 1, one report, nothing on the standard error", out[-3000:] + err)
    # From a regular file, /dev/stdin is a regular file by its path, and what opening it again gives depends on the system:
    # on Linux the file anew, so the second attempt reads the objectives and solves the file; on macOS the descriptor of
    # the standard input, already at its end, so no second attempt is made.
    in_file = write("second_one_objective.txt", one_objective)
    if not binary:
        pass   # (counted in the note above)
    elif sys.platform.startswith("linux") or sys.platform == "darwin":
        with open(in_file, "rb") as source:
            res = subprocess.run(stdin_args, stdin=source, capture_output=True)
        code, out, err = res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")
        if sys.platform == "darwin":
            case(as_it_always_was(code, out, err, 1) and out.count(no_certificate) == 1,
                 "the objectives on the standard input, from a file (macOS: a reader of /dev/stdin does not begin anew): no second attempt",
                 f"exit {code}   expected 1, one report, nothing on the standard error", out[-3000:] + err)
        else:
            first, second = cut(out, note1)
            case(code == 0 and first is not None and first.count(no_certificate) == 1 and certified(second, [optimum], slack) and "no objective in this file" not in err,
                 "the objectives on the standard input, from a file (Linux: a reader of /dev/stdin begins anew): the second attempt reads them again",
                 f"exit {code}; second report: {said(second)}   expected 0, two reports, and -17/16 between the two bounds of the second", out[-3000:] + err)
    else:
        NOT_RUN.append("(1 case of the group \"second attempt\" on objectives that a file gives on the standard input was not run: it is written for Linux and for macOS)")

    # ---- --gap-rule distance: no second attempt ----
    # Under that rule a run can end with exit status 0 on an estimate, which no second attempt may cause: the run is the
    # run under SCONE_ONE_ATTEMPT but for the line of the setting.
    code, out, err = pmp(seed1, ["--gap-rule", "distance"])
    code1, out1, err1 = pmp(seed1, ["--gap-rule", "distance"], env={"SCONE_ONE_ATTEMPT": "1"})
    case(code == 1 and code1 == 1 and alone(out) and out.count("\nresult: ") == 1 and "ESTIMATE of --gap-rule distance" not in out and words not in out
         and err == err1 and "NOTE" not in err and mask(out) == mask(without_line(out1, 2)),
         "--gap-rule distance: no second attempt, and the run is the run that it always was",
         f"exits {code}, {code1}   expected 1, 1, one report, and the report of the run under SCONE_ONE_ATTEMPT=1 but for the line of the setting", out + err + out1)

    # ---- runs that are one attempt ----
    # Blocks that see every direction: the head of the report, word for word but for the times and the name of the file.
    for name, head in (
            ("tiny.json",
             ["  threads 2; --prec 768 bits: the precision of the data and of the final checks (and of Gram-Schmidt, if it computes the change of variables)",
              "  variables 2; blocks 3 (1x1: 1, 2x2: 1, larger: 1); constraint rows 5",
              "  block reduction: 2 blocks depend on fewer amplitudes than matrix entries (5 rows saved of 10)",
              "  read + reduce: T s",
              "  preconditioning: T s (change of variables by Gram-Schmidt at 768 bits: T s); metric from 2 bounding blocks (4 rows); cancellation depth of the basis ~ 2^0 (1e0)",
              "    Gram-Schmidt because the inner product is over 4 of the 5 constraint rows (those of the norm-bounded blocks), and the exact products modulo primes "
              "handle only the inner product over all rows"]),
            ("medium.json",
             ["  threads 2; --prec 768 bits: the precision of the data and of the final checks (and of Gram-Schmidt, if it computes the change of variables)",
              "  variables 13; blocks 47 (1x1: 3, 2x2: 39, larger: 5); constraint rows 129",
              "  block reduction: 42 blocks depend on fewer amplitudes than matrix entries (48 rows saved of 177)",
              "  1 constant blocks dropped (0 of them NOT positive semidefinite)",
              "  read + reduce: T s",
              "  preconditioning: T s (change of variables by Gram-Schmidt at 768 bits: T s); metric from 39 bounding blocks (78 rows); cancellation depth of the basis ~ 2^10 (1e3)",
              "    Gram-Schmidt because the inner product is over 78 of the 129 constraint rows (those of the norm-bounded blocks), and the exact products modulo primes "
              "handle only the inner product over all rows"])):
        # (the options of SCONE_TEST_ARGS are left out: --ortho, --threads and --prec are named in these lines)
        code, out, err = start([SCONE, "--pmp", os.path.join(SDPB_REF, name), "--threads", "2"] + UNITARITY)
        got = re.sub(r"\d+\.\d+(?= s\b)", "T", out).split("\n")
        log = next((i for i, ln in enumerate(got) if ln.startswith("[")), len(got))
        case(code == 0 and got[1:log] == head and alone(out) and words in out, "bounding blocks that see every direction, " + name,
             f"exit {code}; {log - 1} lines of the head   expected 0 and the {len(head)} lines of the head as they always were", "\n".join(got[:log]) + err[-300:])
    # Discs that are discs exactly and do not see every direction: the unit disc on y1 and y2 next to constraints on y3
    # (and y4), certified by the first attempt with the metric of the disc.  One file for each way in which the reader
    # hands on its blocks.
    up3 = [[("0", "0", "-1", "2"), ("0", "0", "0", "0.5")], [("0", "0", "0", "0.5"), ("0", "0", "0", "1")]]     # [[2 - y3, 1/2], [1/2, 1]]: y3 <= 7/4
    down3 = [[("0", "0", "1", "2"), ("0", "0", "0", "0.5")], [("0", "0", "0", "0.5"), ("0", "0", "0", "1")]]    # [[2 + y3, 1/2], [1/2, 1]]: y3 >= -7/4
    lo3, hi3 = SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "2")                                    # y3 <= 2 and y3 >= -2
    pair = [SECOND_ROW("0", "0", "1", "-1", "0"), SECOND_ROW("0", "0", "-1", "1", "0")]                           # y3 - y4 >= 0 and -(y3 - y4) >= 0
    ends = [SECOND_ROW("0", "0", "-1", "0", "2"), SECOND_ROW("0", "0", "0", "1", "2")]                            # y3 <= 2 and y4 >= -2
    for way, text, exact, metric in (
            ("no 1 x 1 block", second_file(["1", "1", "1", "0"], [SECOND_DISC(3), up3, down3]), root2 + Decimal("1.75"), "1 bounding blocks (2 rows)"),
            ("1 x 1 blocks and no pair", second_file(["1", "1", "1", "0"], [SECOND_DISC(3), lo3, hi3]), root2 + 2, "1 bounding blocks (2 rows)"),
            ("two discs, with as many rows as there are variables and more", second_file(["1", "1", "1", "0"], [SECOND_DISC(3), SECOND_DISC(3, "2"), lo3, hi3]), root2 + 2,
             "2 bounding blocks (4 rows)"),
            ("a pair of opposite 1 x 1 blocks, read as an equality", second_file(["1", "1", "1", "0", "0"], [SECOND_DISC(4)] + pair + ends), root2 + 2, "1 bounding blocks (2 rows)")):
        path = write("second_disc_%s.json" % way.split(",")[0].replace(" ", "_"), text)
        code, out, err = pmp(path)
        case(code == 0 and alone(out) and "metric from " + metric in out and out.count("  1 directions are not seen by those blocks at all") == 1
             and certified(out, [F(exact)], F(1, 10 ** 20)), "an exact disc that does not see every direction: one attempt, " + way,
             f"exit {code}; {said(out)}   expected 0, the optimum {float(exact):.15g}, the metric of the disc and one report", out + err)
    # Three hand-made files, each with a bounding block that is one in fact and leaves y3 unseen, each certified by the
    # first attempt:
    #   a very elongated block [[1 + 2 y1, x y1 + y2], [x y1 + y2, 1 - 2 t y1]], t = 1e-80, x = 2e-40: optimum
    #   5e79 - 1e40 + 5/2 to within 1;
    #   an exact disc of radius C = 77...7 (150 digits) under the normalisation n = (0.1, 0.3, 0.7, 0.9, 1): optimum
    #   C / 1e150 + 2;
    #   a disc to 90 digits only, [[R + R y1 + 1e60 y3, R y2], [R y2, R - R y1]] with R = 1e150: optimum sqrt 2 + 2.
    t80, x40 = "2e-80", "2e-40"
    elongated = second_file(["1", "1", "1", "0"], [[[("2", "0", "0", "1"), (x40, "1", "0", "0")], [(x40, "1", "0", "0"), ("-" + t80, "0", "0", "1")]],
                                                   SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "3")])
    nrm = [Decimal("0.1"), Decimal("0.3"), Decimal("0.7"), Decimal("0.9"), Decimal(1)]
    with decimal.localcontext() as ctx:
        ctx.prec = 400
        lifted = lambda const, lin: tuple(format(Decimal(const) * nrm[k] + Decimal(lin[k]), "f") for k in range(4)) + (format(Decimal(const), "f"),)
        C = "7" * 150
        e00, e11, e10 = lifted(C, (1, 1, 1, 0)), lifted(C, (-1, -1, -1, 0)), lifted(0, (1, -1, 0, 0))
        rows = [lifted(10, (0, 0, -1, 0)), lifted(10, (0, 0, 1, 0)), lifted(2, (0, 0, 0, -1)), lifted(3, (0, 0, 0, 1))]
    not_unit = second_file(["1e-150", "1e-150", "1e-150", "1", "0"], [[[e00, e10], [e10, e11]]] + [[[r]] for r in rows], normalization=[format(v, "f") for v in nrm])
    R = "1e150"
    to_90_digits = second_file(["1", "1", "1", "0"], [[[(R, "0", "1e60", R), ("0", R, "0", "0")], [("0", R, "0", "0"), ("-" + R, "0", "0", R)]],
                                                     SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "3")])
    for name, text, exact, room in (
            ("a very elongated bounding block", elongated, F(5 * 10 ** 79 - 10 ** 40) + F(5, 2), F(1)),
            ("an exact disc under a normalisation that is not a unit vector", not_unit, F(int("7" * 150), 10 ** 150) + 2, F(1, 10 ** 100)),
            ("a disc to 90 digits, written at radius 1e150", to_90_digits, F(root2) + 2, F(1, 10 ** 20))):
        path = write("second_kept_%s.json" % name.split(",")[0].replace(" ", "_"), text)
        code, out, err = pmp(path)
        case(code == 0 and alone(out) and bounding in out and certified(out, [exact], room), "a certificate that earlier forms of the repair lost is kept: " + name,
             f"exit {code}; {said(out)}   expected 0, one report with the metric of the block, and the optimum between its two bounds", out + err)
    # An exact disc on y1 and y2 written at radius 1e150, 1e200 and 1e-200 (every number of its block times that), next to
    # -3 <= y3 <= 2, optimum sqrt 2 + 2; and norm0013_K80_J100.json, whose one bounding block has one row for two
    # variables and whose objective is -5 at every point.  Each is certified by the first attempt.
    for radius in ("1e150", "1e200", "1e-200"):
        path = write("second_exact_disc_radius_%s.json" % radius,
                     second_file(["1", "1", "1", "0"], [SECOND_DISC(3, radius), SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "3")]))
        code, out, err = pmp(path)
        case(code == 0 and alone(out) and bounding in out and out.count("  1 directions are not seen by those blocks at all") == 1 and certified(out, [F(root2) + 2], F(1, 10 ** 20)),
             "a certificate that the first form of the repair lost is kept: an exact disc written at radius " + radius,
             f"exit {code}; {said(out)}   expected 0, one report with the metric of the disc, and sqrt 2 + 2 between its two bounds", out + err)
    code, out, err = pmp(os.path.join(REPRO, "norm0013_K80_J100.json"))
    case(code == 0 and alone(out) and "metric from 1 bounding blocks (1 rows)" in out and out.count("  1 directions are not seen by those blocks at all") == 1
         and certified(out, [F(-5)], F(1, 10 ** 9)), "a certificate that the first form of the repair lost is kept: norm0013_K80_J100.json",
         f"exit {code}; {said(out)}   expected 0, one report with the metric of its bounding block, and -5 between its two bounds", out + err)
    # bounding_two_blocks_K12.json: a block that bounds nothing next to one that does, which together see every
    # direction, so no second attempt is made and the run ends without a certificate (optimum -17/16).  The case records
    # that limit: a change that solves this file changes the case.
    two_blocks = os.path.join(REPRO, "bounding_two_blocks_K12.json")
    code, out, err = pmp(two_blocks)
    lo, up = bounds(out)
    case(code == 1 and alone(out) and "metric from 2 bounding blocks (4 rows)" in out and "directions are not seen by those blocks" not in out
         and out.count(no_certificate) == 1 and len(lo) == 1 and lo[0] is not None and lo[0] <= optimum + F(1, 10 ** 9) and up == [None],
         "a false bounding block next to a true one, which together see every direction: not solved, one attempt",
         f"exit {code}; {said(out)}   expected 1, one report, no upper bound, and no b.y above -17/16", out + err)
    code, out, err = pmp(two_blocks, env={SECOND_VARIABLE: "1"})
    case(code == 0 and count_reports(out) == 1 and out.split("\n")[2] == SECOND_DEVELOPER % "1" and not_bounding in out and certified(out, [optimum], slack),
         "the same file with no block taken for bounding (the variable set by hand)", f"exit {code}; {said(out)}   expected 0 and -17/16 between the two bounds", out + err)
    # a native file says which of its records bound the variables: one attempt, whatever they see, with or without the variable
    path = write("second_native.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 1 1\nD 1 0 0 1 0 0 1 0 0\nL 2 0 0 -1\nL 2 0 0 1\n")
    cmd = [SCONE, "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS + ["--metric", "unitarity"]
    code, out, err = start(cmd)
    code2, out2, err2 = start(cmd, env={SECOND_VARIABLE: "1"})
    case(code == 0 and code2 == 0 and alone(out) and solved(code, out, float(root2) + 2.0) and bounding in out and "  1 directions are not seen by those blocks at all" in out
         and mask(out) == mask(out2) and err == err2, "a native file is one attempt, and the variable changes nothing for it",
         f"exits {code}, {code2}   expected 0, 0, sqrt 2 + 2, and the same report with and without the variable", out + err + out2 + err2)
    return failed, total


# ---- the larger starts (docs/HOW_IT_WORKS.md, section 3) -----------------------------------------------------------
# The file of these cases is tests/data/larger_starts/far_solution.cone (its README.txt says what it is): with --work dd
# the run without the larger starts ends with exit status 1; with the default ladder it arrives at 192 bits.  "The run
# is the run without the larger starts" is tested as: the report, without the line of the setting and with the times
# taken out, and every output file, are those of the same command under SCONE_ONE_ATTEMPT=1.
LARGER_STARTS = os.path.join(ROOT, "tests", "data", "larger_starts")
# the optimum of far_solution.cone lies between these two (tests/data/larger_starts/README.txt)
LARGER_STARTS_OPTIMUM = (Decimal("-1.062654827779668"), Decimal("-1.062654827779412"))
# The file is 4.5 MB, and a copy of the tests need not carry it.  It is looked for in tests/data/larger_starts and
# where the environment variable SCONE_TEST_FAR_SOLUTION says, and recognised by its size and its SHA-256.
LARGER_STARTS_FILE = (4496431, "558f1d1e27d8304ecbbd93c1c478473ede1613f2373825ed412d3ee21283c8c3")
# the same file in version 2 of the format (scone 0.1), which this program refuses at line 1: named, not run
LARGER_STARTS_FILE_VERSION_2 = (4496431, "669e92f8a11de29874b7d01eb80d3b0423252af3cef30eb66477eaf0728463e0")
LARGER_STARTS_ONE_ATTEMPT = {"SCONE_ONE_ATTEMPT": "1"}
# the line that a report under that setting has as its third line, and no other report has
LARGER_STARTS_ONE_ATTEMPT_LINE = "  NOTE: the developer setting SCONE_ONE_ATTEMPT is in force (environment: SCONE_ONE_ATTEMPT=1): "
# Every line that only the larger starts print: the NOTE after the first path, the NOTE of a larger start that gave no
# result, the two forms of the last NOTE of an objective, and the line of an entry that the watch ended.
LARGER_STARTS_FIRST = re.compile(r"(?m)^  NOTE: the path from the generic start has ended after (\d+) iterations? without a result that the run can report as solved")
LARGER_STARTS_NO_RESULT = re.compile(r"(?m)^  NOTE: (?:the path from the generic start with the starting slack \S+ (?:is left|ended) after "
                                     r"|with the starting slack \S+ the generic start gave no starting point)")
LARGER_STARTS_FROM_LARGER = re.compile(r"(?m)^  NOTE: this result is that of the generic start with the starting slack (\S+)\.  Before it the generic start was made (\d+) times? without")
LARGER_STARTS_FROM_LAST = re.compile(r"(?m)^  NOTE: for this objective the generic start was made (\d+) times\.  The first (\d+) \(with the starting slacks ([^:]*):")
LARGER_STARTS_ANY = re.compile(r"(?m)^  NOTE: (?:the path from the generic start|with the starting slack|this result is that of the generic start|for this objective the generic start)"
                               r"|: ended by the watch after |starting slack")
LARGER_STARTS_LAST_START = "    result of this objective follows them."   # the last line of the NOTE that announces the start that is made last
LARGER_STARTS_END_OF_NOTE = "the solve time does."                        # the last words of the last NOTE of an objective


def larger_starts_folders(a, b):
    """the files of two output folders: how many, and the names of those that differ once the times are taken out"""
    def files(root):
        found = {}
        for base, _, names in os.walk(root):
            for name in names:
                found[os.path.relpath(os.path.join(base, name), root)] = os.path.join(base, name)
        return found
    fa, fb = files(a), files(b)
    differ = sorted(set(fa) ^ set(fb))
    for name in sorted(set(fa) & set(fb)):
        ta, tb = read_file(fa[name]), read_file(fb[name])
        if ta != tb and os.path.basename(name) == "out.txt":
            ta, tb = [re.sub(rb"(Solver runtime\s*=\s*)[^;]*", rb"\1T", t) for t in (ta, tb)]
        if ta != tb and os.path.basename(name) == "iterations.json":
            ta, tb = [re.sub(rb'("(?:total_time|iter_time)":\s*)[0-9.eE+-]+', rb"\1T", t) for t in (ta, tb)]
        if ta != tb:
            differ.append(name)
    return len(fa), differ


# The parenthesis at the end of the line "Gram-Schmidt because ..." differs between a run that is eligible for exact
# products kept beyond their first limit and the same run under SCONE_ONE_ATTEMPT=1: the comparisons of this group,
# which are about the larger starts, leave it out.
LARGER_STARTS_ROUTE = re.compile(r"(?m)^(    Gram-Schmidt because .*?)\. \((?:In this run the exact products|The exact products are kept while).*\)$")


def larger_starts_route(text):
    return LARGER_STARTS_ROUTE.sub(lambda m: m.group(1) + ". (...)", text)


def larger_starts_one_attempt(out, folder=None):
    """The report of a run under SCONE_ONE_ATTEMPT=1 as the lines of a run without the setting, times taken out: its third
    line, the line of the setting, is taken out (None if the report has no such third line, or has that line twice)."""
    lines = out.split("\n")
    if len(lines) < 3 or not lines[2].startswith(LARGER_STARTS_ONE_ATTEMPT_LINE) or out.count(LARGER_STARTS_ONE_ATTEMPT_LINE) != 1:
        return None
    text = "\n".join(lines[:2] + lines[3:])
    return larger_starts_route(sdpb_mask(text.replace(folder, "DIR") if folder else text)).split("\n")


def larger_starts_report(out, folder=None):
    """the lines of a report, times taken out"""
    return larger_starts_route(sdpb_mask(out.replace(folder, "DIR") if folder else out)).split("\n")


def larger_starts_parts(lines):
    """The report of one objective in which the generic start was made five times, cut at the NOTEs of the larger starts:
    (the lines before the first of those NOTEs, the lines after the NOTE that announces the last start without the last
    NOTE of the objective); None if the report is not of that form."""
    first = [i for i, l in enumerate(lines) if LARGER_STARTS_FIRST.match(l)]
    announced = [i for i, l in enumerate(lines) if l == LARGER_STARTS_LAST_START]
    closing = [i for i, l in enumerate(lines) if LARGER_STARTS_FROM_LAST.match(l)]
    if len(first) != 1 or len(announced) != 1 or len(closing) != 1 or not first[0] < announced[0] < closing[0]:
        return None
    end = next((i for i in range(closing[0], len(lines)) if lines[i].endswith(LARGER_STARTS_END_OF_NOTE)), None)
    if end is None:
        return None
    return lines[:first[0]], lines[announced[0] + 1:closing[0]] + lines[end + 1:]


def larger_starts():
    """the first path from the generic start to its own end, what the watch records on it, the larger starting slacks after
    it, and the start that is made last: the cases on the file far_solution.cone"""
    failed = total = 0
    far = os.environ.get("SCONE_TEST_FAR_SOLUTION") or os.path.join(LARGER_STARTS, "far_solution.cone")
    size = os.path.getsize(far) if os.path.isfile(far) else None
    pinned = (size, hashlib.sha256(read_file(far)).hexdigest()) if size == LARGER_STARTS_FILE[0] else None
    if pinned != LARGER_STARTS_FILE:
        NOT_RUN.append("(15 cases of the larger starts on a problem whose solution lies far from the generic start were not run: "
                       + ("%s is that file in version 2 of the cone format, which this program refuses at its line 1; give its version 3, of SHA-256 %s)"
                          % (far, LARGER_STARTS_FILE[1]) if pinned == LARGER_STARTS_FILE_VERSION_2 else
                          "its file, tests/data/larger_starts/far_solution.cone, is not part of this copy of the tests; set SCONE_TEST_FAR_SOLUTION to the file)"))
        return failed, total
    one_attempt = LARGER_STARTS_ONE_ATTEMPT
    same_folders = larger_starts_folders
    certified = "result: optimal to the requested tolerance, certified at high precision"
    any_note, first_note, no_result = LARGER_STARTS_ANY, LARGER_STARTS_FIRST, LARGER_STARTS_NO_RESULT
    from_a_larger_start, from_the_last_start = LARGER_STARTS_FROM_LARGER, LARGER_STARTS_FROM_LAST

    def case(ok, name, what, out):
        nonlocal failed, total
        failed += report(ok, "larger starts: " + name, what, out)
        total += 1

    def run_on(kind, path, opts, env=None):
        res = subprocess.run([SCONE, kind, path, "--quiet", "--threads", "2"] + TEST_ARGS + opts, capture_output=True, env=dict(os.environ, **env) if env else None)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    def number(out, words):
        m = re.search(re.escape(words) + r"\s+=\s+(\S+)", out)
        try:
            return Decimal(m.group(1)) if m else None
        except decimal.InvalidOperation:
            return None

    def bracket_of(out):
        low, high = number(out, "bound: b.y"), number(out, "upper bound on the optimum")
        return low, high, low is not None and high is not None and low <= LARGER_STARTS_OPTIMUM[1] and high >= LARGER_STARTS_OPTIMUM[0] and low < high

    def before_the_result(lines):
        """the lines of a report before its result line"""
        k = next((i for i, l in enumerate(lines) if l.startswith("result: ")), len(lines))
        return lines[:k]

    def twice(name, kind, path, opts, folder_option):
        """the same command as it is and under SCONE_ONE_ATTEMPT=1, each with a folder of its own for its output:
        (exit status, report, exit status under the setting, report under the setting, the two folders)"""
        outs = [os.path.join(OUT, "larger_starts_%s_%s" % (name, which)) for which in ("as_it_is", "one_attempt")]
        for d in outs:
            shutil.rmtree(d, ignore_errors=True)
        code, out = run_on(kind, path, opts + [folder_option, outs[0]])
        code1, out1 = run_on(kind, path, opts + [folder_option, outs[1]], env=one_attempt)
        return code, out, code1, out1, outs

    def the_same_run(name, kind, path, opts, folder_option, want):
        """The run is the run without the larger starts: exit status `want` both times, none of their lines, and report and
        output files of the run under SCONE_ONE_ATTEMPT=1."""
        code, out, code1, out1, outs = twice(name, kind, path, opts, folder_option)
        mine, theirs = larger_starts_report(out, outs[0]), larger_starts_one_attempt(out1, outs[1])
        n_files, differ = same_folders(outs[0], outs[1])
        ok = code == want and code1 == want and any_note.search(out) is None and theirs is not None and mine == theirs and n_files > 0 and not differ
        return ok, (f"exits {code}, {code1}; the report is {'that' if mine == theirs else 'NOT that'} of the run under SCONE_ONE_ATTEMPT=1 ({len(mine)} lines); "
                    f"{n_files} output files, {len(differ)} differ   expected {want}, {want}, the same report but for the line of the setting, the same files"), out, out1

    def ends_as_one_attempt(name, kind, path, opts, folder_option):
        """No start gives a result that the run can report as solved.  The same command as it is and under
        SCONE_ONE_ATTEMPT=1: exit status 1 both times; the generic start made five times (the NOTE after the first path, a
        NOTE for each of the three larger starts, the last NOTE); without the lines from the first of those NOTEs to the
        NOTE that announces the last start, and without the last NOTE, the report is that of the run under the setting;
        the lines of the first path stand a second time after the NOTE that announces the last start, line for line;
        and the output files are those of the run under the setting."""
        code, out, code1, out1, outs = twice(name, kind, path, opts, folder_option)
        mine, theirs = larger_starts_report(out, outs[0]), larger_starts_one_attempt(out1, outs[1])
        parts = larger_starts_parts(mine)
        closing = from_the_last_start.search(out)
        head, tail = parts if parts else ([], [])
        # the lines of the first path from the generic start: what stands in front of the result in the run under the
        # setting, from the line of its generic start on
        start = next((i for i, l in enumerate(theirs or []) if re.match(r"\[[^\]]+\] generic start", l)), None)
        path_lines = before_the_result(theirs)[start:] if theirs is not None and start is not None else None
        repeated = bool(path_lines) and head[-len(path_lines):] == path_lines and before_the_result(tail) == path_lines
        as_one = parts is not None and theirs is not None and head + tail[len(path_lines or []):] == theirs
        n_files, differ = same_folders(outs[0], outs[1])
        ok = (code == 1 and code1 == 1 and len(first_note.findall(out)) == 1 and len(no_result.findall(out)) == 3 and closing is not None
              and closing.group(1) == "5" and closing.group(3) == "1, 1e+06, 1e+12, 1e+18" and from_a_larger_start.search(out) is None
              and any_note.search(out1) is None and repeated and as_one and n_files > 0 and not differ and "result: optimal" not in out)
        return ok, (f"exits {code}, {code1}; the generic start made {closing.group(1) if closing else '?'} times; the lines of the first path "
                    f"{'stand' if repeated else 'do NOT stand'} twice ({len(path_lines or [])} lines); without the starts in between the report is "
                    f"{'that' if as_one else 'NOT that'} of the run under SCONE_ONE_ATTEMPT=1 ({len(theirs or [])} lines); {n_files} output files, "
                    f"{len(differ)} differ{': ' + ', '.join(differ[:4]) if differ else ''}   expected 1, 1, five starts, the same report and the same files"), out

    # ---- where the run without the larger starts arrives, it is that run ----
    # (the default ladder: the path from the generic start arrives at 192 bits, and nothing new is done)
    ok, what, out, out1 = the_same_run("far_solution", "--cone", far, [], "--out", 0)
    low, high, bracket = bracket_of(out)
    case(ok and certified in out and bracket and " 0 of 2289 constraints violated" in out, "a path that arrives late is followed to its end: the run without them",
         what + f"; [{low}, {high}], a bracket that must meet [%s, %s]" % LARGER_STARTS_OPTIMUM, out + out1)

    # ---- where it does not arrive: the path of that run first, then a larger start ----
    # (--work dd: the command with which the run without the larger starts ends with exit status 1)
    code, out = solve(far, ["--work", "dd"], out=os.path.join(OUT, "larger_starts_far_solution_dd"))
    code1, out1 = solve(far, ["--work", "dd"], out=os.path.join(OUT, "larger_starts_far_solution_dd_one_attempt"), env=one_attempt)
    low, high, bracket = bracket_of(out)
    arrived, noted = from_a_larger_start.search(out), first_note.findall(out)
    ok = (code == 0 and certified in out and bracket and " 0 of 2289 constraints violated" in out and len(noted) == 1 and arrived is not None
          and arrived.group(2) == "1" and len(no_result.findall(out)) == 0 and LARGER_STARTS_LAST_START not in out and out.count("(The starting slack: ") == 1
          and out.count("The watch: ") == 1 and out.count("The watch: on a start that is made again with a larger starting slack, an entry of --work") == 1)
    case(ok, "the path does not arrive: a larger start after it (--work dd)",
         f"exit {code}, [{low}, {high}], the result that of the starting slack {arrived.group(1) if arrived else 'none'}, after {arrived.group(2) if arrived else '?'} start "
         "without a result   expected 0, the certificate, a bracket that meets [%s, %s], and the NOTEs" % LARGER_STARTS_OPTIMUM, out)
    # the path that comes first is the path of the run without the larger starts, line for line: what stands in front of the
    # first NOTE is what that run prints in front of its result
    mine, theirs = larger_starts_report(out), larger_starts_one_attempt(out1)
    k = next((i for i, l in enumerate(mine) if first_note.match(l)), None)
    ok = code1 == 1 and theirs is not None and k is not None and mine[:k] == before_the_result(theirs) and any("generic start" in l for l in mine[:k])
    case(ok, "the path that comes first is that of the run without them", f"exit under SCONE_ONE_ATTEMPT=1: {code1}; {k if k is not None else '?'} lines in front of the first NOTE, "
         f"{len(before_the_result(theirs)) if theirs is not None else '?'} in front of the result of that run   expected 1, and the same lines", out + out1)
    ok = (code1 == 1 and theirs is not None and any_note.search(out1) is None and "result: NOT solved: no certificate" in out1 and "result: optimal" not in out1
          and sum(1 for l in out1.split("\n") if l.startswith("scone ")) == 1)
    case(ok, "one attempt (SCONE_ONE_ATTEMPT): no larger start, and the run says so", f"exit {code1}   expected 1, no certificate, the line of the setting as the third line "
         "and no line of the larger starts", out1)
    # one start: the developer setting SCONE_INIT_S names the starting slack of the one start that is made, and nothing is recorded
    code, out = solve(far, ["--work", "dd"], env={"SCONE_INIT_S": "1"})
    ok = code == 1 and any_note.search(out) is None and "result: optimal" not in out and "NOTE: developer settings are in force (environment: SCONE_INIT_S=1)" in out
    case(ok, "one start (SCONE_INIT_S) does not arrive, and nothing is made again", f"exit {code}   expected 1, the note of the setting and no line of the larger starts", out)
    # --gap-rule distance: no larger start (with several objectives, one that a larger start certifies could turn an exit
    # status 1 into 0), so the command above ends with exit status 1, as the run under SCONE_ONE_ATTEMPT=1.
    ok, what, out, out1 = the_same_run("far_solution_dd_distance", "--cone", far, ["--work", "dd", "--gap-rule", "distance"], "--out", 1)
    case(ok and "result: optimal" not in out, "--gap-rule distance: no larger start, and the run is the run without them (--work dd)", what, out + out1)

    # ---- no larger start gives a result: the run ends as the run without them ----
    # A gap that double-double cannot reach, with the ladder of --work cut to double-double: the path of the run ends at
    # its limit of iterations, and each of the three larger starts ends by a rule of its entry.
    ok, what, out = ends_as_one_attempt("gap_out_of_reach", "--cone", far, ["--work", "dd", "--gap", "1e-28"], "--out")
    case(ok, "no larger start arrives (a gap out of reach)", what, out)
    # (a larger start that ends with a certificate short of the gap is not reported; its NOTE gives the gap that held)
    held = re.findall(r"(?m)^  NOTE: the path from the generic start with the starting slack (\S+) ended after \d+ iterations at a point where the certificate\n"
                      r"    holds with a relative gap of (\S+), which is not within the gap asked\.", out)
    case(ok and len(held) >= 1 and "upper bound on the optimum         = none" in out, "a certificate short of the gap is not reported, and its gap is said",
         f"{len(held)} larger start{'' if len(held) == 1 else 's'} ended with a certificate short of the gap ({', '.join('%s: %s' % h for h in held)})"
         "   expected at least one, with its gap in the NOTE, and the result of the run without the larger starts", out)
    # With the iteration log the path of the run stands twice, where it was followed and after the NOTE that announces the
    # last start, the same lines, times apart, as in the run under SCONE_ONE_ATTEMPT=1.
    logged = []
    for env in (None, one_attempt):
        res = subprocess.run([SCONE, "--cone", far, "--threads", "2"] + TEST_ARGS + ["--work", "dd", "--gap", "1e-28"], capture_output=True,
                             env=dict(os.environ, **env) if env else None)
        logged.append((res.returncode, re.sub(r"\d+\.\d+(?=s\b)", "T", sdpb_mask(res.stdout.decode("utf-8", "replace")))))
    (code, out), (code1, out1) = logged
    mine, theirs = out.split("\n"), larger_starts_one_attempt(out1)
    parts = larger_starts_parts(mine)

    def path_of(lines):
        """the lines of a path from the generic start: those after the lines of the centring that failed"""
        k = max((i for i, l in enumerate(lines) if "falling back to a generic start" in l), default=None)
        return lines[k + 1:] if k is not None else None
    first_path = path_of(parts[0]) if parts else None
    again = before_the_result(parts[1]) if parts else None
    alone = path_of(before_the_result(theirs)) if theirs is not None else None
    ok = code == 1 and code1 == 1 and first_path is not None and len(first_path) > 200 and first_path == again and first_path == alone
    case(ok, "the path of the run is repeated line for line, with its iteration log",
         f"exits {code}, {code1}; {len(first_path or [])} lines of the first path, {len(again or [])} after the NOTE that announces the last start, "
         f"{len(alone or [])} in the run under SCONE_ONE_ATTEMPT=1   expected 1, 1, and the same lines three times, times apart", "\n".join(mine[-40:]))
    # The same constraints with an objective that grows without bound (tests/data/larger_starts/README.txt): no start
    # can arrive.  (objective_without_optimum.txt is line 3 of such a file: the constant first.)
    text = read_file(far).decode().split("\n")
    text[2] = read_file(os.path.join(LARGER_STARTS, "objective_without_optimum.txt")).decode().strip()
    without = write("larger_starts_without_optimum.cone", "\n".join(text))
    ok, what, out = ends_as_one_attempt("without_optimum", "--cone", without, ["--work", "dd"], "--out")
    case(ok, "a problem without optimum keeps its verdict", what, out)

    # ---- the same as a matrix file: the output folder ----
    # (the records of far_solution.cone have no constants, and its one equality is the normalization: a matrix file of degree zero;
    # the objective of the matrix file is the n coefficients of line 3, after its constant, which is 0)
    lines = [l.split() for l in read_file(far).decode().split("\n") if l.strip() and not l.startswith("#")]
    n = int(lines[1][1])
    cell = lambda entry: "[" + ", ".join('["%s"]' % c for c in entry) + "]"
    norm, blocks, i = None, [], 3
    while i < len(lines):
        if lines[i][0] == "E":
            norm = lines[i][2:]
        elif lines[i][0] == "L":
            blocks.append("[[%s]]" % cell(lines[i][2:]))
        else:   # P 2: the entries (0,0), (1,0), (1,1)
            e = [cell(lines[i + k][1:]) for k in (1, 2, 3)]
            blocks.append("[[%s, %s], [%s, %s]]" % (e[0], e[1], e[1], e[2]))
            i += 3
        i += 1
    matrix = write("larger_starts_far_solution.json", '{"objective": [%s], "normalization": [%s], "PositiveMatrixWithPrefactorArray": [%s]}\n' % (
        ", ".join('"%s"' % c for c in lines[2][2:n + 2]), ", ".join('"%s"' % c for c in norm),
        ", ".join('{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": %s}' % b for b in blocks)))
    ok, what, out, out1 = the_same_run("matrix_file_default", "--pmp", matrix, [], "--outDir", 0)
    case(ok and certified in out, "the matrix file: a path that arrives late, and the folder of the run without them", what, out + out1)
    folder = os.path.join(OUT, "larger_starts_far_solution_folder")
    shutil.rmtree(folder, ignore_errors=True)
    code, out = run_on("--pmp", matrix, ["--work", "dd", "--outDir", folder])
    low, high, bracket = bracket_of(out)
    counted = re.search(r"(?m)^  (\d+) path iterations;", out)
    try:
        log = json.loads(read_file(os.path.join(folder, "iterations.json")))
    except (OSError, ValueError):
        log = []
    in_log = sum(1 for r in log if r.get("phase") == "path")
    ok = (code == 0 and certified in out and bracket and len(first_note.findall(out)) == 1 and from_a_larger_start.search(out) is not None
          and counted is not None and in_log == int(counted.group(1)) and "the iterations of iterations.json" in out)
    case(ok, "the matrix file, and the iterations of the output folder (--work dd)",
         f"exit {code}, [{low}, {high}], {counted.group(1) if counted else '?'} path iterations in the report, {in_log} in iterations.json"
         "   expected 0, the certificate, and in the folder the iterations of the start that gave the result", out)
    ok, what, out = ends_as_one_attempt("matrix_file", "--pmp", matrix, ["--work", "dd", "--gap", "1e-28"], "--outDir")
    case(ok, "the matrix file, no larger start arrives", what, out)

    # ---- two objectives ----
    double = decimal.Context(prec=400)
    objective = lines[2][1:]   # (the constant, then the n coefficients: a line of a list for --cone, as it stands)
    objectives = write("larger_starts_two_objectives.txt", CONE_LIST + "one: %s\ntwo: %s\n" % (
        " ".join(objective), " ".join(format(double.multiply(Decimal(c), 2), "e") if Decimal(c) else "0" for c in objective)))
    # Both arrive late, on the default ladder: for both the path shows the sign, and the run without the larger starts
    # solves both.  The run is that run, for the second objective as for the first.
    ok, what, out, out1 = the_same_run("two_objectives", "--cone", far, ["--objectives", objectives], "--out", 0)
    lows = [Decimal(v) for v in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
    case(ok and out.count(certified) == 2 and len(lows) == 2 and abs(lows[1] - 2 * lows[0]) <= Decimal("1e-10"),
         "two objectives that arrive late: the run without them, for both", what + f"; bounds {' and '.join('%.12f' % v for v in lows)}, the second must be twice the first", out + out1)
    # With --work dd neither arrives on its first path: each objective has its own first path, its own NOTEs and its own larger start.
    code, out = solve(far, ["--work", "dd", "--objectives", objectives])
    lows = [Decimal(v) for v in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
    ok = (code == 0 and out.count(certified) == 2 and len(first_note.findall(out)) == 2 and len(from_a_larger_start.findall(out)) == 2 and len(lows) == 2
          and abs(lows[1] - 2 * lows[0]) <= Decimal("1e-10") and out.count("(The starting slack: ") == 2)
    case(ok, "two objectives, each with its own first path and its own larger start (--work dd)",
         f"exit {code}, bounds {' and '.join('%.12f' % v for v in lows)}   expected 0, the second bound twice the first, and for each objective the NOTE after its first path and a "
         "larger start that arrives", out)

    return failed, total


def larger_starts_same_run():
    """where the watch records nothing, or the first path arrives, the run is the run without the larger starts (the cases that need no file)"""
    failed = total = 0
    one_attempt, any_note, same_folders = LARGER_STARTS_ONE_ATTEMPT, LARGER_STARTS_ANY, larger_starts_folders
    # Problems that the generic start solves, and problems without optimum on which the sign is not seen: the same exit
    # status, the same report but for the line of the developer setting, and the same files.
    for name, want, problems in (
            ("solved from the generic start", 0, (("disc", DISC.decode(), ["--no-center"]), ("benchmark_like", scales_benchmark_like(), ["--no-center"]),
                                                   ("many_rows", MANY_ROWS, ["--no-center"]), ("far_row", "scone-cone-problem 3\nn 1\nobjective 0 1\nL 0 1\nL 1.5e13 -1e13\n", ["--no-center"]),
                                                   # (two on which the centring fails and the generic start arrives)
                                                   ("centring_fails", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5e100 0 -1e100\n", []),
                                                   ("centring_fails_long_path", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nU 1 0 0 1\nL 0.5e100 0 -1e100\n", []))),
            ("without optimum, nothing made again", 1, (("supremum_not_attained", "scone-cone-problem 3\nn 2\nobjective 0 -1 0\nP 2\n0 1 0\n1 0 0\n0 0 1\n", []),
                                                         ("objective_without_bound", "scone-cone-problem 3\nn 1\nobjective -0.765 -0.670\nP 1\n0. -0.452\n", []),
                                                         ("a_direction_that_the_objective_ignores", "scone-cone-problem 3\nn 3\nobjective 0 0 1 0\nD 1 0 0 1 0 0 1 0 0\nL 100 0 0 -1\n", ["--no-center"])))):
        wrong = []
        for label, text, opts in problems:
            path = write("larger_starts_same_run_%s.cone" % label, text)
            outs = [os.path.join(OUT, "larger_starts_same_run_%s_%s" % (label, which)) for which in ("as_it_is", "one_attempt")]
            code, out = solve(path, opts, out=outs[0])
            code1, out1 = solve(path, opts, out=outs[1], env=one_attempt)
            mine, theirs = larger_starts_report(out, outs[0]), larger_starts_one_attempt(out1, outs[1])
            n_files, differ = same_folders(outs[0], outs[1])
            if not (code == want and code1 == want and theirs is not None and mine == theirs and any_note.search(out) is None and "generic start" in out and not differ
                    and (n_files > 0 or want != 0)):
                wrong.append(f"{label} (exits {code}, {code1}; report {'the same' if mine == theirs else 'NOT the same'}; {len(differ)} of {n_files} files differ)")
        failed += report(not wrong, "larger starts: the run without them where nothing is made again, " + name,
                         f"{len(problems)} problems, {len(wrong)} not the same{': ' + '; '.join(wrong) if wrong else ''}   expected exit {want}, and report and files of the run under SCONE_ONE_ATTEMPT=1", "")
        total += 1
    return failed, total


# ---- exact products kept beyond their first limit (docs/HOW_IT_WORKS.md, section 2) ----
# KEEP_HI is a family of small files: 7 unknowns in whole numbers, three unitarity records, and 0 <= y7 <= 2 with the
# upper bound written at 3 x 2^k; on the rows of the exact products the scales lie about 2^(k + 3) apart, and no entry
# of the triangular matrix must be zero.  Its optimum, KEEP_OPTIMUM, is known in closed form, here with 60 digits.
# KEEP_PAIR and KEEP_LONG have two groups of unknowns that share no row, so that four entries of the triangular matrix
# must be zero, and a record at 3 x 2^70: all four come out as zeros with 72 bits and with 120 in KEEP_PAIR, and with
# 72 bits and not with 120 in KEEP_LONG.  The exact products compute with integers: which entries come out as zeros is
# the same on every machine.
KEEP_HI = ("scone-cone-problem 3\nn 7\nobjective 0 -1 -2 8 -6 -13 -1 -5\n# hi k=%d sign=+1 pairs=3 weight=1\nL 0 0 0 0 0 0 0 5\nL %d 0 0 0 0 0 0 %d\n"
           "U 5 0 -5 3 -10 -6 10 6 10 6 10 -3 -10 6\nU 0 0 0 0 7 0 14 7 -14 -7 -14 14 -7 -7\nU 0 0 0 0 0 0 0 0 7 0 14 5 0 -10\n")
KEEP_OPTIMUM = Fraction(Decimal("3.01980390271855696600564482180455639791275418921991928151699"))
KEEP_PAIR = ("scone-cone-problem 3\nn 4\nobjective 0 3 4 -9 -4\nD 1 0 0 8 -3 -5 -8 0 0 0 0\nD 1 0 0 0 0 0 0 1 -1 -6 1\nL 0 0 0 0 5\n"
             "L 7083549724304467820544 0 0 0 -3541774862152233910272\n")
KEEP_LONG = ("scone-cone-problem 3\nn 4\nobjective 0 309619040130652471513547205076913028983980988 -129734124618636603039876501787862268472252425 "
             "-404691199952987426819579981106830394064309096 -578773629581265768188724035179346146600940921\n"
             "D 1 0 0 -587117769422953193367674135620009783776862673 -593974011945570665666071913344558997016558675 "
             "791424538803008367966409842242460482117407995 -795059859203360270990998308892815082148821627 0 0 0 0\n"
             "D 1 0 0 0 0 0 0 316379633484191756720716759033020171865345845 -126934977711864083638270064214644659283144084 "
             "-769939559607016260847631205633395479498438579 462536838066320080017496416813351959619965613\n"
             "L 0 0 0 0 718615360924254660827579709531561378378153935\n"
             "L 7083549724304467820544 0 0 0 -509034764175595974036096362109009889662714294995492499405158744064\n")
# A linear programme as a matrix file: -1 <= z_i <= 1 for three combinations z_i of four unknowns, each side with a
# factor of its own, and 0 <= z_4 <= 2 with the upper side written at 3 x 2^50.  No block is taken for bounding.
KEEP_LP = ('{"objective": ["0", "5", "-9", "1", "0"], "normalization": ["1", "0", "0", "0", "0"], "PositiveMatrixWithPrefactorArray": ['
           '{"polynomials": [[[["3"], ["-3"], ["6"], ["3"], ["-3"]]]]}, {"polynomials": [[[["5"], ["5"], ["-10"], ["-5"], ["5"]]]]}, '
           '{"polynomials": [[[["7"], ["0"], ["-7"], ["-7"], ["14"]]]]}, {"polynomials": [[[["6"], ["0"], ["6"], ["6"], ["-12"]]]]}, '
           '{"polynomials": [[[["5"], ["0"], ["0"], ["-5"], ["5"]]]]}, {"polynomials": [[[["7"], ["0"], ["0"], ["7"], ["-7"]]]]}, '
           '{"polynomials": [[[["0"], ["0"], ["0"], ["0"], ["5"]]]]}, {"polynomials": [[[["6755399441055744"], ["0"], ["0"], ["0"], ["-3377699720527872"]]]]}]}\n')
# A file of the family of KEEP_HI, its objective multiplied by 2^80, on which exact products that are kept can lose the
# certificate that Gram-Schmidt gives with no developer setting; whether they do follows the last bits of the build.
KEEP_F080 = ("scone-cone-problem 3\nn 8\nobjective -2357405348248526890677042.2 0 2417851639229258349412352 4835703278458516698824704 7253554917687775048237056 "
             "2417851639229258349412352 6044629098073145873530880 4835703278458516698824704 -1208925819614629174706176\n"
             "# ddisc k=60 w=0 pairs=3 c=3/2 shift=0 factor=2^80\nD 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 5 0 0 7\nL 5188146770730811392 0 0 0 0 0 0 0 -24211351596743786496\n"
             "U 5 0 -5 5 -10 10 10 10 10 -5 10 10 -10 10 -10 -10\nU 0 0 0 0 3 0 -6 40 -3 80 -3 0 6 -80 -3 80\nU 0 0 0 0 0 0 0 0 7 0 14 40 0 -40 7 -40\n")
KEEP_LARGER = ("The generic start is made again", "ended by the watch", "No larger starting slack is tried", "NOTE: the path from the generic start has ended after")
KEEP_VARIABLE = "SCONE_ORTHO_LIMIT40"   # the internal variable of the second attempt; set by hand, a developer setting
KEEP_FAULT = "SCONE_KEEP_FAULT"         # the developer setting of these tests
# KEEP_SPREAD: the spread of the scales as the report gives it, in four groups: the spread, the two exponents that add
# up to it (the second None where nothing lies on that side of the unit of the solver's variables), the words that
# name them.  KEEP_KEPT72, KEEP_KEPT120: the line under "preconditioning" of a run that keeps exact products.
KEEP_SPREAD = r"2\^(\d+) apart, 2\^(\d+) on one side of the unit of the solver's variables and (?:2\^(\d+)|nothing) on the other \((.+)\)"
KEEP_KEPT72 = re.compile(r"(?m)^    exact products kept beyond their first limit of 2\^40: on their rows the scales of this file lie " + KEEP_SPREAD + r"\. A product of "
                         r"these rows with themselves in double-double \(\d+\.\d\d s\) bounds how far their columns are from orthonormal by 2\^-(\d+\.\d), which gives "
                         r"this run the limit 2\^(\d+) \(whole bits, less 3\)\.$")
KEEP_KEPT120 = re.compile(r"(?m)^    exact products kept beyond their first limit of 2\^40, from a second computation with 120 bits after the binary point of their "
                          r"triangular matrix\. With 72 bits a product of their rows with themselves in double-double \(\d+\.\d\d s\) bounded how far their columns are "
                          r"from orthonormal by 2\^-(\d+\.\d), which gave the limit 2\^(\d+) \(whole bits, less 3\), and on those rows the scales of this file lay "
                          + KEEP_SPREAD + r": that result, computed in \d+\.\d\d s, was discarded and the file read a second time, in \d+\.\d s\. With 120 "
                          r"bits the product \(\d+\.\d\d s\) gives the bound 2\^-(\d+\.\d) and the limit 2\^(\d+), and on these rows the scales lie " + KEEP_SPREAD + r"\.$")
# The parenthesis of the line "Gram-Schmidt because ..." in an eligible run: one computation that was measured
# (KEEP_MEASURED: the limit, the bound, the four groups of the spread, then group 7, up to where a second computation
# is made, or group 8, a scale that the whole file shows), one that lost zeros (KEEP_ZEROS), two (KEEP_TWICE).
KEEP_MEASURED = re.compile(r"(?m)\(In this run the exact products are kept while the scales of a file lie within 2\^(\d+): whole bits, less 3, of the bound 2\^-(\d+\.\d) that "
                           r"a product of their rows with themselves in double-double gave in \d+\.\d\d s\. On these rows the scales lie " + KEEP_SPREAD + r"\. "
                           r"(?:A second computation of the exact products, with 120 bits after the binary point of their triangular matrix, is made only while the scales "
                           r"lie within 2\^(\d+)\.|(A scale that the whole file shows is compared with 2\^40 whatever that limit is, and for that reason no second "
                           r"computation of the exact products, with 120 bits after the binary point of their triangular matrix, is made\.)) Their result, computed in "
                           r"\d+\.\d\d s, was discarded and the file read a second time, in \d+\.\d s\.\)$")
KEEP_ZEROS = re.compile(r"(?m)\(The exact products are kept while the scales of a file lie within 2\^40 of each other\. A larger limit is not measured for this file: (\d+) of "
                        r"the (\d+) entries of their triangular matrix that the zeros of the rows of the file alone show to be zero in exact arithmetic came out different "
                        r"from zero \(counted in \d+\.\d\d\d s\), and "
                        r"each of them adds numbers to the rows in places where those of Gram-Schmidt hold exact zeros, which costs time in the stages of multiple "
                        r"precision\. Their result, computed in \d+\.\d\d s, was discarded and the file read a second time, in \d+\.\d s\.\)$")
KEEP_TWICE = re.compile(r"(?m)\(In this run the exact products were computed twice\. With 72 bits after the binary point of their triangular matrix \(\d+\.\d\d s\) the limit "
                        r"was 2\^(\d+) and on their rows the scales lay " + KEEP_SPREAD + r"\. With 120 bits \(\d+\.\d\d s, after a second reading of the file in \d+\.\d s\) "
                        r"(.+) Neither computation is used: the file was read a third time, in \d+\.\d s\.\)$")
KEEP_FROZEN = re.compile(r"(?m)\(The exact products are kept while the scales of a file lie within 2\^40 of each other; their result, computed in \d+\.\d\d s, was discarded and "
                         r"the file read a second time, in \d+\.\d s\.\)$")
# The NOTE between the two reports, the third line of the second report, and that line under the variable set by hand.
KEEP_NOTE = ("NOTE: the run above kept the exact products of the change of variables beyond their first limit of 2^40 (they were computed with %d bits after the "
             "binary point of their triangular matrix; on their rows the scales of the file lie 2^%d apart, and the limit of that run was 2^%d), and it ended with "
             "exit status 1. A second attempt follows: the same command line from the start, with the exact products kept only while the scales of the file lie "
             "within 2^40. Everything below this NOTE, to the end of the output of this run, is the report of that second attempt.")
KEEP_NOTE_REFUSED = ("NOTE: the run above began a second computation of the exact products of the change of variables, with 120 bits after the binary point of "
                     "their triangular matrix (on the rows of its first computation the scales of the file lay 2^%d apart, beyond the limit of 2^%d that it measured "
                     "for them), and it stopped inside that computation, which was refused memory. A second attempt follows: the same command line from the start, "
                     "with the exact products kept only while the scales of the file lie within 2^40. Everything below this NOTE, to the end of the output of this "
                     "run, is the report of that second attempt.")
KEEP_NOTE_ENDED = ("NOTE: the run above computed the exact products of the change of variables a second time, with 120 bits after the binary point of their "
                   "triangular matrix (on the rows of its first computation the scales of the file lay 2^%d apart, beyond the limit of 2^%d that it measured for "
                   "them), and it stopped in the change of variables that it made with them. A second attempt follows: the same command line from the start, with "
                   "the exact products kept only while the scales of the file lie within 2^40. Everything below this NOTE, to the end of the output of this run, "
                   "is the report of that second attempt.")
KEEP_HEAD = ("  NOTE: this is the second attempt on this file. In this attempt the exact products of the change of variables are kept only while the scales of the "
             "file lie within 2^40, and no further attempt is made")
KEEP_DEVELOPER = ("  NOTE: the developer setting SCONE_ORTHO_LIMIT40 is in force (environment: SCONE_ORTHO_LIMIT40=%s): no limit beyond the first one of 2^40 is "
                  "measured for the exact products of the change of variables, and no second attempt is made: this run is not the solver as the README describes it")
KEEP_NOT_STARTED = ("NOTE: a second attempt on this file, with the exact products of the change of variables kept only within their first limit (the same command "
                    "line with --ortho gs computes the change of variables as that attempt would), could not be started: ")
KEEP_FAULT_NOTE = "  NOTE: the developer setting SCONE_KEEP_FAULT is in force (environment: SCONE_KEEP_FAULT=%s): %s: this run is not the solver as the README describes it"
KEEP_FAULT_EXIT = ("NOTE: SCONE_KEEP_FAULT=1: this attempt has kept the exact products of the change of variables beyond their first limit, and it ends with exit "
                   "status 1 where it would have ended with exit status 0.")
KEEP_FAULT_EXIT2 = "NOTE: SCONE_KEEP_FAULT=exit2: this attempt ends here with exit status 1, in the change of variables, after its second computation of the exact products."
KEEP_FAULT_DOES = {
    "1": "an attempt that has kept the exact products of the change of variables beyond their first limit returns exit status 1 where it would return 0",
    "count": "in the first computation of the exact products of the change of variables the count of the entries of their triangular matrix that must be zero ends as "
             "it does without memory",
    "measure": "in the first computation of the exact products of the change of variables the product of their rows with themselves in double-double ends as it does "
               "without memory",
    "count2": "in a second computation of the exact products of the change of variables the count of the entries of their triangular matrix that must be zero ends as "
              "it does without memory",
    "measure2": "in a second computation of the exact products of the change of variables the product of their rows with themselves in double-double ends as it does "
                "without memory",
    "giveup2": "a second computation of the exact products of the change of variables is taken as one that could not certify its result",
    "exit2": "an attempt ends with exit status 1 in the change of variables, right after a second computation of the exact products"}
# every line that the exact products kept beyond their first limit can add to a report (not the line of SCONE_ONE_ATTEMPT)
KEEP_ANY = re.compile(r"exact products kept beyond their first limit|In this run the exact products|A larger limit is not measured|SCONE_ORTHO_LIMIT40|SCONE_KEEP_FAULT|"
                      r"second attempt|second computation")
KEEP_ONE_ATTEMPT = {"SCONE_ONE_ATTEMPT": "1"}
KEEP_ONE_ATTEMPT_LINE = ("  NOTE: the developer setting SCONE_ONE_ATTEMPT is in force (environment: SCONE_ONE_ATTEMPT=1): nothing is tried a second time in this run. A matrix "
                         "file whose run ends without a certificate is not solved a second time, a generic start whose path does not arrive is not made again with larger "
                         "slacks at its first point, and no limit beyond the first one of 2^40 is measured for the exact products of the change of variables%s: this run "
                         "is not the solver as the README describes it")


def kept_beyond():
    """Exact products kept beyond their first limit: with 72 bits and with 120, with what the report says of each; files
    that go to Gram-Schmidt at once, and files that lose zeros, with the y.txt of --ortho gs byte for byte; the count of the
    zeros with 120 bits; where the first limit keeps, the stored hashes and the run without the change; runs that are not
    eligible, each of which is the run under SCONE_ONE_ATTEMPT=1; the second attempt, on files that are solved, by the
    developer setting SCONE_KEEP_FAULT, and on runs that fail by themselves; the words of that setting that make the count
    or the measure fail, the second computation give up, or the program end inside it; exit status 3 after exact products
    were kept, which starts nothing; objectives that a second attempt could not read again; a first attempt that fails by
    itself, with no line of the larger starts in it; several objectives of which the first attempt loses one; a run under
    the variable of the other second attempt; a matrix file; a second attempt that cannot be started; the NOTE of a
    second attempt, which reaches the output when it is printed; a file of the command line that changes after the run
    was found eligible, which does not cost the second attempt unless the file is gone.  No case accepts two exit
    statuses, and no case reads a file that another case wrote.

    The runs on tests/data/repro/bounding_seed1_K6.json, the file of the group "second attempt", name --metric unitarity
    after SCONE_TEST_ARGS, as that group does: what they test is the second attempt of the reader of a matrix file behind
    its reading over the rows of the bounding blocks, which that value keeps (under the default the file is read over all
    rows and is certified at once: the group "metric all").  The linear programme as a matrix file has no bounding block,
    and is read alike under both values."""
    failed = total = 0
    F = Fraction
    words = "result: optimal to the requested tolerance, certified at high precision"
    because = "Gram-Schmidt because "

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "kept beyond: " + name, what, out)
        total += 1

    def start(path, opts, env=None, quiet=True, kind="--cone"):
        """exit status, standard output, standard error"""
        cmd = [SCONE, kind, path] + (["--quiet"] if quiet else []) + ["--threads", "2"] + TEST_ARGS + opts
        res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    first_line = lambda ln: re.match(r"^scone \S+: ", ln) is not None   # the line with which every report begins
    reports = lambda out: sum(first_line(ln) for ln in out.split("\n"))
    mask = lambda text, folder=None: sdpb_mask(text.replace(folder, "DIR") if folder else text)
    without_line = lambda text, k: "\n".join(ln for i, ln in enumerate(text.split("\n")) if i != k)
    auto = ["--ortho", "auto"]

    def bounds(rep):
        frac = lambda t: F(Decimal(t)) if re.match(r"^[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?$", t) else None
        return ([frac(t) for t in re.findall(r"(?m)^\s*bound: b\.y\s+=\s+(\S+)", rep)], [frac(t) for t in re.findall(r"(?m)^\s*upper bound on the optimum\s+=\s+(\S+)", rep)])

    def certified(rep, optima):
        """one result for each optimum, each certified, with its optimum between its two printed bounds (to 1e-55: the optimum has 60 digits)"""
        lo, up = bounds(rep)
        results = re.findall(r"(?m)^result: .*$", rep)
        slack = F(1, 10 ** 55)
        return (len(results) == len(optima) and all(r.startswith(words) for r in results) and len(lo) == len(up) == len(optima)
                and all(l is not None and u is not None and l <= o + slack and u >= o - slack and u - l <= F(1, 10 ** 9) * max(F(1), abs(o)) for l, u, o in zip(lo, up, optima)))

    def meets(rep, other):
        """one certified result in each of two reports, and the two intervals [b.y, upper bound] have a point in common"""
        (lo, up), (lo2, up2) = bounds(rep), bounds(other)
        ok = all(len(v) == 1 and v[0] is not None for v in (lo, up, lo2, up2)) and rep.count("\n" + words) == 1 and other.count("\n" + words) == 1
        return ok and lo[0] <= up2[0] and lo2[0] <= up[0]

    def cut(out, note):
        """The standard output of a run with a second attempt, cut at the NOTE: (first report, second report); (None, None)
        if it is not of that form: two reports, of which the first begins the output; between them the one line `note`;
        the head line of the second attempt once, as the third line of the second report."""
        lines = out.split("\n")
        heads = [i for i, ln in enumerate(lines) if first_line(ln)]
        if len(heads) != 2 or heads[0] != 0 or heads[1] < 2 or lines[heads[1] - 1] != note or out.count(note) != 1:
            return None, None
        if out.count(KEEP_HEAD) != 1 or len(lines) < heads[1] + 3 or lines[heads[1] + 2] != KEEP_HEAD:
            return None, None
        return "\n".join(lines[:heads[1] - 1]), "\n".join(lines[heads[1]:])

    folder = lambda name: os.path.join(OUT, "keep_" + name + "_dir")   # (no such name begins the name of an input file)

    def adds_up(spread, one, two, said):
        """the spread is the sum of the two exponents that the sentence gives, and the words beside it name both"""
        named = lambda e: re.search(r"2\^-?%d(?!\d)" % int(e), said) is not None
        return int(spread) == int(one) + int(two or 0) and named(one) and (two is None or named(two))

    def one_attempt(path, opts, folder=None, env=None):
        """The same command under SCONE_ONE_ATTEMPT=1, which is the run without any of the changes: (exit status, the lines
        of its report without the line of the setting and without times, its standard output); the lines are None if
        the report has no such third line."""
        code, out, err = start(path, opts + (["--out", folder] if folder else []), env=dict(KEEP_ONE_ATTEMPT, **(env or {})))
        lines = out.split("\n")
        if len(lines) < 3 or lines[2] != KEEP_ONE_ATTEMPT_LINE % "":
            return code, None, out + err
        return code, mask(without_line(out, 2), folder), out + err

    def same_as_one_attempt(name, path, opts, want, env=None):
        """the run is the run without the change: exit status `want` twice, the same report but for the line of the setting
        and the times, the same y.txt, and no line of this change"""
        d, d1 = folder(name), folder(name + "_one")
        code, out, err = start(path, opts + ["--out", d], env=env)
        code1, lines1, out1 = one_attempt(path, opts, d1, env=env)
        y = [read_file(os.path.join(x, "y.txt")) if os.path.exists(os.path.join(x, "y.txt")) else None for x in (d, d1)]
        ok = code == want and code1 == want and lines1 is not None and mask(out, d) == lines1 and y[0] == y[1] and not KEEP_ANY.search(out) and reports(out) == 1
        return ok, f"exits {code}, {code1}; the report is {'that' if lines1 is not None and mask(out, d) == lines1 else 'NOT that'} of the run under SCONE_ONE_ATTEMPT=1", out + err + out1

    hi = {k: write("keep_hi%03d_act.cone" % k, KEEP_HI % (k, 6 * 2 ** k, -3 * 2 ** k)) for k in (50, 70, 100)}
    hashes = lambda err: re.findall(r"(?m)^  \[hash\] change of variables by exact products modulo primes: (T \S+ Q \S+)$", err)

    # ---- kept with 72 bits ----
    code, out, err = start(hi[50], auto + ["--out", folder("hi050")])
    m = KEEP_KEPT72.search(out)
    ok = (code == 0 and reports(out) == 1 and m is not None and (m.group(1), m.group(6)) == ("54", "68") and adds_up(*m.group(1, 2, 3, 4)) and m.group(4).startswith("line 6: ")
          and FAST_LINE in out and because not in out and certified(out, [KEEP_OPTIMUM]) and out.count("exact products kept") == 1)
    case(ok, "kept with 72 bits (a record at 3 x 2^50)", f"exit {code}; " + (f"scales 2^{m.group(1)} apart (2^{m.group(2)} and {'2^' + m.group(3) if m.group(3) else 'nothing'}), bound 2^-{m.group(5)}, "
                                                                           f"limit 2^{m.group(6)}" if m else "no line of the kept products")
         + "   expected 0, one report, the exact products, 2^54 against the limit 2^68, two measures whose exponents add up to 54, certified with the optimum between the bounds", out + err)
    a, f = start(hi[50], auto, env={"SCONE_ORTHO_HASH": "1"}), start(hi[50], ["--ortho", "fast"], env={"SCONE_ORTHO_HASH": "1"})
    ok = a[0] == 0 and len(hashes(a[2])) == 1 and hashes(a[2]) == hashes(f[2]) and KEEP_KEPT72.search(a[1]) is not None
    case(ok, "kept with 72 bits: the exact products of --ortho fast, bit for bit", f"hashes {hashes(a[2])} and {hashes(f[2])}   expected one line, the same", a[1] + a[2] + f[2])
    code, out, err = start(hi[50], auto + ["--gap", "1e-30"])
    m = KEEP_KEPT72.search(out)
    case(code == 0 and reports(out) == 1 and m is not None and certified(out, [KEEP_OPTIMUM]), "kept with 72 bits at --gap 1e-30, the smallest gap of an eligible run",
         f"exit {code}   expected 0, the exact products kept, certified", out + err)

    # ---- kept with 120 bits ----
    code, out, err = start(hi[70], auto + ["--out", folder("hi070")])
    m = KEEP_KEPT120.search(out)
    ok = (code == 0 and reports(out) == 1 and m is not None and (m.group(2), m.group(3), m.group(8), m.group(9)) == ("68", "73", "91", "74")
          and adds_up(*m.group(3, 4, 5, 6)) and adds_up(*m.group(9, 10, 11, 12)) and m.group(6).startswith("line 6: ") and m.group(12).startswith("line 6: ")
          and FAST_LINE in out and because not in out and certified(out, [KEEP_OPTIMUM]) and out.count("exact products kept") == 1)
    case(ok, "kept with 120 bits (a record at 3 x 2^70)", f"exit {code}; " + (f"72 bits: 2^{m.group(3)} against 2^{m.group(2)}; 120 bits: 2^{m.group(9)} against 2^{m.group(8)}" if m else "no line of the kept products")
         + "   expected 0, one report, 2^73 against 2^68 and then 2^74 against 2^91, each spread the sum of its two measures, certified with the optimum between the bounds", out + err)
    a, f = start(hi[70], auto, env={"SCONE_ORTHO_HASH": "1"}), start(hi[70], ["--ortho", "fast"], env={"SCONE_ORTHO_HASH": "1"})
    ha, hf = hashes(a[2]), hashes(f[2])
    ok = a[0] == 0 and len(ha) == 2 and len(hf) == 1 and ha[0] == hf[0] and ha[1] != hf[0] and "T " in ha[1]
    case(ok, "kept with 120 bits: the first computation is that of --ortho fast, the second another one", f"hashes {ha} and {hf}   expected two lines, the first that of --ortho fast",
         a[1] + a[2] + f[2])

    # ---- Gram-Schmidt at once, and the y.txt of --ortho gs ----
    def as_gs(name, path, opts=None, env=None):
        """a run with --ortho auto and the run with --ortho gs, each with its folder: both, and whether their y.txt are the same bytes"""
        a = start(path, auto + (opts or []) + ["--out", folder(name)], env=env)
        g = start(path, ["--ortho", "gs"] + (opts or []) + ["--out", folder(name + "_gs")])
        ya, yg = [os.path.join(folder(n), "y.txt") for n in (name, name + "_gs")]
        return a, g, os.path.exists(ya) and os.path.exists(yg) and read_file(ya) == read_file(yg)

    a, g, same = as_gs("hi100", hi[100])
    m = KEEP_MEASURED.search(a[1])
    ok = (a[0] == 0 and g[0] == 0 and reports(a[1]) == 1 and same and GS_LINE in a[1] and because in a[1] and m is not None and (m.group(1), m.group(3), m.group(7)) == ("68", "103", "90")
          and m.group(8) is None and adds_up(*m.group(3, 4, 5, 6)) and certified(a[1], [KEEP_OPTIMUM]) and "exact products kept" not in a[1])
    case(ok, "Gram-Schmidt at once (a record at 3 x 2^100)", f"exits {a[0]}, {g[0]}; " + (f"limit 2^{m.group(1)}, scales 2^{m.group(3)} apart, a second computation within 2^{m.group(7)}" if m else "no such parenthesis")
         + f"; y.txt {'that' if same else 'NOT that'} of --ortho gs   expected 0, 0, Gram-Schmidt, 2^103 against 2^68 and 2^90, the same y.txt", a[1] + a[2])
    # A scale that the whole file shows, within the limit that was measured: nothing is kept, no second computation is
    # made, and the parenthesis says that this is why.
    whole = write("keep_whole_file_at_1e14.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nU 0.5 0 0 0.5\nL 0 1e14 0\nL 0 -1e14 1e14\n")
    a, g, same = as_gs("whole_file", whole)
    m = KEEP_MEASURED.search(a[1])
    ok = (solved(a[0], a[1] + a[2], 2.0 + 2.0 * S2) and g[0] == 0 and reports(a[1]) == 1 and same and GS_LINE in a[1] and m is not None and m.group(8) is not None and m.group(7) is None
          and adds_up(*m.group(3, 4, 5, 6)) and int(m.group(3)) <= int(m.group(1)) and because + "the file as a whole is written too far from scale one" in a[1]
          and "exact products kept" not in a[1])
    case(ok, "a scale that the whole file shows, within the measured limit: Gram-Schmidt, and no second computation for that reason",
         f"exits {a[0]}, {g[0]}; " + (f"limit 2^{m.group(1)}, scales 2^{m.group(3)} apart; {'the sentence of the whole file' if m.group(8) else 'NO sentence of the whole file'}" if m else "no such parenthesis")
         + f"; y.txt {'that' if same else 'NOT that'} of --ortho gs   expected 0, 0, a spread within the limit, the sentence that says why no second computation is made, the same y.txt", a[1] + a[2])
    # A scale of the whole file on the other side, every constant 2^-99 of its row (a box of 1e-30, optimum 4): the
    # parenthesis calls the weakest column a size against the unit of the solver's variables, as the debug line gives it.
    rows_above = write("keep_rows_above_constants.cone", "scone-cone-problem 3\nn 2\nobjective 0 1e30 1e30\nL 1e-30 1 0\nL 1e-30 0 1\nL 2e-30 -1 0\nL 2e-30 0 -1\n")
    a, g, same = as_gs("rows_above", rows_above, env={"SCONE_DEBUG": "1"})
    m = KEEP_MEASURED.search(a[1])
    weak = re.search(r"(?m)^  \[debug\] exact products, discarded: .*; weakest column 2\^(-\d+) \((line \d+)\)", a[2])
    want = (", while the rows of %s are 2^%s along one direction, measured against the unit of those variables, and no other constraint sees that direction at a larger size"
            % (weak.group(2), weak.group(1))) if weak else None
    ok = (solved(a[0], a[1] + a[2], 4.0) and g[0] == 0 and reports(a[1]) == 1 and same and GS_LINE in a[1] and m is not None and m.group(8) is not None and m.group(7) is None
          and adds_up(*m.group(3, 4, 5, 6)) and weak is not None and m.group(6).endswith(want) and "times the size of its constants, and no other" not in m.group(6)
          and because + "the file as a whole is written too far from scale one" in a[1] and "exact products kept" not in a[1])
    case(ok, "a scale that the whole file shows, the rows above the constants: the weakest column is called a size against the unit of the solver's variables",
         f"exits {a[0]}, {g[0]}; " + (f"scales 2^{m.group(3)} apart: {m.group(6)}" if m else "no such parenthesis") + f"; the debug line: {'weakest column 2^' + weak.group(1) + ' (' + weak.group(2) + ')' if weak else 'NOT THERE'}"
         + f"; y.txt {'that' if same else 'NOT that'} of --ortho gs   expected 0, 0, the optimum 4, the words of the weakest column with the constraint and the exponent of the debug line, the same y.txt", a[1] + a[2])

    # ---- files that lose zeros go to Gram-Schmidt, and say why ----
    # (the second has 40 unknowns that no row links with the last one: under --direct on the exact products are made group by group and
    # lose nothing, which is the last case of this block)
    for name, text, exact, lost in (("three discs, the third at 1e16", SCALES_THREE_DISCS % (16, 16), SCALES_THREE_DISCS_OPTIMUM, ("2", "2")),
                                    ("many rows and one more variable at 1e16", scales_many_rows_plus_one_variable(16), 20.0 * S2 + 1.0, ("16", "40"))):
        path = write("keep_zeros_" + name.split(",")[0].replace(" ", "_") + ".cone", text)
        a, g, same = as_gs("zeros_" + name.split(",")[0].replace(" ", "_"), path, DIRECT_OFF if name.startswith("many rows") else None)
        m = KEEP_ZEROS.search(a[1])
        ok = (solved(a[0], a[1] + a[2], exact) and g[0] == 0 and reports(a[1]) == 1 and same and GS_LINE in a[1] and m is not None and m.groups() == lost
              and "exact products kept" not in a[1] and "was discarded and the file read a second time" in a[1])
        case(ok, "lost zeros: " + name, f"exits {a[0]}, {g[0]}; " + (f"{m.group(1)} of the {m.group(2)} entries that must be zero are not" if m else "no such parenthesis")
             + f"; y.txt {'that' if same else 'NOT that'} of --ortho gs   expected 0, 0, Gram-Schmidt, {lost[0]} of {lost[1]}, the same y.txt", a[1] + a[2])

    path = write("keep_zeros_many_rows_and_one_more_variable_at_1e16.cone", scales_many_rows_plus_one_variable(16))
    a, g, same = as_gs("zeros_by_groups", path)
    ok = (solved(a[0], a[1] + a[2], 20.0 * S2 + 1.0) and g[0] == 0 and reports(a[1]) == 1 and FAST_LINE in a[1] and KEEP_ZEROS.search(a[1]) is None and meets(a[1], g[1])
          and "  the unknowns fall into 2 groups that no row links (40 + 1 of the 41)" in a[1])
    case(ok, "the same file by groups of unknowns: no zero is lost, and the exact products are kept", f"exits {a[0]}, {g[0]}   expected 0, 0, two groups, an interval that meets that of --ortho gs", a[1] + a[2])

    # ---- entries that must be zero: the count with 72 bits and with 120 ----
    pair, long = write("keep_pair.cone", KEEP_PAIR), write("keep_long.cone", KEEP_LONG)
    a, g, same = as_gs("pair", pair, env={"SCONE_DEBUG": "1"})
    counts = re.findall(r"exact products of an eligible run, (\d+) bits after the binary point of their triangular matrix: (\d+) of its entries above the diagonal must be zero, (\d+) of them are not", a[2])
    m = KEEP_KEPT120.search(a[1])
    ok = a[0] == 0 and g[0] == 0 and counts == [("72", "4", "0"), ("120", "4", "0")] and m is not None and reports(a[1]) == 1 and meets(a[1], g[1])
    case(ok, "four entries that must be zero, and are with 72 bits and with 120: kept with 120 bits", f"exits {a[0]}, {g[0]}; counts {counts}"
         "   expected 0, 0, the counts 0 of 4 twice, the exact products kept, an interval that meets that of --ortho gs", a[1] + a[2])
    a, g, same = as_gs("long", long, env={"SCONE_DEBUG": "1"})
    counts = re.findall(r"exact products of an eligible run, (\d+) bits after the binary point of their triangular matrix: (\d+) of its entries above the diagonal must be zero, (\d+) of them are not", a[2])
    m = KEEP_TWICE.search(a[1])
    said = ("2 of the 4 entries of that matrix that the zeros of the rows of the file alone show to be zero in exact arithmetic came out different from zero, "
            "and no limit is measured for such a result.")
    ok = (a[0] == 0 and g[0] == 0 and counts == [("72", "4", "0"), ("120", "4", "2")] and m is not None and m.group(6) == said and adds_up(*m.group(2, 3, 4, 5)) and same
          and reports(a[1]) == 1 and GS_LINE in a[1] and "exact products kept" not in a[1] and a[1].count("\n" + words) == 1)
    case(ok, "zeros with 72 bits and not with 120: the second computation is not kept", f"exits {a[0]}, {g[0]}; counts {counts}; y.txt {'that' if same else 'NOT that'} of --ortho gs"
         "   expected 0, 0, the counts 0 of 4 and 2 of 4, Gram-Schmidt after a third reading, the same y.txt", a[1] + a[2])
    # (SCONE_DEBUG) After two computations of which neither is used, the debug line of the discarded products carries
    # the scales of the rows of the first computation, as the line of the report does.
    before = re.findall(r"(?m)^  \[debug\] exact products with 72 bits, before a second computation: (.*)$", a[2])
    discarded = re.findall(r"(?m)^  \[debug\] exact products, discarded: (.*)$", a[2])
    case(a[0] == 0 and len(before) == 1 and discarded == before, "after two computations that are not used, the debug line of the discarded products has the scales of the first",
         f"{len(before)} line(s) in front of the second reading, {len(discarded)} of the discarded products, {'the same numbers' if discarded == before else 'NOT the same numbers'}"
         "   expected one of each, with the same numbers", a[2])

    # ---- where the first limit keeps: nothing but the count and the measure, which change nothing ----
    for name, want in ROUTES_HASHES:
        path = write("keep_route_" + name + ".cone", [t for t in ROUTES_SOLVED if t[0] == name][0][2])
        a = start(path, auto, env={"SCONE_ORTHO_HASH": "1"})
        got = hashes(a[2])
        ok, what, shown = same_as_one_attempt("route_" + name, path, auto, 0)
        case(a[0] == 0 and got == [want] and ok, "where the first limit keeps, " + name + ": the stored hashes, and the run without the change", f"hashes {got}; {what}"
             f"   expected {want}, exit 0 twice and the same report and y.txt", a[1] + a[2] + shown)
    path = write("keep_many_rows_plus_one_variable.cone", scales_many_rows_plus_one_variable(0))
    dbg = start(path, auto + DIRECT_OFF, env={"SCONE_DEBUG": "1"})
    lost = re.search(r"exact products of an eligible run, 72 bits after the binary point of their triangular matrix: (\d+) of its entries above the diagonal must be zero, (\d+) of them are not", dbg[2])
    ok, what, shown = same_as_one_attempt("many_rows_plus_one_variable", path, auto + DIRECT_OFF, 0)
    case(ok and lost is not None and int(lost.group(2)) > 0 and FAST_LINE in dbg[1], "where the first limit keeps and zeros are lost: the run without the change",
         (f"{lost.group(2)} of the {lost.group(1)} entries that must be zero are not; " if lost else "no count; ") + what + "   expected a count that is not zero, the exact products, the same report and y.txt", dbg[1] + dbg[2] + shown)

    # ---- runs that are not eligible: each is the run under SCONE_ONE_ATTEMPT=1 ----
    ypath = os.path.join(folder("not_eval_y_its_y"), "y.txt")
    for name, opts in (("--gap 1e-31", ["--gap", "1e-31"]), ("--gap-rule distance", ["--gap-rule", "distance"]), ("--ortho fast", ["--ortho", "fast"]),
                       ("--ortho gs", ["--ortho", "gs"]), ("--eval-y", ["--eval-y", ypath])):
        made = name != "--eval-y" or start(hi[50], auto + ["--out", folder("not_eval_y_its_y")])[0] == 0   # (the y that this case evaluates: a run of its own)
        ok, what, shown = same_as_one_attempt("not_" + re.sub(r"[^a-z0-9]+", "_", name), hi[50], (auto if not name.startswith("--ortho") else []) + opts, 0)
        case(made and ok, "not eligible, " + name + ": the run without the change", what + "   expected exit 0 twice, the same report and y.txt, no line of the kept products", shown)
    by_hand = start(hi[50], auto + ["--out", folder("hi050_by_hand")], env={KEEP_VARIABLE: "1"})
    lines = by_hand[1].split("\n")
    code1, lines1, out1 = one_attempt(hi[50], auto, folder("hi050_by_hand_one"))
    ok = (by_hand[0] == 0 and reports(by_hand[1]) == 1 and len(lines) > 2 and lines[2] == KEEP_DEVELOPER % "1" and by_hand[1].count(KEEP_VARIABLE) == 2
          and GS_LINE in by_hand[1] and KEEP_FROZEN.search(by_hand[1]) is not None and "exact products kept" not in by_hand[1] and certified(by_hand[1], [KEEP_OPTIMUM]))
    case(ok, "the variable set by hand: one attempt with the first limit alone, which says so", f"exit {by_hand[0]}   expected 0, one report that names the developer setting, Gram-Schmidt", by_hand[1] + by_hand[2])
    case(ok and lines1 is not None and mask(without_line(by_hand[1], 2), folder("hi050_by_hand")) == lines1
         and read_file(os.path.join(folder("hi050_by_hand"), "y.txt")) == read_file(os.path.join(folder("hi050_by_hand_one"), "y.txt")),
         "the run under the variable is the run without the change", "expected the report of the run under SCONE_ONE_ATTEMPT=1 but for the third line and the times, and its y.txt", by_hand[1] + out1)
    code, out, err = start(hi[50], auto, env=dict(KEEP_ONE_ATTEMPT, **{KEEP_VARIABLE: "1", SECOND_VARIABLE: "1"}))
    lines = out.split("\n")
    both = " (%s and %s, which are in the environment too, are not read)" % (SECOND_VARIABLE, KEEP_VARIABLE)
    ok = code == 0 and reports(out) == 1 and len(lines) > 2 and lines[2] == KEEP_ONE_ATTEMPT_LINE % both and "the developer setting SCONE_ORTHO_LIMIT40 is in force" not in out and GS_LINE in out
    case(ok, "one attempt (SCONE_ONE_ATTEMPT): the line names the three things, and neither variable is read", f"exit {code}   expected 0, one report, the line of the setting with both variables", out + err)

    # ---- the second attempt, on files that are solved: the developer setting SCONE_KEEP_FAULT=1 ----
    fault = {KEEP_FAULT: "1"}
    for name, k, kept, note in (("72 bits", 50, KEEP_KEPT72, KEEP_NOTE % (72, 54, 68)), ("120 bits", 70, KEEP_KEPT120, KEEP_NOTE % (120, 74, 91))):
        d, dh, dp = folder("hi%03d_fault" % k), folder("hi%03d_hand" % k), folder("hi%03d_plain" % k)
        code, out, err = start(hi[k], auto + ["--out", d], env=fault)
        hand = start(hi[k], auto + ["--out", dh], env={KEEP_VARIABLE: "1"})
        plain = start(hi[k], auto + ["--out", dp])   # (the run without the setting, for the first report)
        first, second = cut(out, note)
        ok = (code == 0 and hand[0] == 0 and first is not None and kept.search(first) is not None and KEEP_FAULT_NOTE % ("1", KEEP_FAULT_DOES["1"]) in first.split("\n")
              and first.split("\n")[-1] == KEEP_FAULT_EXIT and first.count("\n" + words) == 1 and GS_LINE in second and KEEP_FROZEN.search(second) is not None
              and "exact products kept" not in second and KEEP_FAULT not in second and certified(second, [KEEP_OPTIMUM]) and err == "")
        case(ok, "the second attempt after exact products kept with " + name, f"exit {code}; {reports(out)} reports"
             "   expected 0, two reports, the NOTE between them, the head line of the second, Gram-Schmidt and a certificate in the second", out + err)
        # the first report is the report of the run without the setting, but for the two lines of the setting, the times and the
        # last line of the run without the setting, its verdict, which the attempt under the setting does not print (it ends with
        # exit status 1); the second is the report of a run under the variable set by hand, but for its third line and the times;
        # and so are the files
        lines = [ln for ln in (first or "").split("\n") if not ln.startswith("  NOTE: the developer setting SCONE_KEEP_FAULT") and ln != KEEP_FAULT_EXIT]
        plain_text = plain[1].rstrip("\n")
        if plain_text.endswith("\n" + PAPER_VERDICT):
            plain_text = plain_text[:-len("\n" + PAPER_VERDICT)]
        ok2 = ok and plain[0] == 0 and plain[1].rstrip("\n").endswith("\n" + PAPER_VERDICT) and mask("\n".join(lines), d) == mask(plain_text, dp)
        ok3 = ok and mask(without_line(second, 2), d) == mask(without_line(hand[1], 2), dh)
        files = all(os.path.exists(os.path.join(x, "y.txt")) for x in (d, dh)) and read_file(os.path.join(d, "y.txt")) == read_file(os.path.join(dh, "y.txt"))
        case(ok2 and ok3 and files, "the two reports of that run (" + name + ")", f"first report {'as' if ok2 else 'NOT as'} without the setting; second report {'as' if ok3 else 'NOT as'} under the variable; "
             f"y.txt {'that' if files else 'NOT that'} of the run under the variable   expected all three", out + hand[1])
    code, out, err = start(hi[50], auto + ["--out", folder("hi050_fault_hand")], env=dict(fault, **{KEEP_VARIABLE: "1"}))
    alone = start(hi[50], auto + ["--out", folder("hi050_fault_hand_alone")], env={KEEP_VARIABLE: "1"})
    ok = (code == 0 and alone[0] == 0 and reports(out) == 1 and KEEP_FAULT not in out and mask(out, folder("hi050_fault_hand")) == mask(alone[1], folder("hi050_fault_hand_alone"))
          and read_file(os.path.join(folder("hi050_fault_hand"), "y.txt")) == read_file(os.path.join(folder("hi050_fault_hand_alone"), "y.txt")))
    case(ok, "SCONE_KEEP_FAULT=1 under the variable set by hand: nothing is kept, and the setting is not read", f"exit {code}; {reports(out)} report(s)"
         "   expected 0, one report, that of the run under the variable alone", out + err)
    code, out, err = start(hi[50], auto + ["--out", folder("hi050_fault_one")], env=dict(fault, **KEEP_ONE_ATTEMPT))
    code1, lines1, out1 = one_attempt(hi[50], auto, folder("hi050_fault_one_one"))
    ok = code == 0 and code1 == 0 and reports(out) == 1 and KEEP_FAULT not in out and lines1 is not None and mask(without_line(out, 2), folder("hi050_fault_one")) == lines1
    case(ok, "SCONE_KEEP_FAULT=1 under SCONE_ONE_ATTEMPT=1 is not read either", f"exits {code}, {code1}   expected 0 twice, and the report of the run under SCONE_ONE_ATTEMPT=1 alone", out + err + out1)
    objectives = write("keep_two_objectives.txt", CONE_LIST + "0 -1 -2 8 -6 -13 -1 -5\n0 -2 -4 16 -12 -26 -2 -10\n")
    code, out, err = start(hi[50], auto + ["--objectives", objectives], env=fault)
    first, second = cut(out, KEEP_NOTE % (72, 54, 68))
    ok = code == 0 and first is not None and first.count("\n" + words) == 2 and certified(second, [KEEP_OPTIMUM, 2 * KEEP_OPTIMUM])
    case(ok, "the second attempt with two objectives: both are solved again", f"exit {code}; {reports(out)} reports   expected 0, two reports, two certificates in each", out + err)

    # ---- the second attempt on runs that fail by themselves ----
    # A ladder that cannot reach the gap asked: the first attempt keeps the exact products and ends with exit status 1, and
    # so does the second, with Gram-Schmidt: two reports, and nothing after the second.
    code, out, err = start(hi[50], auto + ["--work", "double", "--gap", "1e-20"])
    first, second = cut(out, KEEP_NOTE % (72, 54, 68))
    ok = (code == 1 and first is not None and KEEP_KEPT72.search(first) is not None and words not in out and GS_LINE in second and "exact products kept" not in second
          and first.count("\nresult: ") == 1 and second.count("\nresult: ") == 1 and out.count(KEEP_NOTE % (72, 54, 68)) == 1)
    case(ok, "a first attempt that fails by itself, and a second that fails too: two reports and no third", f"exit {code}; {reports(out)} reports"
         "   expected 1, two reports, the NOTE once, no certificate in either", out + err)
    # A ladder that ends at the gap asked (--work double,dd): with the exact products kept the first attempt can end
    # without a certificate where Gram-Schmidt has one; either way the run ends with exit status 0 and a certificate in
    # its last report.
    code, out, err = start(hi[50], auto + ["--work", "double,dd"])
    n = reports(out)
    last = out if n == 1 else (cut(out, KEEP_NOTE % (72, 54, 68))[1] or "")
    ok = code == 0 and n in (1, 2) and certified(last, [KEEP_OPTIMUM]) and (n == 1 or (GS_LINE in last and "exact products kept" not in last))
    case(ok, "a ladder that ends at the gap asked (--work double,dd): certified, in the first attempt or in the second", f"exit {code}; {n} report(s)"
         "   expected 0, and a certificate with the optimum between the bounds in the last report", out + err)

    # ---- the words of the developer setting that make the count or the measure fail, or the second computation give up ----
    for k, word, parenthesis, said in ((50, "count", KEEP_FROZEN, None), (50, "measure", KEEP_FROZEN, None),
                                       (70, "count2", KEEP_TWICE, "there was no memory to count the entries of that matrix that the zeros of the rows of the file alone show to be zero in exact arithmetic, "
                                                                  "and no limit is measured without that count."),
                                       (70, "measure2", KEEP_TWICE, "the product of their rows with themselves in double-double gave no bound, and with it no limit."),
                                       (70, "giveup2", KEEP_TWICE, None)):
        a, g, same = as_gs("hi%03d_%s" % (k, word), hi[k], env={KEEP_FAULT: word})
        m = parenthesis.search(a[1])
        gave = m is not None and word == "giveup2" and re.match(r"^they gave no result: the exact products modulo primes could not certify their result after \d+\.\d\d s "
                                                               r"\(SCONE_KEEP_FAULT=giveup2 is set \(a test\)\)\.$", m.group(6)) is not None
        ok = (a[0] == 0 and g[0] == 0 and reports(a[1]) == 1 and same and GS_LINE in a[1] and "exact products kept" not in a[1] and m is not None
              and (said is None or m.group(6) == said) and (word != "giveup2" or gave) and KEEP_FAULT_NOTE % (word, KEEP_FAULT_DOES[word]) in a[1].split("\n")
              and certified(a[1], [KEEP_OPTIMUM]))
        case(ok, "SCONE_KEEP_FAULT=" + word + ": the result is not kept, and the run goes on as without the change", f"exits {a[0]}, {g[0]}; y.txt {'that' if same else 'NOT that'} of --ortho gs"
             "   expected 0, 0, Gram-Schmidt, the same y.txt, and what the report says of it", a[1] + a[2])
    # the words that do not concern the computation that is made are named and change nothing
    plain = start(hi[50], auto)
    for word in ("measure2", "exit2"):
        code, out, err = start(hi[50], auto, env={KEEP_FAULT: word})
        lines = [ln for ln in out.split("\n") if not ln.startswith("  NOTE: the developer setting SCONE_KEEP_FAULT")]
        case(code == 0 and plain[0] == 0 and KEEP_FAULT_NOTE % (word, KEEP_FAULT_DOES[word]) in out.split("\n") and mask("\n".join(lines)) == mask(plain[1]),
             "SCONE_KEEP_FAULT=" + word + " where no second computation is made: the kept run, and the line of the setting", f"exit {code}   expected 0 and the report of the kept run with one line more", out + err)
    # exit2: the first attempt ends inside its second computation, in the change of variables; the second attempt follows,
    # with the NOTE of that case, and is the run under the variable set by hand
    d, dh = folder("hi070_exit2"), folder("hi070_hand2")
    code, out, err = start(hi[70], auto + ["--out", d], env={KEEP_FAULT: "exit2"})
    hand = start(hi[70], auto + ["--out", dh], env={KEEP_VARIABLE: "1"})
    first, second = cut(out, KEEP_NOTE_ENDED % (73, 68))
    files = all(os.path.exists(os.path.join(x, "y.txt")) for x in (d, dh)) and read_file(os.path.join(d, "y.txt")) == read_file(os.path.join(dh, "y.txt"))
    ok = (code == 0 and hand[0] == 0 and first is not None and first.split("\n")[-1] == KEEP_FAULT_EXIT2 and "result:" not in first and "preconditioning" not in first
          and "exact products kept" not in first and "exact products kept" not in second and GS_LINE in second and KEEP_FROZEN.search(second) is not None
          and KEEP_FAULT not in second and certified(second, [KEEP_OPTIMUM]) and mask(without_line(second, 2), d) == mask(without_line(hand[1], 2), dh) and files)
    case(ok, "SCONE_KEEP_FAULT=exit2: a first attempt that ends inside its second computation is followed by the second attempt", f"exit {code}; {reports(out)} reports; y.txt "
         f"{'that' if files else 'NOT that'} of the run under the variable   expected 0, two reports, the NOTE of that case, the second report and y.txt of the run under the variable", out + err)
    code, out, err = start(hi[50], auto, env={KEEP_FAULT: "2"})
    ok = code == 2 and "bad value '2' of the developer setting SCONE_KEEP_FAULT (1 | count | measure | count2 | measure2 | giveup2 | exit2)" in err and "result:" not in out
    case(ok, "SCONE_KEEP_FAULT with a word that is none of its seven", f"exit {code}   expected 2 and the line that lists them", out + err)

    # ---- a matrix file with the other second attempt; threads; nothing said twice ----
    seed1 = os.path.join(REPRO, "bounding_seed1_K6.json")
    # (--ortho auto: the first attempt is eligible, and reads the setting, whatever SCONE_TEST_ARGS holds; --metric unitarity:
    # the reading of the bounding blocks behind which the reader's second attempt comes, as in the group "second attempt")
    code, out, err = start(seed1, auto + UNITARITY, env=fault, kind="--pmp")
    plain = start(seed1, auto + UNITARITY, kind="--pmp")
    lines = [ln for ln in out.split("\n") if ln != KEEP_FAULT_NOTE % ("1", KEEP_FAULT_DOES["1"])]
    ok = (code == 0 and plain[0] == 0 and reports(out) == 2 and out.count("NOTE: the reader took ") == 1 and out.count(KEEP_FAULT) == 2 and len(lines) == len(out.split("\n")) - 1
          and not re.search(r"exact products kept beyond|SCONE_ORTHO_LIMIT40", out) and out.count("\n" + words) == 1 and mask("\n".join(lines)) == mask(plain[1]))
    case(ok, "the second attempt of the reader of a matrix file is as it was (under SCONE_KEEP_FAULT=1)", f"exit {code}; {reports(out)} reports"
         "   expected 0, two reports, the NOTE of the reader; the line of the setting in the first report, and the run without the setting otherwise", out + err)
    code, out, err = start(seed1, UNITARITY, env={KEEP_VARIABLE: "1"}, kind="--pmp")
    lines = out.split("\n")
    ok = code == 1 and reports(out) == 1 and len(lines) > 2 and lines[2] == KEEP_DEVELOPER % "1" and "NOTE: the reader took " not in out and words not in out
    case(ok, "under the variable set by hand no second attempt of either kind is made", f"exit {code}; {reports(out)} report(s)   expected 1, one report that names the developer setting", out + err)
    for k, kept in ((50, KEEP_KEPT72), (70, KEEP_KEPT120)):
        one = start(hi[k], auto + ["--threads", "1", "--out", folder("hi%03d_one_thread" % k)])
        two = start(hi[k], auto + ["--out", folder("hi%03d_two_threads" % k)])
        l1, l2 = kept.search(one[1]), kept.search(two[1])
        same = read_file(os.path.join(folder("hi%03d_one_thread" % k), "y.txt")) == read_file(os.path.join(folder("hi%03d_two_threads" % k), "y.txt"))
        case(one[0] == 0 and two[0] == 0 and l1 is not None and l2 is not None and mask(l1.group(0)) == mask(l2.group(0)) and same, "one thread and two: the same line of the kept products and the same y.txt (%d)" % k,
             f"exit {one[0]}; y.txt {'the same' if same else 'NOT the same'}   expected 0, the same numbers, the same file", one[1] + one[2])
    # without --quiet: the file is read a second time for the second computation, and nothing is said twice
    code, out, err = start(hi[70], auto, quiet=False)
    said = [ln for ln in (out + err).split("\n") if ln.strip() and not ln.startswith("[")]
    ok = code == 0 and KEEP_KEPT120.search(out) is not None and len(said) == len(set(said)) and "reading the file again, for exact products with 120 bits after the binary point of their triangular matrix" in err
    case(ok, "the second reading in front of the second computation prints nothing twice", f"exit {code}   expected 0, the line that says what is read again, and no line of the reader or of the report twice", out + err)

    # ---- an exit status that starts nothing: 3, after exact products were kept beyond the first limit ----
    # The unit disc and y1 >= 2, which no y satisfies, and 0 <= y3 <= 2 with the upper bound written at 3 x 2^50: the
    # exact products are kept, and the run ends with exit status 3, as under the variable set by hand, with nothing after it.
    infeasible = write("keep_kept_then_infeasible.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nL -2 1 0 0\nL 0 0 0 5\nL %d 0 0 %d\n" % (6 * 2 ** 50, -3 * 2 ** 50))
    said = "line 4: Lines 4 and 5 of the file cannot hold together"
    code, out, err = start(infeasible, auto + DIRECT_OFF)
    code1, out1, err1 = start(infeasible, auto + DIRECT_OFF, env={KEEP_VARIABLE: "1"})
    ok = (code == 3 and reports(out) == 1 and KEEP_KEPT72.search(out) is not None and "A second attempt follows" not in out and said in err and "result:" not in out
          and code1 == 3 and reports(out1) == 1 and because in out1 and "exact products kept" not in out1 and said in err1 and "result:" not in out1)
    case(ok, "kept with 72 bits, and then the centring shows that no y satisfies the constraints: exit status 3, and no second attempt",
         f"exits {code}, {code1} (the second: under the variable set by hand)   expected 3 twice, one report each, the exact products kept in the first and Gram-Schmidt in the "
         "second, and in both the line of the file that is infeasible", out + err + out1 + err1)

    # ---- a first attempt that keeps beyond and fails by itself, with no developer setting ----
    # On KEEP_F080 at --gap 1e-30: where the first attempt, on the kept products, ends without a certificate it has no
    # line of the larger starts, and the second attempt is the run under the variable set by hand; where it certifies,
    # the run is one report.  Either way the exit status is 0, and the case says which of the two it saw.
    f080 = write("keep_ddisc060_f080.cone", KEEP_F080)
    d, dh = folder("f080"), folder("f080_hand")
    line = lambda where: [SCONE, "--cone", f080, "--quiet"] + TEST_ARGS + auto + ["--gap", "1e-30", "--prec", "8192", "--threads", "1", "--out", where]
    res = subprocess.run(line(d), capture_output=True)
    code, out, err = res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")
    m = KEEP_KEPT72.search(out)
    n = reports(out)
    if n == 2 and m is not None:
        res = subprocess.run(line(dh), capture_output=True, env=dict(os.environ, **{KEEP_VARIABLE: "1"}))
        hand = (res.returncode, res.stdout.decode("utf-8", "replace"))
        first, second = cut(out, KEEP_NOTE % (72, int(m.group(1)), int(m.group(6))))
        files = all(os.path.exists(os.path.join(x, "y.txt")) for x in (d, dh)) and read_file(os.path.join(d, "y.txt")) == read_file(os.path.join(dh, "y.txt"))
        ok = (code == 0 and hand[0] == 0 and first is not None and adds_up(*m.group(1, 2, 3, 4)) and first.count("\nresult: ") == 1 and words not in first
              and not any(w in first for w in KEEP_LARGER) and GS_LINE in second and "exact products kept" not in second and certified(second, [F(1)])
              and mask(without_line(second, 2), d) == mask(without_line(hand[1], 2), dh) and files and err == "")
        saw = "the first attempt ended without a certificate and the second attempt followed"
    else:
        ok = code == 0 and n == 1 and m is not None and certified(out, [F(1)])
        saw = "the first attempt certified"
    case(ok, "a first attempt that keeps beyond and fails by itself: no larger start in it, and the second attempt is the run under the variable",
         f"exit {code}; {n} report(s): {saw}   expected 0; with two reports: no line of a larger start in the first, the NOTE, and the report and y.txt of the run under the variable; "
         "with one: the kept products and a certificate", out + err)

    # ---- several objectives of which the first attempt loses one ----
    # The objective zero, which every point solves, and that of the file, which --work double cannot bring to 1e-20: the
    # first attempt certifies one and loses the other, and the second attempt follows, solves both again, and ends as
    # the first did.
    one_lost = write("keep_one_lost.txt", CONE_LIST + "0 0 0 0 0 0 0 0\n0 -1 -2 8 -6 -13 -1 -5\n")
    code, out, err = start(hi[50], auto + ["--objectives", one_lost, "--work", "double", "--gap", "1e-20"])
    first, second = cut(out, KEEP_NOTE % (72, 54, 68))
    ends = lambda rep: (rep.count("\n" + words), rep.count("\nresult: "))
    ok = (code == 1 and first is not None and KEEP_KEPT72.search(first) is not None and ends(first) == (1, 2) and ends(second) == (1, 2) and GS_LINE in second
          and "exact products kept" not in second and out.count(KEEP_NOTE % (72, 54, 68)) == 1)
    case(ok, "two objectives of which the first attempt certifies one and loses the other: the second attempt follows", f"exit {code}; {reports(out)} reports; certified and results in the "
         f"first report {ends(first) if first is not None else '-'}, in the second {ends(second) if second is not None else '-'}   expected 1, two reports, one certificate of two results in each", out + err)

    # ---- under the variable of the other second attempt a run is not eligible ----
    code, out, err = start(hi[50], auto, env={SECOND_VARIABLE: "1"})
    ok = (code == 0 and reports(out) == 1 and GS_LINE in out and KEEP_FROZEN.search(out) is not None and "exact products kept" not in out and KEEP_VARIABLE not in out
          and certified(out, [KEEP_OPTIMUM]))
    case(ok, "under the variable of the reader's second attempt (SCONE_NO_BOUNDING by hand) nothing is kept beyond the first limit", f"exit {code}; {reports(out)} report(s)"
         "   expected 0, one report, Gram-Schmidt with the sentence that it always had, certified", out + err)

    # ---- a matrix file whose exact products are kept beyond the first limit, and its second attempt with --outDir ----
    lp = write("keep_lp.json", KEEP_LP)
    d, dh = folder("lp_fault"), folder("lp_hand")
    plain = start(lp, auto + ["--outDir", folder("lp_plain")], kind="--pmp")
    code, out, err = start(lp, auto + ["--outDir", d], env=fault, kind="--pmp")
    hand = start(lp, auto + ["--outDir", dh], env={KEEP_VARIABLE: "1"}, kind="--pmp")
    m = KEEP_KEPT72.search(plain[1])
    first, second = cut(out, KEEP_NOTE % (72, int(m.group(1)), int(m.group(6)))) if m else (None, None)
    count, differ = larger_starts_folders(d, dh)
    ok = (plain[0] == 0 and reports(plain[1]) == 1 and m is not None and adds_up(*m.group(1, 2, 3, 4)) and m.group(4).startswith("block 7: ") and plain[1].count("\n" + words) == 1
          and code == 0 and hand[0] == 0 and first is not None and KEEP_KEPT72.search(first) is not None and first.split("\n")[-1] == KEEP_FAULT_EXIT
          and GS_LINE in second and "exact products kept" not in second and second.count("\n" + words) == 1 and count > 0 and differ == []
          and mask(without_line(second, 2), d) == mask(without_line(hand[1], 2), dh))
    case(ok, "a matrix file: the exact products kept with 72 bits, and the second attempt with --outDir", f"exits {plain[0]}, {code}, {hand[0]}; {reports(out)} reports under the fault; "
         f"{count} files in the folder, {len(differ)} not those of the run under the variable{': ' + ', '.join(differ[:6]) if differ else ''}"
         "   expected 0 three times, the kept products, two reports, and the folder and the second report of the run under the variable", plain[1] + out + err + hand[1])

    import shutil
    import time

    def held_at_its_first_line(cmd, d, change):
        """A first attempt under the developer setting (`fault`), with --ortho auto and --out d, that is held while
        change() is called: its standard error is a pipe that is full, so that it waits at the first line that it writes
        there, the line of its reader.  That line comes after the folder of --out is made (when the folder is there the
        program has begun: it took the identity of its executable in its first statement, and that of its input files
        when it had read the command line) and before the run is found eligible or not.  Then change() is called and the
        pipe is read.  (held, exit status, standard output, standard error).  The standard output goes to a file: a pipe
        that nobody reads meanwhile would hold the program a second time where it is shorter than the report."""
        shutil.rmtree(d, ignore_errors=True)
        report_file = d + ".report"
        r, w = os.pipe()
        os.set_blocking(w, False)
        filled = 0
        for piece in (b"." * 4096, b"."):   # (whole pages first, then single bytes: after this no byte fits)
            try:
                while True:
                    filled += os.write(w, piece)
            except BlockingIOError:
                pass
        os.set_blocking(w, True)
        with open(report_file, "wb") as report:
            proc = subprocess.Popen(cmd + ["--threads", "2"] + TEST_ARGS + auto + ["--out", d], stdout=report, stderr=w, env=dict(os.environ, **fault))
        os.close(w)
        waited = 0.0
        while not os.path.isdir(d) and proc.poll() is None and waited < 120.0:
            time.sleep(0.01)
            waited += 0.01
        held = os.path.isdir(d) and proc.poll() is None
        if held:
            change()
        said = b""
        while True:
            piece = os.read(r, 65536)
            if not piece:
                break
            said += piece
        os.close(r)
        code = proc.wait()
        return held, code, read_file(report_file).decode("utf-8", "replace"), said[filled:].decode("utf-8", "replace")

    with open(os.path.abspath(SCONE), "rb") as f:
        binary = f.read(4) in (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xfe\xed\xfa\xce", b"\xca\xfe\xba\xbe")
    if not binary:
        NOT_RUN.append("(3 cases of the group \"kept beyond\" were not run, on a second attempt that cannot be started and on the NOTE that reaches the output at once: "
                       "the solver is started through a script)")
    else:
        # ---- a second attempt that cannot be started, in the words of this second attempt ----
        # The executable is a copy, removed while the first attempt is held (held_at_its_first_line): the attempt goes
        # on, keeps the exact products, ends with exit status 1 (the fault), and cannot start itself again.
        copy, d = os.path.join(OUT, "keep-copy-of-the-solver"), folder("not_started")
        if os.path.lexists(copy):
            os.remove(copy)
        shutil.copy2(os.path.abspath(SCONE), copy)
        held, code, out, err = held_at_its_first_line([copy, "--cone", hi[50]], d, lambda: os.remove(copy))
        lines = [ln for ln in err.split("\n") if ln.startswith("NOTE: ")]
        ok = (held and code == 1 and reports(out) == 1 and KEEP_KEPT72.search(out) is not None and out.rstrip("\n").split("\n")[-1] == KEEP_FAULT_EXIT and "A second attempt follows" not in out
              and len(lines) == 1 and lines[0].startswith(KEEP_NOT_STARTED) and lines[0].endswith(SECOND_NOT_AS_STARTED))
        case(ok, "a second attempt that cannot be started (the executable is removed): one report, exit status 1, and the sentence of this second attempt",
             f"exit {code}; {reports(out)} report(s); {len(lines)} line(s) with NOTE on the standard error{'' if held else '; the attempt was NOT held'}"
             "   expected 1, one report with the kept products, and one line that names --ortho gs", out + err)
        if os.path.lexists(copy):
            os.remove(copy)

        # ---- the NOTE of a second attempt reaches the output at once (both second attempts) ----
        # Both streams go to one pipe: the NOTE (standard output, buffered) stands in front of the reader's line of the
        # second attempt (standard error, not buffered) only if it was written out when it was printed.  The reader's
        # line of a matrix file begins with a carriage return.
        for name, path, kind, env, note, reader, pin in (("after exact products kept beyond their first limit", hi[50], "--cone", fault, KEEP_NOTE % (72, 54, 68), "  read 5 blocks", []),
                                                         ("of the reader of a matrix file", os.path.join(REPRO, "bounding_seed1_K6.json"), "--pmp", None, "NOTE: the reader took ", "\r  read 21 blocks",
                                                          UNITARITY)):
            res = subprocess.run([SCONE, kind, path, "--threads", "2"] + TEST_ARGS + auto + pin, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=dict(os.environ, **env) if env else None)
            text = res.stdout.decode("utf-8", "replace")
            lines = text.split("\n")
            notes = [i for i, ln in enumerate(lines) if ln.startswith(note)]
            reads = [i for i, ln in enumerate(lines) if ln.startswith(reader)]
            ok = res.returncode == 0 and reports(text) == 2 and len(notes) == 1 and len(reads) == 2 and reads[0] < notes[0] < reads[1]
            case(ok, "the NOTE of the second attempt " + name + " is written out when it is printed", f"exit {res.returncode}; {reports(text)} reports; the NOTE at line "
                 f"{notes[0] + 1 if notes else 0}, the reader's lines at {', '.join(str(i + 1) for i in reads)}   expected 0, two reports, the NOTE between the two lines of the reader", text)

    # ---- input that a second attempt could not read again as the first read it: such a run is not eligible ----
    # A run is eligible only if its input and its file of --objectives can be read a second time as the first attempt
    # read them (the test of the group "second attempt"): objectives through a pipe are read once, so nothing is kept.
    # (Not run where a script stands in for the solver: it may read the standard input before the solver does.)
    two = CONE_LIST + "0 -1 -2 8 -6 -13 -1 -5\n0 -2 -4 16 -12 -26 -2 -10\n"
    cmd = [SCONE, "--cone", hi[50], "--quiet", "--threads", "2"] + TEST_ARGS + auto

    def not_eligible(code, out, optima=(KEEP_OPTIMUM, 2 * KEEP_OPTIMUM)):
        return (code == 0 and reports(out) == 1 and not KEEP_ANY.search(out) and GS_LINE in out and KEEP_FROZEN.search(out) is not None
                and certified(out, list(optima)))

    if not binary:
        NOT_RUN.append("(8 cases of the group \"kept beyond\" with input that a second attempt could not read again, or that changes while the first attempt is at work, "
                       "were not run: the solver is started through a script)")
        return failed, total
    # the standard input from a pipe: no regular file
    res = subprocess.run(cmd + ["--objectives", "/dev/stdin"], input=two.encode(), capture_output=True, env=dict(os.environ, **fault))
    code, out, err = res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")
    case(not_eligible(code, out), "the objectives on the standard input, from a pipe: nothing is kept beyond the first limit, and one attempt is made", f"exit {code}; {reports(out)} report(s)"
         "   expected 0, one report, Gram-Schmidt, two certificates, no line of the kept products", out + err)
    # The standard input from a regular file: on macOS /dev/stdin opened again is at its end, and the run is not
    # eligible; on Linux it opens the file anew, the run keeps the exact products, and its second attempt reads the
    # objectives again.
    if sys.platform.startswith("linux") or sys.platform == "darwin":
        with open(objectives, "rb") as f:
            res = subprocess.run(cmd + ["--objectives", "/dev/stdin"], stdin=f, capture_output=True, env=dict(os.environ, **fault))
        code, out, err = res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")
        if sys.platform == "darwin":
            case(not_eligible(code, out), "the objectives on the standard input, from a file (macOS: a reader of /dev/stdin does not begin anew): nothing is kept beyond the first limit, "
                 "and one attempt is made", f"exit {code}; {reports(out)} report(s)   expected 0, one report, Gram-Schmidt, two certificates, no line of the kept products", out + err)
        else:
            first, second = cut(out, KEEP_NOTE % (72, 54, 68))
            ok = (code == 0 and first is not None and KEEP_KEPT72.search(first) is not None and first.count("\n" + words) == 2
                  and certified(second, [KEEP_OPTIMUM, 2 * KEEP_OPTIMUM]) and "no objective in this file" not in err)
            case(ok, "the objectives on the standard input, from a file (Linux: a reader of /dev/stdin begins anew): the run is eligible, and its second attempt reads them again",
                 f"exit {code}; {reports(out)} report(s)   expected 0, two reports, the kept products in the first, two certificates in each", out + err)
    else:
        NOT_RUN.append("(1 case of the group \"kept beyond\" on objectives that a file gives on the standard input was not run: it is written for Linux and for macOS)")
    # The input file gets another time of change while the attempt is held at the line of its reader, before it is
    # found eligible (held_at_its_first_line): the run is not eligible, keeps nothing beyond the first limit, and is one
    # attempt.
    again = write("keep_written_again.cone", KEEP_HI % (50, 6 * 2 ** 50, -3 * 2 ** 50))   # (the file hi[50], in a file of its own)

    def write_it_again():
        st = os.stat(again)
        os.utime(again, (st.st_atime, st.st_mtime + 7))

    held, code, out, err = held_at_its_first_line([SCONE, "--cone", again], folder("written_again"), write_it_again)
    case(held and not_eligible(code, out, (KEEP_OPTIMUM,)) and "NOTE" not in err, "the input file is written again while the first attempt reads it: nothing is kept beyond the first limit, "
         "and one attempt is made", f"exit {code}; {reports(out)} report(s){'' if held else '; the attempt was NOT held'}"
         "   expected 0, one report, Gram-Schmidt, a certificate, no line of the kept products", out + err)

    # ---- a file of the command line that changes AFTER the run was found eligible: the second attempt is made all the same ----
    # At the end of a first attempt that kept the exact products, a second attempt needs its files only to be readable
    # from their beginning: a file that got another time of change, or was replaced by a copy of itself, does not cost
    # it; a file that is gone does, and one line says so.  `held_after_it_kept` makes the change while forty objectives
    # of the first report are still to come, more than two pipes hold.
    kept_line = b"exact products kept beyond their first limit"
    MANY = 40
    many_text = CONE_LIST + "".join(" ".join(str(k * v) for v in (0, -1, -2, 8, -6, -13, -1, -5)) + "\n" for k in range(1, MANY + 1))
    many_optima = [k * KEEP_OPTIMUM for k in range(1, MANY + 1)]

    def held_after_it_kept(cmd, change):
        """A first attempt under the developer setting (`fault`) that has kept the exact products and is at work on its
        objectives while change() is called: (held, exit status, standard output, standard error).  held: the line of
        the kept products had arrived before the change, the program had not ended after it, and what was left of the
        first report was longer than two pipes hold.  The standard error goes to a file."""
        said = os.path.join(OUT, "keep_changed_later.stderr")
        with open(said, "wb") as errors:
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errors, env=dict(os.environ, **fault))
        seen = b""
        while kept_line not in seen:
            piece = os.read(proc.stdout.fileno(), 4096)
            if not piece:
                break
            seen += piece
        kept = kept_line in seen
        if kept:
            change()
        at_work = kept and proc.poll() is None
        rest = proc.stdout.read()
        proc.stdout.close()
        code = proc.wait()
        out = (seen + rest).decode("utf-8", "replace")
        first_report = out.split("\nNOTE: the run above kept", 1)[0]
        return at_work and len(first_report.encode()) - len(seen) > 2 * 65536, code, out, read_file(said).decode("utf-8", "replace")

    def later(name):
        """the input file and the file of the objectives of one case, each in a file of its own"""
        return (write("keep_changed_later_%s.cone" % name, KEEP_HI % (50, 6 * 2 ** 50, -3 * 2 ** 50)), write("keep_changed_later_%s.txt" % name, many_text))

    def another_time(path):
        st = os.stat(path)
        os.utime(path, (st.st_atime, st.st_mtime + 7))

    def a_copy_of_itself(path):
        shutil.copy(path, path + ".new")
        os.replace(path + ".new", path)

    for tag, name, which, change in (("touched", "the input file gets another time of change", 0, another_time),
                                     ("replaced", "the input file is replaced by a copy of itself", 0, a_copy_of_itself),
                                     ("objectives", "the file of --objectives gets another time of change", 1, another_time)):
        files = later(tag)
        held, code, out, err = held_after_it_kept([SCONE, "--cone", files[0], "--threads", "2"] + TEST_ARGS + auto + ["--objectives", files[1]], lambda: change(files[which]))
        first, second = cut(out, KEEP_NOTE % (72, 54, 68))
        ok = (held and code == 0 and first is not None and KEEP_KEPT72.search(first) is not None and first.count("\nresult: ") == MANY
              and first.rstrip("\n").split("\n")[-1] == KEEP_FAULT_EXIT and GS_LINE in second and "exact products kept" not in second and certified(second, many_optima)
              and "NOTE" not in err)
        case(ok, name + " after the run was found eligible: the second attempt is made", f"exit {code}; {reports(out)} report(s){'' if held else '; the attempt was NOT held'}"
             f"   expected 0, two reports, the kept products and {MANY} results in the first, the {MANY} optima between the bounds of the second, no NOTE on the standard error",
             out[:3000] + out[-3000:] + err)
    # The file of --objectives is removed: no second attempt could read it.  The first attempt has read it and ends as
    # it would (exit status 1, by the developer setting), and one line on the standard error names the file.
    files = later("removed")
    held, code, out, err = held_after_it_kept([SCONE, "--cone", files[0], "--threads", "2"] + TEST_ARGS + auto + ["--objectives", files[1]], lambda: os.remove(files[1]))
    lines = [ln for ln in err.split("\n") if ln.startswith("NOTE: ")]
    ok = (held and code == 1 and reports(out) == 1 and KEEP_KEPT72.search(out) is not None and out.count("\nresult: ") == MANY and out.rstrip("\n").split("\n")[-1] == KEEP_FAULT_EXIT
          and "A second attempt follows" not in out
          and lines == [KEEP_NOT_STARTED + files[1] + " is not found as a regular file that a reader opens at its beginning. The run ends as it stands above."])
    case(ok, "the file of --objectives is removed after the run was found eligible: one report, exit status 1, and one line that names the file",
         f"exit {code}; {reports(out)} report(s); {len(lines)} line(s) with NOTE on the standard error{'' if held else '; the attempt was NOT held'}"
         "   expected 1, one report with the kept products, and the line of a second attempt that could not be started", out[:3000] + out[-3000:] + err)
    if not hasattr(os, "mkfifo"):
        NOT_RUN.append("(1 case of the group \"kept beyond\" with the objectives through a named pipe was not run: this system has no named pipes)")
        return failed, total
    fifo = os.path.join(OUT, "keep_objectives.fifo")
    if os.path.lexists(fifo):
        os.remove(fifo)
    os.mkfifo(fifo)
    proc = subprocess.Popen(cmd + ["--objectives", fifo], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=dict(os.environ, **fault))
    # (the pipe can be opened for writing when the program has opened it for reading; tried every hundredth of a second,
    # for two minutes at most and while the program runs)
    pipe, waited = None, 0.0
    while pipe is None and proc.poll() is None and waited < 120.0:
        try:
            pipe = os.open(fifo, os.O_WRONLY | os.O_NONBLOCK)
        except OSError:
            time.sleep(0.01)
            waited += 0.01
    if pipe is not None:
        os.write(pipe, two.encode())
        os.close(pipe)
    waits = False
    try:
        out, err = proc.communicate(timeout=600 if pipe is not None else 1)
    except subprocess.TimeoutExpired:
        # (The program still runs: it waits at the pipe.  A writer that comes and goes lets it end by itself.)
        waits = True
        try:
            os.close(os.open(fifo, os.O_WRONLY | os.O_NONBLOCK))
        except OSError:
            proc.kill()
        out, err = proc.communicate()
    code, out, err = proc.returncode, out.decode("utf-8", "replace"), err.decode("utf-8", "replace")
    case(not waits and not_eligible(code, out), "the objectives through a named pipe: nothing is kept beyond the first limit, and the run does not wait at the pipe a second time",
         f"exit {code}; {reports(out)} report(s){'; the program WAITED at the pipe' if waits else ''}   expected 0, one report, Gram-Schmidt, two certificates, no line of the kept products", out + err)
    os.remove(fifo)
    return failed, total


# ---- the cone format of scone 0.2.0: version 3 alone ---------------------------------------------------------------
# Files of version 3 written by hand, not by any converter, each with its exact optimum.  A reader that took the
# constant of the objective line last at one of its places would give the other value of each line instead: the reader
# of the file (src/cone.hpp, read_once), its elimination of the equalities in fractions and in rounded numbers, the final
# check and --eval-y (cone::verify), the point that the equalities fix, the reader of a list of objectives (its rounded
# numbers, and after an elimination in fractions its decimal texts) and tools/check_cone.py.
# name, the file, its optimum, the optimum read with the constant last, a point of --eval-y (exact in binary), the
# objective there, and that objective read with the constant last
FORMAT_FILES = [
    ("F_A_the_toy", "scone-cone-problem 3\nn 4\nobjective 0 0 0 0 1\n# the toy of examples/01_toy, written by hand: maximise y4\n"
     "U 1 0 0 1 0 0 0 0\nD 1 0 0 0 1 0 0 1 0 0 0\nL 0.4 0 -1 0 0\nL 0 0 0 1 0\nE 0 2 1 1 -1\n",
     Fraction(13, 5), Fraction(1), ["0.5", "0.25", "0.5", "1.75"], Fraction(7, 4), Fraction(1)),
    ("F_B_a_disc", "scone-cone-problem 3\nn 2\nobjective 0 3 4\nD 1 0 0 1 0 0 1\n", Fraction(5), Fraction(7), ["0.5", "0.5"], Fraction(7, 2), Fraction(11, 2)),
    # y1 = 2 and -1 <= y2 <= 1: 5 + y1 + y2 is at most 8, at (2, 1); read with the constant last, 1 + 5 y1 + y2, 12 at the same point
    ("F_C_an_equality", "scone-cone-problem 3\nn 2\nobjective 5 1 1\nE -2 1 0\nL 1 0 -1\nL 1 0 1\n", Fraction(8), Fraction(12), ["2", "1"], Fraction(8), Fraction(12)),
    # the equalities fix y = (5, 1): 3 + 5 + 2 = 10; read with the constant last, 15 + 1 + 2 = 18
    ("F_E_every_variable_fixed", "scone-cone-problem 3\nn 2\nobjective 3 1 2\nE -5 1 0\nE -1 0 1\nL 10 -1 -1\n", Fraction(10), Fraction(18),
     ["5", "1"], Fraction(10), Fraction(18)),
    # the example of the paper's Appendix A.1: maximise y2 with y1^2 + (1 - y2)^2 <= 1 and y2 <= 3/2
    ("F_P_the_paper", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5 0 -1\n", Fraction(3, 2), Fraction(1), ["0.5", "1.25"], Fraction(5, 4), Fraction(1)),
]
# name, the file of FORMAT_FILES, the list, its optima, those read with each constant last, environment.  F_G reads the
# decimal texts of its lines again after the elimination in fractions (src/main.cpp, read_objectives): a reader that
# rotated the rounded numbers of a line and not its texts would give (12, 0).
FORMAT_LISTS = [
    ("F_D_a_list_on_the_disc", "F_B_a_disc", CONE_LIST + "a: 0 3 4\nb: 3 0 -4\n", [5, 7], [7, -1], None),
    ("F_D_with_CR_LF_a_comment_and_blanks", "F_B_a_disc", "scone-objectives 3 \r\n# two objectives\r\n\r\na: 0 3 4\r\nb:\t3 0 -4\r\n", [5, 7], [7, -1], None),
    ("F_G_a_list_on_the_equality", "F_C_an_equality", CONE_LIST + "a: 5 1 1\nb: 0 0 -1\n", [8, 1], [12, -1], None),
    ("F_G_with_the_equality_in_rounded_numbers", "F_C_an_equality", CONE_LIST + "a: 5 1 1\nb: 0 0 -1\n", [8, 1], [12, -1], {"SCONE_EXACT_WORK": "0"}),
    ("a_list_on_the_fixed_point", "F_E_every_variable_fixed", CONE_LIST + "a: 3 1 2\nb: 0 1 0\n", [10, 5], [18, 1], None),
]
# Lists refused at line 1 (exit status 1), before the problem file is read: name, --cone or --pmp, the list, the words
# the message must hold, words it must not hold.  The words of a list of scone 0.1 tell how to rotate its numbers, so
# they must not be given to a list written for this version whose first line is misplaced or misspelled: rotated, its
# numbers would state other objectives without a word.  No list of scone 0.1 has such a first line (0.1.1 refuses it:
# "'scone-objectives' is not a number"), and a list of 0.1 must get the recipe, also where it names the word in a
# comment or in a label.
FORMAT_LIST_RECIPE = "move the constant of each line to its front and add the line, both together"
FORMAT_LIST_MISPLACED = 'the line "scone-objectives 3" must be line 1 of the list, alone, with nothing before it (not even a comment or a blank line)'
FORMAT_REFUSED_LISTS = [
    ("a_list_of_scone_0.1", "--cone", "a: 3 4 0\n", ['line 1: a list of objectives for a cone problem begins with the line "scone-objectives 3"', FORMAT_LIST_RECIPE], []),
    ("a_list_of_scone_0.1_whose_label_begins_with_the_word", "--cone", "scone-objectives 3: 3 4 0\n", [FORMAT_LIST_RECIPE], []),
    ("a_list_of_scone_0.1_with_the_word_in_a_comment", "--cone", "# a list for scone-objectives\na: 3 4 0\n", [FORMAT_LIST_RECIPE], []),
    ("the_first_line_after_a_comment", "--cone", "# my list\nscone-objectives 3\na: 0 3 4\n",
     [FORMAT_LIST_MISPLACED, "here it stands at line 2. Put it there and change nothing else: the objectives after it are read constant first."], [FORMAT_LIST_RECIPE]),
    ("the_first_line_after_a_blank_line", "--cone", "\nscone-objectives 3\na: 0 3 4\n", [FORMAT_LIST_MISPLACED, "here it stands at line 2."], [FORMAT_LIST_RECIPE]),
    ("the_first_line_after_a_byte_order_mark", "--cone", "\ufeffscone-objectives 3\na: 0 3 4\n", [FORMAT_LIST_MISPLACED + " and one blank between the word and the 3. Put it there"],
     [FORMAT_LIST_RECIPE, "here it stands"]),
    ("the_first_line_with_a_tab", "--cone", "scone-objectives\t3\na: 0 3 4\n", [FORMAT_LIST_MISPLACED], [FORMAT_LIST_RECIPE, "here it stands"]),
    ("an_unknown_version", "--cone", "scone-objectives 4\na: 0 3 4\n",
     ['line 1: unknown version of the list of objectives (with --cone this program reads a list that begins with the line "scone-objectives 3")'], [FORMAT_LIST_RECIPE]),
    ("a_list_for_a_matrix_file", "--cone", PMP_LIST + "a: 3 4 0\n", ['line 1: "scone-matrix-objectives 1" begins a list for a matrix file (--pmp)'], [FORMAT_LIST_RECIPE]),
    ("a_list_for_a_matrix_file_after_a_comment", "--cone", "# c\n" + PMP_LIST + "a: 3 4 0\n",
     ['line 1: this list names "scone-matrix-objectives" at line 2, the first line of a list for a matrix file (--pmp)'], [FORMAT_LIST_RECIPE]),
    ("a_list_for_a_cone_problem_with_pmp", "--pmp", CONE_LIST + "a: 0 3 4\n", ['line 1: "scone-objectives 3" begins a list for a cone problem (--cone)'], []),
    ("a_list_of_scone_0.1_with_pmp", "--pmp", "a: 3 4 0\n",
     ['line 1: a list of objectives for a matrix file (--pmp) begins with the line "scone-matrix-objectives 1"', "If it was written for this matrix file, add the line"], []),
    ("the_first_line_after_a_comment_with_pmp", "--pmp", "# my list\n" + PMP_LIST + "a: 3 4 0\n",
     ['the line "scone-matrix-objectives 1" must be line 1 of the list', "here it stands at line 2. Put it there and change nothing else"], ["add the line"]),
    ("an_unknown_version_with_pmp", "--pmp", "scone-matrix-objectives 2\na: 3 4 0\n",
     ['line 1: unknown version of the list of objectives (with --pmp this program reads a list that begins with the line "scone-matrix-objectives 1")'], []),
]
# list_labels: what the start of a run empties.  DIR/a, DIR/obj0, DIR/obj1 and DIR/obj2 hold an out.txt; the list names
# a, then an objective without a label (obj1, by its place); the problem file, or the list, is refused at its line 1
# after the emptying.  DIR/a and DIR/obj1 must be empty, DIR/obj0 and DIR/obj2 as they were: a pass that took the first
# line for an objective would name obj0, a, obj2.  A list of scone 0.1 has its labels as 0.1 read them, a and obj1.
FORMAT_LABEL_LISTS = [
    ("the_first_line", "--cone", CONE_LIST + "a: 0 3 4\n0 1 0\n"),
    ("a_blank_after_the_3", "--cone", "scone-objectives 3 \na: 0 3 4\n0 1 0\n"),
    ("CR_LF", "--cone", "scone-objectives 3\r\na: 0 3 4\r\n0 1 0\r\n"),
    ("with_pmp", "--pmp", PMP_LIST + "a: 3 4 0\n1 0 0\n"),
    ("a_list_for_a_matrix_file_with_cone", "--cone", PMP_LIST + "a: 3 4 0\n1 0 0\n"),
    ("an_unknown_version", "--cone", "scone-objectives 4\na: 0 3 4\n0 1 0\n"),
    ("a_list_of_scone_0.1", "--cone", "a: 3 4 0\n1 0 0\n"),
    ("the_first_line_after_a_comment", "--cone", "# my list\n" + CONE_LIST + "a: 0 3 4\n0 1 0\n"),
    ("the_first_line_after_a_byte_order_mark", "--cone", "\ufeff" + CONE_LIST + "a: 0 3 4\n0 1 0\n"),
]


def version_3_alone(py):
    """the cone format of scone 0.2.0: the files of version 3 written by hand with their exact optima (solve, --eval-y,
    tools/check_cone.py), lists of objectives on them, the lists refused at line 1, and what the start of a run empties
    for a list (FORMAT_... above)"""
    failed = total = 0

    def case(ok, name, what, out):
        nonlocal failed, total
        failed += report(ok, "format: " + name, what, out)
        total += 1

    exact = lambda text: Fraction(Decimal(text))
    paths = {}
    for name, text, optimum, misread, y, value, misread_value in FORMAT_FILES:
        path = paths[name] = write("format_" + name + ".cone", text)
        ypath = write_y("format_" + name + ".y.txt", y)
        for env in ([None, {"SCONE_EXACT_WORK": "0"}] if name == "F_C_an_equality" else [None]):
            code, out = solve(path, [], env=env)
            case(solved(code, out, float(optimum)), name + (" (the equality eliminated in rounded numbers)" if env else ""),
                 f"exit {code}   expected 0 and the optimum {optimum} (read with the constant last: {misread})", out)
            code, out = solve(path, ["--eval-y", ypath], env=env)
            m = re.search(r"objective of the file at this y: (\S+)", out)
            got = exact(m.group(1)) if m else None
            case(code == 0 and got == value and "--eval-y: this y satisfies every constraint of the file" in out,
                 name + ", --eval-y" + (" (the equality eliminated in rounded numbers)" if env else ""),
                 f"exit {code}, objective {got} at {y}   expected 0 and exactly {value} (read with the constant last: {misread_value})", out)
        if py:
            code, out = check(py, [], path, ypath)
            m = re.search(r"objective\s+= (\S+)", out)
            got = exact(m.group(1)) if m else None
            case(code == 0 and got == value, "checker: " + name, f"exit {code}, objective {got}   expected 0 and exactly {value} (read with the constant last: {misread_value})", out)

    for name, problem, text, optima, misread, env in FORMAT_LISTS:
        code, out = solve(paths[problem], ["--objectives", write("format_" + name + ".txt", text)], env=env)
        bounds = [Decimal(v) for v in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
        violated = re.findall(r"(\d+) of \d+ constraints violated", out)
        ok = (code == 0 and len(bounds) == len(optima) and all(abs(b - v) <= Decimal("1e-10") * max(1, abs(v)) for b, v in zip(bounds, optima))
              and violated and all(v == "0" for v in violated))
        case(ok, name, f"exit {code}, bounds {[float(b) for b in bounds]}   expected 0 and {optima} (read with each constant last: {misread})", out)

    # (the same list through a pipe is read once, after the problem file, with the same words)
    disc = paths["F_B_a_disc"]
    matrix = write("format_a_disc.json", matrix_file(["3", "4", "0"], [DISC_BLOCK]))   # maximise 3 y1 + 4 y2 on the unit disc: 5
    for name, kind, text, wants, nots in FORMAT_REFUSED_LISTS:
        listed = write("format_refused_" + name + ".txt", text)
        code, out = run([SCONE, kind, disc if kind == "--cone" else matrix, "--objectives", listed, "--quiet", "--threads", "2"] + TEST_ARGS)
        ok = (code == 1 and all(w in out for w in wants) and not any(w in out for w in nots) and "result:" not in out
              and "read + reduce" not in out)
        case(ok, "refused at line 1, " + name, f"exit {code}   expected 1 before the problem file is read, the words {wants} and not {nots}", out)
    res = subprocess.run([SCONE, "--cone", disc, "--objectives", "/dev/stdin", "--quiet", "--threads", "2"] + TEST_ARGS,
                         input=b"# my list\nscone-objectives 3\na: 0 3 4\n", capture_output=True)
    code, out = res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")
    case(code == 1 and "/dev/stdin, line 1: " + FORMAT_LIST_MISPLACED in out and "here it stands at line 2" in out and FORMAT_LIST_RECIPE not in out
         and "read + reduce" in out, "refused at line 1, the first line after a comment, through a pipe (read once: after the problem file)",
         f"exit {code}   expected 1 and the words of the file case", out)
    code, out = run([SCONE, "--pmp", matrix, "--objectives", write("format_a_list_for_a_matrix_file.txt", PMP_LIST + "a: 3 4 0\n"), "--quiet", "--threads", "2"] + TEST_ARGS)
    bound = re.search(r"bound: b\.y\s+=\s+(\S+)", last_report(out))
    case(code == 0 and bound is not None and abs(float(bound.group(1)) - 5.0) <= 1e-10, "a list for a matrix file, with --pmp",
         f"exit {code}, bound {bound.group(1) if bound else None}   expected 0 and 5", out)

    # list_labels
    words = b"the words of an earlier run\n"
    refused = {"--cone": write("format_labels_problem.cone", OLD_DISC), "--pmp": write("format_labels_problem.json", "{\n")}
    for name, kind, text in FORMAT_LABEL_LISTS:
        folder = os.path.join(OUT, "format_labels_" + name)
        shutil.rmtree(folder, ignore_errors=True)
        for label in ("a", "obj0", "obj1", "obj2"):
            os.makedirs(os.path.join(folder, label))
            write(os.path.join(folder, label, "out.txt"), words)
        code, out = run([SCONE, kind, refused[kind], "--objectives", write("format_labels_" + name + ".txt", text), "--out", folder, "--quiet",
                         "--threads", "2"] + TEST_ARGS)
        left = {label: read_file(os.path.join(folder, label, "out.txt")) for label in ("a", "obj0", "obj1", "obj2")}
        ok = code == 1 and "result:" not in out and left == {"a": b"", "obj0": words, "obj1": b"", "obj2": words}
        case(ok, "list_labels, " + name, f"exit {code}; out.txt left with text in {[k for k, v in left.items() if v]}   expected 1, and text in obj0 and obj2 only", out)
    return failed, total


# ---- the paper: the files and the commands of its Appendix A, as printed ----------------------------------------------
# Appendix A of the paper ("Input format and output folder") prints a complete cone file and the command that solves it,
# a matrix record, the command that takes the place of SDPB's two, the main options with their defaults, and the exit
# statuses.  The two commands run here as printed, with their relative paths, in a folder of their own under build/tests
# that is emptied first: without SCONE_TEST_ARGS, and with the threads set by OMP_NUM_THREADS, so that the command line
# stays as printed.  Two statements of the appendix are tested by other groups and not here again: equalities that
# contradict each other end the run with exit status 3 (REFUSED, "equalities_contradict"), and without arguments the
# program prints the usage text on the standard error, with exit status 2, and every option in it (the group
# "command line"; this group adds the defaults of the appendix's table).
PAPER_EXAMPLE = "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\nL 1.5 0 -1\n"   # maximise y2: (1 - y2)^2 + y1^2 <= 1 and 1.5 - y2 >= 0 give 3/2
PAPER_MATRIX = "scone-cone-problem 3\nn 2\nobjective 0 0 1\nP 2\n1 1 0\n0 0 1\n1 -1 0\n"   # [[1 + y1, y2], [y2, 1 - y1]] >= 0, y1^2 + y2^2 <= 1: max y2 = 1
PAPER_VERDICT = "verdict: optimal, certified"   # the last line of a run whose every objective is certified
# the options of the appendix's table, each with its default as the usage text writes it (None: no default)
PAPER_OPTIONS = [("--cone", None), ("--pmp", None), ("--gap", "[1e-12]"), ("--prec", "[768]"), ("--work", "[dd,mp192/dd"), ("--threads", "[all]"),
                 ("--out", None), ("--outDir", None)]


def paper_appendix():
    """the files and the commands of the paper's Appendix A, as printed (PAPER_... above)"""
    failed = total = 0

    def case(ok, name, what, out):
        nonlocal failed, total
        failed += report(ok, "paper: " + name, what, out)
        total += 1

    scone = os.path.abspath(SCONE)   # (the commands run in another folder)

    def printed(folder, args):
        """a command line of the paper, run in FOLDER: exit status, standard output, standard error"""
        res = subprocess.run([scone] + args, capture_output=True, cwd=folder, env=dict(os.environ, OMP_NUM_THREADS="2"))
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    def fresh(name):
        folder = os.path.join(OUT, name)
        shutil.rmtree(folder, ignore_errors=True)
        os.makedirs(folder)
        return folder

    def bracket(path):
        """the text of an out.txt, and its dualObjective and primalObjective as fractions (None where one is missing)"""
        text = read_file(path).decode("utf-8", "replace") if os.path.isfile(path) else ""
        value = lambda key: (lambda m: Fraction(Decimal(m.group(1))) if m else None)(re.search(r"(?m)^%s\s*=\s*([-+0-9.eE]+);$" % key, text))
        return text, value("dualObjective"), value("primalObjective")

    def encloses(lower, upper, optimum, gap):
        """bound <= optimum <= upper bound, with a relative gap of at most GAP: (upper bound - bound) / max(1, |upper bound| + |bound|)"""
        return lower is not None and upper is not None and lower <= optimum <= upper and upper - lower <= gap * max(1, abs(upper) + abs(lower))

    shown = lambda q: "none" if q is None else "%.16g" % float(q)
    optimal = 'terminateReason = "found primal-dual optimal solution";\n'

    # A.1: the example, "scone --cone example.cone --out result", ends with the verdict and writes the bracket and y
    folder = fresh("paper_example")
    write(os.path.join("paper_example", "example.cone"), PAPER_EXAMPLE)
    code, out, err = printed(folder, ["--cone", "example.cone", "--out", "result"])
    result = os.path.join(folder, "result")
    files = sorted(os.listdir(result)) if os.path.isdir(result) else []
    text, lower, upper = bracket(os.path.join(result, "out.txt"))
    y = read_file(os.path.join(result, "y.txt")).decode("utf-8", "replace").split("\n") if "y.txt" in files else []
    ok = (code == 0 and out.endswith("\n" + PAPER_VERDICT + "\n") and out.count(PAPER_VERDICT) == 1 and files == ["out.txt", "y.txt"]
          and text.startswith(optimal) and encloses(lower, upper, Fraction(3, 2), Fraction(1, 10 ** 12)) and y[:1] == ["2 1"] and len(y) == 4 and y[3] == "")
    case(ok, "the example of A.1, scone --cone example.cone --out result",
         f"exit {code}; last line '{out.rstrip(chr(10)).split(chr(10))[-1]}'; result/ {files}; [{shown(lower)}, {shown(upper)}]   expected 0, the verdict as "
         "the last line, out.txt and y.txt, and 3/2 between the two bounds with a relative gap of at most 1e-12", out + err)

    # A.1: the matrix record P of the appendix, the unit disc as a 2 x 2 matrix
    code, out = solve(write("paper_matrix_record.cone", PAPER_MATRIX), [])
    case(solved(code, out, 1.0) and PAPER_VERDICT in out, "the record P of A.1, y1^2 + y2^2 <= 1: max y2 = 1", f"exit {code}   expected 0 and 1", out)

    # A.2: a record without unknowns that fails ends the run as infeasible, exit status 3
    code, out = run([SCONE, "--cone", write("paper_record_without_unknowns.cone", PAPER_EXAMPLE + "L -1 0 0\n"), "--quiet", "--threads", "2"] + TEST_ARGS)
    want = "line 6: this constraint does not depend on y, and it does not hold: the problem is infeasible"
    case(code == 3 and want in out and "result:" not in out, "a record without unknowns that fails, L -1 0 0: exit status 3",
         f"exit {code}   expected 3 and '{want}'", out)

    # A.2: an output file that cannot be written, exit status 5: the folder of --out below a regular file (the group
    # "command line" has --out naming the regular file itself)
    code, out, err = printed(folder, ["--cone", "example.cone", "--out", "example.cone/result"])
    want = "cannot write example.cone/result/out.txt: Not a directory\n"
    case(code == 5 and err == want and out == "", "--out below a regular file: exit status 5, before any work", f"exit {code}   expected 5 and '{want.strip()}'", out + err)

    # A.2: without arguments the program prints the options of the appendix's table, with the defaults that the table gives
    code, out, err = printed(OUT, [])
    lines = err.split("\n")

    def entry(option):
        """the entry of OPTION in the usage text: its line and the lines indented below it, joined (None if not one line begins with it)"""
        at = [i for i, ln in enumerate(lines) if ln.startswith("  " + option + " ")]
        if len(at) != 1:
            return None
        k = at[0] + 1
        while k < len(lines) and lines[k].startswith(" " * 21) and lines[k].strip():
            k += 1
        return " ".join(lines[at[0]:k])

    missing = [o for o, default in PAPER_OPTIONS
               if not (default is None and (" scone " + o + " " in err or "\n  " + o + " " in err) or default is not None and default in (entry(o) or ""))]
    case(code == 2 and out == "" and not missing, "without arguments: the options of the table of A.2 with their defaults, on the standard error",
         f"exit {code}; missing or without the default of the table: {missing}   expected 2 and all of {[o for o, _ in PAPER_OPTIONS]}", out + err)

    # A.3: "scone --pmp pmp.json --gap 1e-15 --outDir out --writeSolution y,z", on the matrix file of tiny.json (optimum 33/5)
    folder = fresh("paper_sdpb")
    shutil.copyfile(os.path.join(SDPB_REF, "tiny.json"), os.path.join(folder, "pmp.json"))
    code, out, err = printed(folder, ["--pmp", "pmp.json", "--gap", "1e-15", "--outDir", "out", "--writeSolution", "y,z"])
    written = ["out.txt", "iterations.json", "c_minus_By/c_minus_By.json", "y.txt", "z.txt"]
    missing = [f for f in written if not (os.path.isfile(os.path.join(folder, "out", f)) and os.path.getsize(os.path.join(folder, "out", f)) > 0)]
    text, lower, upper = bracket(os.path.join(folder, "out", "out.txt"))
    ok = (code == 0 and out.endswith("\n" + PAPER_VERDICT + "\n") and not missing and text.startswith(optimal)
          and encloses(lower, upper, Fraction(33, 5), Fraction(1, 10 ** 15)))
    case(ok, "the command of A.3, scone --pmp pmp.json --gap 1e-15 --outDir out --writeSolution y,z",
         f"exit {code}; missing in out/: {missing}; [{shown(lower)}, {shown(upper)}]   expected 0, the verdict as the last line, {written}, and 33/5 "
         "between the two bounds with a relative gap of at most 1e-15", out + err)
    return failed, total


def checker_python():
    py = os.environ.get("SCONE_CHECK_PYTHON") or sys.executable
    return py if subprocess.run([py, "-c", "import flint"], capture_output=True).returncode == 0 else None


# ---- the end of the program by several threads at once ----
# The first attempt on a matrix file can end inside a parallel loop ("lost rank; raise --prec"), where several threads
# can arrive at the same moment: the second attempt must begin all the same.  The file of these cases is the public
# mixed-correlator problem of SDPB as a matrix file with every polynomial block sampled at 9 points (274 unknowns, 397
# blocks, 668 rows, 8 MB); it is not part of the tests, and the cases run when the environment variable
# SCONE_TEST_MIXED9 names it.  The runs name --metric unitarity, under which the first change of variables ends the
# program; each asks for exit status 1, and the second report tells the attempts apart.
SEVERAL_THREADS_FILE = (8092936, "a50706d420646fc188c7e838cdf9d154b2726f59f6954bcc8630cadf4ecd1bdb")   # size, sha256
SEVERAL_THREADS_RUNS = 6


def several_threads():
    """threads that end the program at the same moment inside the first change of variables on a matrix file: the second
    attempt begins in every run"""
    failed = total = 0
    path = os.environ.get("SCONE_TEST_MIXED9", "")
    if not (path and os.path.isfile(path) and os.path.getsize(path) == SEVERAL_THREADS_FILE[0] and hashlib.sha256(read_file(path)).hexdigest() == SEVERAL_THREADS_FILE[1]):
        NOT_RUN.append("(3 cases of the group \"several threads\" on the mixed-correlator matrix file on a grid of 9 points were not run: the file, 8 MB, is not "
                       "part of the tests; " + ("SCONE_TEST_MIXED9 does not name it)" if path else "set SCONE_TEST_MIXED9 to the file)"))
        return failed, total

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "several threads: " + name, what, out)
        total += 1

    def start(threads, env=None):
        """exit status, standard output, standard error"""
        res = subprocess.run([SCONE, "--pmp", path, "--quiet", "--no-center", "--maxit", "1", "--threads", str(threads)] + TEST_ARGS + UNITARITY, capture_output=True,
                             env=dict(os.environ, **env) if env else None)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    reports = lambda out: sum(re.match(r"^scone \S+: ", ln) is not None for ln in out.split("\n"))
    lost = lambda err: sum("lost rank; raise --prec" in ln for ln in err.split("\n"))
    seen = SECOND_SEEN % (2, 272, 274, 2, 2)

    code, out, err = start(8, env={"SCONE_ONE_ATTEMPT": "1"})
    ok = (code == 1 and reports(out) == 1 and lost(err) >= 1 and "second attempt" not in out and seen not in out and SECOND_NOT_STARTED not in err
          and len(out.split("\n")) > 2 and out.split("\n")[2].startswith(SECOND_ONE_ATTEMPT))
    case(ok, "one attempt (SCONE_ONE_ATTEMPT): the run stops in its change of variables, in a parallel loop",
         f"exit {code}; {reports(out)} report, {lost(err)} lines 'lost rank'   expected 1, one report that names the setting, and such a line", out + err)
    # the program as it is, several times: every run has its second attempt
    for threads in (8, 2):
        good, lines, last = 0, [], ""
        for _ in range(SEVERAL_THREADS_RUNS):
            code, out, err = start(threads)
            lines.append(lost(err))
            this = (code == 1 and reports(out) == 2 and out.count(seen) == 1 and out.count(SECOND_FOLLOWS) == 1 and SECOND_STOPPED in out and out.count(SECOND_HEAD) == 1
                    and lost(err) >= 1 and SECOND_NOT_STARTED not in err)
            good += this
            if not this or not last:
                last = out + err
        case(good == SEVERAL_THREADS_RUNS, f"the second attempt begins in every one of {SEVERAL_THREADS_RUNS} runs with --threads {threads}",
             f"{good} of {SEVERAL_THREADS_RUNS} runs with exit status 1, two reports and the NOTE between them once; lines 'lost rank' in the runs: {' '.join(map(str, lines))}   "
             f"expected {SEVERAL_THREADS_RUNS}", last)
    return failed, total


def left_over_registration():
    """macOS: LLVM's OpenMP library notes each process that uses it in the file /tmp/__KMP_REGISTERED_LIB_<process number>.  What a
    process that was killed at its start has left there, empty or cut, does not end a later process of the same number"""
    failed = total = 0
    if sys.platform != "darwin":
        NOT_RUN.append("(4 cases of the group \"left-over registration\" were not run: they are about macOS)")
        return failed, total
    path = write("left_over_registration.cone", DISC)
    become = ("import os, sys\nwith open('/tmp/__KMP_REGISTERED_LIB_%d' % os.getpid(), 'wb') as f:\n    f.write(bytes.fromhex(sys.argv[1]))\n"
              "os.execv(sys.argv[2], sys.argv[2:])\n")   # (the process that writes the file becomes scone, with the same number)
    for name, content in (("empty", b""), ("of zeros", bytes(1024)), ("cut", b"0x104f3".ljust(1024, b"\0")),
                          ("whole", b"0x104f3c0a8-cafe1234-libomp.dylib".ljust(1024, b"\0"))):
        child = subprocess.Popen([sys.executable, "-c", become, content.hex(), SCONE, "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        out = child.communicate()[0].decode("utf-8", "replace")
        left = "/tmp/__KMP_REGISTERED_LIB_%d" % child.pid
        still = os.path.exists(left)
        if still:
            os.remove(left)
        failed += report(child.returncode == 0 and "verdict: optimal, certified" in out and not still, "left-over registration: " + name,
                         f"exit {child.returncode}{', the file is still there' if still else ''}   expected 0 and no file", out)
        total += 1
    return failed, total


# ---- the default reading of a matrix file, --metric all, and the net behind it ----
# The NOTE between the report of a first attempt over all rows and the output of the net, as net_note builds it: what
# the reader took for bounding, all rows, the unknowns, the other blocks, and how the run above ended.
NET_START = "NOTE: the run above read this file with its inner product over all rows (--metric all)"
NET_ENDED, NET_STOPPED = "ended without a certificate within the gap asked", "stopped in its change of variables"
NET_FOR = "ended without a certificate within the gap asked for %d of its %d objectives"     # (several objectives, some of them certified)
NET_EACH = "ended without a certificate within the gap asked for each of its %d objectives"  # (several objectives, none of them certified)
# the line on the standard error where the net cannot be started, in front of the reason
NET_NOT_STARTED = "NOTE: a second attempt on this file, with the file read as under --metric unitarity, could not be started: "
NET_VARIABLE = "SCONE_METRIC_NET"   # the variable that the program sets for the net
# the entry of --metric in the usage text
METRIC_USAGE = (
    "  --metric WHICH     rows over which the inner product of the change of variables is taken: all | unitarity.",
    "                     all: every constraint row (for --pmp: the blocks that the reader takes for bounding, as a",
    "                     unitarity disc bounds, in the frame in which they bound the unknowns, and every other block",
    "                     with its own rows).  unitarity: the rows of the norm-bounded blocks only (--cone: U, D, C;",
    "                     --pmp: the blocks taken for bounding).  The exact products of --ortho need the inner product",
    "                     over all rows: where unitarity leaves rows out, Gram-Schmidt computes the change of",
    "                     variables.  A matrix file in which the reader takes no block for bounding, or every block, is",
    "                     read in the same way with either value  [all]")


def net_note(blocks, rows, all_rows, unknowns, others, ended):
    """the NOTE of the net, as the program prints it"""
    s, k = "" if rows == 1 else "s", "" if others == 1 else "s"
    see = (", which see%s no more than %d of the %d directions (independent combinations of the unknowns)," % ("s" if rows == 1 else "", rows, unknowns)
           if rows < unknowns else "")
    if blocks == 1:
        what = ("its reader took 1 block of the file for a bounding block (one that bounds the unknowns, as a unitarity disc does), next to %d block%s that it did "
                "not take for bounding, and the %d row%s of that block%s entered the inner product of the change of variables, which is over all %d rows, in the "
                "frame in which such a block bounds the unknowns" % (others, k, rows, s, see, all_rows))
    else:
        what = ("its reader took %d blocks of the file for bounding blocks (blocks that bound the unknowns, as a unitarity disc does), next to %d block%s that it "
                "did not take for bounding, and the %d row%s of those blocks%s entered the inner product of the change of variables, which is over all %d rows, in "
                "the frame in which such blocks bound the unknowns" % (blocks, others, k, rows, s, see, all_rows))
    return (NET_START + ": %s. The run above relied on that reading and %s, possibly because of it: what it advises (to raise --prec, for one) need not apply. "
            "A second attempt follows: the same command line from the start, with the file read as under --metric unitarity, where the inner product of the "
            "change of variables is over the rows of the bounding blocks alone. Everything below this NOTE, to the end of the output of this run, is the output "
            "that the same command line with --metric unitarity gives, its own second attempt included where it makes one." % (what, ended))


def metric_all_files():
    """The matrix files of the group "second attempt" that the group "metric all" runs under the default, built as that
    group builds them (the same bytes): name -> (text, the optimum, the room around it in which the printed bounds may
    fall).  Three hand-made files on which a reading decided while the file was read lost a certificate, and three exact
    discs written at a far scale (their comments in second_attempt); the file with a direction without end, and the same
    with its disc written at radius 1e150; and bounding_seed1_K6.json with its false block written twice."""
    F = Fraction
    root2 = Decimal(2).sqrt()
    files = {}
    t80, x40 = "2e-80", "2e-40"
    files["second_kept_a_very_elongated_bounding_block"] = (
        second_file(["1", "1", "1", "0"], [[[("2", "0", "0", "1"), (x40, "1", "0", "0")], [(x40, "1", "0", "0"), ("-" + t80, "0", "0", "1")]],
                                           SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "3")]), F(5 * 10 ** 79 - 10 ** 40) + F(5, 2), F(1))
    nrm = [Decimal("0.1"), Decimal("0.3"), Decimal("0.7"), Decimal("0.9"), Decimal(1)]
    with decimal.localcontext() as ctx:
        ctx.prec = 400
        lifted = lambda const, lin: tuple(format(Decimal(const) * nrm[k] + Decimal(lin[k]), "f") for k in range(4)) + (format(Decimal(const), "f"),)
        C = "7" * 150
        e00, e11, e10 = lifted(C, (1, 1, 1, 0)), lifted(C, (-1, -1, -1, 0)), lifted(0, (1, -1, 0, 0))
        rows = [lifted(10, (0, 0, -1, 0)), lifted(10, (0, 0, 1, 0)), lifted(2, (0, 0, 0, -1)), lifted(3, (0, 0, 0, 1))]
    files["second_kept_an_exact_disc_under_a_normalisation_that_is_not_a_unit_vector"] = (
        second_file(["1e-150", "1e-150", "1e-150", "1", "0"], [[[e00, e10], [e10, e11]]] + [[[r]] for r in rows], normalization=[format(v, "f") for v in nrm]),
        F(int("7" * 150), 10 ** 150) + 2, F(1, 10 ** 100))
    R = "1e150"
    files["second_kept_a_disc_to_90_digits"] = (
        second_file(["1", "1", "1", "0"], [[[(R, "0", "1e60", R), ("0", R, "0", "0")], [("0", R, "0", "0"), ("-" + R, "0", "0", R)]],
                                           SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "3")]), F(root2) + 2, F(1, 10 ** 20))
    for radius in ("1e150", "1e200", "1e-200"):
        files["second_exact_disc_radius_" + radius] = (
            second_file(["1", "1", "1", "0"], [SECOND_DISC(3, radius), SECOND_ROW("0", "0", "-1", "2"), SECOND_ROW("0", "0", "1", "3")]), F(root2) + 2, F(1, 10 ** 20))
    flat = [SECOND_ROW("0", "0", "-1", "0", "2"), SECOND_ROW("0", "0", "1", "0", "2"), SECOND_ROW("0", "0", "0", "1", "2")]
    files["second_flat_direction"] = (second_file(["1", "1", "1", "0", "0"], [SECOND_DISC(4)] + flat), None, None)
    files["second_flat_direction_radius_1e150"] = (second_file(["1", "1", "1", "0", "0"], [SECOND_DISC(4, "1e150")] + flat), None, None)
    text = read_file(os.path.join(REPRO, "bounding_seed1_K6.json")).decode().split("\n")
    at = [i for i, ln in enumerate(text) if ln.startswith('{"polynomials"')][6]
    files["second_seed1_block6_twice"] = ("\n".join(text[:at] + [text[at].rstrip(",") + ","] + text[at:]), F(-17, 16), F(1, 10 ** 60))
    return files


def metric_all_lp_with_a_disc():
    """KEEP_LP, the linear programme as a matrix file whose exact products are kept beyond their first limit, with the disc
    [[8 + z1, z2], [z2, 8 - z1]] in front of its blocks: a block that the reader takes for bounding next to blocks that it
    does not, so that the default reads the file over all rows.  The optimum of the programme, 15 at z = (6, 2, 3, 2)
    (with w1 = z1 - 2 z2 - z3 + z4, w2 = z2 + z3 - 2 z4 and w3 = z3 - z4 the objective is 5 w1 + w2 + 5 w3 + 2 z4, each
    of them at the upper end of its range), lies inside the disc, and is the optimum of the file."""
    data = json.loads(KEEP_LP)
    disc = {"polynomials": [[[["8"], ["1"], ["0"], ["0"], ["0"]], [["0"], ["0"], ["1"], ["0"], ["0"]]],
                            [[["0"], ["0"], ["1"], ["0"], ["0"]], [["8"], ["-1"], ["0"], ["0"], ["0"]]]]}
    data["PositiveMatrixWithPrefactorArray"].insert(0, disc)
    return json.dumps(data) + "\n"


def metric_all():
    """The default reading of a matrix file, --metric all, and the net behind it.  A matrix file whose reader takes some of
    its blocks for bounding, and not all of them, is read over all rows: the bounding blocks enter the inner product of the
    change of variables in the frame in which they bound the unknowns, every other block with its own rows, and the exact
    products modulo primes compute the change of variables where the scales of the file allow it.  A run on such a file
    that does not end with a certificate is followed by the same command line as --metric unitarity runs it (the net): a
    NOTE, then the output of that run, whose exit status and files are those of the whole run.

    The cases.  The default on the small files of SDPB's folders: one report, the line that names the rows of the inner
    product, the exact products, the certificate, and an interval that meets that of --metric unitarity.  The files of the
    group "second attempt": one attempt where the default certifies them; the net where it does not, with its NOTE word for
    word, and with everything below that NOTE the output of the same command line under --metric unitarity, line for line
    but for the times and the places of output, its exit status and its files, and above the NOTE the report of the first
    attempt alone (SCONE_ONE_ATTEMPT=1, but for the line of the setting); several objectives of which one is certified; a
    first attempt that stops in its change of variables; the hand-made files on which a reading over all rows could lose a
    certificate, each certified by its first attempt or by the net.  --gap-rule distance: an estimate under the default,
    the diameter under --metric unitarity.  A file whose scales lie beyond the first limit of the exact products: a run
    that reads it over all rows does not keep them beyond it, and Gram-Schmidt computes its change of variables.  The entry
    of --metric in the usage text.  Where the net is not made: SCONE_ONE_ATTEMPT, --gap-rule distance, a verdict of
    --eval-y, objectives through a named pipe, the status of the writer of the folder in SDPB's layout; a value of
    SCONE_METRIC_NET written by hand, which is not read; a net that cannot be started.  And, with SCONE_TEST_MIXED9, the
    mixed-correlator file in full under both values: the default ends no worse than --metric unitarity.

    Whether a first attempt over all rows is certified on a given file can follow the options of SCONE_TEST_ARGS.  The
    cases on files where that is so say which end they saw: without SCONE_TEST_ARGS they ask for the end named in the
    case, and with them they take either end as it comes."""
    import select
    import time
    failed = total = 0
    F = Fraction
    bare = not TEST_ARGS   # (a pass without SCONE_TEST_ARGS: the end of every first attempt is asked for)

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "metric all: " + name, what, out)
        total += 1

    def start(cmd, env=None):
        """exit status, standard output, standard error"""
        res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    def pmp(path, opts=(), env=None, threads="2"):
        """a run on a matrix file: the default, unless opts name --metric (they come after SCONE_TEST_ARGS)"""
        return start([SCONE, "--pmp", path, "--quiet", "--threads", threads] + TEST_ARGS + list(opts), env=env)

    def place(name):
        """a directory for an output place, not there yet"""
        d = os.path.join(OUT, "metric_all_" + name)
        shutil.rmtree(d, ignore_errors=True)
        return d

    first_line = lambda ln: re.match(r"^scone \S+: ", ln) is not None   # the line with which every report begins
    count_reports = lambda out: sum(first_line(ln) for ln in out.split("\n"))
    mask = lambda text: re.sub(r"\d+\.\d+(?=s\b)", "T", sdpb_mask(text))   # (the times; also the last column of the iteration tables)
    without_line = lambda text, k: "\n".join(ln for i, ln in enumerate(text.split("\n")) if i != k)
    words = "result: optimal to the requested tolerance, certified at high precision"
    no_certificate = "result: NOT solved: no certificate."
    auto = ["--ortho", "auto"]   # (named where the end of a first attempt over all rows depends on the route: a variant --ortho gs would change it)

    def hide(text, dirs):
        """the names of the output places of a run as PLACE0, PLACE1, ..."""
        for i, d in enumerate(dirs):
            text = text.replace(d, "PLACE%d" % i)
        return text

    def bounds(rep):
        """the printed bounds of a report as exact fractions, in their order: every b.y, every upper bound (None for one that is not a number)"""
        frac = lambda t: F(Decimal(t)) if re.match(r"^[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?$", t) else None
        return ([frac(t) for t in re.findall(r"(?m)^\s*bound: b\.y\s+=\s+(\S+)", rep)],
                [frac(t) for t in re.findall(r"(?m)^\s*upper bound on the optimum\s+=\s+(\S+)", rep)])

    def certified(rep, optima, slack=F(0)):
        """the report has one result for each optimum, in their order, each of them certified, with its optimum between its two printed bounds"""
        lo, up = bounds(rep)
        results = re.findall(r"(?m)^result: .*$", rep)
        return (len(results) == len(optima) and all(r.startswith(words) for r in results) and len(lo) == len(up) == len(optima)
                and all(l is not None and u is not None and l <= o + slack and u >= o - slack and u - l <= F(1, 10 ** 9) * max(F(1), abs(o))
                        for l, u, o in zip(lo, up, optima)))

    def said(rep):
        lo, up = bounds(rep or "")
        show = lambda v: ("%.17g" % float(v)) if v is not None else "none"
        return "b.y %s, upper bound %s" % (", ".join(show(v) for v in lo) or "-", ", ".join(show(v) for v in up) or "-")

    def overlap(a, b):
        """two reports of one certified result each, whose intervals [b.y, upper bound] have a point in common"""
        (lo, up), (lo2, up2) = bounds(a), bounds(b)
        ok = all(len(v) == 1 and v[0] is not None for v in (lo, up, lo2, up2)) and a.count("\n" + words) == 1 and b.count("\n" + words) == 1
        return ok and lo[0] <= up2[0] and lo2[0] <= up[0]

    def at_net(out):
        """the standard output of a run cut at the NOTE of the net: (the text before it, the NOTE, the text after it);
        (out, None, None) without such a line; (None, None, None) with more than one"""
        lines = out.split("\n")
        at = [i for i, ln in enumerate(lines) if ln.startswith(NET_START)]
        if not at:
            return out, None, None
        if len(at) > 1:
            return None, None, None
        return "\n".join(lines[:at[0]]) + "\n", lines[at[0]], "\n".join(lines[at[0] + 1:])

    def against_unitarity(tag, path, opts, places):
        """The default run on `path` with `opts`, the same command line under --metric unitarity, and the default under
        SCONE_ONE_ATTEMPT=1 (the first attempt alone, which says so in the third line of its report), each with places of
        its own for the options of `places` (--out, --outDir), whose names are hidden where the texts are compared.
        Returns the three runs (exit status, standard output, standard error, places), the standard output of the default
        cut at the NOTE of the net, and what does not hold of the net: below the NOTE, the standard output of the run under
        --metric unitarity; its standard error at the end of that of the default; its exit status; its files, in every
        place; above the NOTE one report, that of the first attempt alone but for the line of the setting (not compared
        where that attempt made a larger start, which the setting does not make)."""
        runs = {}
        for kind, extra, env in (("default", [], None), ("unitarity", UNITARITY, None), ("one", [], {"SCONE_ONE_ATTEMPT": "1"})):
            dirs = [place("%s_%s_%d" % (tag, kind, i)) for i in range(len(places))]
            runs[kind] = pmp(path, extra + list(opts) + [x for option, d in zip(places, dirs) for x in (option, d)], env=env) + (dirs,)
        code, out, err, dirs = runs["default"]
        code_u, out_u, err_u, dirs_u = runs["unitarity"]
        code_1, out_1, err_1, dirs_1 = runs["one"]
        parts = at_net(out)
        before, note, after = parts
        if note is None:
            return runs, parts, ["no NOTE of the net" if before is not None else "more than one NOTE of the net"]
        wrong = []
        if mask(hide(after, dirs)) != mask(hide(out_u, dirs_u)):
            wrong.append("below the NOTE another output than that of the run under --metric unitarity")
        if not mask(hide(err, dirs)).endswith(mask(hide(err_u, dirs_u))):
            wrong.append("the standard error of the run under --metric unitarity is not at the end of that of the run")
        if code != code_u:
            wrong.append("exit status %d, under --metric unitarity %d" % (code, code_u))
        for d, du in zip(dirs, dirs_u):
            count, differ = larger_starts_folders(d, du)
            if not (os.path.isdir(d) and os.path.isdir(du)) or differ:
                wrong.append("the files of %s are not those of the run under --metric unitarity: %s" % (os.path.basename(d), ", ".join(differ[:4]) or "no folder"))
        lines_1 = out_1.split("\n")
        if count_reports(before) != 1:
            wrong.append("%d reports above the NOTE" % count_reports(before))
        elif LARGER_STARTS_ANY.search(before) is None and (code_1 != 1 or len(lines_1) < 3 or not lines_1[2].startswith(SECOND_ONE_ATTEMPT)
                                                           or mask(hide(before, dirs)).rstrip("\n") != mask(hide(without_line(out_1, 2), dirs_1)).rstrip("\n")):
            wrong.append("above the NOTE another report than that of the first attempt alone (SCONE_ONE_ATTEMPT=1)")
        return runs, parts, wrong

    # ---- the small files of SDPB's folders: one report, all rows, the exact products, and the interval of --metric unitarity ----
    for file, line, optimum in (
            ("tiny.json", "metric from all 5 rows (--metric all: the 4 rows of 2 bounding blocks, in the frame in which they bound the unknowns, and the 1 row of the 1 other "
                          "block)", F(33, 5)),
            ("medium.json", "metric from all 129 rows (--metric all: the 78 rows of 39 bounding blocks, in the frame in which they bound the unknowns, and the 51 rows of "
                            "the 8 other blocks)", None)):
        path = os.path.join(SDPB_REF, file)
        code, out, err = pmp(path, auto)
        code_u, out_u, err_u = pmp(path, auto + UNITARITY)
        ok = (code == 0 and count_reports(out) == 1 and NET_START not in out and line in out and FAST_LINE in out and (optimum is None or certified(out, [optimum]))
              and code_u == 0 and "    Gram-Schmidt because the inner product is over " in out_u and overlap(out, out_u))
        case(ok, "%s: one report, the inner product over all rows, the exact products, and an interval that meets that of --metric unitarity" % file,
             f"exit {code}, {count_reports(out)} report(s), {said(out)}; under --metric unitarity exit {code_u}, {said(out_u)}   expected 0 and 0, the line of the rows, "
             "the route, and two certified intervals with a point in common", out + err + out_u)

    # ---- the file whose bounding block bounds nothing, the same file with that block written twice, and its twin ----
    files = metric_all_files()
    seed1, seed6 = os.path.join(REPRO, "bounding_seed1_K6.json"), os.path.join(REPRO, "bounding_seed6_K6.json")
    optimum, slack = F(-17, 16), F(1, 10 ** 60)   # (the numbers of these files are rounded in their 80th digit, and so is their optimum)
    twice = write("metric_all_second_seed1_block6_twice.json", files["second_seed1_block6_twice"][0])
    for name, path, line in (
            ("a block that bounds nothing", seed1,
             "metric from all 34 rows (--metric all: the 2 rows of 1 bounding block, in the frame in which it bounds the unknowns, and the 32 rows of the 20 other blocks)"),
            ("the false block written twice", twice,
             "metric from all 36 rows (--metric all: the 4 rows of 2 bounding blocks, in the frame in which they bound the unknowns, and the 32 rows of the 20 other blocks)")):
        code, out, err = pmp(path, auto)
        ok = (code == 0 and count_reports(out) == 1 and NET_START not in out and "NOTE: the reader took " not in out and line in out and FAST_LINE in out
              and certified(out, [optimum], slack))
        case(ok, name + ": certified in one attempt", f"exit {code}, {count_reports(out)} report(s), {said(out)}   expected 0, one report, the line of the rows, the exact "
             "products, and -17/16 between the two bounds", out + err)
    code, out, err = pmp(seed6, WEIGHTS_OFF)   # (--metric unitarity has no weights of the rows)
    code_u, out_u, err_u = pmp(seed6, UNITARITY)
    ok = (code == 0 and code_u == 0 and count_reports(out) == 1 and "metric from 0 bounding blocks (0 rows)" in out and certified(out, [optimum], slack)
          and mask(out) == mask(out_u) and mask(err) == mask(err_u))
    case(ok, "the twin file, whose block is not taken for bounding: the same run under both values",
         f"exits {code}, {code_u}; the reports {'the same' if mask(out) == mask(out_u) else 'NOT the same'} but for the times   expected 0, 0 and one report, the same", out + out_u)

    # ---- the net ----
    # A file without a certificate (the unit disc on y1 and y2, -2 <= y3 <= 2, y4 >= -2, maximise y1 + y2 + y3): under
    # --metric unitarity it is solved twice without a certificate; under the default the first attempt over all rows, the
    # NOTE of the net, then those two reports, and no fourth.
    flat = write("metric_all_second_flat_direction.json", files["second_flat_direction"][0])
    places = ("--out", "--outDir")
    seen_flat = net_note(1, 2, 5, 4, 3, NET_ENDED)
    runs, (before, note, after), wrong = against_unitarity("flat", flat, [], places)
    code, out, err, dirs = runs["default"]
    out_u = runs["unitarity"][1]
    ok = (not wrong and code == 1 and note == seen_flat and count_reports(out) == 3 and before.count(no_certificate) == 1
          and "metric from all 5 rows (--metric all: the 2 rows of 1 bounding block" in before and count_reports(out_u) == 2
          and out_u.count(SECOND_NOTE % (2, 2, 4, 2, 2, SECOND_ENDED)) == 1 and out_u.count(SECOND_HEAD) == 1
          and all(os.path.exists(os.path.join(d, "out.txt"))
                  and read_file(os.path.join(d, "out.txt")).startswith(b'terminateReason = "not converged: no certificate, no upper bound is established";') for d in dirs))
    case(ok, "a file without a certificate: the first attempt, the NOTE of the net, and the run under --metric unitarity, with its own second attempt",
         f"exit {code}, {count_reports(out)} reports; the NOTE {'as it is written' if note == seen_flat else 'NOT as it is written'}" + ("; " + "; ".join(wrong) if wrong else "")
         + "   expected 1, three reports, and below the NOTE the output, exit status and files of the run under --metric unitarity", out + err)
    # the same with the disc written at radius 1e150: the second attempt of the run under --metric unitarity is refused
    # before it writes, and every out.txt is empty
    far = write("metric_all_second_flat_direction_radius_1e150.json", files["second_flat_direction_radius_1e150"][0])
    runs, (before, note, after), wrong = against_unitarity("far", far, [], places)
    code, out, err, dirs = runs["default"]
    ok = (not wrong and code == 1 and note == seen_flat and count_reports(out) == 3 and before.count(no_certificate) == 1 and before.count("  wrote ") == 2
          and "result:" not in last_report(out) and "  wrote " not in last_report(out) and "outside the range of the iteration" in err
          and all(os.path.exists(os.path.join(d, "out.txt")) and os.path.getsize(os.path.join(d, "out.txt")) == 0 for d in dirs))
    case(ok, "the same, written at radius 1e150: the last attempt is refused before it writes, and every out.txt is empty",
         f"exit {code}, {count_reports(out)} reports" + ("; " + "; ".join(wrong) if wrong else "") + "   expected 1, three reports, the refusal, and two empty out.txt", out + err)
    # Two objectives, one certified and one not: the net comes all the same, its NOTE says for how many objectives the run
    # above ended without a certificate, and below it stands the run under --metric unitarity, with its files.
    objs = write("metric_all_second_bounded_and_flat.txt", PMP_LIST + "bounded: 1 1 1 -1 0\nflat: 1 1 1 0 0\n")
    runs, (before, note, after), wrong = against_unitarity("objectives", flat, ["--objectives", objs], places)
    code, out, err, dirs = runs["default"]
    allowed = [net_note(1, 2, 5, 4, 3, NET_FOR % (1, 2))] + ([] if bare else [net_note(1, 2, 5, 4, 3, NET_EACH % 2)])
    words_of = lambda d, label: read_file(os.path.join(d, label, "out.txt")) if os.path.exists(os.path.join(d, label, "out.txt")) else b""
    ok = (not wrong and code == 1 and note in allowed and count_reports(out) == 2 and before.count("\nresult: ") == 2
          and (not bare or (before.count("\n" + words) == 1 and out.rstrip("\n").split("\n")[-1] == SECOND_NOT_AGAIN % (2, 2, 4, 2, 2, 1, 2)
                            and all(words_of(d, "bounded").startswith(b'terminateReason = "found primal-dual optimal solution";')
                                    and words_of(d, "flat").startswith(b'terminateReason = "not converged: no certificate') for d in dirs))))
    case(ok, "two objectives, one certified and one not: the net, with the count of the objectives in its NOTE",
         f"exit {code}, {count_reports(out)} reports; the NOTE {'as it is written' if note in allowed else 'NOT as it is written'}" + ("; " + "; ".join(wrong) if wrong else "")
         + "   expected 1, two reports, the NOTE that names 1 of 2 objectives, and below it the run under --metric unitarity with its NOTE of several objectives", out + err)
    # A first attempt that stops in its change of variables (norm0110_K0_J225.json at --prec 512, --ortho auto: where a
    # change of variables stops can follow its route): the NOTE says so, and the run under --metric unitarity stops there
    # as well, twice.
    runs, (before, note, after), wrong = against_unitarity("norm0110", os.path.join(REPRO, "norm0110_K0_J225.json"), auto + ["--prec", "512"] + WEIGHTS_OFF, ())
    code, out, err, _ = runs["default"]
    seen = net_note(1, 1, 5, 2, 2, NET_STOPPED)
    ok = not wrong and code == 1 and note == seen and count_reports(out) == 3 and "result:" not in before and "preconditioning" not in before
    case(ok, "a first attempt that stops in its change of variables: the net, and its NOTE says so",
         f"exit {code}, {count_reports(out)} reports; the NOTE {'as it is written' if note == seen else 'NOT as it is written'}" + ("; " + "; ".join(wrong) if wrong else "")
         + "   expected 1, three reports, no result above the NOTE, and below it the run under --metric unitarity", out + err)
    # tests/data/repro/norm0013_K80_J100.json: over all rows the first attempt ends with the high-precision checks failed,
    # and the net certifies the file, with the report and the files of the run under --metric unitarity.  (Under --direct off:
    # the direct start certifies it at once.)
    norm0013 = os.path.join(REPRO, "norm0013_K80_J100.json")
    runs, (before, note, after), wrong = against_unitarity("norm0013", norm0013, auto + DIRECT_OFF, places)
    code, out, err, dirs = runs["default"]
    seen = net_note(1, 1, 4, 2, 3, NET_ENDED)
    if note is not None or bare:
        ok = not wrong and code == 0 and note == seen and count_reports(out) == 2 and "the high-precision checks FAILED" in before and certified(after, [F(-5)], F(1, 10 ** 9))
        saw = "the net"
    else:
        ok = code == 0 and count_reports(out) == 1 and certified(out, [F(-5)], F(1, 10 ** 9))
        saw = "its first attempt, under the options of SCONE_TEST_ARGS"
    case(ok, "norm0013_K80_J100.json: the first attempt over all rows fails its checks, and the net certifies the file",
         f"exit {code}, {count_reports(out)} reports, certified by {saw}; {said(last_report(out))}" + ("; " + "; ".join(wrong) if wrong else "")
         + "   expected 0, the NOTE, -5 between the bounds of the last report, and the files of the run under --metric unitarity", out + err)
    # (no net under SCONE_ONE_ATTEMPT: that run of the same command line, above)
    code_1, out_1, err_1, _ = runs["one"]
    lines_1 = out_1.split("\n")
    ok = (count_reports(out_1) == 1 and len(lines_1) > 2 and lines_1[2].startswith(SECOND_ONE_ATTEMPT) and NET_START not in out_1 and NET_NOT_STARTED not in err_1
          and (code_1 == 1 if bare else code_1 in (0, 1)))
    case(ok, "no net under the developer setting SCONE_ONE_ATTEMPT: norm0013_K80_J100.json ends as its first attempt ends",
         f"exit {code_1}, {count_reports(out_1)} report(s)   expected 1 (the certificate of the run under --metric unitarity is not reached), one report, the line of the setting", out_1 + err_1)

    # ---- the hand-made files on which a reading over all rows could lose a certificate ----
    # Each is certified under the default: by its first attempt, or by the net; the optimum lies between the bounds of the
    # last report.  (Which of the two it was is said in the line.)
    for label, name in (("a very elongated bounding block", "second_kept_a_very_elongated_bounding_block"),
                        ("an exact disc under a normalisation that is not a unit vector", "second_kept_an_exact_disc_under_a_normalisation_that_is_not_a_unit_vector"),
                        ("a disc to 90 digits, written at radius 1e150", "second_kept_a_disc_to_90_digits"),
                        ("an exact disc written at radius 1e150", "second_exact_disc_radius_1e150"),
                        ("an exact disc written at radius 1e200", "second_exact_disc_radius_1e200"),
                        ("an exact disc written at radius 1e-200", "second_exact_disc_radius_1e-200"),
                        ("norm0013_K80_J100.json", None)):
        if name:
            text, exact, room = files[name]
            path = write("metric_all_%s.json" % name, text)
        else:
            path, exact, room = norm0013, F(-5), F(1, 10 ** 9)
        code, out, err = pmp(path, auto)
        before, note, after = at_net(out)
        ok = code == 0 and before is not None and certified(last_report(out), [exact], room) and (note is None) == (count_reports(out) == 1)
        case(ok, "certified under the default, by the first attempt or by the net: " + label,
             f"exit {code}, {count_reports(out)} report(s), certified by {'the net' if note else 'the first attempt'}; {said(last_report(out))}   expected 0 and the optimum "
             "between the two bounds of the last report", out + err)

    # ---- a false bounding block next to a true one, which together see every direction ----
    two_blocks = os.path.join(REPRO, "bounding_two_blocks_K12.json")
    code, out, err = pmp(two_blocks, auto)
    before, note, after = at_net(out)
    lo, up = bounds(last_report(out))
    if note is None:
        ok = (code == 0 and count_reports(out) == 1 and certified(out, [optimum], slack) and "metric from all 50 rows (--metric all: the 4 rows of 2 bounding blocks, in the frame "
              "in which they bound the unknowns, and the 46 rows of the 24 other blocks)" in out)
        saw = "certified in one attempt"
    else:
        ok = not bare and code == 1 and len(lo) == 1 and lo[0] is not None and lo[0] <= optimum + F(1, 10 ** 9) and up == [None]
        saw = "not certified, and the net followed (under the options of SCONE_TEST_ARGS)"
    case(ok, "a false bounding block next to a true one: certified in one attempt", f"exit {code}: {saw}; {said(last_report(out))}   expected 0, one report, and -17/16 between "
         "the two bounds", out + err)

    # ---- --gap-rule distance: an estimate under the default, the diameter under --metric unitarity ----
    # Over all rows a file has no radius and the rule rests its gap on an estimated distance; over the rows of bounding
    # blocks that see every direction, on the diameter of the feasible set.  No net follows either.  tiny.json is solved
    # under both readings (asked without SCONE_TEST_ARGS); of medium.json only what holds whatever the end is asked.
    estimate, diameter = "solved by the estimate of --gap-rule distance, not certified", "solved by --gap-rule distance with the diameter of the feasible set, not certified"
    unsolved = "not converged under --gap-rule distance: no upper bound is established"
    by_estimate = "result: optimal to the requested tolerance by the ESTIMATE of --gap-rule distance"
    by_diameter = "result: optimal to the requested tolerance by the rule --gap-rule distance (y verified feasible; the gap rests on the diameter of the feasible set"
    for file in ("tiny.json", "medium.json"):
        path = os.path.join(SDPB_REF, file)
        d, du = place("distance_" + file.split(".")[0]), place("distance_" + file.split(".")[0] + "_unitarity")
        code, out, err = pmp(path, ["--gap-rule", "distance", "--outDir", d])
        code_u, out_u, err_u = pmp(path, UNITARITY + ["--gap-rule", "distance", "--outDir", du])
        reason = lambda folder: (dict(sdpb_out_txt(os.path.join(folder, "out.txt")) or []).get(SDPB_KEYS[0], "").strip('"')
                                 if os.path.exists(os.path.join(folder, "out.txt")) else "")
        r, ru = reason(d), reason(du)
        # (under this rule the folder never has SDPB's words for an optimum)
        ok = (count_reports(out) == 1 and NET_START not in out and "the gap rests on the diameter" not in out and r in (estimate, unsolved)
              and count_reports(out_u) == 1 and by_estimate not in out_u and ru in (diameter, unsolved)
              and (not bare or file != "tiny.json" or (code == 0 and by_estimate in out and r == estimate and code_u == 0 and by_diameter in out_u and ru == diameter)))
        case(ok, "--gap-rule distance on %s: an estimate under the default, the diameter under --metric unitarity" % file,
             f"exits {code}, {code_u}; terminateReason \"{r}\" and \"{ru}\"   expected one report each, no diameter under the default and no estimate under "
             "--metric unitarity" + (", and for this file 0 and 0, the estimate and the diameter" if file == "tiny.json" else ""), out + err + out_u)

    # ---- scales beyond the first limit of the exact products ----
    # KEEP_LP alone keeps its exact products beyond 2^40; with a disc next to its blocks the default reads it over all
    # rows and keeps them only within 2^40: Gram-Schmidt computes the change of variables, and the file is certified.
    lp = write("metric_all_keep_lp.json", KEEP_LP)
    lp_disc = write("metric_all_keep_lp_with_a_disc.json", metric_all_lp_with_a_disc())
    code0, out0, err0 = pmp(lp, auto + WEIGHTS_OFF)
    code, out, err = pmp(lp_disc, auto + WEIGHTS_OFF)
    ok = (code0 == 0 and KEEP_KEPT72.search(out0) is not None
          and code == 0 and count_reports(out) == 1 and NET_START not in out and "metric from all " in out and GS_LINE in out and "    Gram-Schmidt because " in out
          and KEEP_FROZEN.search(out) is not None and KEEP_ANY.search(out) is None and certified(out, [F(15)]))
    case(ok, "a file read over all rows whose scales lie beyond 2^40: Gram-Schmidt, nothing kept beyond the first limit, certified",
         f"exits {code0}, {code}; the file without its disc keeps the exact products: {KEEP_KEPT72.search(out0) is not None}; {said(out)}   expected 0 and 0, Gram-Schmidt "
         "with the sentence of exact products discarded, and 15 between the two bounds", out0 + out + err)

    # ---- the usage text ----
    code, usage, err = start([SCONE, "--help"])
    lines = usage.split("\n")
    at = [i for i, ln in enumerate(lines) if ln.startswith("  --metric WHICH ")]
    entry = []
    if len(at) == 1:
        k = at[0] + 1
        while k < len(lines) and lines[k].startswith(" " * 21) and lines[k].strip():
            k += 1
        entry = lines[at[0]:k]
    case(code == 0 and tuple(entry) == METRIC_USAGE, "the usage text: the entry of --metric", f"exit {code}; {len(entry)} lines   expected 0 and the {len(METRIC_USAGE)} lines of the entry",
         "\n".join(entry))

    # ---- where the net is not made ----
    # --gap-rule distance on a file without a feasible point: no net (and without that rule the net follows)
    infeasible = os.path.join(SDPB_REF, "tiny_infeasible.json")
    code, out, err = pmp(infeasible, ["--gap-rule", "distance"])
    code2, out2, err2 = pmp(infeasible, DIRECT_OFF)
    ok = (code == 1 and count_reports(out) == 1 and NET_START not in out and NET_NOT_STARTED not in err
          and code2 == 1 and out2.count(NET_START) == 1 and count_reports(out2) >= 2)
    case(ok, "no net under --gap-rule distance (tiny_infeasible.json)", f"exits {code}, {code2} (the second without that rule); reports {count_reports(out)}, {count_reports(out2)}"
         "   expected 1 and 1, one report, and the net in the run without the rule", out + err + out2)
    # a verdict of --eval-y: a y outside the disc of the file without a certificate
    code, out, err = pmp(flat, ["--eval-y", write_y("metric_all_outside_the_disc.y.txt", ["3", "0", "0", "0"])])
    ok = code == 1 and count_reports(out) == 1 and NET_START not in out and "--eval-y: this y is NOT shown to satisfy every constraint of the file" in out
    case(ok, "no net after a verdict of --eval-y", f"exit {code}, {count_reports(out)} report(s)   expected 1, one report and the verdict", out + err)
    # the status of the writer of the folder in SDPB's layout: a bilinear basis with X asked, certified, exit status 1
    basis = place("basis")
    code, out, err = pmp(os.path.join(SDPB_REF, "tiny_basis.json"), ["--gap", "1e-15", "--outDir", basis, "--writeSolution", "x,y,z,X"])
    ok = (code == 1 and count_reports(out) == 1 and NET_START not in out and "result: optimal" in out
          and 'the key "bilinearBasis" changes the matrices X and Y of SDPB' in out + err)
    case(ok, "no net after the status of the writer of the folder (a bilinear basis with X asked)", f"exit {code}, {count_reports(out)} report(s)   expected 1 after a certified "
         "report, one report", out + err)
    code, out, err = pmp(norm0013, auto + DIRECT_OFF)
    code_h, out_h, err_h = pmp(norm0013, auto + DIRECT_OFF, env={NET_VARIABLE: "1:e:1:1:4:2:3:1:1"})
    ok = (code_h == code and mask(out_h) == mask(out) and mask(err_h) == mask(err)
          and (not bare or (code == 0 and out.count(NET_START) == 1 and count_reports(out) == 2)))
    case(ok, "SCONE_METRIC_NET written by hand with the number of another process is not read: the run is the run without it",
         f"exits {code_h}, {code} (without the variable); the output {'the same' if mask(out_h) == mask(out) else 'NOT the same'} but for the times   expected the same, with the net",
         out_h + err_h)
    # objectives through a named pipe (a file that the net could not read again), and a net that cannot be started (the
    # executable, a copy, is removed while the first attempt is at work: held as in the group "second attempt")
    exe = os.path.abspath(SCONE)
    with open(exe, "rb") as f:
        magic = f.read(4)
    binary = magic in (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xfe\xed\xfa\xce", b"\xca\xfe\xba\xbe")
    if not binary or not hasattr(os, "mkfifo"):
        NOT_RUN.append("(2 cases of the group \"metric all\" were not run, which give the objectives through a named pipe or remove the executable while the first "
                       "attempt is at work: " + ("the solver is started through a script)" if not binary else "this system has no named pipes)"))
    else:
        fifo = os.path.join(OUT, "metric_all_input.fifo")
        if os.path.lexists(fifo):
            os.remove(fifo)
        os.mkfifo(fifo)
        proc = subprocess.Popen([SCONE, "--pmp", flat, "--objectives", fifo, "--quiet", "--threads", "2"] + TEST_ARGS, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        pipe, waited = None, 0.0
        while pipe is None and proc.poll() is None and waited < 120.0:
            try:
                pipe = os.open(fifo, os.O_WRONLY | os.O_NONBLOCK)
            except OSError:
                time.sleep(0.01)
                waited += 0.01
        if pipe is not None:
            os.set_blocking(pipe, True)
            os.write(pipe, PMP_LIST.encode() + b"flat: 1 1 1 0 0\n")
            os.close(pipe)
        try:
            out, err = (t.decode("utf-8", "replace") for t in proc.communicate(timeout=120.0 if pipe is not None else 1.0))
            code = proc.returncode if pipe is not None else None
        except subprocess.TimeoutExpired:
            proc.kill()
            out, err = (t.decode("utf-8", "replace") for t in proc.communicate())
            code = None
        os.remove(fifo)
        ok = code == 1 and count_reports(out) == 1 and NET_START not in out and out.count("\nresult: ") == 1 and words not in out and err == ""
        case(ok, "no net where the objectives come through a named pipe", f"exit {code} (None: the run did not end)   expected 1, one report, nothing on the standard error",
             out[-3000:] + err)

        MANY = 24   # (objectives without a certificate, each of some 9000 bytes of report: more than a pipe holds)

        def held(cmd, change):
            """Starts the program with its standard output in a pipe, waits until the first bytes of the report can be read,
            calls change() and reads the output only then: exit status, standard output, standard error, and whether the
            program was still at work when change() had returned (it is, when its report is longer than a pipe holds)."""
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            arrived = bool(select.select([proc.stdout], [], [], 120.0)[0])
            if arrived:
                change()
            at_work = arrived and proc.poll() is None
            if not arrived:
                proc.kill()
            out, err = (t.decode("utf-8", "replace") for t in proc.communicate())
            return proc.returncode, out, err, at_work and len(out.encode()) > 2 * 65536

        many = write("metric_all_flat_objectives.txt", PMP_LIST + "".join("o%d: %d %d %d 0 0\n" % (k, k, k, k) for k in range(1, MANY + 1)))
        copy = os.path.join(OUT, "metric-all-copy-of-the-solver")
        if os.path.lexists(copy):
            os.remove(copy)
        shutil.copy2(exe, copy)
        code, out, err, at_work = held([copy, "--pmp", flat, "--objectives", many, "--quiet", "--threads", "2"] + TEST_ARGS, lambda: os.remove(copy))
        ok = (at_work and code == 1 and count_reports(out) == 1 and NET_START not in out and out.count("\nresult: ") == MANY and words not in out
              and err.count(NET_NOT_STARTED) == 1 and err.rstrip("\n").endswith(SECOND_NOT_AS_STARTED) and err.count("\n") == 1)
        case(ok, "a net that cannot be started (the executable is removed): one report, exit status 1, and one line on the standard error",
             f"exit {code}; the change was made while the first attempt was at work: {at_work}   expected 1, one report, and the line that names the net", out[-3000:] + err)
        if os.path.lexists(copy):
            os.remove(copy)

    # ---- the mixed-correlator file, in full under both values ----
    # (The file of the group "several threads", without --maxit: some minutes.)  The default ends no worse than --metric
    # unitarity: where the first attempt over all rows is not certified, everything below the NOTE of the net is the output
    # of that run (its standard error is not compared: on several threads a line that names a block can name another one).
    path9 = os.environ.get("SCONE_TEST_MIXED9", "")
    if not (path9 and os.path.isfile(path9) and os.path.getsize(path9) == SEVERAL_THREADS_FILE[0] and hashlib.sha256(read_file(path9)).hexdigest() == SEVERAL_THREADS_FILE[1]):
        NOT_RUN.append("(1 case of the group \"metric all\" on the mixed-correlator matrix file on a grid of 9 points was not run: the file, 8 MB, is not part of the tests; "
                       + ("SCONE_TEST_MIXED9 does not name it)" if path9 else "set SCONE_TEST_MIXED9 to the file)"))
    else:
        d9, u9 = place("mixed9_default"), place("mixed9_unitarity")
        t0 = time.time()
        code, out, err = pmp(path9, ["--no-center", "--out", d9], threads="8")
        t1 = time.time()
        code_u, out_u, err_u = pmp(path9, UNITARITY + ["--no-center", "--out", u9], threads="8")
        t2 = time.time()
        before, note, after = at_net(out)
        count, differ = larger_starts_folders(d9, u9)
        if note is not None:
            ok = (code == code_u and (code_u != 0 or code == 0) and count_reports(before) == 1 and mask(hide(after, [d9])) == mask(hide(out_u, [u9])) and not differ)
            saw = "the first attempt over all rows ended without a certificate, and the net followed"
        else:
            ok = before is not None and code == 0 and count_reports(out) == 1 and out.count("\n" + words) == 1
            saw = "the first attempt over all rows certified the file"
        route = re.search(r"(?m)^  preconditioning: .*$", out)
        case(ok, "the mixed-correlator file in full: the default ends no worse than --metric unitarity",
             f"exits {code}, {code_u} (--metric unitarity); {saw}; reports {count_reports(out)}, {count_reports(out_u)}; last report {said(last_report(out))}, under --metric "
             f"unitarity {said(last_report(out_u))}; {t1 - t0:.0f} and {t2 - t1:.0f} seconds; the route of the first attempt: {route.group(0).strip()[:160] if route else '-'}"
             + (f"; files that differ: {', '.join(differ[:4])}" if differ else ""), out + err)
    return failed, total


WEIGHTS_LINE = re.compile(r"(?m)^  each row enters that inner product with a weight of its own, from 2\^(-?\d+) to 2\^(-?\d+) \(--row-weights off: without them\)$")
WEIGHTS_LONE = re.compile(r"(?m)^  the weights of the rows are not used: (\d+) rows? of raised weight sees? a direction that no other row sees, and the file was read again without them$")
WEIGHTS_NOTE = ("NOTE: in the run above each row of the constraints entered the inner product of the change of variables at a size of its own (--row-weights "
                "on, the default), and that run %s, possibly because of it: what it advises (to raise --prec, for one) need not apply. A second attempt "
                "follows: the same command line from the start, without weights of the rows. Everything below this NOTE, to the end of the output of this "
                "run, is the output that the same command line with --row-weights off gives, its own second attempt included where it makes one.")
WEIGHTS_ENDED, WEIGHTS_STOPPED = "ended without a certificate within the gap asked", "stopped in its change of variables"
WEIGHTS_NO_EFFECT = "  NOTE: --row-weights on has no effect in this run: "


def text_of_a_matrix_file():
    """How the reader and the final check cut the text of a matrix file: by all threads, in batches of 512 blocks, and block by
    block in the order of the file as soon as anything is unusual.

    The file: maximise y1 + y2 under 1500 blocks, y1 <= 1 + 1/k and y2 <= 2 + 1/k in turn (and one 2 x 2 block in ten), so that
    every block has to be read, the last ones decide, and there are three batches.  The same problem in other layouts has the same
    optimum on one thread and on four.  A damaged text gets the message of the first damage that the reader meets: a batch is parsed
    before its numbers are read, so that a bad number in block 100 comes before a missing bracket in block 600 and after
    one in block 300; the byte is counted here, from the text."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "matrix text: " + name, what, out)
        total += 1

    N = 1500
    exact = 3 + 1 / N + 1 / (N - 1)

    def blocks():
        out = []
        for k in range(1, N + 1):
            mine, other = (["-1"], ["0"]) if k % 2 == 0 else (["0"], ["-1"])
            top = f"{(1 if k % 2 == 0 else 2) * k + 1}"
            row = [[top], [str(k * int(mine[0]))], [str(k * int(other[0]))]]
            one = [["1"], ["0"], ["0"]]
            nil = [["0"], ["0"], ["0"]]
            out.append({"polynomials": [[row, nil], [nil, one]] if k % 10 == 5 else [[row]]})
        return out

    def text(bl, head=True, tail=False, indent=None, separators=(",", ":"), extra=()):
        keys = [("objective", ["0", "1", "1"]), ("normalization", ["1", "0", "0"])]
        arr = ("PositiveMatrixWithPrefactorArray", bl)
        items = (keys if head else []) + [arr] + ([] if head else keys) + list(extra if tail else ())
        return json.dumps(dict(items), indent=indent, separators=separators)

    def start(name, t, threads):
        path = write("text_" + name + ".json", t)
        return run([SCONE, "--pmp", path, "--quiet", "--threads", str(threads)] + TEST_ARGS)

    plain = text(blocks())
    noted = blocks()
    for k, b in enumerate(noted):
        if k % 7 == 3:
            b["note"] = ["]}", "{[", "[[{", "}, {", ""][k % 5]
        if k % 11 == 4:
            b["remark"] = {"base": "1", "list": [[], ["{"]]}
    long_text = blocks()
    for k, b in enumerate(long_text):   # 12 MB: three pieces and more, with quotes and brackets wherever they are cut
        b["note"] = "{[]}, " * 1300 if k % 3 else ["1." + "0" * 3900, "]" * 3900]
    slash = blocks()
    slash[700]["note"] = 'a "quoted" word and a \\ and ]}'
    for name, t in (("in one line", plain), ("one item per line", text(blocks(), indent=1, separators=(" ,", " : "))),
                    ("the array before the objective", text(blocks(), head=False)), ("keys and brackets in strings beside the blocks", text(noted)),
                    ("12 MB", text(long_text)), ("a backslash in a string", text(slash)),
                    ("a key with brackets behind the array", text(blocks(), tail=True, extra=(("comment", "]}{"), ("more", [{"a": ["{"]}]))))):
        outs = [start(name.replace(" ", "_"), t, th) for th in (1, 4)]
        found = [re.search(r"bound: b\.y\s+=\s+(\S+)", o) for _, o in outs]
        ok = all(c == 0 and m and abs(float(m.group(1)) - exact) <= 1e-10 * exact and f" 0 of {N} blocks violated" in o for (c, o), m in zip(outs, found))
        ok = ok and found[0].group(1) == found[1].group(1)
        case(ok, name, f"exits {outs[0][0]}, {outs[1][0]}; {[m.group(1) if m else None for m in found]}   expected {exact:.12f}, the same digits on 1 and 4 threads", outs[1][1])

    # the places of the blocks in the text in one line: at[k] the first byte of block k (from 0), end[k] the byte behind it
    at, end, p = [], [], plain.index('Array":[') + len('Array":[')
    for b in json.loads(plain)["PositiveMatrixWithPrefactorArray"]:
        size = len(json.dumps(b, separators=(",", ":")))
        at.append(p)
        end.append(p + size)
        p += size + 1

    def cut(k, n=1):          # without the last n characters of block k
        return end[k] - n, end[k], ""

    def bad(k):               # the first number of block k is none (what follows moves by one byte)
        q = plain.index('"', plain.index("[[[[", at[k])) + 1
        return q, q, "x"

    def damaged(*changes):
        t = plain
        for a, b, new in sorted(changes, reverse=True):
            t = t[:a] + new + t[b:]
        return t

    q = "PMP parse error at byte %d: %s"
    for name, t, want in (
            ("no comma behind block 700", damaged((end[700], end[700] + 1, "")), q % (end[700], "expected ']'")),
            ("two commas behind block 700", damaged((end[700], end[700], ",")), q % (end[700] + 1, "expected '{'")),
            ("a comma behind the last block", damaged((end[-1], end[-1], ",")), q % (end[-1] + 1, "expected '{'")),
            ("a number in the place of a block", damaged((end[700], end[700], ",5")), q % (end[700] + 1, "expected '{'")),
            ("block 700 has no polynomials", damaged((at[700], end[700], '{"a":1}')), q % (at[700] + 7, 'block without "polynomials"')),
            ("the array closes behind block 700", damaged((end[700], end[700] + 1, "]")), q % (end[700] + 1, "expected '}'")),
            ("the text ends in block 700", plain[:at[700] + 9], q % (at[700] + 9, "unterminated string")),
            ("the text ends behind block 700", plain[:end[700]], q % (end[700], "unterminated array/object")),
            ("a bad number in block 100", damaged(bad(100)), "PMP parse error: bad number 'x"),
            ("a bad number in block 100, an empty entry in block 300", damaged(bad(100), (at[300], end[300], '{"polynomials":[[[]]]}')), q % (at[300] + 19, "expected a number")),
            ("a bad number in block 100, an empty entry in block 600", damaged(bad(100), (at[600], end[600], '{"polynomials":[[[]]]}')), "PMP parse error: bad number 'x"),
            ("two damages in one batch, in the order of the file", damaged((at[610], end[610], '{"a":1}'), (at[600], end[600], '{"b":2}')), q % (at[600] + 7, 'block without "polynomials"')),
            ("a polynomial of degree 1", damaged((at[700], end[700], '{"polynomials":[[[["1"],["1","2"],["0"]]]]}')), "polynomial of degree > 0: only degree-0 (sampled) programs are supported"),
            ("a second coefficient that is no number", damaged((at[700], end[700], '{"polynomials":[[[["1"],["1","z"],["0"]]]]}')), "PMP parse error: bad number 'z'"),
            ("an entry with two variables", damaged((at[700], end[700], '{"polynomials":[[[["1"],["1"]]]]}')), "matrix entry with the wrong number of variables")):
        outs = [start("damaged", t, th) for th in (1, 4, 4)]
        case(all(c == 1 and want in o for c, o in outs), name, f"exits {[c for c, _ in outs]}   expected 1 and '{want}'", outs[1][1])
    t = damaged((at[700], end[700], '{"polynomials":[[[["1"],["-1","0.0e-5"],["0", "-0"]]]]}'))
    outs = [start("degree_zero", t, th) for th in (1, 4)]
    case(all(c == 0 for c, _ in outs), "second coefficients that are zero", f"exits {[c for c, _ in outs]}   expected 0", outs[1][1])
    return failed, total


def weights_of_the_rows():
    """--row-weights on, the default: each row enters the inner product over all rows divided by a power of two near its
    natural size (pmp::weigh_rows).

    The cases.  Files with a record written at another scale, or with a scale of its own that no factor removes, each with
    its optimum: solved with few iterations of the centring.  The answers do not depend on the units: a file with an unknown
    or a record in other units takes the iterations of the file as it was.  Where every row has about the size of its
    constants nothing changes: the output of the run is that of --row-weights off.  The parts behind the weights: a
    direction that one row of raised weight sees alone (the file is read again without weights), a run that ends without a
    certificate or stops in its change of variables (the same command line follows with no weights, and what stands below
    its NOTE is the output of --row-weights off, line for line but for the times, with its exit status and its files), and
    where that run is not made.  Where the weights do not apply: --metric unitarity, --gap-rule distance, --eval-y,
    --dump-rows, an input that cannot be read twice.  The other routes of the solver behind weighted rows: Gram-Schmidt,
    exact products kept beyond their first limit, factorisations through QR.  The same files on one thread and on four."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "weights: " + name, what, out)
        total += 1

    def start(path, opts=(), env=None, stdin=None, threads="2", timeout=None):
        """exit status, standard output, standard error; --ortho auto, the default, whatever SCONE_TEST_ARGS says"""
        cmd = [SCONE, "--pmp" if path.endswith(".json") else "--cone", path, "--quiet", "--threads", threads] + TEST_ARGS + ["--ortho", "auto"] + list(opts)
        res = subprocess.run(cmd, capture_output=True, stdin=stdin, timeout=timeout, env=dict(os.environ, **env) if env else None)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    def place(name):
        d = os.path.join(OUT, "weights_" + name)
        shutil.rmtree(d, ignore_errors=True)
        return d

    mask = lambda text, folder=None: re.sub(r"\d+\.\d+(?=s\b)", "T", sdpb_mask(text.replace(folder, "PLACE") if folder else text))
    count_reports = lambda out: len(re.findall(r"(?m)^scone \S+: ", out))
    centred = lambda out: [int(v) for v in re.findall(r"centred on the path at mu = \S+ in (\d+) Newton iterations", out)]
    path_steps = lambda out: [int(v) for v in re.findall(r"(\d+) path iterations;", out)]
    # what the default adds to the report of a file whose rows have weights, taken out again
    without_lines = lambda out: re.sub(r"metric from (all \d+ rows|\d+ bounding blocks \(\d+ rows\))", "metric", WEIGHTS_LONE.sub("", WEIGHTS_LINE.sub("", out))).replace("\n\n", "\n")
    steps = lambda out: f"centring {centred(out) or '-'}, path {path_steps(out) or '-'}"

    # ---- files with an optimum that is known ----
    head2, head3 = "scone-cone-problem 3\nn 2\nobjective 0 ", "scone-cone-problem 3\nn 3\nobjective 0 "
    s3 = math.sqrt(0.75)
    unitarity = "U 1 0 0 1\n"   # y1^2 + (y2 - 1)^2 <= 1
    known = [
        # the row y2 <= 1/2, or y2 <= 3/2, with every number multiplied by 10^30 ... 10^150, next to numbers of order one
        ("a unitarity record and y2 <= 1/2 at 1e30", head2 + "1 0\n" + unitarity + "L 0.5e30 0 -1e30\n", s3),
        ("a unitarity record and y2 <= 1/2 at 1e100", head2 + "1 0\n" + unitarity + "L 0.5e100 0 -1e100\n", s3),
        ("a unitarity record and y2 <= 1/2 at 1e-100", head2 + "1 0\n" + unitarity + "L 0.5e-100 0 -1e-100\n", s3),
        ("a unitarity record and y2 <= 3/2 at 1e40", head2 + "0 1\n" + unitarity + "L 1.5e40 0 -1e40\n", 1.5),
        ("a unitarity record and y2 <= 3/2 at 1e150", head2 + "0 1\n" + unitarity + "L 1.5e150 0 -1e150\n", 1.5),
        # refused by the versions before: the rows of the second record are beyond the range of the iteration
        ("two discs, one at 1e160", head2 + "1 1\nD 1 0 0 1 0 0 0\nD 1e160 0 0 0 0 1e160 0\n", 2.0),
        ("three discs, the third at 1e40", SCALES_THREE_DISCS % (40, 40), SCALES_THREE_DISCS_OPTIMUM),
        ("a linear program with one row at 1e150", head2 + "1 1\nL 2e150 -1e150 0\nL 1 0 -1\nL 0 1 0\nL 0 0 1\n", 3.0),
        ("the unit disc at 1e155", head2 + "1 1\nD 1e155 0 0 1e155 0 0 1e155\n", S2),
        ("the unit disc at 1e-100000000", head2 + "1 1\nD 1e-100000000 0 0 1e-100000000 0 0 1e-100000000\n", S2),
        ("rows without a constant at 1e40 next to a disc", head2 + "1 1\nD 1 0 0 1 0 0 1\nL 0 1e40 -1e40\n", S2),
        # a slab 1e-34 wide in the unit disc, its two rows almost opposite
        ("a slab 1e-34 wide", head2 + "1 1\nD 1 0 0 1 0 0 1\nL 0 1 -1\nL 1e-34 -1 1\n", S2),
        ("an optimum that is not unique", head2 + "1 0\nU 0.3 0.4 -0.2 0.5\nL 1e10 -1e10 0\nL 1e10 0 -1e10\nL 1e10 1e10 0\nL 1e10 0 1e10\n", 1.0),
        ("many rows and one more variable at 1e35", scales_many_rows_plus_one_variable(35), 20 * S2 + 1),
    ]
    for name, text, exact in known:
        code, out, err = start(write("weights_%s.cone" % re.sub(r"\W+", "_", name), text))
        ok = solved(code, out, exact) and WEIGHTS_LINE.search(out) is not None and count_reports(out) == 1 and "certified at high precision" in out
        ok = ok and (len(centred(out)) == 1 and centred(out)[0] <= 25)
        case(ok, name, f"exit {code}; {steps(out)}   expected the optimum {exact:.14g} in one attempt, the line of the weights, and at most 25 iterations of the centring", out + err)

    # ---- a constraint on one side with a tiny constant ----
    # y1 >= -1e-20 next to |y| <= 1 says nothing about the size of y1: the other side sets its unit.  (With units from the
    # tiny constant alone the centring of these files takes tens of iterations more than without weights.)
    for name, text, exact in (
            ("y1 >= -1e-20 in the unit disc", head2 + "1 1\nD 1 0 0 1 0 0 1\nL 1e-20 1 0\n", S2),
            ("y1 >= -1e-20 in the unit disc, towards it", head2 + "-1 1\nD 1 0 0 1 0 0 1\nL 1e-20 1 0\n", 1.0),
            ("a 2 x 2 matrix with constants of 1e-20", head3 + "1 1 1\nD 1 0 0 1 0 0 1 0 0\nD 1 0 0 0 0 0 0 1 0\nP 2\n1e-20 1 0 0\n0 0 1 0\n1e-20 0 0 1\n", 1 + S2),
            ("a 2 x 2 matrix with constants of 1e-20, the optimum on it", head3 + "-1 1 0\nD 1 0 0 1 0 0 1 0 0\nD 1 0 0 0 0 0 0 1 0\nP 2\n1e-20 1 0 0\n0 0 1 0\n1e-20 0 0 1\n", 0.25),
            ("a unitarity record with numbers of 1e-20 and one with numbers of order one",
             head3 + "1 0 0\nU 1 0 0 1 0 0\nU 0 0 0 0 1e-20 1e-20\nL 1e-20 0 0 1e-20\nL 0.5 0 -1 0\n", s3)):
        path = write("weights_%s.cone" % re.sub(r"\W+", "_", name), text)
        a, b = start(path), start(path, WEIGHTS_OFF)
        total_steps = [sum(centred(o)) + sum(path_steps(o)) for o in (a[1], b[1])]
        ok = solved(a[0], a[1], exact) and count_reports(a[1]) == 1 and b[0] == 0 and total_steps[0] <= total_steps[1] + 4
        case(ok, name, f"exit {a[0]}; {steps(a[1])}, with off {steps(b[1])}   expected the optimum {exact:.14g} in one attempt, in no more iterations than with off (and 4)", a[1] + a[2] + b[1])

    # ---- the units of the file ----
    # A problem of the shape of the benchmark files, then with its unknowns and its records in other units: the weights are
    # made from ratios that do not see them, and the iterations are the same.
    base = scales_benchmark_like().rstrip("\n").split("\n")
    n = int(base[1].split()[1])
    unit = [Fraction(10) ** e for e in ([0, 9, -12, 3, 17, -5, 8, -20, 1, -2, 30, -7] * n)[:n]]
    power = lambda v: "%se%d" % (v[0], v[1])

    def scaled(line, per_block):
        """a record with its unknowns in the units `unit`, all its numbers times 10^per_block"""
        words = line.split()
        per = {"U": 2, "L": 1}[words[0]]
        lead = 1 if words[0] == "L" else 0
        out = [words[0]] + [power((w, per_block)) for w in words[1:1 + lead]]
        for k in range(n):
            for w in words[1 + lead + per * k:1 + lead + per * (k + 1)]:
                e = len(str(unit[k].numerator)) - 1 if unit[k] >= 1 else -(len(str(unit[k].denominator)) - 1)
                out.append(power((w, e + per_block)))
        return " ".join(out)
    other = base[:2] + ["objective " + base[2].split()[1] + " " + " ".join(
        power((w, len(str(unit[k].numerator)) - 1 if unit[k] >= 1 else -(len(str(unit[k].denominator)) - 1))) for k, w in enumerate(base[2].split()[2:]))]
    # (a unitarity record has the constant 1 of its own, and no factor; the rows through the origin take any)
    other += [scaled(line, 0 if line[0] == "U" else (-1) ** i * (i % 40)) for i, line in enumerate(base[3:])]
    code0, out0, err0 = start(write("weights_units_base.cone", "\n".join(base) + "\n"))
    code1, out1, err1 = start(write("weights_units_other.cone", "\n".join(other) + "\n"))
    b0, b1 = (re.search(r"bound: b\.y\s+=\s+(\S+)", o) for o in (out0, out1))
    ok = (code0 == code1 == 0 and b0 is not None and b1 is not None and abs(float(b0.group(1)) - float(b1.group(1))) <= 1e-10 * max(1.0, abs(float(b0.group(1))))
          and WEIGHTS_LINE.search(out1) is not None and centred(out0) and centred(out1) and abs(centred(out0)[0] - centred(out1)[0]) <= 2 and abs(path_steps(out0)[0] - path_steps(out1)[0]) <= 3)
    case(ok, "unknowns and rows in other units: the same iterations", f"exits {code0}, {code1}; {steps(out0)} and {steps(out1)}   expected 0, 0, the same bound, and the same numbers but for two or three", out0 + out1 + err1)

    # ---- where nothing changes ----
    # (a matrix file with numbers of order one: y1, y2 and y3 stand in the off-diagonal entries of its 2 x 2 blocks alone.
    # The reduction of a block combines its rows, and the zeros of the diagonal come back as roundings, 1e-230: they are no
    # limits on these unknowns)
    zeros = [
        ("1 0 0 0 -1 -0.2194", "0.2085 0.1583 -0.1470 -0.0027 -0.0303 0.0910", "1 0 0 0 0.1732 -1"),
        ("1 0 0 0 -1 -0.2437", "-0.2830 0.2015 -0.0403 0.1574 -0.2987 -0.0328", "1 0 0 0 0.1329 -1"),
        ("1 0 0 0 -1 -0.1627", "0.2672 0.2409 -0.2816 -0.2847 0.0248 0.2635", "1 0 0 0 -0.0713 -1"),
        ("1 -1 0 0 0 0",),
        ("1 0 -1 0 0 0",),
        ("1 0 0 -1 0 0",),
        ("3 0 0 0 1 0",),
        ("3 0 0 0 0 1",)]
    entry = lambda words: "[" + ", ".join('["%s"]' % w for w in words.split()) + "]"
    square = lambda e: "[[%s]]" % entry(e[0]) if len(e) == 1 else "[[%s, %s], [%s, %s]]" % (entry(e[0]), entry(e[1]), entry(e[1]), entry(e[2]))
    zeros_file = write("weights_zeros_of_a_block.json", '{"objective": [%s], "normalization": ["1", "0", "0", "0", "0", "0"], "PositiveMatrixWithPrefactorArray": [%s]}\n' % (
        ", ".join('"%s"' % w for w in "0 -0.1700 -0.0467 -0.2826 1 1".split()),
        ", ".join('{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": %s}' % square(e) for e in zeros)))
    for name, path in (("many rows", write("weights_many_rows.cone", MANY_ROWS)), ("the toy problem", write("weights_disc.cone", DISC)),
                       ("zeros of a matrix file that come back as roundings", zeros_file),
                       ("a disc at 100 next to a disc", write("weights_within_the_band.cone", head2 + "1 1\nD 1 0 0 1 0 0 1\nD 200 0 0 100 0 0 100\n"))):
        d = [place("same_%d" % i) for i in range(2)]
        runs = [start(path, ["--out", d[0]]), start(path, WEIGHTS_OFF + ["--out", d[1]])]
        same = mask(runs[0][1], d[0]) == mask(runs[1][1], d[1]) and all(read_file(os.path.join(d[0], f)) == read_file(os.path.join(d[1], f)) for f in ("y.txt",))
        ok = runs[0][0] == runs[1][0] == 0 and same and WEIGHTS_LINE.search(runs[0][1]) is None
        case(ok, "rows of comparable size, %s: the run of --row-weights off, bit for bit" % name, f"exits {runs[0][0]}, {runs[1][0]}; the outputs {'the same' if same else 'NOT the same'}   expected 0, 0 and the same", runs[0][1] + runs[1][1])

    # ---- a direction that one row of raised weight sees alone ----
    for name, path in (("two columns that differ by 1e-90", write("weights_nearly_repeated_column.cone", nearly_repeated_column(90))),):
        d = [place("lone_%d" % i) for i in range(2)]
        runs = [start(path, ["--out", d[0]]), start(path, WEIGHTS_OFF + ["--out", d[1]])]
        m = WEIGHTS_LONE.search(runs[0][1])
        same = all(os.path.exists(os.path.join(v, "y.txt")) for v in d) and read_file(os.path.join(d[0], "y.txt")) == read_file(os.path.join(d[1], "y.txt"))
        lines = [ln for ln in without_lines(mask(runs[0][1], d[0])).split("\n") if ln.strip()] == [ln for ln in without_lines(mask(runs[1][1], d[1])).split("\n") if ln.strip()]
        ok = runs[0][0] == runs[1][0] == 0 and m is not None and same and lines
        case(ok, name + ": the weights are given up, and the run is that of --row-weights off", f"exits {runs[0][0]}, {runs[1][0]}; the line of it: {m is not None}; y.txt {'the same' if same else 'NOT the same'}; "
             f"the reports {'the same' if lines else 'NOT the same'}   expected 0, 0, the line, and the same", "\n".join(runs[0][1:]) + runs[1][1])

    # ---- the run behind one that ends without a certificate ----
    # two columns that agree to 90 digits: at 256 bits the second is taken for a multiple of the first
    ones = ["1." + "0" * 89 + c for c in "12"]
    equal_columns = head2 + "1 0\nD 1 0 0 1 0 %s 0\nD 1 0 0 0 1 0 %s\nL 1 1 1\nL 1 -1 -1\nL 3e30 -1e30 -1e30\n" % tuple(ones)
    objective_along_a_half_line = head2 + "1 0\nL 1e30 -1e30 0\nL 0 0 1\nL 0 0 1e30\n"   # y1 <= 1, y2 >= 0: the optimum 1, and no certificate exists
    for name, path, opts, want, ended in (
            ("no certificate exists", write("weights_half_line.cone", objective_along_a_half_line), [], 1, WEIGHTS_ENDED),
            ("a change of variables that stops", write("weights_equal_columns.cone", equal_columns), ["--prec", "256"], 1, WEIGHTS_STOPPED),
            ("a file that the run without weights certifies", write("weights_face.cone", head2 + "1 -1\nL 1e150 -1 -1\nL 0 1 1\nL 1 -1 1\nL 0 1 -1\n"), [], 0, WEIGHTS_ENDED)):
        d = [place("net_%d" % i) for i in range(2)]
        runs = [start(path, opts + ["--out", d[0]]), start(path, opts + WEIGHTS_OFF + ["--out", d[1]])]
        code, out, err = runs[0]
        parts = out.split(WEIGHTS_NOTE % ended + "\n")
        below = len(parts) == 2 and mask(parts[1], d[0]) == mask(runs[1][1], d[1])
        alone = start(path, opts + ["--out", place("net_2")], env={"SCONE_ONE_ATTEMPT": "1"})
        one = alone[0] == 1 and count_reports(alone[1]) <= 1 and "A second attempt follows" not in alone[1]
        count, differ = larger_starts_folders(d[0], d[1])
        ok = code == runs[1][0] == want and below and count_reports(parts[0]) <= 1 and not differ and one
        case(ok, "the run without weights behind one that failed: " + name, f"exits {code}, {runs[1][0]}; {len(parts)} parts; below the NOTE {'the output of' if below else 'NOT the output of'} --row-weights off; "
             f"{count} files, {len(differ)} differ; SCONE_ONE_ATTEMPT: {'one report' if one else 'NOT one report'}   expected {want}, {want}, the NOTE once, the same output, files and exit status", out + err)
    # the numbers of the file show that the set has no interior: weights change nothing about that, and no run follows
    code, out, err = start(write("weights_no_interior.cone", head3 + "1 1 1\nD 1 0 0 1 0 0 1 0 0\nD 1 0 0 0 0 0 0 1 0\nL 0 1e40 -1e40 0\nL 0 0 1e40 -1e40\nL 0 -1e40 0 1e40\n"))
    ok = code == 1 and WEIGHTS_LINE.search(out) is not None and count_reports(out) == 1 and "the feasible set has no interior" in out and "A second attempt follows" not in out
    case(ok, "a set without interior: no run follows", f"exit {code}, {count_reports(out)} report(s)   expected 1, one report that says why", out + err)

    # ---- where the weights do not apply ----
    far = os.path.join(OUT, "weights_a_unitarity_record_and_y2_1_2_at_1e30.cone")
    y_far = write_y("weights_far.y.txt", ["0.5", "0.4"])
    for name, opts in (("--metric unitarity", ["--metric", "unitarity"]), ("--gap-rule distance", ["--gap-rule", "distance"]), ("--eval-y", ["--eval-y", y_far])):
        a, b, c = start(far, opts), start(far, opts + WEIGHTS_OFF), start(far, opts + ["--row-weights", "on"])
        note = [ln for ln in c[1].split("\n") if ln.startswith(WEIGHTS_NO_EFFECT)]
        rest = "\n".join(ln for ln in c[1].split("\n") if not ln.startswith(WEIGHTS_NO_EFFECT))
        ok = a[0] == b[0] == c[0] and mask(a[1]) == mask(b[1]) == mask(rest) and len(note) == 1 and WEIGHTS_LINE.search(a[1]) is None
        case(ok, "no weights under " + name, f"exits {a[0]}, {b[0]}, {c[0]}; with --row-weights on named: {len(note)} NOTE   expected the output of --row-weights off, and one NOTE where the option is named", a[1] + c[1])
    dumps = [os.path.join(OUT, "weights_rows_%s.bin" % w) for w in ("on", "off")]
    codes = [start(far, ["--dump-rows", f] + o)[0] for f, o in zip(dumps, ([], WEIGHTS_OFF))]
    case(codes == [0, 0] and read_file(dumps[0]) == read_file(dumps[1]), "--dump-rows writes the rows as they are read", f"exits {codes}   expected 0, 0 and the same file")
    lines = CONE_LIST + "a: 0 1 0\n"
    res = subprocess.run([SCONE, "--cone", far, "--quiet", "--threads", "2"] + TEST_ARGS + ["--row-weights", "on", "--objectives", "/dev/stdin"], input=lines.encode(), capture_output=True)
    out = res.stdout.decode("utf-8", "replace")
    ok = res.returncode == 0 and WEIGHTS_LINE.search(out) is None and WEIGHTS_NO_EFFECT + "a second attempt without them could not follow this run" in out
    case(ok, "no weights where the objectives come through a pipe", f"exit {res.returncode}   expected 0, no line of the weights, and the NOTE", out + res.stderr.decode("utf-8", "replace"))
    code, out, err = start(far, ["--row-weights", "yes"])
    case(code == 2 and "bad value 'yes' of --row-weights (on | off)" in err, "another word is refused", f"exit {code}   expected 2", out + err)
    a, b = start(far), start(far, env={"SCONE_ROW_WEIGHTS": "1:e"})
    case(a[0] == b[0] == 0 and mask(a[1]) == mask(b[1]), "a value of SCONE_ROW_WEIGHTS that this process did not write is not read", f"exits {a[0]}, {b[0]}   expected the same output", b[1])
    # (nor does it hide the value that the run writes for the one that follows it, which would then have weights and be followed in its turn)
    half_line = os.path.join(OUT, "weights_half_line.cone")
    a = start(half_line)
    for value in ("off", "", "1:e"):
        try:
            b = start(half_line, env={"SCONE_ROW_WEIGHTS": value}, timeout=120)
        except subprocess.TimeoutExpired:
            b = (None, "", "no end within 120 seconds")
        case(a[0] == b[0] == 1 and mask(a[1]) == mask(b[1]) and count_reports(b[1]) == 2, f"SCONE_ROW_WEIGHTS='{value}' in the environment of a run that fails: one run follows it",
             f"exits {a[0]}, {b[0]}; {count_reports(b[1])} reports   expected 1, 1 and two", b[1] + b[2])
    # (a file on standard input: /dev/stdin is that file from its beginning on Linux, and from where the first run left it on macOS)
    face, objectives = os.path.join(OUT, "weights_face.cone"), write("weights_face_objectives.txt", CONE_LIST + "a: 0 1 -1\n")
    a = start(face, ["--objectives", objectives])
    with open(objectives) as f:
        b = start(face, ["--objectives", "/dev/stdin"], stdin=f)
    # (not the whole report: with this list the exact products have another limit on macOS, which the report says; docs/LIMITS.md)
    bounds = [re.findall(r"(?:bound: b\.y|upper bound on the optimum)\s+=\s+\S+", v[1]) for v in (a, b)]
    ok = a[0] == b[0] == 0 and bounds[0] == bounds[1] and len(bounds[0]) >= 2 and count_reports(a[1]) == count_reports(b[1]) == 2
    case(ok, "a list of objectives redirected from a file: the run that follows reads it again", f"exits {a[0]}, {b[0]}; {count_reports(b[1])} reports; {bounds}   expected 0, 0, two reports, and the bounds of the list named by its path", b[1] + b[2])

    # ---- the other routes behind weighted rows ----
    for name, text, want, texts in (
            ("exact products kept beyond their first limit, a slab 1e-20 wide", head2 + "1 1\nD 1 0 0 1 0 0 1\nL 0 1 -1\nL 1e-20 -1 1\n", S2, ["exact products kept beyond their first limit"]),
            ("Gram-Schmidt, a rectangle 1e50 long", head2 + "1 0\nL 1 -1 0\nL 1 1 0\nL 1e50 0 -1\nL 1e50 0 1\n", 1.0, [])):
        code, out, err = start(write("weights_route_%s.cone" % re.sub(r"\W+", "_", name), text))
        ok = solved(code, out, want) and all(t in out for t in texts)
        case(ok, name, f"exit {code}; {steps(out)}   expected {want:.14g} and {texts}", out + err)

    # ---- a solution far from the start: the file of the group "larger starts", where it is there ----
    far_file = os.environ.get("SCONE_TEST_FAR_SOLUTION") or os.path.join(LARGER_STARTS, "far_solution.cone")
    for name, path in (("the cone file", far_file), ("the same as a matrix file", os.path.join(OUT, "larger_starts_far_solution.json"))):
        if not (os.path.isfile(far_file) and os.path.isfile(path)):
            continue
        code, out, err = start(path)
        b = [re.search(re.escape(w) + r"\s+=\s+(\S+)", out) for w in ("bound: b.y", "upper bound on the optimum")]
        ok = (code == 0 and count_reports(out) == 1 and WEIGHTS_LINE.search(out) is not None and all(b) and "certified at high precision" in out
              and Decimal(b[0].group(1)) <= LARGER_STARTS_OPTIMUM[1] and Decimal(b[1].group(1)) >= LARGER_STARTS_OPTIMUM[0])
        case(ok, "a solution far from the start, " + name, f"exit {code}; {steps(out)}; weights {WEIGHTS_LINE.search(out).groups() if WEIGHTS_LINE.search(out) else 'none'}   expected the certificate in one attempt", out + err)

    # ---- threads, and several objectives ----
    path = os.path.join(OUT, "weights_many_rows_and_one_more_variable_at_1e35.cone")
    d = [place("threads_%d" % i) for i in range(2)]
    a, b = start(path, ["--out", d[0]], threads="1"), start(path, ["--out", d[1]], threads="4")
    same = a[0] == b[0] == 0 and read_file(os.path.join(d[0], "y.txt")) == read_file(os.path.join(d[1], "y.txt"))
    case(same, "one thread and four: the same y.txt", f"exits {a[0]}, {b[0]}; y.txt {'the same' if same else 'NOT the same'}", a[1] + b[1])
    code, out, err = start(far, ["--objectives", write("weights_objectives.txt", CONE_LIST + "a: 0 1 0\nb: 0 0 1\nc: 0 -1 0\n")])
    got = [float(v) for v in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
    ok = code == 0 and len(got) == 3 and all(abs(u - v) <= 1e-10 for u, v in zip(got, (s3, 0.5, s3))) and WEIGHTS_LINE.search(out) is not None and count_reports(out) == 1
    case(ok, "three objectives in one run", f"exit {code}; {got}   expected 0 and sqrt(0.75), 1/2, sqrt(0.75)", out + err)
    return failed, total


# ---- the hot start (--save-start DIR, --hot-start DIR) ----------------------------------------------------------------
def centred_point():
    """--save-start writes the centred point of the first objective, a point strictly inside every constraint in the
    variables of the file, and changes nothing else of the run.  --hot-start with a folder that holds this point alone, as the
    test versions before 1.0 wrote it, centres the first objective from it: the same optimum, certified, in fewer iterations
    of the centring.  (The other file of --save-start is taken out of the folder after every run here: the group "hot start" has it.)

    The cases.  The point of the file itself, and the run on one thread and on four.  Points that cannot be used (no folder, a
    damaged file, a word, nan): one line, and then the run without --hot-start, bit for bit; a point so far outside that
    the centring from it fails: the same, after the centring from scratch.  A folder that cannot be written: status 5
    before any work.  The file of a point with one constraint more, which the point violates.  Rows of very different
    sizes, with the point of a run with --row-weights on in one with off and the reverse.  Equalities, in a cone file and in a
    matrix file: the point holds every unknown of the file.  Several objectives.  One folder for both options.  Runs that
    are followed by a second one (--metric unitarity; the run without weights): the point is written by the one whose first
    objective is certified, and both start from the point that the command was given, also where it is in the folder that is
    written.  A run that is not certified says that it wrote nothing.

    The group runs with --direct off, so that a run from scratch centres; the group "direct" has the folder of a run without a
    centring.  (--hot-start does the same with either value of --direct while its own path arrives.)"""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "centred point: " + name, what, out)
        total += 1

    work = os.path.join(OUT, "centred_point")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    d = lambda *names: os.path.join(work, *names)

    def start(path, opts=(), threads="2", env=None):
        """exit status, everything that was printed"""
        cmd = [SCONE, "--pmp" if path.endswith(".json") else "--cone", path, "--quiet", "--threads", threads] + TEST_ARGS + list(opts)
        res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None)
        if "--save-start" in opts:
            iterates = os.path.join(opts[list(opts).index("--save-start") + 1], "path_points.bin")
            if os.path.isfile(iterates):
                os.remove(iterates)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    mask = lambda text: re.sub(r"\d+\.\d+(?=s\b)", "T", sdpb_mask(text))
    centred = lambda out: [int(v) for v in re.findall(r"centred on the path at mu = \S+ in (\d+) Newton iterations", out)]
    outside = lambda out: [int(v) for v in re.findall(r"\(from the point of --hot-start: (\d+) of \d+ blocks outside", out)]
    y_of = lambda *names: read_file(d(*names, "y.txt")) if os.path.isfile(d(*names, "y.txt")) else None
    wrote = lambda folder: "  --save-start: wrote " + os.path.join(folder, "centred_y.txt") + " (the centred point of the first objective)"
    began = lambda folder: "  --hot-start: the centring of the first objective starts from " + os.path.join(folder, "centred_y.txt")
    without_path = lambda out: re.sub(r"  --save-start: wrote \S+/path_points\.bin \(\d+ iterates of the path of the first objective\)\n", "", out)
    NOTHING = "  --save-start: nothing is written, since not every objective is certified: "

    def bounds(out):
        """the two printed bounds of every objective, in their order"""
        value = lambda text: [Decimal(v) for v in re.findall(re.escape(text) + r"\s+=\s+(-?\d\S*)", out)]
        return list(zip(value("bound: b.y"), value("upper bound on the optimum")))

    def around(out, exact, i=0):
        """bounds that hold the optimum between them, to the double it is given in"""
        b, tol = bounds(out), Decimal(1e-12) * max(Decimal(1), abs(Decimal(exact)))
        return len(b) > i and b[i][0] <= Decimal(exact) + tol and b[i][1] >= Decimal(exact) - tol and b[i][1] - b[i][0] <= Decimal(1e-9) * max(Decimal(1), abs(b[i][0]))

    certified = lambda code, out: code == 0 and out.rstrip().endswith("verdict: optimal, certified")

    def point(folder):
        """the numbers of a centred_y.txt, if its layout is that of y.txt"""
        path = os.path.join(folder, "centred_y.txt")
        lines = read_file(path).decode().split("\n") if os.path.isfile(path) else []
        m = re.fullmatch(r"([1-9]\d*) 1", lines[0]) if lines else None
        values = [ln for ln in lines[1:] if ln]
        return [Fraction(v) for v in values] if m and len(values) == int(m.group(1)) else None

    # ---- the point of the file itself ----
    problem = write("hot_benchmark_like.cone", scales_benchmark_like())
    code0, out0 = start(problem, ["--out", d("plain")])
    y0, b0 = y_of("plain"), bounds(out0)
    code, out = start(problem, ["--out", d("save"), "--save-start", d("saved")])
    p = point(d("saved"))
    here = lambda text, name: mask(text).replace(d(name), "PLACE")
    same = here(without_path(out).replace(wrote(d("saved")) + "\n", "", 1), "save") == here(out0, "plain")
    ok = certified(code0, out0) and code == 0 and p is not None and len(p) == 12 and out.count(wrote(d("saved"))) == 1 and same and y0 is not None and y_of("save") == y0
    case(ok, "--save-start writes the centred point, and the run is the run without it",
         f"exit {code}; centred_y.txt {'with %d numbers' % len(p) if p else 'missing or damaged'}; the report without its line {'the same' if same else 'NOT the same'}, "
         f"y.txt {'the same' if y0 and y_of('save') == y0 else 'NOT the same'}   expected 0, 12 numbers, the same report and y.txt", out)
    code, out = start(problem, ["--eval-y", d("saved", "centred_y.txt"), "--save-start", d("not_made")])
    ok = code == 0 and "0 of 70 constraints violated" in out and not os.path.exists(d("not_made")) and "--save-start" not in out
    case(ok, "the point is inside every constraint (--eval-y), and --eval-y writes none", f"exit {code}   expected 0, and no folder", out)

    code, out = start(problem, ["--out", d("hot"), "--hot-start", d("saved")])
    b1 = bounds(out)
    ok = (certified(code, out) and len(b0) == len(b1) == 1 and b1[0][0] <= b0[0][1] and b0[0][0] <= b1[0][1] and began(d("saved")) in out and outside(out) == [0]
          and len(centred(out)) == len(centred(out0)) == 1 and centred(out)[0] <= 2 < centred(out0)[0])
    case(ok, "--hot-start from it: the same optimum, certified, in fewer iterations",
         f"exit {code}; centring {centred(out)} against {centred(out0)}, {outside(out)} blocks outside; b.y {b1[0][0] if b1 else None}   expected 0, at most 2 iterations, none outside, bounds that overlap", out)
    a, b = (start(problem, ["--out", d("threads_" + t), "--hot-start", d("saved"), "--save-start", d("saved_" + t)], threads=t) for t in ("1", "4"))
    same = a[0] == b[0] == 0 and y_of("threads_1") is not None and y_of("threads_1") == y_of("threads_4") and point(d("saved_1")) is not None and point(d("saved_1")) == point(d("saved_4"))
    case(same, "one thread and four: the same y.txt and the same point", f"exits {a[0]}, {b[0]}; {'the same' if same else 'NOT the same'}", a[1] + b[1])

    # ---- points that cannot be used ----
    text = read_file(d("saved", "centred_y.txt")).decode().rstrip("\n").split("\n") if p else ["12 1"] + ["0"] * 12
    for name, lines, why in (("a named pipe", "pipe", "it is not a regular file"),
                             ("too few numbers", text[:3], "it holds 2 numbers after line 1, which announces 12"),
                             ("a number too many", text + ["0"], "line 14 holds a number after the 12 that line 1 announces"),
                             ("another count of variables", ["11 1"] + text[1:12], "it holds 11 numbers, and this problem has 12 variables"),
                             ("a line 1 of another kind", ["12"] + text[1:], 'its line 1 is not "<n> 1"'),
                             ("an empty file", [], 'its line 1 is not "<n> 1"'),
                             ("a word that is not a number", text[:12] + ["abc"], "line 13: 'abc' is not a number"),
                             ("nan", text[:12] + ["nan"], "line 13: 'nan' is not a number"),
                             ("inf", text[:1] + ["inf"] + text[2:], "line 2: 'inf' is not a number")):
        folder = d("bad_" + re.sub(r"\W+", "_", name))
        if lines == "pipe":
            os.makedirs(folder)
            os.mkfifo(os.path.join(folder, "centred_y.txt"))
        else:
            os.makedirs(folder)
            with open(os.path.join(folder, "centred_y.txt"), "w") as f:
                f.write("".join(ln + "\n" for ln in lines))
        code, out = start(problem, ["--hot-start", folder, "--out", d("fallback")])
        said = f"  --hot-start: {os.path.join(folder, 'centred_y.txt')} is not used ({why}): the run starts from scratch\n"
        same = here(out.replace(said, "", 1), "fallback") == here(out0, "plain") and y_of("fallback") == y0
        case(code == 0 and out.count(said) == 1 and same, "a point that cannot be used: " + name,
             f"exit {code}; {out.count(said)} line that says why; the rest {'the same' if same else 'NOT the same'}   expected 0, one line, and the run without --hot-start", out)
    for size in ("1e100", "-1e300", "1e100000"):
        folder = d("far_" + size)
        os.makedirs(folder)
        with open(os.path.join(folder, "centred_y.txt"), "w") as f:
            f.write("12 1\n" + (size + "\n") * 12)
        code, out = start(problem, ["--hot-start", folder, "--out", d("fallback")])
        again = len(re.findall(r"the centring from the point of --hot-start failed \(\S+ s\)\n(?:.*\n)??  --hot-start: no centring from that point: the run goes on from scratch\n", out))
        same = y_of("fallback") == y0 and centred(out) == centred(out0)
        case(certified(code, out) and again == 1 and same, f"a point with every number {size}: the centring starts again, from scratch",
             f"exit {code}; {again} line that says so; y.txt {'the same' if same else 'NOT the same'}   expected 0, one line, and the y.txt of the run without --hot-start", out)

    # ---- a folder that cannot be written ----
    with open(d("a_file"), "w") as f:
        f.write("x\n")
    places = [("below a regular file", d("a_file", "sub"), "--save-start: cannot make "), ("a regular file", d("a_file"), "is not a directory")]
    if os.geteuid() != 0:   # (the super-user writes in any folder)
        os.makedirs(d("closed"))
        os.chmod(d("closed"), 0o555)
        places.append(("closed", d("closed"), "--save-start: cannot write a new file in "))
    for name, folder, words in places:
        res = subprocess.run([SCONE, "--cone", problem, "--quiet", "--threads", "2", "--out", d("refused"), "--save-start", folder] + TEST_ARGS, capture_output=True)
        err, std = res.stderr.decode("utf-8", "replace"), res.stdout.decode("utf-8", "replace")
        ok = res.returncode == 5 and std == "" and err.count("\n") == 1 and err.startswith("--save-start: ") and words in err
        case(ok, "a folder of --save-start that cannot be written: " + name, f"exit {res.returncode}; standard error {err.strip()!r}; "
             f"{len(std)} characters on the standard output   expected 5, one line, nothing read", err + std)
    if os.path.isdir(d("closed")):
        os.chmod(d("closed"), 0o755)
    os.makedirs(d("taken", "centred_y.txt"))   # (a folder in the place of the file: the point cannot be moved there)
    code, out = start(problem, ["--save-start", d("taken"), "--out", d("not_written")])
    ok = certified(code, out) and f"  --save-start: {d('taken', 'centred_y.txt')} could not be written\n" in out and "--save-start: wrote" not in without_path(out) and os.listdir(d("taken")) == ["centred_y.txt"] and y_of("not_written") == y0
    case(ok, "a point that cannot be written at its place: one line, the run goes on, nothing is left behind", f"exit {code}; in the folder {os.listdir(d('taken'))}   expected 0, the line, and the y.txt of the run without it", out)

    # ---- the point of another problem ----
    # y1 + y2 on the unit disc, sqrt 2 at y1 = y2 = 0.707; then with a row more, which the centred point near zero violates
    head2 = "scone-cone-problem 3\nn 2\nobjective 0 "
    disc = head2 + "1 1\nD 1 0 0 1 0 0 1\n"
    code, out = start(write("hot_disc.cone", disc), ["--save-start", d("disc")])
    case(certified(code, out) and point(d("disc")) is not None, "the unit disc, its centred point", f"exit {code}", out)
    for name, rows, exact, count in (("y1 >= 1/2, which leaves the optimum", "L -0.5 1 0\n", S2, 1),
                                     ("y1 >= 0.9, which moves it", "L -0.9 1 0\n", 0.9 + math.sqrt(0.19), 1),
                                     ("0.7 <= y1 <= 0.71, a thin slab", "L -0.7 1 0\nL 0.71 -1 0\n", S2, 1),
                                     ("y1 >= 1/2 with every number at 1e50", "L -0.5e50 1e50 0\n", S2, 1),
                                     ("y1 >= 0.9 and y2 >= 0.9, which leave no point", "L -0.9 1 0\nL -0.9 0 1\n", None, 2)):
        path = write("hot_disc_and_%s.cone" % re.sub(r"\W+", "_", name), disc + rows)
        cold, (code, out) = start(path), start(path, ["--hot-start", d("disc")])
        ok = (certified(code, out) and around(out, exact) and outside(out) == [count]) if exact is not None else (code == cold[0] != 0 and "optimal, certified" not in out and began(d("disc")) in out)
        case(ok, "the point of the unit disc, then " + name, f"exit {code}; centring {centred(out)} (from scratch {centred(cold[1])}); {outside(out)} outside   "
             f"expected {'%d block outside, and the optimum %.14g' % (count, exact) if exact is not None else 'no solution, as from scratch (exit %d)' % cold[0]}", out)

    # ---- rows of very different sizes, with and without their weights ----
    for name, body, exact in (("a unitarity record and y2 <= 1/2 at 1e100", head2 + "1 0\nU 1 0 0 1\nL 0.5e100 0 -1e100\n", math.sqrt(0.75)),
                              ("three discs, the third at 1e40", SCALES_THREE_DISCS % (40, 40), SCALES_THREE_DISCS_OPTIMUM)):
        path, tag = write("hot_%s.cone" % re.sub(r"\W+", "_", name), body), re.sub(r"\W+", "_", name)
        on, off = d(tag + "_on"), d(tag + "_off")
        runs = [start(path, ["--save-start", on]), start(path, ["--hot-start", on]), start(path, WEIGHTS_OFF + ["--hot-start", on, "--save-start", off]), start(path, ["--hot-start", off])]
        ok = all(certified(*r) and around(r[1], exact) for r in runs) and all(outside(r[1])[:1] == [0] and centred(r[1])[-1] <= 2 for r in (runs[1], runs[3]))
        case(ok, name + ": the point with the weights on, then off, then on",
             f"exits {[r[0] for r in runs]}; centring {[centred(r[1]) for r in runs]}   expected the optimum {exact:.14g} four times, and at most 2 iterations with the weights", runs[1][1] + runs[2][1] + runs[3][1])

    # ---- equalities ----
    # y1 + y3 on the unit disc of (y1, y2) with y3 = y2 and y2 = 0.6; the point has the three unknowns and satisfies them
    path = write("hot_equalities.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 1 0 0\nE 0 0 1 -1\nE -0.6 0 1 0\n")
    a = start(path, ["--save-start", d("equalities")])
    p = point(d("equalities"))
    b = start(path, ["--hot-start", d("equalities")])
    tiny = Fraction(1, 10 ** 60)
    ok = (certified(*a) and certified(*b) and p is not None and len(p) == 3 and abs(p[1] - p[2]) <= tiny and abs(p[1] - Fraction(3, 5)) <= tiny and p[0] ** 2 + p[1] ** 2 < 1
          and around(b[1], 1.4) and outside(b[1]) == [0] and centred(b[1])[0] <= 2)
    case(ok, "a cone file with equalities: the point holds the unknowns that they fix", f"exits {a[0]}, {b[0]}; the point {[float(v) for v in p] if p else None}; centring {centred(a[1])}, then {centred(b[1])}   "
         "expected (y1, 0.6, 0.6), and the optimum 1.4 from it", a[1] + b[1])
    # y1 + y2 on the unit disc of a matrix file with y2 = 0.6 as two opposite blocks
    path = write("hot_equalities.json", matrix_file(["1", "1", "0"], [DISC_BLOCK, [[("0", "1", "-0.6")]], [[("0", "-1", "0.6")]]]))
    a = start(path, ["--save-start", d("opposite")])
    p = point(d("opposite"))
    b = start(path, ["--hot-start", d("opposite")])
    ok = certified(*a) and certified(*b) and p is not None and len(p) == 2 and abs(p[1] - Fraction(3, 5)) <= tiny and p[0] ** 2 + p[1] ** 2 < 1 and around(b[1], 1.4) and outside(b[1]) == [0] and centred(b[1])[0] <= 2
    case(ok, "a matrix file with two opposite blocks: the point holds the unknown that they fix",
         f"exits {a[0]}, {b[0]}; the point {[float(v) for v in p] if p else None}; centring {centred(a[1])}, then {centred(b[1])}   expected (y1, 0.6), and the optimum 1.4 from it", a[1] + b[1])

    # ---- several objectives, and one folder for both options ----
    path = os.path.join(OUT, "hot_disc.cone")
    objs = ["--objectives", write("hot_objectives.txt", CONE_LIST + "a: 0 1 1\nb: 0 0 1\nc: 0 -1 0\n")]
    first, second = start(path, objs + ["--hot-start", d("three"), "--save-start", d("three")]), start(path, objs + ["--hot-start", d("three"), "--save-start", d("three")])
    ok = (first[0] == second[0] == 0 and "path_points.bin is not used (it cannot be opened): the run starts from scratch" in first[1] and began(d("three")) in second[1] and "is not used" not in second[1]
          and all(r[1].count(wrote(d("three"))) == 1 for r in (first, second)) and outside(second[1]) == [0]
          and all(around(r[1], exact, i) for r in (first, second) for i, exact in enumerate((S2, 1.0, 1.0))))
    case(ok, "three objectives, twice, with one folder for both options", f"exits {first[0]}, {second[0]}; {len(bounds(second[1]))} bounds   "
         "expected the first run from scratch, the second from the point of the first, and sqrt 2, 1, 1 in both", first[1] + second[1])

    # a list whose first objective is constant: there is nothing to centre on, and the point is that of the second
    code, out = start(path, ["--objectives", write("hot_objectives_constant_first.txt", CONE_LIST + "a: 3 0 0\nb: 0 1 1\n"), "--save-start", d("later")])
    said = "  --save-start: wrote " + d("later", "centred_y.txt") + " (the centred point of objective 2, the first that depends on y)\n"
    case(code == 0 and out.count(said) == 1 and "--save-start: nothing" not in out and point(d("later")) == point(d("disc")), "a first objective without a centred point: the line names the one whose point it is",
         f"exit {code}; {out.count(said)} line   expected 0, one line that names objective 2, and the point of that objective alone", out)

    # ---- runs that are followed by a second one ----
    # a matrix file whose run is followed by a second (the group "second attempt", with --metric unitarity), and one whose
    # run with the weights is centred, ends without a certificate and is made again without them, again without one
    for name, file, opts, want in (("--metric unitarity, solved by the second", "bounding_seed1_K6.json", UNITARITY, 0), ("the run without weights behind one with them", "norm_dropped_K240_S245.json", [], 1)):
        path, folder, given = os.path.join(REPRO, file), d("second_%d" % want), d("second_given_%d" % want)
        plain = start(path, opts + ["--out", d("second_plain")])
        a = start(path, opts + ["--save-start", folder, "--out", d("second_save")])
        same = y_of("second_save") == y_of("second_plain")
        parts = reports_of(a[1])
        if want:
            ok = [plain[0], a[0]] == [1, 1] and same and len(parts) == 2 and all(NOTHING + folder + " stays as it is\n" in q and "--save-start: wrote" not in q for q in parts) and not os.listdir(folder)
            case(ok, "a second run: " + name + ", neither certified", f"exits {plain[0]}, {a[0]}; {len(parts)} reports; in the folder {os.listdir(folder)}   expected 1, 1, two reports that say that nothing was written, and an empty folder", a[1])
            continue
        # b starts from the point of a; c from the same point, in the folder that it writes as well: both its runs start there
        b = start(path, opts + ["--hot-start", folder])
        shutil.copytree(folder, given)
        c = start(path, opts + ["--hot-start", given, "--save-start", given])
        qb, qc = reports_of(b[1]), reports_of(c[1])
        ok = ([r[0] for r in (plain, a, b, c)] == [0] * 4 and same and len(parts) == len(qb) == len(qc) == 2 and wrote(folder) not in parts[0] and wrote(folder) in parts[1]
              and all(began(folder) in q for q in qb) and all(began(given) in q for q in qc) and wrote(given) not in qc[0] and wrote(given) in qc[1]
              and centred(b[1]) == centred(c[1]) != [] and all(certified(0, q[-1]) for q in (parts, qb, qc)))
        case(ok, "a second run: " + name, f"exits {[r[0] for r in (plain, a, b, c)]}; {[len(q) for q in (parts, qb, qc)]} reports; centring {[centred(r[1]) for r in (plain, a, b, c)]}   "
             "expected 0 each time, two reports, the point written by the second alone, and with one folder both runs from the point that was there before", a[1] + b[1] + c[1])

    # ---- a run that is not certified ----
    # (the feasible set is one point: the centring stops, whatever the arithmetic, since there is no interior)
    path = write("hot_no_centred_point.cone", head2 + "1 1\nL 0 1 0\nL 0 0 1\nL 0 -1 -1\n")
    plain = start(path)
    a = start(path, ["--save-start", d("none")])
    said = NOTHING + d("none") + " stays as it is\n"
    ok = plain[0] == a[0] == 1 and not centred(a[1]) and a[1].count(said) == len(re.findall(r"(?m)^scone \S+: ", a[1])) >= 1 and os.listdir(d("none")) == []
    case(ok, "a run that is not certified: --save-start says that nothing is written", f"exits {plain[0]}, {a[0]}; {a[1].count(said)} lines   expected the exit status of the run without it, and the line in every report", a[1])
    with open(d("none", "centred_y.txt"), "w") as f:
        f.write("2 1\n0.25\n0.5\n")
    b = start(path, ["--save-start", d("none")])
    ok = b[0] == a[0] and point(d("none")) == [Fraction(1, 4), Fraction(1, 2)] and said in b[1]
    case(ok, "the same with a point already there: it stays", f"exit {b[0]}", b[1])
    # --no-center: the point given is not used; what is written is a point of the path, and it is inside every constraint
    c = start(problem, ["--no-center", "--hot-start", d("saved"), "--save-start", d("none_2"), "--out", d("no_center")])
    e = start(problem, ["--no-center", "--out", d("no_center_plain")])
    f = start(problem, ["--eval-y", d("none_2", "centred_y.txt")])
    ok = (c[0] == e[0] == 0 and "  --hot-start: not used under --no-center\n" in c[1]
          and " (a point of the path, inside every constraint: this run needed no centring)\n" in c[1] and y_of("no_center") == y_of("no_center_plain")
          and f[0] == 0 and "0 of 70 constraints violated" in f[1])
    case(ok, "--no-center: the point that is given has no effect, and a point of the path is written", f"exits {c[0]}, {e[0]}, {f[0]}", c[1] + f[1])
    return failed, total


# ---- the hot start: the file path_points.bin of --save-start, and --hot-start ---------------------------------------
def block_print(data):
    """BlockPrint of src/pmp.hpp, two numbers of 64 bits, written here from its description: the body of MurmurHash3 x64 128
    with two seeds"""
    M = (1 << 64) - 1
    rot = lambda v, k: ((v << k) | (v >> (64 - k))) & M
    c1, c2 = 0x87c37b91114253d5, 0x4cf5ad432745937f
    h1, h2, n = 0x9e3779b97f4a7c15, 0xd1b54a32d192ed03, len(data)
    data += b"\0" * (-n % 16)
    for a, b in struct.iter_unpack("<QQ", data):
        h1 = (rot(h1 ^ (rot(a * c1 & M, 31) * c2 & M), 27) + h2) * 5 + 0x52dce729 & M
        h2 = (rot(h2 ^ (rot(b * c2 & M, 33) * c1 & M), 31) + h1) * 5 + 0x38495ab5 & M

    def mix(k):
        k = (k ^ k >> 33) * 0xff51afd7ed558ccd & M
        k = (k ^ k >> 33) * 0xc4ceb9fe1a85ec53 & M
        return k ^ k >> 33
    h1, h2 = h1 ^ n, h2 ^ n
    h1 = h1 + h2 & M
    h2 = h2 + h1 & M
    h1, h2 = mix(h1), mix(h2)
    h1 = h1 + h2 & M
    return h1, h2 + h1 & M


class PathFile:
    """path_points.bin (src/path_file.hpp) read and written without a line of the solver"""
    def __init__(self, path):
        data = read_file(path)
        cut = data.index(b"\nbinary\n") + 8
        lines = data[:cut].decode().split("\n")
        self.first = lines[0]
        a = lines[1].split()
        self.nvars, self.nblk, self.nnum, count, self.gap = int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4]
        self.work, self.steps = lines[2].split()[::2], [int(v) for v in lines[2].split()[1::2]]
        self.points, at = [], 3   # each: [mu, step, y as text, x as doubles, s as doubles or None]
        for _ in range(count):
            mu, step, own = lines[at].split()
            self.points.append([mu, int(step), lines[at + 1:at + 1 + self.nvars], None, [] if own == "1" else None])
            at += 1 + self.nvars
        self.words = lines[at]
        self.mark = data[cut:cut + 8]
        cut += 8
        self.prints = [struct.unpack_from("<QQ", data, cut + 16 * j) for j in range(self.nblk)]
        cut += 16 * self.nblk
        self.sizes = list(struct.unpack_from("<%di" % self.nblk, data, cut))
        cut += 4 * self.nblk
        for q in self.points:
            q[3] = list(struct.unpack_from("<%dd" % (2 * self.nnum), data, cut))
            cut += 16 * self.nnum
            if q[4] is not None:
                q[4] = list(struct.unpack_from("<%dd" % (2 * self.nnum), data, cut))
                cut += 16 * self.nnum
        self.sum = struct.unpack_from("<QQ", data, cut)
        self.whole = cut + 16 == len(data)
        self.right = self.sum == block_print(self.parts()[1])

    def parts(self):
        head = "%s\n%d %d %d %d %s\n%s\n" % (self.first, self.nvars, self.nblk, self.nnum, len(self.points), self.gap, " ".join("%s %d" % v for v in zip(self.work, self.steps)))
        head += "".join("%s %d %d\n%s\n" % (q[0], q[1], q[4] is not None, "\n".join(q[2])) for q in self.points) + "binary\n"
        parts = [head.encode(), self.mark, b"".join(struct.pack("<QQ", *v) for v in self.prints), struct.pack("<%di" % self.nblk, *self.sizes)]
        parts += [struct.pack("<%dd" % (2 * self.nnum), *v) for q in self.points for v in q[3:5] if v is not None]
        return parts, b"".join(struct.pack("<QQ", *block_print(v)) for v in parts)

    def write(self, path):
        parts, sums = self.parts()
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as f:
            f.write(b"".join(parts) + struct.pack("<QQ", *block_print(sums)))


def hot_start():
    """--save-start writes iterates of the path of the first objective, once it is certified; --hot-start follows the path of a
    similar file from a late one of them, with the multipliers and slacks that it had; constraints that are new to the file may
    be violated there.

    What must hold: the optimum is that of a run from scratch, certified; and where the run finds no start, or leaves the
    path from it, everything that it writes is what the same command line without --hot-start writes."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "hot start: " + name, what, out)
        total += 1

    work = os.path.join(OUT, "hot_start")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    d = lambda *names: os.path.join(work, *names)

    def start(path, *opts, threads="2"):
        """exit status, everything that was printed"""
        cmd = [SCONE, "--pmp" if path.endswith(".json") else "--cone", path, "--quiet", "--threads", threads] + TEST_ARGS + list(opts)
        res = subprocess.run(cmd, capture_output=True)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    centred = lambda out: [int(v) for v in re.findall(r"centred on the path at mu = \S+ in (\d+) Newton iterations", out)]
    steps = lambda out: [int(v) for v in re.findall(r"after (\d+) iterations; stage time", out)]
    taken = lambda out: [int(v) for v in re.findall(r"--hot-start: the path is taken up at iterate (\d+) of", out)]
    LEFT = "the run goes on from scratch"
    UNUSED = "the run starts from scratch"
    certified = lambda code, out: code == 0 and out.rstrip().endswith("verdict: optimal, certified")
    # what a run writes, without its times
    TIMED = {"out.txt": rb"(?m)^Solver runtime .*$", "iterations.json": rb'"(?:total_time|iter_time)": ?"?[^,"}]*'}

    def written(folder):
        got = {}
        for base, _, names in os.walk(folder):
            for name in names:
                got[os.path.relpath(os.path.join(base, name), folder)] = re.sub(TIMED.get(name, rb"(?!)"), b"T", read_file(os.path.join(base, name)))
        return got

    def bounds(out):
        value = lambda text: [Decimal(v) for v in re.findall(re.escape(text) + r"\s+=\s+(-?\d\S*)", out)]
        return list(zip(value("bound: b.y"), value("upper bound on the optimum")))

    def meet(a, b):
        """the certified intervals of two runs, objective by objective, have a point in common"""
        p, q = bounds(a), bounds(b)
        return len(p) == len(q) > 0 and all(u[0] <= v[1] and v[0] <= u[1] for u, v in zip(p, q))

    def and_without(name, path, folder, *opts, threads="2"):
        """the run with --hot-start, that without it, and whether the first left the path and they write the same"""
        for kind in ("h", "w"):
            shutil.rmtree(d(name + "_" + kind), ignore_errors=True)
        place = "--outDir" if path.endswith(".json") else "--out"
        a = start(path, place, d(name + "_h"), "--hot-start", folder, *opts, threads=threads)
        b = start(path, place, d(name + "_w"), *opts, threads=threads)
        return a, b, a[0] == b[0] and written(d(name + "_h")) == written(d(name + "_w")) != {} and a[1].count(LEFT) + a[1].count(UNUSED) >= 1

    # ---- the file ----
    problem = write("hot_path_benchmark_like.cone", scales_benchmark_like())
    points_file = lambda folder: os.path.join(folder, "path_points.bin")
    plain = start(problem, "--out", d("plain"))
    saved = start(problem, "--out", d("save"), "--save-start", d("saved"))
    p = PathFile(points_file(d("saved"))) if os.path.isfile(points_file(d("saved"))) else None
    mus = [float(q[0]) for q in p.points] if p else []
    ok = (certified(*plain) and certified(*saved) and p is not None and p.whole and p.right and p.first == "scone path 1" and p.words == "binary" and p.mark == struct.pack("<d", 1.0)
          and (p.nvars, p.nblk, len(p.steps), float(p.gap)) == (12, 70, len(steps(saved[1])), 1e-12) and p.steps == steps(saved[1]) and p.work == ["dd", "mp192/dd"][:len(p.steps)] and sum(s * (s + 1) // 2 for s in p.sizes) == p.nnum
          and len(mus) >= 5 and all(a >= 2 * b * 0.999999 for a, b in zip(mus, mus[1:])) and p.points[0][1] == 0 and all(a[1] < b[1] for a, b in zip(p.points, p.points[1:]))
          and p.points[-1][1] <= p.steps[0] and saved[1].count("  --save-start: wrote %s (%d iterates of the path of the first objective)\n" % (points_file(d("saved")), len(mus))) == 1)
    case(ok, "--save-start writes iterates of the path, each with half the x.s of the one before it or less",
         f"exit {saved[0]}; {len(mus)} iterates, x.s/D from {mus[0] if mus else None} to {mus[-1] if mus else None}, steps {p.steps if p else None}", saved[1])
    # its blocks are named by their text: the records of the file, whose prints are computed here, each once
    texts = [ln + "\n" for ln in scales_benchmark_like().split("\n")[3:] if ln]
    ours = {block_print(v.encode()) for v in texts} | {block_print(v.rstrip("\n").encode()) for v in texts}
    case(p is not None and set(p.prints) <= ours and len(set(p.prints)) == 70, "the blocks are named by the print of their lines", f"{len(set(p.prints) & ours) if p else 0} of 70 known   expected all")
    if p is None:
        return failed, total

    # ---- the same file again ----
    def inside(name, out):
        """the run named its centred_y.txt for what it is, a point of its path or its solution, and no constraint is violated there"""
        path = d(name, "centred_y.txt")
        said = re.findall(r"(?m)^  --save-start: wrote %s \((a point of the path, inside every constraint|the solution of this run, which satisfies every constraint)\)$" % re.escape(path), out)
        value = start(problem, "--eval-y", path)
        return len(said) == 1 and value[0] == 0 and "0 of 70 constraints violated" in value[1]
    code, out = start(problem, "--out", d("again"), "--hot-start", d("saved"), "--save-start", d("again_saved"))
    q = PathFile(points_file(d("again_saved"))) if os.path.isfile(points_file(d("again_saved"))) else None
    ok = (certified(code, out) and meet(out, plain[1]) and not centred(out) and taken(out) == [len(p.points)] and len(steps(out)) == 1 and steps(out)[0] <= 3 and LEFT not in out
          and q is not None and q.whole and q.right and q.prints == p.prints and q.points[:len(p.points)] == p.points
          and q.steps[0] == p.points[-1][1] + steps(out)[0] and inside("again_saved", out))
    case(ok, "the same file: from the last iterate, no centring, and the path is handed on, with a point of this run",
         f"exit {code}; from iterate {taken(out)} of {len(p.points)}, {steps(out)} steps (from scratch {centred(plain[1])} + {steps(plain[1])})", out)
    code, out = start(problem, "--hot-start", d("again_saved"), "--save-start", d("again_saved"))
    case(certified(code, out) and meet(out, plain[1]) and out.count("--save-start: wrote") == 2 and not centred(out) and inside("again_saved", out), "the same with one folder for both options",
         f"exit {code}; {out.count('--save-start: wrote')} lines that something was written   expected that of the path and that of a point inside every constraint", out)

    # a strip thinner than what the arithmetic of the path resolves of the slacks: the point that is written is inside all the same
    seen = []
    for k in (13, 15, 20):
        thin = write("hot_path_thin%d.cone" % k, "scone-cone-problem 3\nn 2\nobjective 0 0 1\nD 1 0 0 1 0 0 1\nL -0.9 1 0\nL 0.9%s1 -1 0\n" % ("0" * (k - 2)))
        a = start(thin, "--save-start", d("thin%d" % k))
        b = start(thin, "--eval-y", d("thin%d" % k, "centred_y.txt"))
        seen.append((certified(*a), b[0], "0 of 3 constraints violated" in b[1]))
    case(all(v == (True, 0, True) for v in seen), "strips of 1e-13, 1e-15 and 1e-20: the point of the folder is inside every constraint", f"{seen}")

    # ---- one thread and four ----
    lines = scales_benchmark_like().rstrip("\n").split("\n")
    y_last = [Decimal(v) for v in p.points[-1][2]]
    y_mid = [Decimal(v) for v in p.points[len(p.points) // 2][2]]
    # a row that holds at the iterate in the middle of the path with a tenth of its change to the end left, and not at the end
    a = [v - w for v, w in zip(y_mid, y_last)]
    dot = lambda u, v: sum(x * y for x, y in zip(u, v))
    cut = Decimal("0.9") * dot(a, y_mid) + Decimal("0.1") * dot(a, y_last)
    row = "L %s %s" % (-cut, " ".join(map(str, a)))
    more = write("hot_path_one_row_more.cone", "\n".join(lines[:3] + [row] + lines[3:]) + "\n")
    cold = start(more)
    runs = [start(more, "--out", d("t" + k), "--hot-start", d("saved"), "--save-start", d("saved_t" + k), threads=k) for k in ("1", "4")]
    # (the last digits of the upper bound, some 230 digits in, depend on the number of threads in every run: they are rounded outwards)
    upper = lambda files: {k: re.sub(rb"(?m)^(?:primalObjective|dualityGap) .*$", b"", v) for k, v in files.items()}
    same = upper(written(d("t1"))) == upper(written(d("t4"))) != {} and written(d("saved_t1")) == written(d("saved_t4")) != {}
    out = runs[0][1]
    ok = (all(certified(*r) and meet(r[1], cold[1]) and LEFT not in r[1] and not centred(r[1]) for r in runs) and same and 1 < taken(out)[0] < len(p.points)
          and "; 70 of the 71 blocks of this\n    file are among them\n" in out)
    case(ok, "a row more, in front, which the end of the path violates: an iterate before it; one thread and four, bit for bit",
         f"exits {[r[0] for r in runs]}; from iterate {taken(out)} of {len(p.points)}, {steps(out)} steps (from scratch {centred(cold[1])} + {steps(cold[1])}); {'the same' if same else 'NOT the same'}", out)

    # ---- files that cannot be used ----
    data = read_file(points_file(d("saved")))
    at = data.index(b"\nbinary\n") + 8
    changed = lambda i, c: data[:i] + bytes([data[i] ^ c]) + data[i + 1:]
    kinds = [("no file", None, "it cannot be opened"), ("a named pipe", "pipe", "it is not a regular file"), ("empty", b"", "it is not a file of --save-start that this version reads"),
             ("another first line", b"scone path 2" + data[12:], "it is not a file of --save-start that this version reads"),
             ("a point in its place", read_file(d("saved", "centred_y.txt")), "it is not a file of --save-start that this version reads")]
    kinds += [("cut after %d bytes of %d" % (k, len(data)), data[:k], "it is not") for k in (5, 14, 40, at // 2, at - 3, at, at + 9, at + 8 + 16 * 70 + 100, len(data) - 1)]
    kinds += [("a byte more", data + b"\0", "it is not complete")]
    kinds += [("a byte changed at %d of %d" % (k, len(data)), changed(k, 1), "it was written by a machine with another order of bytes" if k < at + 8 else "it is") for k in (at + 3, at + 8 + 5, at + 8 + 16 * 70 + 1, at + 5000, len(data) - 3)]
    k = data.index(b"\n", data.index(b"\n", data.index(b"\n") + 1) + 1) + 30   # a digit of the first iterate
    kinds += [("a digit of an iterate changed", changed(data.index(b"5", k), 1), "it is damaged")]
    # numbers that no run writes, under a right print of the whole
    def forged(change):
        q = PathFile(points_file(d("saved")))
        change(q)
        parts, sums = q.parts()
        return b"".join(parts) + struct.pack("<QQ", *block_print(sums))

    def first_block(size):
        def change(q):
            q.sizes[0] = size
        return change

    def counts(steps, step):
        def change(q):
            q.steps = [steps] * len(q.steps)
            q.points[-1][1] = step
        return change
    old = "it is not a file of --save-start that this version reads"
    kinds += [("a block of size %d" % k, forged(first_block(k)), "it is damaged") for k in (0, -1, 46341, 100000, 2 ** 31 - 1)]
    second_line = b"%s %d 0\n" % (p.points[-1][0].encode(), p.points[-1][1])
    kinds += [("a 2 where 0 or 1 says whether slacks are kept", data.replace(second_line, second_line[:-2] + b"2\n", 1), "it is damaged"),
              ("a 1 there, without the slacks", data.replace(second_line, second_line[:-2] + b"1\n", 1), "it is not complete")]
    kinds += [("2^63 - 1 iterations in every entry", forged(counts(2 ** 63 - 1, 3)), old), ("an iterate after 2^63 - 1 iterations", forged(counts(48, 2 ** 63 - 1)), "it is damaged"),
              ("an entry of --work without its iterations", data.replace(b" %d\n" % p.steps[-1], b"\n", 1), old)]
    for name, content, why in kinds:
        folder = d("bad_" + re.sub(r"\W+", "_", name))
        os.makedirs(folder)
        if content is not None:   # (the point beside it is not looked at)
            shutil.copy(d("saved", "centred_y.txt"), folder)
        if content == "pipe":
            os.mkfifo(points_file(folder))   # (opening it as a file is opened would wait for ever)
        elif content is not None:
            with open(points_file(folder), "wb") as f:
                f.write(content)
        shutil.rmtree(d("fallback"), ignore_errors=True)
        code, out = start(problem, "--out", d("fallback"), "--hot-start", folder)
        said = re.findall(r"  --hot-start: %s is not used \((.*)\): the run starts from scratch\n" % re.escape(points_file(folder)), out)
        same = written(d("fallback")) == written(d("plain")) and steps(out) == steps(plain[1])
        case(code == 0 and len(said) == 1 and said[0].startswith(why) and same, "a file that cannot be used: " + name,
             f"exit {code}; {said}; the result {'the same' if same else 'NOT the same'} as without the option", out)
    os.makedirs(d("taken", "path_points.bin"))
    code, out = start(problem, "--save-start", d("taken"), "--out", d("not_written"))
    ok = certified(code, out) and f"  --save-start: {points_file(d('taken'))} could not be written\n" in out and sorted(os.listdir(d("taken"))) == ["centred_y.txt", "path_points.bin"]
    case(ok, "a file that cannot be written at its place: one line, the run is the same, nothing is left behind", f"exit {code}; in the folder {os.listdir(d('taken'))}", out)

    # ---- paths of other problems ----
    disc = "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n"
    code, out = start(write("hot_path_disc.cone", disc), "--save-start", d("disc"))
    case(certified(code, out) and os.path.isfile(points_file(d("disc"))), "the unit disc, its path", f"exit {code}", out)
    for name, path, folder, why in (("another count of variables", problem, d("disc"), "it is a path in 2 variables, and this problem has 12"),
                                    ("no block in common", write("hot_path_other_disc.cone", disc.replace("D 1 ", "D 2 ")), d("disc"), "no block of this file was in the file of that run")):
        a, b, same = and_without("other", path, folder)
        case(certified(*a) and same and f"is not used ({why}): {UNUSED}\n" in a[1], "the path of another problem: " + name, f"exit {a[0]}; {'the same' if same else 'NOT the same'} as without the option", a[1])
    # y1 + y2 on the unit disc, sqrt 2 at y1 = y2; rows are added to it, and taken away again.  A row that the end of the path
    # violates: the start is an iterate before the end, at which the row may be violated all the same
    for name, rows, exact, whence in (("y1 >= 1/2, which leaves the optimum", "L -0.5 1 0\n", S2, "last"), ("y1 >= 0.70, close to it", "L -0.7 1 0\n", S2, "last"),
                                      ("y1 <= 0.707, which cuts off the end", "L 0.707 -1 0\n", 0.707 + math.sqrt(1 - 0.707 ** 2), "before"),
                                      ("y1 <= 0.6, which moves the optimum", "L 0.6 -1 0\n", 1.4, "before"),
                                      ("y1 <= -1/2, which no iterate satisfies", "L -0.5 -1 0\n", -0.5 + math.sqrt(0.75), "any"),
                                      ("y1 >= 1/2 with every number at 1e50", "L -0.5e50 1e50 0\n", S2, "last"),
                                      ("y1 >= 0.9 and y2 >= 0.9, which leave no point", "L -0.9 1 0\nL -0.9 0 1\n", None, "any")):
        path = write("hot_path_disc_and_%s.cone" % re.sub(r"\W+", "_", name), disc + rows)
        a, b, same = and_without("rows", path, d("disc"))
        count = len(PathFile(points_file(d("disc"))).points)
        good = whence == "any" or (taken(a[1]) == [count] and LEFT not in a[1] if whence == "last" else taken(a[1])[:1] < [count] and taken(a[1]) and LEFT not in a[1] if whence == "before" else same)
        value = bounds(a[1])
        tol = Decimal(1e-12)
        ok = good and (a[0] == b[0] == 3 if exact is None else certified(*a) and value[0][0] <= Decimal(exact) + tol and value[0][1] >= Decimal(exact) - tol and value[0][1] - value[0][0] < Decimal(1e-9))
        case(ok, "the unit disc, then " + name, f"exit {a[0]}; from iterate {taken(a[1])} of {count}, {centred(a[1])} + {steps(a[1])} steps (with --hot-start {centred(b[1])} + {steps(b[1])}); "
             f"b.y {value[0][0] if value else None}, expected {exact}", a[1])
    path = write("hot_path_two_rows.cone", disc + "L 0.6 -1 0\nL 5 -1 0\n")
    start(path, "--save-start", d("two_rows"))
    for name, text, exact in (("a row that did not matter", disc + "L 0.6 -1 0\n", 1.4), ("the row on which the optimum was", disc + "L 5 -1 0\n", S2),
                              ("both, and the records in another order", disc, S2)):
        code, out = start(write("hot_path_rows_gone.cone", text), "--hot-start", d("two_rows"))
        value = bounds(out)
        case(certified(code, out) and abs(value[0][0] - Decimal(exact)) < Decimal(1e-11), "taken away again: " + name, f"exit {code}; tried from {taken(out)}, {centred(out)} + {steps(out)} steps; b.y {value[0][0]}", out)
    # equal records: the first goes with the first, and one that is there more often is new
    twice = disc + "L 0.6 -1 0\n" * 2
    start(write("hot_path_twice.cone", twice), "--save-start", d("twice"))
    code, out = start(write("hot_path_four_times.cone", twice + "L 0.6 -1 0\n" * 2), "--hot-start", d("twice"))
    known = re.search(r"whose file had (\d+) blocks; (\d+) of the (\d+) blocks of this\n    file", out)
    case(certified(code, out) and abs(bounds(out)[0][0] - Decimal("1.4")) < Decimal(1e-11) and known is not None and known.group(1) == known.group(2) and LEFT not in out,
         "a record that stands twice, then four times", f"exit {code}; {known.groups() if known else None}; {steps(out)} steps", out)

    # ---- another objective ----
    same_rows = lambda objective: "\n".join(lines[:2] + ["objective 0 " + " ".join(objective)] + lines[3:]) + "\n"
    v = lines[2].split()[2:]
    for name, w, whence in (("twice as large", [str(2 * Decimal(x)) for x in v], "shorter"), ("the constant alone", None, "last"),
                            ("changed by 1e-10 in one number", [str(Decimal(v[0]) + Decimal("1e-10"))] + v[1:], "shorter"), ("changed by 1e-4 in one number", [str(Decimal(v[0]) + Decimal("1e-4"))] + v[1:], "any"),
                            ("another one", [str(-Decimal(x)) for x in v], "any")):
        text = same_rows(w) if w else "\n".join(lines[:2] + ["objective 7.25 " + " ".join(v)] + lines[3:]) + "\n"
        path = write("hot_path_objective.cone", text)
        cold = start(path)
        a, b, same = and_without("objective", path, d("saved"))
        ok = certified(*cold) and certified(*a) and meet(a[1], cold[1]) and (same and whence == "any" if LEFT in a[1] else whence == "any" or not centred(a[1]) and 2 * sum(steps(a[1])) < steps(cold[1])[0])
        ok = ok and (whence != "last" or taken(a[1]) == [len(p.points)] and steps(a[1]) == [0])
        case(ok, "another objective: " + name, f"exits {cold[0]}, {a[0]}; tried from {taken(a[1])} of {len(p.points)}, {centred(a[1])} + {steps(a[1])} steps (from scratch {centred(cold[1])} + {steps(cold[1])})"
             f"{', then as without the option' if LEFT in a[1] else ''}", a[1])

    # ---- a start that is refused, a path that is left: the run is that with --hot-start ----
    def altered(name, change):
        q = PathFile(points_file(d("saved")))
        change(q)
        q.write(points_file(d(name)))
        shutil.copy(d("saved", "centred_y.txt"), d(name))
        return d(name)

    def scaled(f):
        def change(q):
            for u in q.points:
                u[3] = [f(i // 2) * v for i, v in enumerate(u[3])]
        return change

    def both(f):
        """multipliers f times as large, and x.s/D with them: the two agree, and the equation of the multipliers does not hold"""
        def change(q):
            scaled(lambda i: f)(q)
            for u in q.points:
                u[0] = repr(f * float(u[0]))
        return change

    def one_entry_less(q):
        q.points, q.steps = q.points[:1], q.steps[:1]
    for name, change, options, words in (
            ("every multiplier ten times too large", scaled(lambda i: 10.0), (), "no iterate of the earlier run is taken for a start"),
            ("multipliers of the wrong blocks", scaled(lambda i: 1.0 + (i % 7)), (), "no iterate of the earlier run is taken for a start"),
            ("multipliers and x.s/D a hundred times too small", both(0.01), (), "no iterate of the earlier run is taken for a start"),
            ("negative multipliers", scaled(lambda i: -1.0), (), "no iterate of the earlier run is taken for a start"),
            ("multipliers that are no numbers", scaled(lambda i: float("nan")), (), "no iterate of the earlier run is taken for a start"),
            ("a gap that one entry of --work does not reach", one_entry_less, ("--gap", "1e-40"), "the path from that iterate")):
        folder = altered("altered_" + re.sub(r"\W+", "_", name), change)
        a, b, same = and_without("altered", problem, folder, *options)
        ok = certified(*a) and certified(*b) and same and a[1].count(LEFT) == 1 and words in a[1]
        case(ok, "left: " + name, f"exits {a[0]}, {b[0]}; tried from {taken(a[1])}, then {centred(a[1])} + {steps(a[1])} steps, with --hot-start {centred(b[1])} + {steps(b[1])}; "
             f"what they write is {'the same' if same else 'NOT the same'}", a[1])
    # iterates that hold slacks of their own (those before the path had brought them to c + A y), and slacks that are none: the
    # bound is that of a run from scratch, from a start or without one
    def early(change):
        def kept(q):
            q.points = [u for u in q.points if u[4] is not None]
            for u in q.points:
                u[4] = [change(i // 2) if change(i // 2) != change(i // 2) else change(i // 2) * v for i, v in enumerate(u[4])]
        return kept
    held = [u for u in p.points if u[4] is not None]
    for name, change in (("as they are", lambda i: 1.0), ("ten times too large", lambda i: 10.0), ("negative", lambda i: -1.0), ("zero", lambda i: 0.0),
                         ("some of them 1e300 times too large", lambda i: 1e300 if i % 5 == 0 else 1.0), ("no numbers", lambda i: float("nan"))):
        a, b, same = and_without("altered", problem, altered("slacks_" + re.sub(r"\W+", "_", name), early(change)))
        ok = len(held) >= 1 and certified(*a) and meet(a[1], plain[1]) and (same or LEFT not in a[1]) and (name in ("as they are", "ten times too large") or LEFT in a[1])
        case(ok, "%d iterates with slacks of their own, " % len(held) + name, f"exit {a[0]}; tried from {taken(a[1])}, {steps(a[1])} steps (from scratch {steps(plain[1])})", a[1])
    # (multipliers that are too large are no obstacle: with x = f x' and mu = f mu', rho stays below the square root of the size)
    a, b, same = and_without("altered", problem, altered("altered_large", both(100.0)))
    case(certified(*a) and meet(a[1], plain[1]) and (same or LEFT not in a[1]), "multipliers and x.s/D a hundred times too large: a start, or none, and the bound of a run from scratch",
         f"exit {a[0]}; tried from {taken(a[1])}, {centred(a[1])} + {steps(a[1])} steps", a[1])
    # the first iterate alone, in a path that is said to have ended there: the path from it is given sixteen steps, and needs more
    def least_steps(folder, new):
        q = PathFile(points_file(folder))
        q.points, q.steps, q.work = q.points[:1], [q.points[0][1] + 1], q.work[:1]
        q.write(points_file(new))
        return new
    path = write("hot_path_far_disc.cone", certificate_offset(1, 20))
    start(path, "--save-start", d("far_disc"))
    a, b, same = and_without("far", path, least_steps(d("far_disc"), d("far_disc_left")))
    case(certified(*a) and same and "the path from that iterate has not arrived in the iterations that it may take in this entry" in a[1], "left: a path that is given sixteen steps",
         f"exits {a[0]}, {b[0]}; tried from {taken(a[1])}, {steps(a[1])} steps, without the option {steps(b[1])}; what they write is {'the same' if same else 'NOT the same'}", a[1])
    # the same with the folder of SDPB's layout, whose iterations.json holds the iterations of the path that is reported alone
    json = write("hot_path_disc.json", matrix_file(["1", "1", "0"], [DISC_BLOCK, [[("1", "0", "0.5")]]]))
    code, out = start(json, "--save-start", d("json"))
    longer = os.path.join(SDPB_REF, "tiny_padded.json")
    start(longer, "--save-start", d("longer"))
    a, b, same = and_without("json", longer, least_steps(d("longer"), d("longer_left")), "--writeSolution", "x,y,X,Y")
    ok = certified(*a) and same and a[1].count(LEFT) == 1 and len(taken(a[1])) >= 1 and "iterations.json" in written(d("json_h")) and any("x_0" in k for k in written(d("json_h")))
    case(ok, "left, on a matrix file: every file of --outDir as without the option", f"exits {a[0]}, {b[0]}; {len(written(d('json_h')))} files, {'the same' if same else 'NOT the same'}", a[1])
    code, out = start(json, "--hot-start", d("json"), "--outDir", d("json_out"))
    ok = certified(code, out) and abs(bounds(out)[0][0] - Decimal(S2)) < Decimal(1e-11) and not centred(out) and LEFT not in out
    case(ok, "a matrix file: the path goes on from its last iterate", f"exit {code}; {steps(out)} steps", out)

    # ---- a chain, with one folder: tangents of the unit disc join a polygon round by round ----
    rng = random.Random(20261225)
    direction = lambda: (lambda t: (math.cos(t), math.sin(t)))(rng.uniform(0, 2 * math.pi))
    rows = ["L 1 %.6f %.6f" % (-u, -w) for u, w in [direction() for _ in range(8)] + [(1, 0), (0, 1), (-1, 0), (0, -1)]]
    head = "scone-cone-problem 3\nn 2\nobjective 0 0.6 0.8\n"
    told, good, saves = [], True, 0
    for k in range(7):
        path = write("hot_path_chain.cone", head + "\n".join(rows) + "\n")
        cold = start(path, "--out", d("chain"))
        a = start(path, "--hot-start", d("chain_path"), "--save-start", d("chain_path"))
        q = PathFile(points_file(d("chain_path")))
        good = good and certified(*cold) and certified(*a) and meet(a[1], cold[1]) and q.whole and q.right and q.nblk == len(rows) and q.points[0][1] == 0 and all(float(u[0]) > float(w[0]) for u, w in zip(q.points, q.points[1:]))
        saves += not centred(a[1])
        told.append((taken(a[1]), centred(a[1]), steps(a[1]), len(q.points)))
        y = [float(v) for v in read_file(d("chain", "y.txt")).split()[2:]]
        norm = math.hypot(*y)
        rows.append("L 1 %.17g %.17g" % (-y[0] / norm, -y[1] / norm))   # the tangent that cuts off this optimum
        if k % 3 == 2:
            rows.pop(rng.randrange(len(rows) - 1))
    case(good and saves >= 2, "a chain of seven polygons with one folder, a tangent more in each and a row less in some",
         f"iterate taken up, centring, steps, iterates kept: {told}   expected every bound that of a run from scratch, and at least two rounds without a centring", a[1])

    # ---- an objective that does not depend on y: there is no path, and nothing is written ----
    path = write("hot_path_zero_objective.cone", disc.replace("objective 0 1 1", "objective 3 0 0"))
    a = start(path, "--save-start", d("zero"))
    b = start(path, "--hot-start", d("disc"), "--save-start", d("zero"))
    ok = (certified(*a) and certified(*b) and os.listdir(d("zero")) == [] and all(r[1].count("  --save-start: nothing is written: the objective does not depend on y\n") == 1 for r in (a, b))
          and not taken(b[1]) and all(v == (Decimal(3), Decimal(3)) or abs(v[0] - 3) < Decimal(1e-11) for v in bounds(b[1])))
    case(ok, "an objective that does not depend on y: no path is written and none is followed", f"exits {a[0]}, {b[0]}; steps {steps(a[1])}, then {steps(b[1])}", b[1])

    # ---- the other options ----
    objs = ("--objectives", write("hot_path_objectives.txt", CONE_LIST + "a: 0 1 1\nb: 0 0 1\nc: 0 -1 0\n"))
    path = os.path.join(OUT, "hot_path_disc.cone")
    a, b = (start(path, *objs, "--hot-start", d("three"), "--save-start", d("three")) for _ in range(2))
    near = lambda out: len(bounds(out)) == 3 and all(abs(v[0] - Decimal(x)) < Decimal(1e-11) for v, x in zip(bounds(out), (S2, 1.0, 1.0)))
    ok = a[0] == b[0] == 0 and near(a[1]) and near(b[1]) and "is not used (it cannot be opened)" in a[1] and len(taken(b[1])) == 1 and len(centred(a[1])) == 3 and len(centred(b[1])) == 2
    case(ok, "three objectives, twice, with one folder: the first goes on from the path, the others are centred", f"exits {a[0]}, {b[0]}; centrings {centred(a[1])}, then {centred(b[1])}", b[1])
    a, b = start(problem, "--no-center", "--hot-start", d("saved"), "--save-start", d("no_center"), "--out", d("nc_h")), start(problem, "--no-center", "--out", d("nc"))
    case(a[0] == b[0] and written(d("nc_h")) == written(d("nc")) and "  --hot-start: not used under --no-center\n" in a[1], "--no-center: the option has no effect", f"exits {a[0]}, {b[0]}", a[1])
    code, out = start(problem, "--eval-y", d("saved", "centred_y.txt"), "--save-start", d("not_made"), "--hot-start", d("saved"))
    case(code == 0 and not os.path.exists(d("not_made")) and "path is taken up" not in out, "--eval-y: nothing is solved and nothing written", f"exit {code}", out)
    # a run that ends without a certificate leaves the path that is there
    before = read_file(points_file(d("saved_t1")))
    code, out = start(problem, "--save-start", d("saved_t1"), "--maxit", "4")
    case(code == 1 and read_file(points_file(d("saved_t1"))) == before and "path_points.bin" not in out, "a run without a certificate writes no path, and the one that is there stays", f"exit {code}", out)
    # an earlier run in another arithmetic: the line that names it
    first = start(problem, "--work", "mp192/dd", "--save-start", d("other_work"))
    code, out = start(problem, "--hot-start", d("other_work"))
    q = PathFile(points_file(d("other_work")))
    ok = certified(*first) and certified(code, out) and q.work == ["mp192/dd"] and not centred(out) and out.count(" iterations of the earlier run in mp192/dd (x.s/D = ") == 1
    case(ok, "an earlier run with --work mp192/dd, named as such", f"exits {first[0]}, {code}; the path file says {q.work} {q.steps}, then {steps(out)} steps", out)
    # an objective so small that x.s is no double: no path is written, and a line says so
    path = write("hot_path_tiny_objective.cone", disc.replace("objective 0 1 1", "objective 0 1e-330 1e-330"))
    code, out = start(path, "--save-start", d("tiny"))
    case(certified(code, out) and os.listdir(d("tiny")) == ["centred_y.txt"] and "or its numbers are too small or too large for doubles)" in out, "an objective of size 1e-330: no path is written", f"exit {code}; {os.listdir(d('tiny'))}", out)
    # a list whose first objective is certified and whose second has no bound, with one folder for both options: the folder stays
    # as it was given, and the second attempt (the run without the weights of the rows) begins from it as the first did
    path = write("hot_path_strip.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 1e20 -1e20 0\nL 1 0 -1\nL 1 0 1\n")
    one = start(path, "--save-start", d("strip"))
    kept = written(d("strip"))
    two = start(path, "--objectives", write("hot_path_strip.txt", CONE_LIST + "a: 0 1 1\nb: 0 -1 0\n"), "--hot-start", d("strip"), "--save-start", d("strip"))
    parts = reports_of(two[1])
    ok = certified(*one) and two[0] == 1 and len(parts) >= 2 and written(d("strip")) == kept != {} and all(" iterates of the path of an earlier run" in q and "nothing is written, since not every objective is certified" in q for q in parts)
    case(ok, "a list whose second objective has no bound: the folder stays as it is, and every run begins from it", f"exits {one[0]}, {two[0]}; {len(parts)} reports; the folder {'as it was' if written(d('strip')) == kept else 'CHANGED'}", two[1])
    # a smaller gap than that of the earlier run: the path has the steps for it
    coarse = start(problem, "--gap", "1e-5", "--save-start", d("coarse"))
    code, out = start(problem, "--gap", "1e-24", "--hot-start", d("coarse"))
    case(certified(*coarse) and certified(code, out) and LEFT not in out and not centred(out), "--gap 1e-5, then 1e-24 from its path", f"exits {coarse[0]}, {code}; {steps(coarse[1])}, then {steps(out)} steps", out)
    # the path of a run with the weights of the rows in one without them, and the reverse
    path = write("hot_path_three_discs.cone", SCALES_THREE_DISCS % (40, 40))
    on, off = start(path, "--save-start", d("on")), start(path, *WEIGHTS_OFF, "--hot-start", d("on"), "--save-start", d("off"))
    back = start(path, "--hot-start", d("off"))
    ok = all(certified(*r) and abs(bounds(r[1])[0][0] - Decimal(SCALES_THREE_DISCS_OPTIMUM)) < Decimal(1e-10) for r in (on, off, back)) and not centred(off[1]) and not centred(back[1])
    case(ok, "three discs, the third at 1e40: the path with the weights on, then off, then on", f"exits {on[0]}, {off[0]}, {back[0]}; steps {steps(on[1])}, {steps(off[1])}, {steps(back[1])}", off[1] + back[1])
    # equalities: the iterates hold every unknown of the file
    path = write("hot_path_equalities.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 0 1\nD 1 0 0 1 0 0 1 0 0\nE 0 0 1 -1\nE -0.6 0 1 0\n")
    a, b = start(path, "--save-start", d("equalities")), start(path, "--hot-start", d("equalities"))
    q = PathFile(points_file(d("equalities")))
    ok = certified(*a) and certified(*b) and q.nvars == 3 and not centred(b[1]) and abs(bounds(b[1])[0][0] - Decimal("1.4")) < Decimal(1e-11) and all(abs(Decimal(u[2][2]) - Decimal("0.6")) < Decimal(1e-60) for u in q.points)
    case(ok, "a file with equalities", f"exits {a[0]}, {b[0]}; steps {steps(a[1])}, then {steps(b[1])}", b[1])

    # ---- runs that are followed by a second one: both begin from the folder that was given ----
    for name, file, opts, want in (("--metric unitarity, solved by the second", "bounding_seed1_K6.json", UNITARITY, 0), ("the run without weights behind one with them", "norm_dropped_K240_S245.json", [], 1)):
        path, folder = os.path.join(REPRO, file), d("second_" + file[:4])   # (the second file is not solved: its run writes no path)
        first = start(path, *opts, "--save-start", folder)
        both_runs = start(path, *opts, "--hot-start", folder, "--save-start", folder)
        parts = reports_of(both_runs[1])
        said = [("holds" if " iterates of the path of an earlier run" in q else "not used" if "is not used (it cannot be opened)" in q else None) for q in parts]
        ok = first[0] == both_runs[0] == want and len(parts) >= 1 and said == ["not used" if want else "holds"] * len(parts) and (want or certified(0, both_runs[1]) and meet(reports_of(first[1])[-1], parts[-1]))
        case(ok, "a second run: " + name, f"exits {first[0]}, {both_runs[0]}; {len(reports_of(first[1]))} and {len(parts)} reports; the folder {said}; from iterate {taken(both_runs[1])}", both_runs[1])
    return failed, total


# ---- the direct start (--direct on, the default) ---------------------------------------------------------------------
def direct():
    """--direct on, the default: a run from scratch begins with the direct start, a path without a centring.  Where that path
    gives no result that the run can report as solved, everything that it changed is put back, a NOTE says so, and the run of
    --direct off follows.

    What must hold.  Where the direct start arrives: the optimum of --direct off, certified, without a line of a centring.
    Where it does not: below the NOTE every line, and every file, is what --direct off prints and writes.  It is not made under
    --gap-rule distance, nor for the objectives of a list after one for which it failed; before it, a list has a path from one
    centring for all objectives.  Files of several kinds, on one thread
    and on four; problems without a solution, without a bound, without an interior; a feasible set 1e43 from the origin, which
    only the centring reaches."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "direct: " + name, what, out)
        total += 1

    work = os.path.join(OUT, "direct")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    d = lambda *names: os.path.join(work, *names)

    def start(path, *opts, threads="2", env=None):
        """exit status, everything that was printed"""
        cmd = [SCONE, "--pmp" if path.endswith(".json") else "--cone", path, "--threads", threads] + TEST_ARGS + list(opts)
        res = subprocess.run(cmd, capture_output=True, env=dict(os.environ, **env) if env else None)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    NOTE = "  NOTE: the direct start gives no result that the run can report as solved: "
    SECOND = "    Nothing of its path is used: the run goes on as with --direct off, with the centring first."
    arrived = lambda out: len(re.findall(r"(?m)^\[\S+\] direct start: target reached after \d+ iterations; stage time", out))
    begun = lambda out: len(re.findall(r"(?m)^\[\S+\] direct start: ", out))
    centring = lambda out: len(re.findall(r"(?m)^\[\S+\] centring: ", out))
    certified = lambda code, out: code == 0 and out.count("\nverdict: optimal, certified\n") == 1   # (standard error comes after it)
    TIMED = {"out.txt": rb"(?m)^Solver runtime .*$", "iterations.json": rb'"(?:total_time|iter_time)": ?"?[^,"}]*'}
    mask = lambda text: re.sub(r"\d+\.\d+(?=s\b)", "T", sdpb_mask(text)).split("\n")

    def written(folder):
        got = {}
        for base, _, names in os.walk(folder):
            for name in names:
                got[os.path.relpath(os.path.join(base, name), folder)] = re.sub(TIMED.get(name, rb"(?!)"), b"T", read_file(os.path.join(base, name)))
        return got

    def bounds(out):
        value = lambda text: [Decimal(v) for v in re.findall(re.escape(text) + r"\s+=\s+(-?\d\S*)", out)]
        return list(zip(value("bound: b.y"), value("upper bound on the optimum")))

    def meet(a, b):
        p, q = bounds(a), bounds(b)
        return len(p) == len(q) > 0 and all(u[0] <= v[1] and v[0] <= u[1] for u, v in zip(p, q))

    def without_direct(out, off, name):
        """the lines of a run less those of its direct starts, which end with the two lines of their NOTE: are they those of
        --direct off?  The lines of a direct start begin where the two outputs part."""
        a, b = mask(out.replace(d(name + "_on"), "PLACE")), mask(off.replace(d(name + "_off"), "PLACE"))
        while SECOND in a:
            note = a.index(SECOND)
            first = next((i for i, (u, v) in enumerate(zip(a, b)) if u != v), len(b))
            if not (first < note and a[note - 1].startswith(NOTE)):
                return False
            del a[first:note + 1]
        return a == b

    def pair(name, path, *opts, threads="2"):
        place = "--outDir" if path.endswith(".json") else "--out"
        for kind in ("_on", "_off"):
            shutil.rmtree(d(name + kind), ignore_errors=True)
        a = start(path, place, d(name + "_on"), *opts, threads=threads)
        b = start(path, place, d(name + "_off"), "--direct", "off", *opts, threads=threads)
        return a, b

    # ---- where it arrives ----
    disc = "scone-cone-problem 3\nn 2\nobjective 0 1 1\nD 1 0 0 1 0 0 1\n"
    for name, path, opts in (("seventy constraints of several sizes", write("direct_benchmark_like.cone", scales_benchmark_like()), ()),
                             ("the unit disc", write("direct_disc.cone", disc), ()),
                             ("three discs, the third at 1e40", write("direct_three_discs.cone", SCALES_THREE_DISCS % (40, 40)), ()),
                             ("a record of size 1e50", write("direct_one_row.cone", ONE_ROW_1E50), ()),
                             ("a matrix file", os.path.join(SDPB_REF, "medium.json"), ()),
                             ("the same without the weights of the rows", os.path.join(SDPB_REF, "medium.json"), WEIGHTS_OFF),
                             ("a feasible set 1e20 from the origin", write("direct_far_disc.cone", certificate_offset(1, 20)), ()),
                             ("a gap of 1e-26, through two entries of --work", os.path.join(SDPB_REF, "medium.json"), ("--gap", "1e-26"))):
        a, b = pair("arrives", path, *opts)
        ok = certified(*a) and certified(*b) and meet(a[1], b[1]) and begun(a[1]) == 1 and centring(a[1]) == 0 and NOTE not in a[1] and begun(b[1]) == 0 and centring(b[1]) >= 1
        case(ok, "arrives: " + name, f"exits {a[0]}, {b[0]}; {begun(a[1])} direct start and {centring(a[1])} lines of a centring, with --direct off {begun(b[1])} and {centring(b[1])}; bounds {'meet' if meet(a[1], b[1]) else 'APART'}", a[1])
    problem = os.path.join(OUT, "direct_benchmark_like.cone")
    runs = [start(problem, "--out", d("threads_" + t), threads=t) for t in ("1", "4")]
    same = read_file(d("threads_1", "y.txt")) == read_file(d("threads_4", "y.txt"))
    case(all(certified(*r) and arrived(r[1]) == 1 for r in runs) and same, "one thread and four: the same y.txt", f"exits {[r[0] for r in runs]}; {'the same' if same else 'NOT the same'}", runs[1][1])

    # ---- the steps far from the path (tests/data/repro/README.txt) ----
    for name, file, opts, most in (("a long feasible set: short steps are those of all constraints together", "path_long_feasible_set.cone", (), 30),
                                   ("y that is still on its way into the constraints is waited for", "path_y_on_its_way.cone", ("--work", "mp192/dd"), 20),
                                   ("an objective of zeros: nothing is waited for", "path_constant_objective.cone", (), 30),
                                   ("rho that rounding alone keeps high: the path goes on", "path_rho_from_rounding.cone", ("--work", "double", "--gap", "1e-9"), 15),
                                   ("the same, constraints at scales far apart", "path_scales_far_apart.cone", ("--work", "double", "--row-weights", "off"), 25)):
        r = start(os.path.join(REPRO, file), *opts)
        taken = [int(v) for v in re.findall(r"(?m)^\[\S+\] direct start: .* after (\d+) iterations; stage time", r[1])]
        case(certified(*r) and NOTE not in r[1] and len(taken) == 1 and taken[0] <= most, name, f"exit {r[0]}; {taken} iterations of the direct start   expected 0, in {most} at most and no other attempt", r[1])

    r = start(os.path.join(REPRO, "path_scales_far_apart.cone"), "--work", "double")
    case(certified(*r), "the same with the weights of the rows: certified, by whichever attempt", f"exit {r[0]}", r[1])

    # a feasible set without interior: the direct start comes to the end of its digits, and does not go on with multipliers that are lost
    r = start(os.path.join(REPRO, "path_without_interior.cone"))
    m = re.search(r"its path has ended without a certificate within the gap asked \((\d+) iterations\)", r[1])
    case(r[0] == 1 and r[1].count(NOTE) == 1 and m is not None and int(m.group(1)) <= 75, "no interior: a path whose multipliers are lost is ended", f"exit {r[0]}, after {m.group(1) if m else None} iterations of the direct start   expected 1, after 75 at most", r[1])

    # ---- where it does not: the run of --direct off, line for line ----
    for name, path, want in (("a feasible set 1e43 from the origin, which the centring reaches", write("direct_farther_disc.cone", certificate_offset(1, 43)), 0),
                             ("a slab 1e-20 wide", write("direct_slab.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nL 1e-20 0 1\nL 0 0 -1\n"), None),
                             ("no bound: -y1 where y1 <= 1 and |y2| <= 1", write("direct_unbounded.cone", "scone-cone-problem 3\nn 2\nobjective 0 -1 0\nL 1 -1 0\nL 1 0 -1\nL 1 0 1\n"), 1),
                             ("no interior: three rows that leave one point", write("direct_one_point.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 0 1 0\nL 0 0 1\nL 0 -1 -1\n"), None)):
        a, b = pair("fails", path, "--row-weights", "off")   # (without the weights: one report, and no second attempt behind it)
        lines, files = without_direct(a[1], b[1], "fails"), written(d("fails_on")) == written(d("fails_off"))
        good = lines and files if NOTE in a[1] else want is None and certified(*a) and certified(*b) and meet(a[1], b[1])
        case(a[0] == b[0] and (want is None or a[0] == want) and good, "does not: " + name,
             f"exits {a[0]}, {b[0]}   expected {want if want is not None else 'the same'}; {a[1].count(NOTE)} NOTE; without its direct start the output is {'the same' if lines else 'NOT the same'}, the files {'the same' if files else 'NOT the same'}", a[1])

    # ---- where it is not made ----
    a, b = pair("distance", problem, "--gap-rule", "distance")
    same = mask(a[1].replace(d("distance_on"), "PLACE")) == mask(b[1].replace(d("distance_off"), "PLACE"))
    case(a[0] == b[0] == 0 and same and begun(a[1]) == 0, "--gap-rule distance: no direct start", f"exits {a[0]}, {b[0]}; the reports are {'the same' if same else 'NOT the same'}", a[1])
    a, b = pair("no_center", problem, "--no-center")
    case(certified(*a) and certified(*b) and begun(a[1]) == 1 and begun(b[1]) == 0 and centring(b[1]) == 0 and meet(a[1], b[1]), "--no-center is about the run of --direct off: a direct start before it", f"exits {a[0]}, {b[0]}", a[1])
    # (the setting of the tests that keeps a run from being followed by another: the run of --direct off is part of the same run)
    one = start(os.path.join(OUT, "direct_unbounded.cone"), env={"SCONE_ONE_ATTEMPT": "1"})
    case(one[0] == 1 and begun(one[1]) == 1 and one[1].count(NOTE) == 1 and centring(one[1]) >= 1, "SCONE_ONE_ATTEMPT: the run of --direct off follows all the same", f"exit {one[0]}; {begun(one[1])} direct start, {centring(one[1])} lines of a centring", one[1])

    # ---- several objectives ----
    lists = lambda name, *rows: ("--objectives", write("direct_objectives_%s.txt" % name, CONE_LIST + "".join("%s\n" % r for r in rows)))
    # one centring for all of them; its paths have the corrections of the direct start, and take no more steps than without them
    reached = lambda out: len(re.findall(r"(?m)^\[\S+\] centred on the path at mu = ", out))
    steps = lambda out: sum(int(v) for v in re.findall(r"after (\d+) iterations; stage time", out))
    a, b = pair("three", os.path.join(OUT, "direct_disc.cone"), *lists("three", "a: 0 1 1", "b: 0 0 1", "c: 0 -1 0"))
    ok = certified(*a) and certified(*b) and meet(a[1], b[1]) and len(bounds(a[1])) == 3 and begun(a[1]) == 0 and reached(a[1]) == reached(b[1]) == 3
    case(ok, "three objectives: centred once, the paths with corrections", f"exits {a[0]}, {b[0]}; {begun(a[1])} direct starts, {reached(a[1])} centred points", a[1])
    seventy = " ".join(["0"] * 11)
    a, b = pair("seventy", problem, *lists("seventy", "a: 0 1 " + seventy, "b: 0 -1 " + seventy, "c: 0 " + seventy + " 1", "d: 0 " + seventy + " -1"))
    ok = certified(*a) and certified(*b) and meet(a[1], b[1]) and len(bounds(a[1])) == 4 and begun(a[1]) == 0 and reached(a[1]) == 4 and steps(a[1]) < steps(b[1])
    case(ok, "four objectives on the seventy constraints: fewer steps than with --direct off", f"exits {a[0]}, {b[0]}; {steps(a[1])} steps against {steps(b[1])}", a[1])
    # y1 <= 1 and |y2| <= 1: -y1 has no bound, y1 + y2 and y1 - y2 have.  After the second objective neither attempt is made again
    strip = write("direct_strip.cone", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 1 -1 0\nL 1 0 -1\nL 1 0 1\n")
    a, b = pair("strip", strip, *lists("strip", "a: 0 1 1", "b: 0 -1 0", "c: 0 1 -1"), "--row-weights", "off")
    parts, off = a[1].split("\n=== objective "), b[1].split("\n=== objective ")
    FIRST = "  NOTE: the first attempt on this objective, a path from a centred point with corrections, gives no result that the run can\n"
    # (the centred point of the third is that of the first, whose products have other last digits than with --direct off: of a line of
    # the table of the path the iteration and nine digits of the two values are compared, of one of the centring all but the residuals)
    ten = lambda lines: [re.sub(r"^(\[\S+\] centring:\s+\d+\s+\S+)\s+\S+\s+\S+(.*)$", r"\1\2", re.sub(
        r"^(\[\S+\]\s+\d+)\s+\S+\s+(-?\d\.\d{8})\d*(e\S+\s+)(-?\d\.\d{8})\d*(e\S+).*$", r"\1 \2\3\4\5", v)) for v in lines]
    last = [ten(mask(q[3].split("result:")[0])) if len(q) == 4 else None for q in (parts, off)]
    ok = (a[0] == b[0] == 1 and len(parts) == 4 and [begun(q) for q in parts[1:]] == [0, 1, 0] and a[1].count(NOTE) == a[1].count(FIRST) == 1 and NOTE in parts[2] and FIRST in parts[2]
          and last[0] == last[1] is not None and all(any(abs(v[0] - 2) < Decimal(1e-11) for v in bounds(q)) for q in (parts[1], parts[3])))
    case(ok, "three objectives, the second without a bound: for the third the path of --direct off alone", f"exits {a[0]}, {b[0]}; direct starts {[begun(q) for q in parts[1:]]}; the third as with --direct off: {last[0] == last[1]}", a[1])

    # a constant objective first, whose direct start fails: the objectives after it are solved all the same, as with --direct off
    wide = '{"objective": ["0", "1", "-1"], "normalization": ["2", "1", "0"], "PositiveMatrixWithPrefactorArray": [{"polynomials": [[[["2"], ["0"], ["0"]]]]}, ' \
           '{"polynomials": [[[["2"], ["2"], ["0"]]]]}, {"polynomials": [[[["0"], ["0"], ["1"]]]]}]}\n'
    listed = ("--objectives", write("direct_constant_first.txt", "scone-matrix-objectives 1\nc: 2 1 0\nu: 0 0 1\ng: 0 1 -1\nh: 0 -1 -1\n"))
    a, b = pair("constant_first", write("direct_constant_first.json", wide), *listed)
    solved = lambda r: [v.split("\n", 1)[0].split(" ")[-1] for v in r[1].split("\n=== objective ")[1:] if "\nresult: optimal to the requested tolerance, certified" in v]
    case(a[0] == b[0] == 1 and len(solved(a)) == 2 and solved(a) == solved(b) and "no starting point could be computed" not in a[1], "a list whose first objective is constant and fails: the others are solved as with --direct off",
         f"exits {a[0]}, {b[0]}; solved {solved(a)} and {solved(b)}", a[1])
    # two files on which the run behind the attempts was not that of --direct off (tests/data/repro/README.txt).  They are at the edge
    # of what can be solved: with the options of SCONE_TEST_ARGS --direct off may fail on them too, and then the default may
    a, b = pair("lost_list", os.path.join(REPRO, "direct_list_constant_first.cone"), "--objectives", os.path.join(REPRO, "direct_list_constant_first.txt"), "--row-weights", "off")
    case(a[0] == 0 or (TEST_ARGS and b[0] == 1), "a constant objective, then one that the run of --direct off solves", f"exits {a[0]}, {b[0]}", a[1])
    a, b = pair("lost_groups", os.path.join(REPRO, "direct_groups_behind.cone"))
    case(certified(*a) and certified(*b) and meet(a[1], b[1]) or (TEST_ARGS and b[0] == 1), "groups of unknowns, and a change of variables without them", f"exits {a[0]}, {b[0]}; {begun(a[1])} direct starts", a[1])
    # steps of their own for the constraints far from the path (Ipm::own_steps): the same on one thread and on three
    ys = []
    for threads in ("1", "3"):
        res = subprocess.run([SCONE, "--cone", problem, "--quiet"] + TEST_ARGS + ["--threads", threads, "--out", d("own" + threads)], capture_output=True)
        ys.append((res.returncode, read_file(d("own" + threads, "y.txt"))))
    case(ys[0] == ys[1] and ys[0][0] == 0, "the same y.txt on one thread and on three", f"exits {[v[0] for v in ys]}")

    # ---- the output folder holds the iterations of the path that is reported, alone ----
    path = os.path.join(SDPB_REF, "tiny_padded.json")
    a = start(path, "--outDir", d("log"))
    logged = json.loads(read_file(d("log", "iterations.json")))
    table = len(re.findall(r"(?m)^\[\S+\]\s+[1-9]\d* ", a[1]))
    case(certified(*a) and begun(a[1]) == 1 and len(logged) == sum(int(v) for v in re.findall(r"after (\d+) iterations; stage time", a[1])), "iterations.json holds the iterations of the direct start",
         f"exit {a[0]}; {len(logged)} iterations in the file, {table} lines in the report", a[1])

    # ---- the option ----
    res = subprocess.run([SCONE, "--cone", problem, "--direct", "maybe", "--out", d("refused")], capture_output=True)
    err = res.stderr.decode()
    case(res.returncode == 2 and res.stdout == b"" and err == "bad value 'maybe' of --direct (on | off)\n" and not os.path.exists(d("refused")), "a value that is neither on nor off", f"exit {res.returncode}; {err.strip()!r}", err)
    return failed, total


# ---- problems without a solution (exit status 3) ---------------------------------------------------------------------
def no_solution():
    """Where the constraints have no solution the multipliers of the path grow without bound, and at one of its iterates they
    prove it: exit status 3, the numbers of the proof in the report, the folders as after a run that did not converge.

    What must hold: a problem that has a solution never ends so, however thin its feasible set is; what is claimed is true,
    which is checked in exact rational arithmetic from the files that a run writes."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "no solution: " + name, what, out)
        total += 1

    work = os.path.join(OUT, "no_solution")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    d = lambda *names: os.path.join(work, *names)

    def start(path, *opts):
        """exit status, standard output, standard error"""
        cmd = [SCONE, "--pmp" if path.endswith(".json") else "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS + list(opts)
        res = subprocess.run(cmd, capture_output=True)
        return res.returncode, res.stdout.decode("utf-8", "replace"), res.stderr.decode("utf-8", "replace")

    RESULT = "result: NO SOLUTION: no y satisfies the constraints of the file, proved at %s bits (see below)\n"
    proved = lambda r, bits="768": (r[0] == 3 and r[1].count(RESULT % bits) == 1 and r[1].count("\nresult:") == 1 and "\nverdict:" not in r[1]
                                    and r[2].endswith(": no y satisfies the constraints (proved with multipliers; the report has the numbers)\n"))
    exactly = lambda r: r[0] == 3 and "result:" not in r[1] and ("infeasible" in r[2] or "contradict" in r[2])   # (found by the reader or by the centring)
    eta = lambda out: float(re.search(r"eta = \|e\| / (?:\(sigma lam\)|mu) <= (\S+) \(limit 0\.5\)", out).group(1))

    # ---- the claim, in exact arithmetic ----
    # the unit disc and y1 >= 3/2 in a matrix file.  From x_<j>.txt, y.txt (y0) and c_minus_By alone: x inside the cone, e = A^T x and
    # x.S(y0).  A y in the disc has |y - y0| <= 1 + |y0|, and with y1 >= 3/2 it would have x.S(y) >= 0, where x.S(y) =
    # x.S(y0) + e.(y - y0) <= x.S(y0) + |e| (1 + |y0|).
    # The same with y1 + y2 >= 3, the direction of the objective: the path takes the multiplier of the disc to a matrix of rank one, on
    # the boundary of the cone, and the proof is made with multipliers raised from there.
    for name, row, raised in (("y1 >= 3/2", ("1", "0", "-1.5"), False), ("y1 + y2 >= 3", ("1", "1", "-3"), True)):
        path = write("none_disc_and_row.json", matrix_file(["1", "1", "0"], [DISC_BLOCK, [[row]]]))
        r = start(path, "--outDir", d("exact"), "--out", d("exact_out"), "--writeSolution", "x,y")
        ok, what = proved(r), "the run did not prove it"
        if ok:
            residual, b, slack = sdpb_multiplier_equation(path, d("exact"))
            e = [u - v for u, v in zip(residual, b)]
            y0 = [Fraction(v) for v in sdpb_table(d("exact", "y.txt"))[2]]
            above = lambda q: Fraction(math.isqrt(int(q * 10 ** 40)) + 1, 10 ** 20)   # a number above the square root
            reach = above(sum(v * v for v in e)) * (1 + above(sum(v * v for v in y0)))
            inside = all(sdpb_positive_definite(sdpb_matrix(block)[2]) for block in none_multipliers(d("exact"), [2, 1]))
            ok = slack < 0 and slack + reach < 0 and inside and eta(r[1]) <= 0.5 and (not raised or "exhibited, made from those of [dd] after " in r[1])
            what = f"x.S(y0) = {float(slack):.3e}, |e| (1 + |y0|) <= {float(reach):.3e}, the multipliers {'inside' if inside else 'NOT inside'} the cone   expected the first negative and larger than the second"
        case(ok, "the proof that is claimed, from the files alone: the unit disc and " + name, f"exit {r[0]}; {what}", r[1] + r[2])
    lines = [dict(sdpb_out_txt(os.path.join(folder, "out.txt")) or []) for folder in (d("exact"), d("exact_out"))]
    ok = all(v.get(SDPB_KEYS[0]) == '"%s"' % SCONE_NO_SOLUTION and (v.get(SDPB_KEYS[1]), v.get(SDPB_KEYS[3])) == ("inf", "inf") for v in lines)
    case(ok, "out.txt of --out and of --outDir say it, and give no upper bound", f"{[v.get(SDPB_KEYS[0]) for v in lines]}", r[1])

    # ---- none, by much and by little, at several scales ----
    head2 = "scone-cone-problem 3\nn 2\nobjective 0 1 1\n"
    disc = head2 + "D 1 0 0 1 0 0 1\n"
    row = lambda c, k: "L %se%d 1e%d 0\n" % (c, k, k)
    for name, text in (("the unit disc and y1 >= 2", disc + row("-2", 0)), ("y1 >= 1 + 1e-10", disc + "L -1.0000000001 1 0\n"),
                       ("y1 >= 1 + 1e-20", disc + "L -1.00000000000000000001 1 0\n"), ("y1 >= 1 + 1e-30", disc + "L -1.000000000000000000000000000001 1 0\n"),
                       ("y1 >= 2 with the row at 1e60", disc + row("-2", 60)), ("y1 >= 2 with the row at 1e-60", disc + row("-2", -60)),
                       ("three rows whose sum is -1/2", head2 + "L -1 1 0\nL -1 0 1\nL 1.5 -1 -1\n"),
                       ("two discs that do not meet", disc + "D 1 -3 0 1 0 0 1\n"),
                       ("the disc, y3 = y1 and y3 >= 2", "scone-cone-problem 3\nn 3\nobjective 0 1 0 0\nD 1 0 0 1 0 0 1 0 0\nE 0 1 0 -1\nL -2 0 0 1\n"),
                       ("seventy constraints and one that contradicts them", scales_benchmark_like() + "L -1e6 " + " ".join(["1"] + ["0"] * 11) + "\nL 1e5 " + " ".join(["-1"] + ["0"] * 11) + "\n")):
        r = start(write("none_%s.cone" % re.sub(r"\W+", "_", name), text), "--out", d("none"))
        case(proved(r) or exactly(r), name, f"exit {r[0]}, {'by multipliers, eta %.1e' % eta(r[1]) if proved(r) else 'exactly' if exactly(r) else 'not shown'}   expected 3", r[1] + r[2])
    # where sigma comes from: the rows of the discs alone (--metric unitarity) do not make those of the others orthonormal
    path = write("none_where_sigma_comes_from.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 1 1\nD 1 0 0 1 0 0 1 0 0\nL -3 1 1 0\nL 10 0 0 1\nL 10 0 0 -1\n")
    words = "\n    the smallest singular value of the constraint rows (from %s).\n"
    for name, opts, whence in (("the change of variables", [], "the orthonormal rows of the change of variables"),
                               ("a factorisation, under --metric unitarity", UNITARITY, "a factorisation of the rows as the solver holds them")):
        r = start(path, *opts)
        case(proved(r) and r[1].count(words % whence) == 1, "the report says that sigma comes from " + name, f"exit {r[0]}   expected 3 and '(from {whence})'", r[1] + r[2])
    # a problem with a solution, and one row that asks an objective to be larger than its optimum: the same objective, its opposite, another
    text = scales_benchmark_like()
    head, numbers, rest = re.match(r"(.*\nobjective )(.*?)(\n.*)", text, re.S).groups()
    numbers = numbers.split()
    r = start(write("none_base.cone", text))
    top = re.search(r"upper bound on the optimum += (\S+)", r[1])
    seen, wrong = {}, []
    for by in ("1.001", "2") if top else ():
        more = "L %s %s\n" % (certificate_decimal(-(Fraction(top.group(1)) * Fraction(by))), " ".join(numbers[1:]))
        for which, objective in (("same", numbers), ("opposite", ["0"] + [str(-float(v)) for v in numbers[1:]]), ("first", ["0", "1"] + ["0"] * (len(numbers) - 2))):
            r = start(write("none_above.cone", head + " ".join(objective) + rest + more))
            seen[r[0]] = seen.get(r[0], 0) + 1
            if not (proved(r) or exactly(r)):
                wrong.append((by, which, r[0]))
    case(top is not None and float(top.group(1)) > 0 and not wrong, "a row that asks for more than the optimum, six times", f"optimum {top.group(1)[:12] if top else None}; exits {seen}; wrong {wrong}   expected 3 every time")
    r = start(write("none_named.cone", disc + "L 7 1 0\nL -3 0 1\nL 9 0 1\n"), "--prec", "256")
    m = re.search(r"The largest multipliers are those of (.*)\.\n", r[1])
    case(proved(r, "256") and m is not None and set(re.findall(r"line (\d+)", m.group(1))) == {"4", "6"}, "the constraints that contradict each other are named", f"exit {r[0]}; {m.group(1) if m else None}   expected lines 4 and 6 alone", r[1])

    # multipliers that grow in a direction in which they cancel: steps of their own for the constraints may not undo that
    r = start(os.path.join(REPRO, "none_multipliers_that_cancel.cone"))
    m = re.search(r"after (\d+) path iterations, that no solution allows", r[1])
    case(proved(r) and int(m.group(1)) <= 30, "multipliers that cancel: proved on the way", f"exit {r[0]}, after {m.group(1) if m else None} iterations   expected 3, after 30 at most", r[1] + r[2])
    # the same where the constraints but one have a long feasible set: from the second iterate on x.(c + A y) is far below zero
    r = start(os.path.join(REPRO, "none_long_feasible_set.cone"))
    m = re.search(r"after (\d+) path iterations, that no solution allows", r[1])
    case(proved(r) and int(m.group(1)) <= 30, "one row against a long feasible set: proved on the way", f"exit {r[0]}, after {m.group(1) if m else None} iterations   expected 3, after 30 at most", r[1] + r[2])

    # ---- a solution, by a hair ----
    for name, text in [("y1 >= 1 - 1e-%d, a feasible set that thin" % k, disc + "L -0.%s 1 0\n" % ("9" * k)) for k in (5, 10, 20, 30, 40, 60)] + \
            [("the disc and y1 >= 1, which touch", disc + "L -1 1 0\n"), ("three rows that leave one point", head2 + "L -1 1 0\nL -1 0 1\nL 2 -1 -1\n"),
             ("y1 >= 1 - 1e-20 with the row at 1e60", disc + "L -0.%se60 1e60 0\n" % ("9" * 20))]:
        r = start(write("none_hair_%s.cone" % re.sub(r"\W+", "_", name), text))
        case(r[0] in (0, 1) and "NO SOLUTION" not in r[1] and "infeasible" not in r[2], name, f"exit {r[0]}   expected 0 or 1", r[1] + r[2])
    # random problems around a point that satisfies every row, some with nothing to spare: none may end with exit status 3
    rng, codes, wrong = random.Random(20261225), {}, []
    for k in range(60):
        n = rng.randint(1, 4)
        y = [Fraction(rng.randint(-999, 999), 100) * 10 ** rng.choice((0, 0, 3)) for _ in range(n)]
        rows = []
        for _ in range(rng.randint(n, 3 * n + 2)):
            a = [Fraction(rng.randint(-999, 999), 100) for _ in range(n)]
            spare, unit = Fraction(rng.choice((0, 1, 1, 3)), 10 ** rng.choice((0, 0, 10, 20, 30))), Fraction(10) ** rng.choice((0, 0, 0, 20, -20))
            rows.append([(-sum(u * v for u, v in zip(a, y)) + spare) * unit] + [v * unit for v in a])
        for i in range(n):   # and a box around the point
            rows += [[100 - s * y[i]] + [Fraction(s if j == i else 0) for j in range(n)] for s in (1, -1)]
        rng.shuffle(rows)
        text = "scone-cone-problem 3\nn %d\nobjective 0 %s\n" % (n, " ".join(certificate_decimal(Fraction(rng.randint(-99, 99), 10)) for _ in range(n)))
        r = start(write("none_random.cone", text + "".join("L %s\n" % " ".join(certificate_decimal(v) for v in w) for w in rows)))
        codes[r[0]] = codes.get(r[0], 0) + 1
        if r[0] not in (0, 1):
            wrong.append((k, r[0]))
    case(not wrong and codes.get(0, 0) >= 30, "sixty random problems that have a solution", f"exits {codes}; wrong {wrong}   expected 0 or 1 every time")

    # ---- where it is not shown, and how the run goes on ----
    # y3 has no upper end: along it every constraint holds for ever, and no multipliers inside the cone have A^T x near zero there
    r = start(write("none_free_direction.cone", "scone-cone-problem 3\nn 3\nobjective 0 1 1 -1\nL -1 1 0 0\nL -1 0 1 0\nL 1.5 -1 -1 0\nL 0 0 0 1\n"))
    case(r[0] == 1 and "NO SOLUTION" not in r[1], "no solution next to a direction without end: exit status 1, as before", f"exit {r[0]}", r[1] + r[2])
    infeasible = os.path.join(SDPB_REF, "tiny_infeasible.json")
    for opts in (DIRECT_OFF, ["--gap-rule", "distance"]):
        r = start(infeasible, *opts)
        case(r[0] == 1 and "NO SOLUTION" not in r[1], "not with " + " ".join(opts), f"exit {r[0]}", r[1])
    # a hot start into a file whose new constraint leaves no point; a list of objectives
    start(write("none_disc.cone", disc), "--save-start", d("disc"))
    r = start(write("none_disc_then.cone", disc + "L -2 0.5 1\n"), "--hot-start", d("disc"), "--save-start", d("disc_then"))
    case(proved(r) and "the path is taken up at iterate" in r[1] and os.listdir(d("disc_then")) == [], "a hot start from the file before the last constraint", f"exit {r[0]}; written {os.listdir(d('disc_then')) if os.path.isdir(d('disc_then')) else None}", r[1] + r[2])
    r = start(write("none_list.cone", disc + "L -2 0.5 1\n"), "--objectives", write("none_objectives.txt", CONE_LIST + "a: 0 1 0\nb: 0 0 1\n"), "--out", d("list"))
    case((proved(r) or exactly(r)) and "objective 2/2" not in r[1], "a list of objectives: said once, and the run ends", f"exit {r[0]}", r[1] + r[2])

    # ---- the files of the run ----
    # a block whose sample scaling is not positive is another constraint for SDPB than it is in the file: nothing is claimed of it
    signed = lambda sign: ('{"objective": ["0", "1", "1"], "normalization": ["1", "0", "0"], "PositiveMatrixWithPrefactorArray": [{"polynomials": [[[["1"], ["0"], ["1"]], '
                           '[["0"], ["1"], ["0"]]], [[["0"], ["1"], ["0"]], [["1"], ["0"], ["-1"]]]]}, {"DampedRational": {"constant": "%s1", "base": "1", "poles": []}, '
                           '"polynomials": [[[["-3"], ["1"], ["1"]]]]}]}\n' % sign)
    plus, minus = write("none_scaling_plus.json", signed("")), write("none_scaling_minus.json", signed("-"))
    results = []
    for k, opts in enumerate(([], ["--out", "O"], ["--outDir", "D"], ["--out", "O", "--outDir", "D"])):
        here = [d("scaling%d%s" % (k, v)) if v in "OD" else v for v in opts]
        a, b = start(plus, *here), start(minus, *here)
        texts = [read_file(os.path.join(v, "out.txt")) if os.path.isfile(os.path.join(v, "out.txt")) else b"" for v in here[1::2]]
        results.append((proved(a), b[0], "its sample scaling" in b[2], texts.count(b"") == len(texts), b[2].count("Nothing is written into the directory of --out") == ("--out" in opts)))
    case(all(v == (True, 1, True, True, True) for v in results), "a sample scaling that is not positive: exit status 1 and no text in out.txt, with and without folders", f"{results}")
    os.makedirs(d("taken", "y.txt"))
    r = start(plus, "--outDir", d("taken"), "--out", d("other"))
    case(r[0] == 5 and "Nothing is written into the directory of --out either" in r[2] and not (os.path.isfile(d("other", "out.txt")) and read_file(d("other", "out.txt"))), "a folder that cannot be written: exit status 5, and nothing in the other one", f"exit {r[0]}; {r[2].strip()[-120:]!r}", r[2])
    # y1 = y2 as two opposite blocks, and two discs that do not meet: the multipliers in the files are those of the proof, A^T x = 0
    cell = lambda *v: "[" + ", ".join('["%s"]' % q for q in v) + "]"
    rows = ["[[%s]]" % cell(0, 1, -1, 0), "[[%s]]" % cell(0, -1, 1, 0), "[[%s, %s], [%s, %s]]" % (cell(1, 1, 0, 0), cell(0, 0, 0, 1), cell(0, 0, 0, 1), cell(1, -1, 0, 0)),
            "[[%s, %s], [%s, %s]]" % (cell(-2, 0, 1, 0), cell(0, 0, 0, 1), cell(0, 0, 0, 1), cell(4, 0, -1, 0))]
    worst = []
    for k, objective in enumerate((("0", "5", "0"), ("1e6", "-1e6", "0"))):
        path = write("none_pair%d.json" % k, '{"objective": ["0", %s], "normalization": ["1", "0", "0", "0"], "PositiveMatrixWithPrefactorArray": [%s]}\n' % (
            ", ".join('"%s"' % v for v in objective), ", ".join('{"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": %s}' % v for v in rows)))
        r = start(path, "--outDir", d("pair%d" % k), "--writeSolution", "x,y")
        if proved(r):
            residual, b, slack = sdpb_multiplier_equation(path, d("pair%d" % k))
            worst.append(float(max(abs(u - v) for u, v in zip(residual, b))))
    case(len(worst) == 2 and max(worst) < 1e-15, "x_<j>.txt after a proof holds its multipliers, those of a pair of opposite blocks too", f"largest component of A^T x from the files {worst}   expected below 1e-15")
    return failed, total


def groups_of_unknowns():
    """Where no row of the constraints links the unknowns of one group with those of another (several amplitudes, each row a constant times
    one of them), a run with a direct start makes the change of variables and the products group by group (src/groups.hpp).

    What must hold: the result of the run without groups, whatever the order of the unknowns, whether or not some records take entries from
    several groups, with rows of zeros, on one thread and on three; the same words where a group has columns that the exact products cannot
    tell apart, or that are dependent; and weights of the rows that turn out to do harm are taken back to the last digit."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "groups of unknowns: " + name, what, out)
        total += 1

    work = os.path.join(OUT, "groups")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    d = lambda *names: os.path.join(work, *names)

    def start(path, *opts, threads="2", env=None):
        # (whatever SCONE_TEST_ARGS says of --ortho: groups are looked for where the exact products make the change of variables)
        own = [] if "--ortho" in opts else ["--ortho", "auto"]
        res = subprocess.run([SCONE, "--cone", path, "--quiet", "--threads", threads] + TEST_ARGS + own + list(opts), capture_output=True, env=dict(os.environ, **env) if env else None)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    certified = lambda r: r[0] == 0 and r[1].count("\nverdict: optimal, certified\n") == 1
    steps = lambda r: sum(int(v) for v in re.findall(r"(?m)^  (\d+) path iterations", r[1]))
    line = lambda r: re.findall(r"(?m)^  the unknowns fall into (\d+) groups that no row links \(([^()]*) of the (\d+)\)", r[1])

    def meet(a, b):
        value = lambda r, text: Decimal(re.findall(re.escape(text) + r"\s+=\s+(-?\d\S*)", r[1])[-1])
        low, high = "bound: b.y", "upper bound on the optimum"
        return certified(a) and certified(b) and value(a, low) <= value(b, high) and value(b, low) <= value(a, high)

    def problem(name, sizes, discs, seed, several=0, place=None, near=None, zeros=False, last=None):
        """discs |g.y| <= 1 with g in one group, records P 2 whose entries lie in several; place: where the unknowns go; near = (group, k): its last
        column is another one plus 10^-k of a third; last: that column is the sum of two others; zeros: records P 3 with entries that are zero"""
        rng, n = random.Random(seed), sum(sizes)
        first = [sum(sizes[:g]) for g in range(len(sizes))]
        place = place or list(range(n))
        some = lambda: Fraction(rng.randint(-10 ** 9, 10 ** 9), 10 ** 9)

        def row(g):
            a = [some() for _ in range(sizes[g])]
            if near and near[0] == g:
                a[-1] = a[0] + some() / 10 ** near[1]
            if last == g:
                a[-1] = a[0] + a[1]
            v = [Fraction(0)] * n
            for q, x in enumerate(a):
                v[place[first[g] + q]] = x
            return v

        numbers = lambda c, v: " ".join([c] + [certificate_decimal(x) for x in v])
        records = []
        for g, count in enumerate(discs):
            for _ in range(count):
                a, b = row(g), row(g)
                records.append("D 1 0 0 " + " ".join(certificate_decimal(x) for pair in zip(a, b) for x in pair))
        for _ in range(several):
            g, h = rng.sample(range(len(sizes)), 2)
            records.append("P 2\n" + "\n".join((numbers("1", row(g)), numbers("0", row(h)), numbers("1", row(g)))))
        if zeros:
            for _ in range(6):
                none = [Fraction(0)] * n
                records.append("P 3\n" + "\n".join((numbers("1", row(0)), numbers("0", none), numbers("1", row(1)), numbers("0", none), numbers("0", row(1)), numbers("1", none))))
        rng.shuffle(records)
        objective = [Fraction(0)] * n
        for q in range(n):
            objective[place[q]] = some()
        return write("groups_%s.cone" % name, "scone-cone-problem 3\nn %d\n%s\n" % (n, "objective " + numbers("0", objective)) + "\n".join(records) + "\n"), records, objective

    rng = random.Random(1)
    mixed = list(range(40))
    rng.shuffle(mixed)
    for name, sizes, discs, extra in (("two", [20, 16], [50, 40], {}), ("two, and records of both", [20, 16], [50, 40], {"several": 20}),
                                      ("three, their unknowns in any order", [14, 17, 9], [40, 45, 30], {"several": 15, "place": mixed}),
                                      ("rows of zeros", [20, 16], [50, 40], {"several": 5, "zeros": True}), ("fourteen of three unknowns", [3] * 14, [8] * 14, {"several": 9})):
        path = problem(re.sub(r"\W+", "_", name), sizes, discs, 7, **extra)[0]
        a, dense, off = start(path, "--out", d("one"), threads="1"), start(path, "--schur", "dot"), start(path, *DIRECT_OFF)
        b = start(path, "--out", d("three"), threads="3")
        found = line(a)
        ok = (len(found) == 1 and int(found[0][0]) == len(sizes) and int(found[0][2]) == sum(sizes) and sorted(int(v) for v in re.findall(r"\d+", found[0][1])) == sorted(sizes)[:8]
              and not line(off) and meet(a, dense) and meet(a, off) and steps(a) == steps(dense))
        case(ok, name, f"exits {a[0]}, {dense[0]}, {off[0]}; {found}; {steps(a)} iterations, {steps(dense)} with one product for all rows   expected 0 each, the groups, bounds that agree", a[1])
        same = read_file(d("one", "y.txt")) == read_file(d("three", "y.txt"))
        case(certified(b) and same, name + ": one thread and three", f"y.txt {'the same' if same else 'DIFFERENT'}", b[1])
    path = problem("few", [10, 9], [30, 30], 3)[0]
    r = start(path)
    case(certified(r) and not line(r), "fewer than 32 unknowns: not looked for", f"exit {r[0]}", r[1])

    # ---- columns that the exact products cannot tell apart, in the second group: Gram-Schmidt for the whole; dependent ones: the same message as ever
    path = problem("close", [20, 16], [50, 40], 5, near=(1, 190))[0]
    a, off = start(path), start(path, *DIRECT_OFF)
    case(meet(a, off) and not line(a) and "    Gram-Schmidt because the exact products modulo primes could not certify their result after " in a[1], "two columns of one group that agree to 190 digits", f"exits {a[0]}, {off[0]}", a[1])
    path = problem("dependent", [20, 16], [50, 40], 5, last=1)[0]
    a, off = start(path), start(path, *DIRECT_OFF)
    said = "variable 36 of the file (counting from 1) is linearly dependent on the previous ones"
    case(a[0] == off[0] == 1 and said in a[1] and said in off[1], "a column of one group that is the sum of two others", f"exits {a[0]}, {off[0]}   expected 1 and the name of the variable", a[1])
    path = problem("late", [20, 16], [50, 40], 7, several=20)[0]
    a = start(path, env={"ORTHO_FAIL_LATE": "1"})
    case(certified(a) and "Gram-Schmidt because" in a[1] and not line(a), "the exact products give up after the product: nothing was written", f"exit {a[0]}", a[1])

    # ---- weights of the rows that do harm, taken back without a second reading: every digit of a run without weights
    n = 34
    rows = []
    for k in range(n - 1):
        v = ["0"] * n
        v[k], v[k + 1] = "1e-%d" % (3 * (k % 7)), "-1e-%d" % (3 * (k % 7))
        rows.append("L 0 " + " ".join(v))
    for k, sign, c in ((0, "-1", "2"), (n - 1, "1", "1")):
        v = ["0"] * n
        v[k] = sign
        rows.append("L %s " % c + " ".join(v))
    path = write("groups_chain.cone", "scone-cone-problem 3\nn %d\nobjective 0 %s\n" % (n, " ".join("%.3f" % random.Random(k).uniform(-1, 1) for k in range(n))) + "\n".join(rows) + "\n")
    a, b = start(path, "--out", d("back")), start(path, "--row-weights", "off", "--out", d("without"))
    same = read_file(d("back", "y.txt")) == read_file(d("without", "y.txt"))
    taken = re.search(r"(?m)^  the weights of the rows are not used: \d+ rows of raised weight see a direction that no other row sees$", a[1])
    numbers = lambda r: [ln for ln in r[1].split("\n") if re.match(r"  (bound|upper|relative gap)", ln)]
    case(taken is not None and a[0] == b[0] and same and numbers(a) == numbers(b), "weights taken back", f"exits {a[0]}, {b[0]}; y.txt {'the same' if same else 'DIFFERENT'} as with --row-weights off", a[1])

    # ---- a list of objectives, and a hot start from the file without some of its records
    path, records, objective = problem("loop", [20, 16], [50, 40], 11, several=12)
    text = open(path).read().split("\n")
    part = write("groups_loop_part.cone", "\n".join(text[:3] + records[: len(records) - 9]) + "\n")
    first = start(part, "--save-start", d("start"))
    a, scratch = start(path, "--hot-start", d("start")), start(path)
    case(certified(first) and meet(a, scratch) and "hot start: target reached" in a[1] and line(a) == line(scratch), "a hot start", f"exits {first[0]}, {a[0]}, {scratch[0]}; {steps(a)} iterations, {steps(scratch)} from scratch", a[1])
    labels = write("groups_objectives.txt", CONE_LIST + "a: " + text[2].split(" ", 1)[1] + "\nb: 0 " + " ".join(["1"] + ["0"] * 35) + "\n")
    a, off = start(path, "--objectives", labels), start(path, "--objectives", labels, *DIRECT_OFF)
    case(certified(a) and certified(off) and line(a) and not line(off), "a list of objectives", f"exits {a[0]}, {off[0]}", a[1])
    # the change of variables by Gram-Schmidt: its result has no groups, and the run behind an attempt that fails is that of --direct off
    path = problem("behind", [20, 16], [40, 30], 77)[0]
    def whole(*opts):   # (with its tables, which --quiet leaves out)
        res = subprocess.run([SCONE, "--cone", path, "--threads", "2"] + TEST_ARGS + ["--ortho", "gs", "--maxit", "5"] + list(opts), capture_output=True)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")
    rows = lambda r: [re.sub(r"\s+\S+s$", "", v) for v in re.findall(r"(?m)^\[\S+\](?: centring:)?\s+\d+ .*$", r[1].split("NOTE: the direct start gives no result")[-1])]
    a, b = whole(), whole("--direct", "off")
    case(a[1].count("NOTE: the direct start gives no result") == 1 and rows(a) == rows(b) != [], "behind a direct start that fails, after Gram-Schmidt: the run of --direct off", f"exits {a[0]}, {b[0]}; {len(rows(a))} and {len(rows(b))} lines of the tables, {'the same' if rows(a) == rows(b) else 'NOT the same'}", a[1])
    return failed, total


def factor_in_machine_numbers():
    """--schur auto, the default: from 192 unknowns a path that begins at once forms the Schur complement and its factor in machine numbers
    (src/doubles.hpp) as long as conjugate gradients in double-double arrive with that factor, and in double-double after that.

    What must hold: the result of --schur tiles, in as many iterations but for one or two; the same y on one thread and on three; that it is not
    used where the pages say so; and the change to double-double where the factor in machine numbers fails, at the first step or later."""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "factor in machine numbers: " + name, what, out)
        total += 1

    work = os.path.join(OUT, "machine_numbers")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    d = lambda *names: os.path.join(work, *names)

    def start(path, *opts, threads="3"):
        own = [] if "--schur" in opts else ["--schur", "auto"]   # (whatever SCONE_TEST_ARGS says of it)
        res = subprocess.run([SCONE, "--cone", path, "--quiet", "--threads", threads] + TEST_ARGS + own + list(opts), capture_output=True)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    certified = lambda r: r[0] == 0 and r[1].count("\nverdict: optimal, certified\n") == 1
    steps = lambda r: sum(int(v) for v in re.findall(r"(?m)^  (\d+) path iterations", r[1]))
    used = lambda r: [int(v) for v in re.findall(r"(?m)^\[dd\]   (\d+) factorisations? in machine numbers, with \d+ rounds? of conjugate gradients in double-double to make their solves exact enough$", r[1])]

    def meet(a, b):
        value = lambda r, text: Decimal(re.findall(re.escape(text) + r"\s+=\s+(-?\d\S*)", r[1])[-1])
        low, high = "bound: b.y", "upper bound on the optimum"
        return certified(a) and certified(b) and value(a, low) <= value(b, high) and value(b, low) <= value(a, high)

    def problem(name, sizes, count, seed, tight=0.0, spread=0, several=0):
        """records U and D on groups of unknowns; tight: the part of the discs that are small, so that many are saturated at the optimum;
        spread: the columns go down to 10^-spread; several: records P 2 that take entries from two groups"""
        rng, n = random.Random(seed), sum(sizes)
        first = [sum(sizes[:g]) for g in range(len(sizes))]
        lines = []

        def row(g):
            v = ["0"] * n
            for q in range(sizes[g]):
                v[first[g] + q] = "%.12fe-%d" % (rng.uniform(-1, 1), spread * q // max(1, sizes[g] - 1))
            return v
        for g in range(len(sizes)):
            for _ in range(count * sizes[g] // 100):
                a, b = row(g), row(g)
                radius = "0.%d" % rng.randint(1, 9) if rng.random() < tight else "1"
                lines.append("D %s 0 0 %s" % (radius, " ".join(x for pair in zip(a, b) for x in pair)))
        for _ in range(several):
            g, h = rng.sample(range(len(sizes)), 2)
            lines.append("P 2\n1 %s\n0 %s\n1 %s" % (" ".join(row(g)), " ".join(row(h)), " ".join(row(g))))
        rng.shuffle(lines)
        return write("machine_%s.cone" % name, "scone-cone-problem 3\nn %d\nobjective 0 %s\n" % (n, " ".join("%.9f" % rng.uniform(-1, 1) for _ in range(n))) + "\n".join(lines) + "\n")

    for name, args, several in (("200 unknowns", ([200], 260, 1), {}), ("many saturated discs", ([210], 260, 2, 0.5), {}),
                                ("columns over twelve orders of magnitude", ([200], 260, 3, 0.2, 12), {}), ("three groups", ([90, 70, 60], 300, 4, 0.2), {"several": 60})):
        path = problem(re.sub(r"\W+", "_", name), *args, **several)
        a, tiles, off = start(path, "--out", d("one"), threads="1"), start(path, "--schur", "tiles"), start(path, *DIRECT_OFF)
        b = start(path, "--out", d("three"))
        ok = len(used(a)) == 1 and used(a)[0] >= 3 and not used(tiles) and not used(off) and meet(a, tiles) and meet(a, off) and abs(steps(a) - steps(tiles)) <= 2
        case(ok, name, f"exits {a[0]}, {tiles[0]}, {off[0]}; {used(a)} of {steps(a)} factorisations in machine numbers, {steps(tiles)} iterations with --schur tiles   expected 0 each, bounds that agree", a[1])
        same = read_file(d("one", "y.txt")) == read_file(d("three", "y.txt"))
        case(certified(b) and same, name + ": one thread and three", f"y.txt {'the same' if same else 'DIFFERENT'}", b[1])
        if name == "many saturated discs":
            first = start(path, "--save-start", d("start"))
            more = write("machine_more.cone", open(path).read() + "D 0.05 0 0 " + " ".join("%.6f" % random.Random(k).uniform(-1, 1) for k in range(420)) + "\n")
            hot, scratch = start(more, "--hot-start", d("start")), start(more)
            case(certified(first) and meet(hot, scratch) and "hot start: target reached" in hot[1], "a hot start", f"exits {first[0]}, {hot[0]}, {scratch[0]}; {steps(hot)} iterations, {steps(scratch)} from scratch", hot[1])
            r = start(path, "--gap-rule", "distance")
            case(r[0] in (0, 1) and not used(r), "not under --gap-rule distance", f"exit {r[0]}", r[1])
    path = problem("small", [191], 260, 5)
    r = start(path)
    case(certified(r) and not used(r), "not below 192 unknowns", f"exit {r[0]}", r[1])
    # one row 1e9 times as strong as the others next to them: the factor in machine numbers fails at once or soon, and the path goes on in double-double
    path = problem("strong", [200], 260, 6)
    text = open(path).read()
    strong = write("machine_strong_row.cone", text + "L 1e9 " + " ".join("%.6fe9" % random.Random(k).uniform(-1, 1) for k in range(200)) + "\n")
    a, tiles = start(strong, "--row-weights", "off"), start(strong, "--row-weights", "off", "--schur", "tiles")
    case(meet(a, tiles), "one row far stronger than the others", f"exits {a[0]}, {tiles[0]}; {used(a)} factorisations in machine numbers; {steps(a)} iterations, {steps(tiles)} with --schur tiles", a[1])
    # an objective whose path ends with the factor by QR: the path of the next begins with machine numbers again
    listed = write("machine_objectives.txt", CONE_LIST + "".join("%s: 0 %s\n" % (name, " ".join("%.3f" % random.Random(k * 1000 + q).uniform(-1, 1) for q in range(200))) for k, name in enumerate("abc")))
    r = start(problem("list", [200], 260, 9), "--no-center", "--gap", "1e-18", "--objectives", listed)
    counts = [int(v) for v in re.findall(r"(?m)^\[\S+\]   (\d+) factorisations? in machine numbers", r[1])]
    case(r[0] == 0 and len(counts) == 3 and min(counts) >= 5, "three objectives without a centring, gap 1e-18: each with machine numbers first", f"exit {r[0]}; {counts} factorisations in machine numbers", r[1])
    return failed, total


def none_multipliers(folder, sizes):
    """x_<j>.txt of a folder in SDPB's layout, for blocks of degree zero of these sizes: each as the upper triangle, column by column, an
    entry off the diagonal halved (the file holds twice the multiplier there)"""
    out = []
    for j, n in enumerate(sizes):
        values = [Fraction(v) for v in sdpb_table(os.path.join(folder, "x_%d.txt" % j))[2]]
        at = [(i, k) for k in range(n) for i in range(k + 1)]
        out.append([v if i == k else v / 2 for v, (i, k) in zip(values, at)])
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    failed = total = 0

    for name, exact, text, *more in TOYS:   # more: options of the command line, then a text the output must contain
        if text is None:
            exact, text = EXACT[name]
        path = write(name + ".cone", text)
        code, out = run([SCONE, "--cone", path, "--out", os.path.join(OUT, name), "--quiet", "--threads", "2"] + TEST_ARGS + (more[0] if more else []))
        m = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        bound = float(m.group(1)) if m else float("nan")
        feas = re.search(r"(\d+) of (\d+) constraints violated", out)
        eqs = re.search(r"equalities: (\d+) not satisfied", out)
        ok = (code == 0 and m is not None and abs(bound - exact) <= 1e-10 * max(1.0, abs(exact))
              and feas is not None and feas.group(1) == "0" and (eqs is None or eqs.group(1) == "0")
              and " undecided " not in out and (len(more) < 2 or more[1] in out))
        failed += report(ok, name, f"bound {bound:.14f}   exact {exact:.14f}   exit {code}", out)
        total += 1

    for name, text, y, want, extra in VERDICTS:
        path = write("verdict_" + name + ".cone", text)
        ypath = write_y("verdict_" + name + ".y.txt", y)
        code, out = run([SCONE, "--cone", path, "--eval-y", ypath, "--quiet", "--threads", "2"] + TEST_ARGS + extra)
        feas = re.search(r"(\d+) of (\d+) constraints violated", out)
        und = re.search(r"(\d+) undecided", out)
        eqs = re.search(r"equalities: (\d+) not satisfied", out)
        got = (int(feas.group(1)) if feas else -1, int(und.group(1)) if und else 0, int(eqs.group(1)) if eqs else 0)
        # (The exit status follows the check, 0 or 1; where the reader then refuses the file for solving, the run ends
        # with its message and status, 1 or 3, without the line "--eval-y: this y ...".)
        want_code = 0 if want == (0, 0, 0) else 1
        fine = code == want_code if "\n  --eval-y: this y " in out else code in (1, 3)
        failed += report(got == want and fine, name, f"violated, undecided, equalities not satisfied: {got}   expected {want}; exit {code}", out)
        total += 1

    for name, data, want_code, want_text in REFUSED:
        path = write("refused_" + name + ".cone", data)
        # (with the weights of the rows the last of these files is solved: the group "weights")
        code, out = run([SCONE, "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS + (WEIGHTS_OFF if name == "scales_too_far_apart" else []))
        failed += report(code == want_code and want_text in out, name, f"exit {code}   expected {want_code} and '{want_text}'", out)
        total += 1
    for name, opts, want_code, want_text in (("one_row_at_1e50", [], 0, "result: optimal to the requested tolerance, certified at high precision"),
                                             ("one_row_at_1e50_rule_distance", ["--gap-rule", "distance"], 1, ONE_ROW_AT_1E50_ADVICE)):
        path = write("refused_one_row_at_1e50.cone", ONE_ROW_1E50)
        code, out = run([SCONE, "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS + opts)
        failed += report(code == want_code and want_text in out and (want_code != 0 or solved(code, out, 3.0)), name, f"exit {code}   expected {want_code} and '{want_text}'", out)
        total += 1
    for name, data, want_text in (("two_errors_first_line", TWO_ERRORS, "line 8: 'x' is not a number"),
                                  ("two_errors_equality_first", TWO_KINDS, "line 5: 'x' is not a number")):
        path = write("refused_" + name + ".cone", data)
        outs = [run([SCONE, "--cone", path, "--quiet", "--threads", "4"] + TEST_ARGS) for _ in range(8)]
        wrong = [(c, o) for c, o in outs if c != 1 or want_text not in o]
        failed += report(not wrong, name, f"8 runs, expected '{want_text}' each time" + (f"; {len(wrong)} not so, the first with exit {wrong[0][0]}" if wrong else ""), wrong[0][1] if wrong else "")
        total += 1
    disc = write("options_disc.cone", DISC)
    empty = write("options_no_objective.txt", CONE_LIST + "# no objective here\n\n")
    no_first_line = write("options_no_first_line.txt", "# no objective here\n\n")
    for name, cmd, want_code, want_text in (
            ("metric_unknown_word", ["--metric", "All"], 2, "bad value 'All' of --metric"),
            ("schur_unknown_word", ["--schur", "Tiles"], 2, "bad value 'Tiles' of --schur (auto | tiles | dot)"),
            ("feas_not_positive", ["--feas", "0"], 2, "bad value '0' of --feas"),
            # a residual that double-double cannot reach: not a success, and the report says by how much (under
            # --gap-rule distance, the rule that has this tolerance)
            ("feas_out_of_reach", ["--gap-rule", "distance", "--feas", "1e-60", "--work", "dd"], 1, "ABOVE --feas 1.0e-60"),
            ("objectives_file_empty", ["--objectives", empty], 1, "no objective in this file"),
            # (a list without its first line is refused at line 1, whatever follows: it was written for scone 0.1)
            ("objectives_file_without_first_line", ["--objectives", no_first_line], 1, '%s, line 1: a list of objectives for a cone problem begins with the line "scone-objectives 3"' % no_first_line)):
        code, out = run([SCONE, "--cone", disc, "--quiet", "--threads", "2"] + TEST_ARGS + cmd)
        failed += report(code == want_code and want_text in out, name, f"exit {code}   expected {want_code} and '{want_text}'", out)
        total += 1

    py = checker_python()
    for name, text, y, want_code, want_texts, *opts in CHECKS if py else []:
        path = write("check_" + name + ".cone", text)
        ypath = write_y("check_" + name + ".y.txt", y)
        code, out = run([py, "-B", CHECKER] + (opts[0] if opts else []) + [path, ypath])
        failed += report(code == want_code and all(t in out for t in want_texts), "checker: " + name,
                         f"exit {code}   expected {want_code} and {want_texts}", out)
        total += 1

    # tools/check_cone.py with the problem file alone: the file is read by the rules of the format and nothing is evaluated.
    # A file that obeys them gets one line and exit status 0; one that does not, exit status 2 and the words of the solver.
    if py:
        code, out = run([py, "-B", CHECKER, write("check_alone_well_formed.cone", DISC)])
        failed += report(code == 0 and out.endswith("the file obeys the rules of the format: 2 variables, 1 record. No y file was given: nothing was evaluated.\n") and out.count("\n") == 1,
                         "checker: the problem file alone, a file that obeys the rules", f"exit {code}   expected 0 and one line", out)
        total += 1
        for name, data, _, want_text in [r for r in REFUSED if r[0] in ("comment_before_header", "size_fraction")]:
            path = write("check_alone_" + name + ".cone", data)
            code, out = run([py, "-B", CHECKER, path])
            solver = run([SCONE, "--cone", path, "--quiet", "--threads", "2"] + TEST_ARGS)
            failed += report(code == 2 and out == f"{path}, {want_text}\n" and want_text in solver[1], "checker: the problem file alone, " + name,
                             f"exit {code}   expected 2 and the one line of the solver, '{want_text[:60]}'", out)
            total += 1
        code, out = run([py, "-B", CHECKER])
        failed += report(code == 2 and "python3 check_cone.py problem.cone" in out, "checker: no file at all", f"exit {code}   expected 2 and the usage text", out)
        total += 1

    failed, total = map(sum, zip((failed, total), version_3_alone(py)))
    failed, total = map(sum, zip((failed, total), paper_appendix()))
    with without_weights():
        failed, total = [a + b for a, b in zip((failed, total), route_and_scales())]
    failed, total = [a + b for a, b in zip((failed, total), signs_commandline_advice())]
    failed, total = map(sum, zip((failed, total), opposite_records(py)))
    with without_weights():
        failed_r, total_r = routes()
    failed += failed_r
    total += total_r
    failed, total = map(sum, zip((failed, total), reader_and_final_check(py)))
    failed, total = map(sum, zip((failed, total), ladder_and_checker(py)))
    with centring_first():
        failed, total = map(sum, zip((failed, total), centring_and_fallback_start()))
    failed, total = map(sum, zip((failed, total), gap_rule_metric()))
    failed, total = map(sum, zip((failed, total), certificate_verdicts()))
    failed, total = map(sum, zip((failed, total), numbers_of_the_file()))
    failed, total = map(sum, zip((failed, total), sdpb_folder()))
    with without_weights(), centring_first():
        failed, total = map(sum, zip((failed, total), fast_qr_route()))
    failed, total = map(sum, zip((failed, total), command_line(py)))
    failed, total = map(sum, zip((failed, total), bounds_at_the_border()))
    failed, total = map(sum, zip((failed, total), second_attempt()))
    with without_weights(), centring_first():
        failed, total = map(sum, zip((failed, total), larger_starts()))
    with without_weights(), centring_first():
        failed, total = map(sum, zip((failed, total), larger_starts_same_run()))
    failed, total = map(sum, zip((failed, total), several_threads()))
    failed, total = map(sum, zip((failed, total), left_over_registration()))
    with without_weights():
        failed, total = map(sum, zip((failed, total), kept_beyond()))
    failed, total = map(sum, zip((failed, total), metric_all()))
    failed, total = map(sum, zip((failed, total), text_of_a_matrix_file()))
    with centring_first():
        failed, total = map(sum, zip((failed, total), weights_of_the_rows()))
    with centring_first():
        failed, total = map(sum, zip((failed, total), centred_point()))
    failed, total = map(sum, zip((failed, total), hot_start()))
    failed, total = map(sum, zip((failed, total), direct()))
    failed, total = map(sum, zip((failed, total), no_solution()))
    failed, total = map(sum, zip((failed, total), groups_of_unknowns()))
    failed, total = map(sum, zip((failed, total), factor_in_machine_numbers()))

    # The last case: every cone text that the suite wrote has the line 1 of version 3, but for the cases of line 1
    # (CONE_TEXTS_AS_WRITTEN).  A text left on version 1 or 2 would otherwise be refused at line 1, and a case that
    # reads only an exit status would pass without testing anything.
    others = CONE_TEXTS_OF_ANOTHER_VERSION
    failed += report(not others, "format: every cone text of the suite has the line 1 of version 3",
                     f"{len(others)} other: {', '.join(name for name, _ in others[:6])}" if others else "", "\n".join("%s: %s" % o for o in others))
    total += 1

    print(f"\n{total - failed} of {total} passed" + (f"   (SCONE_TEST_ARGS: {' '.join(TEST_ARGS)})" if TEST_ARGS else ""))
    if not py:
        print(f"({len(CHECKS) + 4} cases of tools/check_cone.py, and the cases of the other groups that need it, were not run: no python-flint; set SCONE_CHECK_PYTHON)")
    for note in NOT_RUN:
        print(note)
    sys.exit(1 if failed else 0)


# ---- the output folder in SDPB's layout (--outDir, --writeSolution) ------------------------------------------------
# scone's folder next to the folders that SDPB wrote for the same files (tests/data/sdpb_ref; its README.txt says what
# they are and how they were made): the same file names and layout, every number in SDPB's notation with SDPB's count of
# digits, the numbers to what the gaps of the two solvers allow, and the same binding blocks.  A relative gap of 1e-15
# fixes the objectives to twice the gap, but y, c_minus_By and x only to its square root at worst: the cases ask 1e-6
# there.  What is decided on a sign is decided in exact rational arithmetic.  The cases of the three large matrix
# files (60, 111 and 384 MB, not part of the tests) run when their archive of SDPB's files is there and the environment
# variable SCONE_SDPB_REF_PMP names the directories that hold the files (separated by ':'), each recognised by its size
# and its SHA-256.
import decimal
import hashlib
import json
import shutil
import tarfile
from fractions import Fraction

SDPB_REF = os.path.join(ROOT, "tests", "data", "sdpb_ref")
SDPB_OPTIMAL = "found primal-dual optimal solution"
# What scone writes as terminateReason, each with the exit status of a run with one objective, and whether
# primalObjective and dualityGap are numbers (an upper bound is given) or "inf".
SCONE_REASONS = {
    SDPB_OPTIMAL: (0, True),
    "not converged: the bounds are proved, the gap is not reached": (1, True),
    "not converged: the bounds are proved, the point is not confirmed by the solver's own check": (1, True),
    "not converged: no certificate, no upper bound is established": (1, False),
    "not converged: y is not shown to satisfy the constraints": (1, False),
    "solved by the estimate of --gap-rule distance, not certified": (0, True),
    "solved by --gap-rule distance with the diameter of the feasible set, not certified": (0, True),
    "not converged under --gap-rule distance: no upper bound is established": (1, False),
    "no solution: no y satisfies the constraints, proved with multipliers": (3, False),
}
SCONE_NOT_FEASIBLE = "not converged: y is not shown to satisfy the constraints"
SCONE_NO_SOLUTION = "no solution: no y satisfies the constraints, proved with multipliers"
SDPB_KEYS = ["terminateReason = ", "primalObjective = ", "dualObjective   = ", "dualityGap      = ", "primalError     = ", "dualError       = ", "Solver runtime  = "]
SDPB_GAP = Fraction(1, 10 ** 15)
SDPB_CLOSE = Fraction(1, 10 ** 6)
NOT_RUN = []   # what was not run, for the summary
# name, the size of the file in bytes, its SHA-256, blocks, SDPB's folders (the first at 768 bits with error thresholds
# of 1e-150, the second with the options of an outer loop around SDPB: 448 bits, default thresholds)
SDPB_LARGE = [
    ("111 unknowns", 60551710, "9e1ec62138031ea98a147553855b15ecb1366f16c82351775fd604f5415aebfc", 808, ("s00_strict", "s00_collab")),
    ("167 unknowns", 111335635, "fcff25dfe66e5789847f1752448129e3a9b7c11c7da204f535d47fa1a5855d1d", 1007, ("s167_strict", "s167_collab")),
    ("333 unknowns", 383780565, "1721593999e86ec3656db92fe859776235f211971423dc750e62abed6f96fbd0", 1667, ("s333_strict",)),
]
# What SDPB leaves in its folder and scone does not write: the files of its timing run (several MPI processes) or of an earlier run
# in the same folder, and c - B.y at checkpoints.
SDPB_NOT_WRITTEN = re.compile(r"^(c_minus_By\.\d+/.*|iterations\.\d+\.json|c_minus_By/c_minus_By\.\d+\.json)$")
SDPB_RECORD = re.compile(r'^\{ "iteration":\d+, "total_time": \d+\.\d{3}, "iter_time": \d+\.\d{3}(, "[A-Za-z_-]+": "[^"]*")+ \},?$')
SDPB_RECORD_KEYS = ["iteration", "total_time", "iter_time", "mu", "P-obj", "D-obj", "gap", "P-err", "p-err", "D-err", "R-err", "P-step", "D-step", "beta",
                    "Q_cond_number", "max_block_cond_number", "block_name", "phase", "stage"]   # SDPB's, in its order, then the two that scone adds
# the parser of out.txt of an outer (cutting-plane) loop around SDPB
SDPB_LOOP_PARSER = re.compile(r'^\s*([A-Za-z][A-Za-z0-9 _]*?)\s*=\s*(.+?)\s*;\s*$')


def sdpb_digits(bits):
    """SDPB's count of significant digits at a precision: this many in out.txt, c_minus_By.json and iterations.json, one fewer in
    the files of --writeSolution"""
    return int(math.ceil(bits * math.log10(2.0))) + 1


def sdpb_number(q, digits):
    """The Fraction q as SDPB writes a number with `digits` significant digits: the rule of number() in src/sdpb_out.hpp,
    written a second time.  (The first case of the group holds it against every number of SDPB's folders.)"""
    if q == 0:
        return "0"
    a = abs(q)
    p, d = a.numerator, a.denominator
    e = len(str(p)) - len(str(d))          # the decimal exponent is e or e - 1
    if (p < d * 10 ** e) if e >= 0 else (p * 10 ** (-e) < d):
        e -= 1
    shift = digits - 1 - e
    num, den = (p * 10 ** shift, d) if shift >= 0 else (p, d * 10 ** (-shift))
    m, r = divmod(num, den)
    if 2 * r > den or (2 * r == den and m % 2 == 1):
        m += 1
    ds = str(m)
    if len(ds) > digits:                   # the rounding has carried into a new digit
        ds, e = ds[:digits], e + 1
    if -4 <= e < digits:
        if e >= 0:
            whole, rest = ds[:e + 1], ds[e + 1:].rstrip("0")
        else:
            whole, rest = "0", ("0" * (-e - 1) + ds).rstrip("0")
        text = whole + ("." + rest if rest else "")
    else:
        rest = ds[1:].rstrip("0")
        text = ds[0] + ("." + rest if rest else "") + "e" + ("-" if e < 0 else "+") + "%02d" % abs(e)
    return ("-" if q < 0 else "") + text


def sdpb_significant(text):
    """the number of significant digits that a number is written with"""
    return len(re.split("[eE]", text.lstrip("-"))[0].replace(".", "").lstrip("0")) or 1


def sdpb_table(path):
    """A file "<r> <c>", then r c numbers, one on each line, a line end after the last: (r, c, the numbers as text).  None if
    the file is laid out in another way."""
    with open(path) as f:
        lines = f.read().split("\n")
    head = lines[0].split(" ")
    if len(head) != 2 or not all(h.isdigit() for h in head):
        return None
    r, c = int(head[0]), int(head[1])
    if len(lines) != r * c + 2 or lines[-1] != "" or any(" " in ln or ln == "" for ln in lines[1:-1]):
        return None
    return r, c, lines[1:-1]


def sdpb_out_txt(path):
    """out.txt: seven lines "key = value;", each ended by a line end: the pairs (the line up to its value, the value).  None otherwise."""
    with open(path) as f:
        lines = f.read().split("\n")
    pairs = [re.match(r"^([A-Za-z ]+= )(.*);$", ln) for ln in lines[:-1]]
    if len(lines) != 8 or lines[-1] != "" or not all(pairs):
        return None
    return [(m.group(1), m.group(2)) for m in pairs]


def sdpb_blocks(folder):
    with open(os.path.join(folder, "c_minus_By", "c_minus_By.json")) as f:
        return json.load(f)["c_minus_By"]


def sdpb_files(folder):
    found = []
    for base, _, names in os.walk(folder):
        found += [os.path.relpath(os.path.join(base, n), folder).replace(os.sep, "/") for n in names]
    return sorted(found)


def sdpb_matrix(flat):
    """a block of c_minus_By, the upper triangle column by column: its size, its entries, the matrix"""
    vals = [Fraction(v) for v in flat]
    d = int(round((math.sqrt(8 * len(vals) + 1) - 1) / 2))
    if d * (d + 1) // 2 != len(vals):
        raise ValueError("%d numbers are not the upper triangle of a matrix" % len(vals))
    M = [[None] * d for _ in range(d)]
    it = iter(vals)
    for j in range(d):
        for i in range(j + 1):
            M[i][j] = M[j][i] = next(it)
    return d, vals, M


def sdpb_positive_definite(M):
    """exactly: by elimination, every pivot positive"""
    A = [row[:] for row in M]
    for k in range(len(A)):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, len(A)):
            f = A[i][k] / A[k][k]
            for j in range(k + 1, len(A)):
                A[i][j] -= f * A[k][j]
    return True


def sdpb_binding(flat, tol=Fraction(1, 1000)):
    """The verdict of an outer (cutting-plane) loop on a block of c_minus_By: binding if the smallest
    eigenvalue is at most tol times the largest |entry| (1 if all entries are zero), inert above that; the loop's tolerance
    is 1e-3 for both.  Decided exactly: the smallest eigenvalue of M is above t exactly when M - t is positive definite."""
    d, vals, M = sdpb_matrix(flat)
    scale = max(abs(v) for v in vals) or Fraction(1)
    for i in range(d):
        M[i][i] -= tol * scale
    return not sdpb_positive_definite(M)


def sdpb_tight(flat, tq=Fraction(1, 10 ** 6)):
    """A second measure, used in analysis scripts: a 2 x 2 block (f00, f10, f11) is tight if
    q = (f00 f11 - f10^2) / (f00 f11) < 1e-6; a larger block if the smallest eigenvalue of the matrix divided on both sides
    by the square roots of its diagonal is below 1e-6, which is: M - 1e-6 diag(M) is not positive definite.  None where the
    measure does not exist (a 1 x 1 block, a diagonal entry that is not positive)."""
    d, vals, M = sdpb_matrix(flat)
    if d < 2 or any(M[i][i] <= 0 for i in range(d)):
        return None
    if d == 2:
        return (M[0][0] * M[1][1] - M[0][1] * M[0][1]) / (M[0][0] * M[1][1]) < tq
    for i in range(d):
        M[i][i] -= tq * M[i][i]
    return not sdpb_positive_definite(M)


def sdpb_references():
    """SDPB's folders, unpacked into build/tests/sdpb_ref: label -> (the folder, the precision in bits that SDPB used).
    The archive with SDPB's folders for the three large files is not part of every copy of the tests: without it
    its labels are not in the result, and the cases that need them are skipped (NOT_RUN says so).  It is any archive
    sdpb_*.tar.xz that stands in tests/data/sdpb_ref next to the two that are always there."""
    dest = os.path.join(OUT, "sdpb_ref")
    shutil.rmtree(dest, ignore_errors=True)
    refs = {}
    always = ["sdpb_small.tar.xz", "sdpb_boundary.tar.xz"]
    for name in always + sorted(n for n in os.listdir(SDPB_REF) if n.startswith("sdpb_") and n.endswith(".tar.xz") and n not in always):
        with tarfile.open(os.path.join(SDPB_REF, name), "r:xz") as tar:
            for member in tar.getmembers():
                target = os.path.normpath(os.path.join(dest, member.name))
                if not member.isfile() or not target.startswith(dest + os.sep):
                    raise ValueError("%s: unexpected member %s" % (name, member.name))
                os.makedirs(os.path.dirname(target), exist_ok=True)
                with open(target, "wb") as f:
                    f.write(tar.extractfile(member).read())
                refs[member.name.split("/")[0]] = None
    for label in refs:
        with open(os.path.join(dest, label, "run.txt")) as f:
            run_txt = dict(ln.rstrip("\n").split("=", 1) for ln in f if "=" in ln)
        refs[label] = (os.path.join(dest, label, "out"), 64 * ((int(run_txt["precision"]) + 63) // 64))   # (SDPB rounds its precision up to a multiple of 64)
    return refs


def sdpb_strings(folder, bits):
    """every number of an output folder of SDPB, as text, with the count of digits it was printed with"""
    P1 = sdpb_digits(bits)
    for rel in sdpb_files(folder):
        path = os.path.join(folder, rel)
        if rel == "out.txt":
            if os.path.getsize(path) == 0:   # (a run that SDPB ended with an error: it empties out.txt when it starts)
                continue
            for _, value in sdpb_out_txt(path)[1:6]:
                yield rel, value, P1
        elif rel.endswith("c_minus_By.json"):
            with open(path) as f:
                for blk in json.load(f)["c_minus_By"]:
                    for value in blk:
                        yield rel, value, P1
        elif rel.startswith("iterations."):
            with open(path) as f:
                for rec in json.load(f):
                    for key, value in rec.items():
                        if isinstance(value, str) and key not in ("block_name", "phase", "stage"):
                            yield rel, value, P1
        elif rel.endswith(".txt"):
            for value in sdpb_table(path)[2]:
                yield rel, value, P1 - 1


def sdpb_binary(text):
    """the number is a binary fraction: the denominator of its value is a power of two, and its decimal digits end where its binary digits end"""
    d = Fraction(text).denominator
    return d & (d - 1) == 0


# The fewest digits of a file of binary fractions printed whole that sdpb_layout takes in place of SDPB's count: such
# files of the small files have 176 to 185 digits at 768 bits, a y held in double or double-double about 53 or 106.
SDPB_BINARY_LEAST = 150


def sdpb_layout(mine, theirs, prec, same_bits, only=None, exact=None, least=0):
    """scone's folder against SDPB's for the same file and the same --writeSolution: what is not laid out as SDPB lays it out
    (a list of findings; empty if nothing).  only: the files that scone's folder must hold, if SDPB's folder was written with
    another list or is not kept in full.
    exact: None, or a list.  With a list, y.txt, z.txt or c_minus_By.json with fewer digits than SDPB's at the same precision,
    but not fewer than least, is no finding where every number of the file is a binary fraction (sdpb_binary), and the file
    is named in the list.  The writer prints a number with all its digits up to SDPB's count, and a binary fraction of fewer
    digits ends before it: under the default, on a matrix file with blocks of both kinds whose change of variables the
    exact products modulo primes compute, the solver holds y as a binary fraction of about 180 bits, whose 232 digits at
    768 bits end in zeros that SDPB's notation leaves out; z, and c - B.y of a file whose numbers are binary fractions, are
    then such numbers too.  A number that is no binary fraction is rounded to SDPB's count, and that count is asked of the
    file."""
    P1 = sdpb_digits(prec)
    wrong = []

    def count_differs(rel, values, theirs_values):
        """the counts of digits of the two files differ, other than as a file of binary fractions printed whole (see above)"""
        a, b = max(map(sdpb_significant, values)), max(map(sdpb_significant, theirs_values))
        if a == b:
            return False
        if exact is not None and least <= a < b and all(sdpb_binary(v) for v in values):
            exact.append("%s (%d digits, SDPB's %d)" % (rel, a, b))
            return False
        return True
    names = sdpb_files(mine)
    expected = sorted(only) if only else [n for n in sdpb_files(theirs) if not SDPB_NOT_WRITTEN.match(n)]
    if names != expected:
        wrong.append("files %s, SDPB wrote %s" % (sorted(set(names) - set(expected)), sorted(set(expected) - set(names))))
    canonical = lambda text, digits: sdpb_number(Fraction(text), digits) == text
    for rel in names:
        path, ref = os.path.join(mine, rel), os.path.join(theirs, rel)
        if rel not in expected:
            continue
        if rel == "out.txt":
            a, b = sdpb_out_txt(path), sdpb_out_txt(ref)
            if a is None or [k for k, _ in a] != [k for k, _ in b] or [k for k, _ in a] != SDPB_KEYS:
                wrong.append("out.txt: not SDPB's seven lines")
                continue
            # (without an upper bound to give, scone writes "inf" for primalObjective and dualityGap: its words say when)
            upper = SCONE_REASONS.get(a[0][1].strip('"'), (None, True))[1]
            values = [v for i, (_, v) in enumerate(a[1:6]) if upper or i not in (0, 2)]
            if not upper and (a[1][1], a[3][1]) != ("inf", "inf"):
                wrong.append("out.txt: a run without an upper bound gives primalObjective %s and dualityGap %s" % (a[1][1][:12], a[3][1][:12]))
            if not (a[0][1].startswith('"') and a[0][1].endswith('"')) or not all(canonical(v, P1) for v in values) or not a[6][1].isdigit():
                wrong.append("out.txt: a value that is not written as SDPB writes it")
            with open(path) as f:   # the parser of the outer loop finds the same keys in both
                keys = [m.group(1) for m in map(SDPB_LOOP_PARSER.match, f) if m]
            if keys != [k.rstrip(" =") for k in SDPB_KEYS]:
                wrong.append("out.txt: the parser of the outer loop reads the keys %s" % keys)
        elif rel == "c_minus_By/c_minus_By.json":
            with open(path) as f:
                text = f.read()
            data = json.loads(text)
            theirs_blocks = sdpb_blocks(theirs)
            if list(data) != ["c_minus_By"] or text != json.dumps(data, separators=(",", ":")):
                wrong.append("c_minus_By.json: not one object without any white space")
            elif [len(b) for b in data["c_minus_By"]] != [len(b) for b in theirs_blocks]:
                wrong.append("c_minus_By.json: other blocks than SDPB's, or of other sizes")
            elif not all(isinstance(v, str) and canonical(v, P1) for b in data["c_minus_By"] for v in b):
                wrong.append("c_minus_By.json: a number that is not a string in SDPB's notation")
            elif same_bits and count_differs("c_minus_By.json", [v for b in data["c_minus_By"] for v in b], [v for b in theirs_blocks for v in b]):
                wrong.append("c_minus_By.json: another count of digits than SDPB's")
        elif rel == "iterations.json":
            with open(path) as f:
                text = f.read()
            theirs_lines = ["[", "]"]
            if os.path.exists(ref):
                with open(ref) as f:
                    theirs_lines = f.read().split("\n")
            records = json.loads(text)
            lines = text.split("\n")
            if not (lines[0] == "[" and lines[-1] == "]" and len(lines) == len(records) + 2 and all(SDPB_RECORD.match(ln) for ln in lines[1:-1])
                    and theirs_lines[0] == "[" and theirs_lines[-1] == "]" and all(SDPB_RECORD.match(ln) for ln in theirs_lines[1:-1])):
                wrong.append("iterations.json: not SDPB's lines")
            elif not all(rec["iteration"] == i + 1 and isinstance(rec["total_time"], float) and isinstance(rec["iter_time"], float)
                         and [k for k in SDPB_RECORD_KEYS if k in rec] == list(rec)
                         and all(isinstance(v, str) for k, v in rec.items() if k not in ("iteration", "total_time", "iter_time"))
                         and all(canonical(v, 17) for k, v in rec.items() if isinstance(v, str) and k not in ("phase", "stage")) for i, rec in enumerate(records)):
                wrong.append("iterations.json: a record that is not laid out as SDPB's records")
        else:
            a, b = sdpb_table(path), sdpb_table(ref)
            if a is None or a[:2] != b[:2]:
                wrong.append("%s: not SDPB's lines" % rel)
            elif not all(canonical(v, P1 - 1) for v in a[2]):
                wrong.append("%s: a number that is not in SDPB's notation" % rel)
            elif same_bits and rel in ("y.txt", "z.txt") and count_differs(rel, a[2], b[2]):
                wrong.append("%s: another count of digits than SDPB's" % rel)
    return wrong


def sdpb_numbers(mine, theirs, exact=None, scales=None):
    """The numbers of scone's folder against those of SDPB's folder: what differs by more than the two gaps allow (a list of
    findings), and the largest differences found, for the report.  exact: the known y, if there is one.
    scales: for every block the size of the terms that make up its entries (sdpb_scales).  Without it a block is measured
    against its own largest entry in SDPB's file, which is right for a disc or a larger block and wrong for a linear row
    that is binding, whose one entry is zero to the gap in both solvers."""
    wrong, seen = [], {}
    names = sdpb_files(mine)
    a, b = dict(sdpb_out_txt(os.path.join(mine, "out.txt"))), dict(sdpb_out_txt(os.path.join(theirs, "out.txt")))
    if a[SDPB_KEYS[0]] != '"%s"' % SDPB_OPTIMAL or b[SDPB_KEYS[0]] != '"%s"' % SDPB_OPTIMAL:
        wrong.append("terminateReason %s, SDPB %s" % (a[SDPB_KEYS[0]], b[SDPB_KEYS[0]]))
    for key in SDPB_KEYS[1:3]:   # the two objectives: each within the gap of the optimum, in both solvers
        diff, size = abs(Fraction(a[key]) - Fraction(b[key])), max(1, abs(Fraction(b[key])))
        seen[key.split()[0]] = diff / size
        if diff > 2 * SDPB_GAP * size:
            wrong.append("%s differs from SDPB's by %.2e" % (key.split()[0], diff))
    if not Fraction(a[SDPB_KEYS[3]]) < SDPB_GAP:
        wrong.append("dualityGap %s" % a[SDPB_KEYS[3]][:12])
    for rel in ("y.txt", "z.txt"):
        if rel not in names:
            continue
        va, vb = [Fraction(v) for v in sdpb_table(os.path.join(mine, rel))[2]], [Fraction(v) for v in sdpb_table(os.path.join(theirs, rel))[2]]
        size = max(abs(v) for v in vb)
        seen[rel] = max(abs(u - v) for u, v in zip(va, vb)) / size
        if len(va) != len(vb) or seen[rel] > SDPB_CLOSE:
            wrong.append("%s differs from SDPB's by %.2e of its largest component" % (rel, seen[rel]))
        if exact and rel == "y.txt" and max(abs(u - v) for u, v in zip(va, exact)) > Fraction(1, 10 ** 12):
            wrong.append("y.txt is not the exact solution to 1e-12")
    # c - B.y and Y: each block on its own scale; x and X: on the scale of the largest multiplier of the problem
    ca, cb = sdpb_blocks(mine), sdpb_blocks(theirs)
    scale = lambda j, block: scales[j] if scales else (max(abs(Fraction(v)) for v in block) or 1)
    seen["c_minus_By"] = max(max(abs(Fraction(u) - Fraction(v)) for u, v in zip(x, y)) / scale(j, y) for j, (x, y) in enumerate(zip(ca, cb)))
    if seen["c_minus_By"] > SDPB_CLOSE:
        wrong.append("c_minus_By differs from SDPB's by %.2e of the scale of a block" % seen["c_minus_By"])
    for kind in ("x_", "X_matrix_", "Y_matrix_"):
        numbered = sorted((int(re.search(r"(\d+)\.txt$", n).group(1)), n) for n in names if n.startswith(kind))
        if not numbered:
            continue
        pairs = [(j, [Fraction(v) for v in sdpb_table(os.path.join(mine, n))[2]], [Fraction(v) for v in sdpb_table(os.path.join(theirs, n))[2]]) for j, n in numbered]
        whole = max(max(abs(v) for v in y) for _, _, y in pairs) or 1
        seen[kind] = max(max(abs(u - v) for u, v in zip(x, y)) / (scale(j // 2, y) if kind == "Y_matrix_" else whole) for j, x, y in pairs)
        if seen[kind] > SDPB_CLOSE:
            wrong.append("%s*.txt differ from SDPB's by %.2e" % (kind, seen[kind]))
    return wrong, ", ".join("%s %.1e" % (k.rstrip("_"), float(v)) for k, v in seen.items())


def sdpb_verdicts(folder):
    """the two readings of c_minus_By: the blocks that the outer loop calls binding, and those that the second measure calls tight"""
    blocks = sdpb_blocks(folder)
    return [j for j, b in enumerate(blocks) if sdpb_binding(b)], [j for j, b in enumerate(blocks) if sdpb_tight(b)]


def sdpb_multiplier_equation(pmp_path, folder, scalings=None, number=Fraction):
    """From the matrix file and the x_<j>.txt of a folder, exactly: the residual b_n + sum_j <L_j, dM_j/dy_n> for every free
    variable n, the objective vector b, and sum_j <L_j, M_j(z)> with M_j(z) taken from c_minus_By (the complementarity).  x holds
    L_j / s_j on the diagonal and 2 L_j / s_j off it, in the order of c_minus_By; s_j: the sample scalings (1 if not given).
    number: Fraction, or decimal.Decimal in a context that refuses to round (faster on a large file; the numbers of the files
    are finite decimals)."""
    with open(pmp_path) as f:
        pmp = json.load(f)
    nrm, obj = [number(v) for v in pmp["normalization"]], [number(v) for v in pmp["objective"]]
    nz = len(nrm)
    i0 = max(range(nz), key=lambda k: (abs(nrm[k]), -k))
    b = [obj[k] - nrm[k] * (obj[i0] / nrm[i0]) for k in range(nz) if k != i0]
    resid = list(b)
    comp = number(0)
    blocks = sdpb_blocks(folder)
    for j, blk in enumerate(pmp["PositiveMatrixWithPrefactorArray"]):
        pol = blk["polynomials"]
        s = number(scalings[j]) if scalings else number(1)
        x = [number(v) for v in sdpb_table(os.path.join(folder, "x_%d.txt" % j))[2]]
        for c in range(len(pol)):
            for r in range(c + 1):
                t = c * (c + 1) // 2 + r
                weight = x[t] * s              # L on the diagonal, 2 L off it: the entry and its mirror image together
                comp += weight * number(blocks[j][t]) / s
                if weight == 0:
                    continue
                entry = [number(v[0]) for v in pol[r][c]]
                const = entry[i0] / nrm[i0]
                kk = 0
                for k in range(nz):
                    if k != i0:
                        resid[kk] += weight * (entry[k] - nrm[k] * const)
                        kk += 1
    return resid, b, comp


def sdpb_scales(pmp_path, ystrings, scalings=None):
    """for every block of a matrix file: the largest sum of the sizes of the terms of an entry at the y of a y.txt, times the
    sample scaling of the block if it has one: the size of what the entries of c_minus_By are made of"""
    _, blocks = sdpb_exact_blocks(pmp_path, ystrings)
    return [max(size for _, size in blk) * (Fraction(scalings[j]) if scalings else 1) or 1 for j, blk in enumerate(blocks)]


def sdpb_exact_blocks(pmp_path, ystrings):
    """c - B.y of a matrix file whose blocks have the prefactor 1, exactly, at the y of a y.txt: per block the entries in the
    order of c_minus_By, and per entry the sum of the sizes of its terms"""
    with open(pmp_path) as f:
        pmp = json.load(f)
    nrm = [Fraction(v) for v in pmp["normalization"]]
    nz = len(nrm)
    i0 = max(range(nz), key=lambda k: (abs(nrm[k]), -k))
    y = [Fraction(v) for v in ystrings]
    z = y[:i0] + [Fraction(0)] + y[i0:]
    z[i0] = (1 - sum(nrm[k] * z[k] for k in range(nz))) / nrm[i0]
    out = []
    for blk in pmp["PositiveMatrixWithPrefactorArray"]:
        pol = blk["polynomials"]
        terms = [[Fraction(v[0]) * z[k] for k, v in enumerate(pol[r][c])] for c in range(len(pol)) for r in range(c + 1)]
        out.append([(sum(t), sum(abs(v) for v in t)) for t in terms])
    return z, out


def sdpb_mask(report):
    """a report without its times"""
    report = re.sub(r"\(path: scaling [^)]*\)", "(path: T)", report)
    report = re.sub(r"(?m)^time: .*$", "time: T", report)
    return re.sub(r"\d+\.\d+(?= s\b)", "T", report)


def sdpb_folder():
    """the output folder in SDPB's layout: --outDir and --writeSolution on matrix files, against folders written by SDPB"""
    failed = total = 0

    def case(ok, name, what, out=""):
        nonlocal failed, total
        failed += report(ok, "sdpb folder: " + name, what, out)
        total += 1

    try:
        refs = sdpb_references()
    except Exception as e:   # (the archives are part of the tests: nothing below can run without them)
        case(False, "SDPB's reference folders", "tests/data/sdpb_ref could not be unpacked: %s" % e)
        return failed, total
    ref_file = lambda name: os.path.join(SDPB_REF, name)
    work = os.path.join(OUT, "sdpb_out")
    for base, dirs, _ in os.walk(work):   # (two cases close a folder for a moment: a run of the group that was stopped there has left it closed)
        for d in dirs:
            os.chmod(os.path.join(base, d), 0o755)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    # a command line that names --outDir and --writeSolution itself keeps them, whatever SCONE_TEST_ARGS holds
    pmp = lambda path, opts, args=None: run([SCONE, "--pmp", path, "--quiet", "--threads", "2"] + (TEST_ARGS if args is None else args) + opts)
    preset = any(a in ("--outDir", "-o", "--writeSolution") or a.startswith("--outDir=") or a.startswith("--writeSolution=") for a in TEST_ARGS)

    # ---- the rule for numbers, against every number that SDPB wrote in the folders of the small files ----
    count, bad = 0, []
    for label in sorted(refs):
        folder, bits = refs[label]
        for rel, value, digits in sdpb_strings(folder, bits):
            count += 1
            if sdpb_number(Fraction(value), digits) != value or sdpb_significant(value) > digits:
                bad.append("%s/%s: %s" % (label, rel, value[:40]))
    enough = 40000 if "s00_strict" in refs else 20000   # (the folders of the three large files hold about half of these numbers)
    case(not bad and count > enough, "the notation of numbers is SDPB's", f"{count} numbers of {len(refs)} folders of SDPB, {len(bad)} that the rule does not give back" + (": " + bad[0] if bad else ""))

    # ---- the small files: every file of the folder against SDPB's ----
    # name, matrix file, --prec, SDPB's folder, the exact y if known, the blocks that are binding, the blocks that are tight
    third = lambda *v: [Fraction(x) for x in v]   # (the exact solution of the hand-written problem)
    small = [
        ("tiny", "tiny.json", 768, "t_strict", third("3/5", "4/5"), [1], [1]),
        ("tiny at 448 bits", "tiny.json", 448, "t_w1", third("3/5", "4/5"), [1], [1]),
        ("tiny with constant blocks", "tiny_const.json", 448, "c_const", third("3/5", "4/5"), [3], [3]),
        ("tiny, normalization (1, 0, 0)", "tiny_e1.json", 448, "c_e1", third("3/5", "4/5"), [1], [1]),
        ("tiny with sample scalings", "tiny_scaled.json", 448, "t_scaled", third("3/5", "4/5"), [1], [1]),
        ("medium", "medium.json", 768, "m_strict", None, [4, 27, 28, 43, 47], [4, 27, 28, 43, 47]),
        ("medium at 448 bits", "medium.json", 448, "m_loop", None, [4, 27, 28, 43, 47], [4, 27, 28, 43, 47]),
    ]
    scalings = {"tiny_scaled.json": ["3", "1/2", "7"]}
    for name, file, prec, label, exact, binding, tight in small:
        out_dir = os.path.join(work, label)
        code, out = pmp(ref_file(file), ["--gap", "1e-15", "--prec", str(prec), "--outDir", out_dir, "--writeSolution", "x,y,z,X,Y"])
        theirs, bits = refs[label]
        if code != 0 or not os.path.exists(os.path.join(out_dir, "out.txt")):
            case(False, name, f"exit {code}   expected 0 and the folder", out)
            continue
        # (a file of binary fractions printed whole can have fewer digits than SDPB's, but not fewer than SDPB_BINARY_LEAST:
        # sdpb_layout, exact; it is named in the line)
        shorter = []
        wrong = sdpb_layout(out_dir, theirs, prec, prec == bits, exact=shorter, least=SDPB_BINARY_LEAST)
        case(not wrong, name + ": files and layout", f"{len(sdpb_files(out_dir))} files against SDPB's folder {label}"
             + ("; binary fractions printed whole, with fewer digits than SDPB's: " + ", ".join(shorter) if shorter else "") + ("; " + "; ".join(wrong) if wrong else ""), out)
        # Y_matrix is the block without its sample scaling: for it the scales are those of the unscaled blocks
        block_scales = sdpb_scales(ref_file(file), sdpb_table(os.path.join(theirs, "y.txt"))[2], scalings.get(file))
        wrong, seen = sdpb_numbers(out_dir, theirs, exact, block_scales)
        case(not wrong, name + ": numbers", "largest differences from SDPB's: " + seen + ("; " + "; ".join(wrong) if wrong else ""), out)
        mine_v, theirs_v = sdpb_verdicts(out_dir), sdpb_verdicts(theirs)
        case(mine_v == theirs_v and mine_v == (binding, tight), name + ": binding blocks",
             f"by the rule of the outer loop {mine_v[0]}, SDPB's file {theirs_v[0]}; by q and the normalised eigenvalue {mine_v[1]}, SDPB's file {theirs_v[1]}", out)
        # the multipliers satisfy their equation in the variables of the file, and are complementary to the blocks
        resid, b, comp = sdpb_multiplier_equation(ref_file(file), out_dir, [Fraction(v) for v in scalings[file]] if file in scalings else None)
        resid, size = max(abs(v) for v in resid), max(abs(v) for v in b)
        mine_out = dict(sdpb_out_txt(os.path.join(out_dir, "out.txt")))
        ok = resid <= Fraction(1, 10 ** 12) * size and 0 <= comp <= SDPB_GAP * 10
        case(ok, name + ": the multiplier equation", f"largest |b_n + sum_j <L_j, dM_j/dy_n>| {float(resid):.1e} (|b| up to {float(size):.3g}); sum_j <L_j, M_j> {float(comp):.1e}", out)
        # what a script that reads these files as plain decimal numbers needs: no line of y.txt and z.txt in exponent notation
        lines = sdpb_table(os.path.join(out_dir, "y.txt"))[2] + sdpb_table(os.path.join(out_dir, "z.txt"))[2]
        case(not any("e" in ln.lower() for ln in lines) and mine_out[SDPB_KEYS[0]] == '"%s"' % SDPB_OPTIMAL, name + ": y.txt and z.txt in plain notation",
             f"{len(lines)} lines, {sum('e' in ln.lower() for ln in lines)} with an exponent", out)
    # The two files at 768 bits under --metric unitarity (Gram-Schmidt at --prec over the rows of the bounding blocks): y,
    # z and c_minus_By are numbers of 768 bits with SDPB's count of digits, asked of every file (no exception for binary
    # fractions).
    for name, file, label in (("tiny", "tiny.json", "t_strict"), ("medium", "medium.json", "m_strict")):
        out_dir = os.path.join(work, label + "_unitarity")
        code, out = pmp(ref_file(file), ["--gap", "1e-15", "--prec", "768", "--outDir", out_dir, "--writeSolution", "x,y,z,X,Y"] + UNITARITY)
        theirs, bits = refs[label]
        folder_there = code == 0 and os.path.exists(os.path.join(out_dir, "out.txt"))
        wrong = sdpb_layout(out_dir, theirs, 768, bits == 768) if folder_there else ["exit %d, or no folder" % code]
        case(not wrong and bits == 768, name + ", --metric unitarity: files and layout, with SDPB's count of digits",
             f"{len(sdpb_files(out_dir)) if folder_there else 0} files against SDPB's folder {label} ({bits} bits)" + ("; " + "; ".join(wrong) if wrong else ""), out)
    tiny = ref_file("tiny.json")

    # ---- the list of --writeSolution, and the spellings of the two options ----
    for name, opts, label in (
            ("--writeSolution y,z", ["--outDir", "@", "--writeSolution", "y,z"], "t_yz"),
            ("-o and --writeSolution=y,z", ["-o", "@", "--writeSolution=y,z"], "t_yz"),
            ("--outDir=DIR, blanks in the list", ["--outDir=@", "--writeSolution", "z y"], "t_yz"),
            ("an empty list", ["--outDir", "@", "--writeSolution", ""], "c_empty"),
            ("--writeSolution=", ["--outDir", "@", "--writeSolution="], "c_empty"),
            ("the default list is x,y", ["--outDir", "@"], "t_def")):
        if name.startswith("the default") and preset:
            continue   # (SCONE_TEST_ARGS names a list: there is no default to see)
        out_dir = os.path.join(work, "list_%d" % total)
        code, out = pmp(tiny, ["--gap", "1e-15", "--prec", "448"] + [o.replace("@", out_dir) for o in opts])
        wrong = sdpb_layout(out_dir, refs[label][0], 448, True) if code == 0 and os.path.isdir(out_dir) else ["no folder"]
        case(code == 0 and not wrong, name, f"exit {code}; files {sdpb_files(out_dir) if os.path.isdir(out_dir) else None}" + ("; " + "; ".join(wrong) if wrong else ""), out)

    # ---- the command line ----
    out_dir = os.path.join(work, "refused")
    for name, opts, wants in (
            ("a word in the list that is no file", ["--outDir", out_dir, "--writeSolution", "y,q"], ["bad value 'y,q' of --writeSolution: a list of x, y, z, X and Y", "'q' is none of them"]),
            ("--outDir without a name", ["--outDir", ""], ["bad value '' of --outDir"]),
            ("--out and --outDir on one directory", ["--out", out_dir, "--outDir", out_dir + "/"], ["--out and --outDir name the same directory"])):
        code, out = pmp(tiny, opts)
        case(code == 2 and all(w in out for w in wants) and out.count("\n") == 1 and not os.path.exists(out_dir), name, f"exit {code}   expected 2, one line with {wants}, and nothing written", out)
    code, out = pmp(tiny, ["--writeSolution", "y"], args=[])   # (without SCONE_TEST_ARGS, which may name --outDir)
    case(code == 2 and "--writeSolution names the files that go into the directory of --outDir" in out and out.count("\n") == 1, "--writeSolution without --outDir",
         f"exit {code}   expected 2 and one line", out)
    code, out = run([SCONE])
    case(code == 2 and " --outDir " in out and " --writeSolution " in out and " -o " in out, "the usage text lists the two options", f"exit {code}", out)
    disc = write("sdpb_out_disc.cone", DISC)
    plain, with_options = solve(disc, []), solve(disc, ["--outDir", out_dir, "--writeSolution", "y,z"])
    # (the run says, in one line on the standard error, that the folder is for a matrix file; the report is the same)
    note = "NOTE: --outDir is for a matrix file (--pmp): nothing is written to"
    said = [line for line in with_options[1].split("\n") if line.startswith(note)]
    rest = "\n".join(line for line in with_options[1].split("\n") if not line.startswith(note))
    case(plain[0] == 0 and sdpb_mask(plain[1]) == sdpb_mask(rest) and len(said) == 1 and with_options[0] == 0 and not os.path.exists(out_dir),
         "a native file: accepted, nothing written, and the run says so",
         f"exit {with_options[0]}; the report is {'the same' if sdpb_mask(plain[1]) == sdpb_mask(rest) else 'ANOTHER'} with the options; {len(said)} line(s) say so; folder {'absent' if not os.path.exists(out_dir) else 'WRITTEN'}", with_options[1])
    # a folder that cannot be made: exit status 5 (that of --out) and its name, at once: before the file is read, as SDPB does
    blocker = write("sdpb_out_a_file", "not a directory\n")
    code, out = pmp(tiny, ["--outDir", os.path.join(blocker, "sub")])
    case(code == 5 and out == os.path.join(blocker, "sub") + ": Not a directory\n", "a folder that cannot be made",
         f"exit {code}   expected 5 and one line, the name of what could not be made, before anything is read", out)

    # ---- --out is the same with --outDir next to it or without: the same bytes, the same report ----
    alone, both = os.path.join(work, "out_alone"), os.path.join(work, "out_both")
    args = [] if preset else None   # (if SCONE_TEST_ARGS names --outDir, the run without it must leave them all out)
    res_a = pmp(tiny, ["--gap", "1e-15", "--out", alone], args=args)
    res_b = pmp(tiny, ["--gap", "1e-15", "--out", both, "--outDir", os.path.join(work, "next_to_out"), "--writeSolution", "x,y,z,X,Y"], args=args)
    same_y = res_a[0] == res_b[0] == 0 and read_file(os.path.join(alone, "y.txt")) == read_file(os.path.join(both, "y.txt"))
    lines_a, lines_b = [read_file(os.path.join(d, "out.txt")).split(b"\n") for d in (alone, both)] if same_y else ([], [None])
    same_out = lines_a[:6] == lines_b[:6] and len(lines_a) == len(lines_b) == 8
    # (the report of the run with --outDir has one line more, which names the folder that was written: exactly that line
    # is let pass, once, and nothing else)
    folder_line = "  wrote %s: the output folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json and the files of --writeSolution x,y,z,X,Y)" % os.path.join(work, "next_to_out")
    report_b = sdpb_mask(res_b[1]).replace(both, "DIR").split("\n")
    same_report = report_b.count(folder_line) == 1 and sdpb_mask(res_a[1]).replace(alone, "DIR") == "\n".join(line for line in report_b if line != folder_line)
    case(same_y and same_out and same_report, "--out next to --outDir is what it is without",
         f"y.txt {'the same bytes' if same_y else 'DIFFERENT'}; out.txt {'the same but for its time' if same_out else 'DIFFERENT'}; the report {'the same but for its times' if same_report else 'DIFFERENT'}",
         res_b[1])
    # the report names the folder that was written, in one line: with the list of --writeSolution, without it for an empty
    # list, and for every objective its own folder
    layout = "the output folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json"
    named = []
    for sub, opts, tail in (("named_default", [], " and the files of --writeSolution x,y)"), ("named_none", ["--writeSolution", ""], ")"), ("named_yz", ["--writeSolution", "y,z"], " and the files of --writeSolution y,z)")):
        code, out = pmp(tiny, ["--outDir", os.path.join(work, sub)] + opts, args=args)
        named.append(code == 0 and [line for line in out.split("\n") if line.startswith("  wrote ")] == ["  wrote %s: %s%s" % (os.path.join(work, sub), layout, tail)])
    case(all(named), "the report names the folder that was written, in one line", f"the default list, an empty list and y,z: {named}   expected the line in each", out)
    code, out = pmp(ref_file("tiny_e1.json"), ["--outDir", os.path.join(work, "named_objectives"), "--writeSolution", "y", "--objectives", write("sdpb_out_named_objectives.txt", PMP_LIST + "up: 1 4 4\nacross: 0 1 0\n")], args=args)
    want = ["  wrote %s: %s and the files of --writeSolution y)" % (os.path.join(work, "named_objectives", label), layout) for label in ("up", "across")]
    case(code == 0 and [line for line in out.split("\n") if line.startswith("  wrote ")] == want, "the report names the folder of every objective", f"exit {code}   expected 0 and one line for each of the two folders", out)
    # and the folder of --outDir holds the y of y.txt of --out, in the other notation
    if same_y:
        old = [Fraction(v.decode()) for v in read_file(os.path.join(both, "y.txt")).split(b"\n")[1:-1]]
        new = [Fraction(v) for v in sdpb_table(os.path.join(work, "next_to_out", "y.txt"))[2]]
        close = len(old) == len(new) and all(abs(u - v) <= abs(v) * Fraction(1, 10 ** 229) for u, v in zip(old, new))
        case(close, "the y of --outDir is the y of --out", f"{len(new)} components, equal to the digits that are written: {close}", "")

    # ---- keys of a block that SDPB reads: a bilinear basis, a reduced scaling ----
    # a bilinear basis or a reduced scaling changes X and Y of SDPB and nothing else: served without X and Y, refused with them
    out_dir = os.path.join(work, "basis")
    unfinished = lambda d: os.path.isdir(d) and sdpb_files(d) == ["out.txt"] and os.path.getsize(os.path.join(d, "out.txt")) == 0   # a folder as a run leaves it that did not get to its result
    code, out = pmp(ref_file("tiny_basis.json"), ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y,z,X"])
    case(code == 1 and 'block 0 (counting from 0): the key "bilinearBasis" changes the matrices X and Y of SDPB' in out and unfinished(out_dir),
         "a bilinear basis: no X and Y", f"exit {code}   expected 1, the block and the key, and a folder with nothing but an empty out.txt", out)
    code, out = pmp(ref_file("tiny_basis.json"), ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y,z"])
    want = [["0"], ["56/5", "28/5", "14/5"], ["56/5", "12/5", "44/5", "-4/5", "32/5", "92/5"]]   # the blocks times 1, 7 and 4
    got = sdpb_blocks(out_dir) if code == 0 and os.path.isdir(out_dir) else []
    ok = [len(b) for b in got] == [1, 3, 6] and all(abs(Fraction(u) - Fraction(v)) <= Fraction(1, 10 ** 12) for x, y in zip(got, want) for u, v in zip(x, y))
    xs = [Fraction(v) for v in sdpb_table(os.path.join(out_dir, "x_1.txt"))[2]] if ok else []
    ok = ok and all(abs(u - Fraction(v)) <= SDPB_CLOSE for u, v in zip(xs, ["1/7", "-4/7", "4/7"]))   # x = L / s, 2 L / s with L = [[1, -2], [-2, 4]], s = 7
    case(ok, "a bilinear basis: x, y, z and c_minus_By", f"exit {code}; c_minus_By is the blocks times 1, 7, 4 and x_1 is (1, -4, 4) / 7: {ok}", out)
    # out.txt is written last, and its text stands for "the folder is complete": the out.txt of an earlier run is empty after a
    # run that wrote nothing (the folder of the run above, and a list with X)
    code, out = pmp(ref_file("tiny_basis.json"), ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y,z,X"])
    emptied = os.path.exists(os.path.join(out_dir, "out.txt")) and os.path.getsize(os.path.join(out_dir, "out.txt")) == 0
    case(code == 1 and ok and emptied and os.path.exists(os.path.join(out_dir, "y.txt")),
         "no out.txt of an earlier run after a run that wrote nothing", f"exit {code}; out.txt {'empty' if emptied else 'NOT EMPTY, OR GONE'}", out)
    # a prefactor with a base, poles and a sample point: s = c b^x / prod (x - p) = 3 * 0.25^0.5 / (1.5 * 3.5) = 2/7 on the second block
    text = read_file(ref_file("tiny.json")).decode()
    marked = text.replace('{\n      "polynomials": [\n        [ [["3"]', '{\n      "prefactor": {"constant": "3", "base": "0.25", "poles": ["-1", "-3"]}, "samplePoints": ["0.5"],\n      "polynomials": [\n        [ [["3"]', 1)
    out_dir = os.path.join(work, "poles")
    code, out = pmp(write("sdpb_out_poles.json", marked), ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y"])
    got = sdpb_blocks(out_dir) if code == 0 and os.path.isdir(out_dir) else []
    ok = marked != text and [len(b) for b in got] == [1, 3, 6] and all(abs(Fraction(u) - Fraction(2, 7) * Fraction(v)) <= Fraction(1, 10 ** 12) for u, v in zip(got[1], ["8/5", "4/5", "2/5"]))
    case(ok, "a prefactor with poles at a sample point", f"exit {code}; the second block of c_minus_By is 2/7 of the block: {ok}", out)
    # a scaling that is not positive: SDPB imposes another constraint, and there is no folder of SDPB's to agree with
    marked = text.replace('{\n      "polynomials": [\n        [ [["3"]', '{\n      "prefactor": {"constant": "-1", "base": "1", "poles": []},\n      "polynomials": [\n        [ [["3"]', 1)
    out_dir = os.path.join(work, "negative")
    code, out = pmp(write("sdpb_out_negative.json", marked), ["--gap", "1e-15", "--outDir", out_dir])
    case(marked != text and code == 1 and "block 1 (counting from 0): its sample scaling" in out and "is -1, not a positive number" in out and "result: optimal" in out and unfinished(out_dir),
         "a sample scaling that is not positive", f"exit {code}   expected 1 after the report, the block, and a folder with nothing but an empty out.txt", out)

    # ---- a file from which the solver removes a common scale: a linear program written at 1e155, max y1 + y2 with
    # 1e155 (1 - y_k) >= 0 and 1e155 (3 + y_k) >= 0; y = (1, 1), and the multipliers of its blocks 1e-155, 1e-155, 0, 0 ----
    cell = lambda c, p1, p2: '{"polynomials": [[[["%s"], ["%s"], ["%s"]]]]}' % (c, p1, p2)
    text = '{"objective": ["0", "1", "1"], "normalization": ["1", "0", "0"], "PositiveMatrixWithPrefactorArray": [%s]}\n' % ", ".join(
        [cell("1e155", "-1e155", "0"), cell("1e155", "0", "-1e155"), cell("3e155", "1e155", "0"), cell("3e155", "0", "1e155")])
    out_dir = os.path.join(work, "common_scale")
    code, out = pmp(write("sdpb_out_common_scale.json", text), WEIGHTS_OFF + ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y"])
    xs = [Fraction(sdpb_table(os.path.join(out_dir, "x_%d.txt" % j))[2][0]) for j in range(4)] if code == 0 and os.path.isdir(out_dir) else []
    unit = Fraction(1, 10 ** 155)
    ok = (code == 0 and "a scale common to all constraints is removed" in out and len(xs) == 4 and all(abs(v - unit) <= SDPB_CLOSE * unit for v in xs[:2])
          and all(0 <= v <= SDPB_CLOSE * unit for v in xs[2:]))
    ok = ok and all(abs(Fraction(v) - 1) <= SDPB_CLOSE for v in sdpb_table(os.path.join(out_dir, "y.txt"))[2]) and abs(Fraction(sdpb_blocks(out_dir)[2][0]) - 4 * 10 ** 155) <= SDPB_CLOSE * 10 ** 155
    case(ok, "the multipliers of a file with a common scale removed", f"exit {code}; x_0 ... x_3 {['%.3g' % float(v) for v in xs]}   expected 1e-155, 1e-155, 0, 0", out)

    # ---- a result that is not an optimum: the folder is written, and says so ----
    out_dir = os.path.join(work, "infeasible")
    code, out = pmp(ref_file("tiny_infeasible.json"), ["--outDir", out_dir, "--writeSolution", "x,y,z,X,Y"])
    mine_out = dict(sdpb_out_txt(os.path.join(out_dir, "out.txt")) or []) if os.path.isdir(out_dir) else {}
    theirs_out = dict(sdpb_out_txt(os.path.join(refs["t_infeas"][0], "out.txt")))
    ok = (code == 3 and mine_out.get(SDPB_KEYS[0]) == '"%s"' % SCONE_NO_SOLUTION and theirs_out[SDPB_KEYS[0]] != '"%s"' % SDPB_OPTIMAL
          and (mine_out.get(SDPB_KEYS[1]), mine_out.get(SDPB_KEYS[3])) == ("inf", "inf")
          and sdpb_files(out_dir) == [n for n in sdpb_files(refs["t_infeas"][0]) if not SDPB_NOT_WRITTEN.match(n)])
    case(ok, "an infeasible file: the folder of a run that did not converge", f"exit {code}; terminateReason {mine_out.get(SDPB_KEYS[0])}, SDPB's {theirs_out[SDPB_KEYS[0]]}; the files of SDPB's folder: {ok}", out)

    # ---- files in which a constraint has no interior ----
    # An equality as two opposite rows, a block with a row and a column of zeros, a singular constant block: whether or
    # not scone solves them, its exit status and out.txt say the same thing, the folder is laid out as SDPB's, and the
    # objective (33/5, to twice the gap), y (3/5, 4/5) and c_minus_By (to 1e-6) are the exact ones, in scone's folder and
    # in SDPB's (that of an outer loop, 448 bits).  tests/data/sdpb_ref/gen_boundary.py writes the three files.
    boundary = (("an equality as two opposite rows", "tiny_equality.json", "b_eq"), ("a block with a row and a column of zeros", "tiny_padded.json", "b_pad"),
                ("a constant block that is singular", "tiny_singular.json", "b_sing"))
    for name, file, label in boundary:
        out_dir = os.path.join(work, label)
        code, out = pmp(ref_file(file), ["--gap", "1e-15", "--prec", "448", "--outDir", out_dir, "--writeSolution", "x,y,z,X,Y"])
        theirs, bits = refs[label + "_loop"]
        mine_out = dict(sdpb_out_txt(os.path.join(out_dir, "out.txt")) or []) if os.path.isdir(out_dir) else {}
        theirs_out = dict(sdpb_out_txt(os.path.join(theirs, "out.txt")))
        reason = mine_out.get(SDPB_KEYS[0])
        words = (reason or "").strip('"')
        agree = words in SCONE_REASONS and SCONE_REASONS[words][0] == code and (words == SDPB_OPTIMAL) == (code == 0)
        wrong = [] if agree else ["exit status %d with terminateReason %s" % (code, reason)]
        wrong += sdpb_layout(out_dir, theirs, 448, bits == 448) if not wrong else []
        if theirs_out[SDPB_KEYS[0]] != '"%s"' % SDPB_OPTIMAL:
            wrong.append("SDPB's folder says %s" % theirs_out[SDPB_KEYS[0]])
        seen = []
        if not wrong:
            _, blocks = sdpb_exact_blocks(ref_file(file), ["3/5", "4/5"])
            for who, folder, values in (("scone", out_dir, mine_out), ("SDPB", theirs, theirs_out)):
                objective = abs(Fraction(values[SDPB_KEYS[2]]) - Fraction(33, 5))
                point = max(abs(Fraction(v) - e) for v, e in zip(sdpb_table(os.path.join(folder, "y.txt"))[2], third("3/5", "4/5")))
                entries = max(abs(Fraction(u) - v) for x, y in zip(sdpb_blocks(folder), blocks) for u, (v, _) in zip(x, y))
                seen.append("%s: objective %.1e, y %.1e, c_minus_By %.1e" % (who, float(objective), float(point), float(entries)))
                if objective > 2 * SDPB_GAP * Fraction(33, 5) or point > SDPB_CLOSE or entries > SDPB_CLOSE:
                    wrong.append("%s is not at the optimum" % who)
        case(not wrong, "no interior, " + name, f"exit {code}, terminateReason {reason}; SDPB (448 bits, thresholds 1e-30) {theirs_out[SDPB_KEYS[0]]}; distance from the exact answer, "
             + "; ".join(seen) + ("; " + "; ".join(wrong) if wrong else ""), out)
    # SDPB itself at 768 bits with error thresholds of 1e-150 on the three files, from what its runs left: an exit status, an
    # out.txt, and for a run that ended with an error the lines of its log
    ends = []
    for _, file, label in boundary:
        folder = os.path.dirname(refs[label + "_strict"][0])
        with open(os.path.join(folder, "run.txt")) as f:
            run_txt = dict(ln.rstrip("\n").split("=", 1) for ln in f if "=" in ln)
        text = read_file(os.path.join(folder, "out", "out.txt")).decode()
        error = read_file(os.path.join(folder, "sdpb_error.txt")).decode() if os.path.exists(os.path.join(folder, "sdpb_error.txt")) else ""
        ends.append((os.path.basename(run_txt["file"]) == file, run_txt["sdpb_exit"], "optimal" if SDPB_OPTIMAL in text else "empty" if text == "" else "other", "was not numerically HPD" in error))
    case(ends == [(True, "1", "empty", True), (True, "0", "optimal", False), (True, "1", "empty", True)], "no interior: SDPB at error thresholds of 1e-150",
         f"exit status and out.txt of SDPB's own runs on the three files: {[e[1:3] for e in ends]}   expected an error (exit 1, an empty out.txt) on the first and the third")

    # ---- whose out.txt it is ----
    # As SDPB does, the folder is made and its out.txt emptied when the run starts, before the file is read, and the seven
    # lines are written last: the out.txt of an earlier run does not outlive a run that names the folder, however it ends.
    out_dir = os.path.join(work, "earlier")
    os.makedirs(out_dir)
    res = pmp(tiny, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z"])
    kept = {n: read_file(os.path.join(out_dir, n)) for n in ("out.txt", "y.txt")} if res[0] == 0 else {"out.txt": b"", "y.txt": b""}
    state = lambda path: None if not os.path.exists(path) else read_file(path)
    said = lambda content: "absent" if content is None else "empty" if content == b"" else "%d bytes" % len(content)
    text = read_file(ref_file("tiny_e1.json")).decode()
    negative = text.replace('"PositiveMatrixWithPrefactorArray": [', '"PositiveMatrixWithPrefactorArray": [\n    { "polynomials": [ [ [["-1"], ["0"], ["0"]] ] ] },', 1)
    unused = ('{"objective": ["0", "1", "0"], "normalization": ["1", "0", "0"], "PositiveMatrixWithPrefactorArray": '
              '[{"polynomials": [[[["1"], ["-1"], ["0"]]]]}, {"polynomials": [[[["1"], ["1"], ["0"]]]]}]}\n')   # (its third variable is in no block)
    cut_off = write("sdpb_out_cut_off.json", text[:200])
    for name, path, want in (
            ("a file that is refused", write("sdpb_out_unused_variable.json", unused), 1),
            ("a file that is cut off", cut_off, 1),
            ("a file that is infeasible as it is read", write("sdpb_out_constant_negative.json", negative), 3),
            ("a file that is not there", os.path.join(OUT, "sdpb_out_no_such_file.json"), 1)):
        write(os.path.join("sdpb_out", "earlier", "out.txt"), kept["out.txt"])
        code, out = pmp(path, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z"])
        now = state(os.path.join(out_dir, "out.txt"))
        case(negative != text and len(kept["out.txt"]) > 500 and code == want and "result:" not in out and now == b"" and state(os.path.join(out_dir, "y.txt")) == kept["y.txt"],
             "the out.txt of an earlier run, after " + name, f"exit {code}   expected {want} before any result; out.txt {said(now)}   expected empty", out)
    # a command line that is refused touches nothing (nor does SDPB's)
    write(os.path.join("sdpb_out", "earlier", "out.txt"), kept["out.txt"])
    code, out = pmp(tiny, ["--outDir", out_dir, "--writeSolution", "y,q"])
    case(code == 2 and state(os.path.join(out_dir, "out.txt")) == kept["out.txt"] != b"", "the out.txt of an earlier run, after a command line that is refused",
         f"exit {code}   expected 2; out.txt {'as it was' if state(os.path.join(out_dir, 'out.txt')) == kept['out.txt'] else 'CHANGED'}", out)
    out_dir = os.path.join(work, "new_and_refused")
    code, out = pmp(cut_off, ["--outDir", out_dir, "--writeSolution", "y,z"])
    case(code == 1 and unfinished(out_dir), "a new folder and a file that is refused: an empty out.txt", f"exit {code}; the folder holds {sdpb_files(out_dir) if os.path.isdir(out_dir) else None}", out)
    # --objectives: the folders are DIR/<label>, and the labels are read before the problem is.  The names are those that the
    # reader of the objectives gives: a label, a label with blanks before its colon, a line without a label (obj2, by its place),
    # empty lines and comments passed over.  The folder of another label, of another run, stays as it is.
    out_dir = os.path.join(work, "earlier_objectives")
    objectives = write("sdpb_out_objectives_labels.txt", PMP_LIST + "up: 1 4 4\n\n# a comment\nacross \t: 0 1 0\n0 0 1\n")
    labels = ("up", "across", "obj2")
    res = pmp(ref_file("tiny_e1.json"), ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z", "--objectives", objectives])
    made = res[0] == 0 and sorted(os.listdir(out_dir)) == sorted(labels) and all(len(state(os.path.join(out_dir, lab, "out.txt")) or b"") > 500 for lab in labels)
    if made:
        os.makedirs(os.path.join(out_dir, "other"))
        write(os.path.join("sdpb_out", "earlier_objectives", "other", "out.txt"), kept["out.txt"])
    code, out = pmp(cut_off, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z", "--objectives", objectives])
    now = [state(os.path.join(out_dir, lab, "out.txt")) for lab in labels]
    case(made and code == 1 and now == [b""] * 3 and state(os.path.join(out_dir, "other", "out.txt")) == kept["out.txt"], "the out.txt of an earlier run, with --objectives",
         f"exit {code}; out.txt of the three objectives {[said(c) for c in now]}   expected empty; that of another folder {'as it was' if made and state(os.path.join(out_dir, 'other', 'out.txt')) == kept['out.txt'] else 'CHANGED'}", out)
    # --eval-y writes no out.txt: that of an earlier solve in the same folder is removed, and y.txt is the given point
    out_dir = os.path.join(work, "earlier_evaly")
    res = pmp(tiny, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z"])
    code, out = pmp(tiny, ["--eval-y", write_y("sdpb_out_given.y.txt", ["0.5", "0.25"]), "--outDir", out_dir])
    ok = res[0] == 0 and code == 0 and sdpb_files(out_dir) == ["c_minus_By/c_minus_By.json", "iterations.json", "y.txt", "z.txt"] and sdpb_table(os.path.join(out_dir, "y.txt"))[2] == ["0.5", "0.25"]
    case(ok, "--eval-y into the folder of an earlier solve: no out.txt", f"exit {code}; the folder holds {sdpb_files(out_dir) if os.path.isdir(out_dir) else None}", out)
    # A folder that cannot be written to is said before the file is read, for one objective and for several, and the
    # out.txt of an earlier run there is emptied all the same.  (Not as root, for whom no folder is closed.)
    locked, frozen = os.path.join(work, "locked"), os.path.join(work, "frozen")
    os.makedirs(locked)
    os.makedirs(frozen)
    res = pmp(ref_file("medium.json"), ["--gap", "1e-15", "--outDir", frozen, "--writeSolution", "y,z"])
    if os.geteuid() != 0:
        earlier = state(os.path.join(frozen, "out.txt"))
        os.chmod(locked, 0o555)
        os.chmod(frozen, 0o555)
        try:
            one = pmp(tiny, ["--outDir", locked, "--writeSolution", "y,z"])
            several = pmp(ref_file("tiny_e1.json"), ["--outDir", locked, "--writeSolution", "y,z", "--objectives", objectives])
            closed = pmp(ref_file("medium.json"), ["--gap", "1e-15", "--outDir", frozen, "--writeSolution", "x,X,y,z"])
        finally:
            os.chmod(locked, 0o755)
            os.chmod(frozen, 0o755)
        said_closed = lambda folder: "cannot write a new file in %s: Permission denied\n" % folder
        case(one == (5, said_closed(locked)) and several == (5, said_closed(locked)) and os.listdir(locked) == [],
             "a folder that cannot be written to is said before the file is read", f"exit {one[0]} and {several[0]}   expected 5 and 5, one line each, nothing read", one[1] + several[1])
        case(res[0] == 0 and closed == (5, said_closed(frozen)) and state(os.path.join(frozen, "out.txt")) == b"" and earlier != b"",
             "a folder in which no new file can be made: said at once, and the out.txt of the earlier run is emptied",
             f"exit {closed[0]}   expected 5 and one line, before anything is read; the out.txt of the earlier run {said(state(os.path.join(frozen, 'out.txt')))}   expected empty", closed[1])
    # Of the files of the blocks, which several threads write, the one that is named when they cannot be written is the
    # first of the first block, whatever the threads do; out.txt then stays empty.  (A folder stands where x_0.txt goes.)
    os.makedirs(os.path.join(frozen, "x_0.txt"))
    code, out = pmp(ref_file("medium.json"), ["--gap", "1e-15", "--outDir", frozen, "--writeSolution", "x,X,y,z"])
    denied = [ln for ln in out.split("\n") if "Is a directory" in ln]
    case(res[0] == 0 and code == 5 and "result: optimal" in out and denied == [os.path.join(frozen, "x_0.txt") + ": Is a directory"] and state(os.path.join(frozen, "out.txt")) == b"",
         "the files of the blocks cannot be made: the first is named, out.txt stays empty", f"exit {code}   expected 5 after the report; lines about files {denied}; out.txt {said(state(os.path.join(frozen, 'out.txt')))}", out)

    # ---- what out.txt says, in the folder of --outDir and in the directory of --out, for every way a run can end ----
    # SDPB's words for an optimum stand there only after a run that ends as solved under the rule of the certificate (or
    # with nothing to optimise); primalObjective is a number only where the report prints an upper bound, and then that
    # number, otherwise "inf", as is dualityGap; dualObjective is the b.y of the report; and the two files say the same.
    def what_is_said(code, out, folders):
        """the lines of the out.txt of each folder against the report of the run: what is wrong (a list), and the words.
        The report is the last one, which wrote the files and set the exit status: a run on a file with blocks of both
        kinds that the default does not certify is followed by the run under --metric unitarity ("the reports of one
        run", at the top of this file)."""
        wrong, words = [], None
        out = last_report(out)
        result = re.search(r"^result: (.*)$", out, re.M)
        result = result.group(1) if result else ""
        lower = re.search(r"bound: b\.y\s+=\s+(\S+)", out)
        upper = re.search(r"upper bound on the optimum\s+=\s+(\S+)", out)
        number = upper is not None and upper.group(1) != "none:"
        if "the equalities fix every variable" in result:   # (no upper bound is printed: the value is the answer, or is not known)
            number = "it is the optimum" in result
            upper = lower
        for folder in folders:
            lines = sdpb_out_txt(os.path.join(folder, "out.txt")) if os.path.exists(os.path.join(folder, "out.txt")) else None
            if not lines or [k for k, _ in lines] != SDPB_KEYS:
                wrong.append("%s: no out.txt of seven lines" % os.path.basename(folder))
                continue
            said = lines[0][1].strip('"')
            words = words or said
            if said != words or said not in SCONE_REASONS:
                wrong.append("terminateReason %s" % lines[0][1])
                continue
            status, gives_upper = SCONE_REASONS[said]
            if status != code:
                wrong.append("exit status %d with the words '%s'" % (code, said))
            if (said == SDPB_OPTIMAL) != (code == 0 and ("certified at high precision" in result or "it is the optimum" in result)):
                wrong.append("SDPB's words for an optimum %s, after the result '%s'" % ("written" if said == SDPB_OPTIMAL else "not written", result[:60]))
            if gives_upper != number:
                wrong.append("the report %s an upper bound and the words are '%s'" % ("prints" if number else "prints no", said))
            if not gives_upper:
                if (lines[1][1], lines[3][1]) != ("inf", "inf"):
                    wrong.append("primalObjective %s and dualityGap %s without an upper bound" % (lines[1][1][:14], lines[3][1][:14]))
            elif number:
                primal, dual, gap = Fraction(lines[1][1]), Fraction(lines[2][1]), Fraction(lines[3][1])
                if abs(primal - Fraction(upper.group(1))) > Fraction(1, 10 ** 30) * max(1, abs(primal)) or primal < dual or gap < 0:
                    wrong.append("primalObjective is not the upper bound of the report")
                if abs(gap - (primal - dual) / max(1, abs(primal) + abs(dual))) > Fraction(1, 10 ** 25) * max(gap, Fraction(1, 10 ** 200)):
                    wrong.append("dualityGap is not SDPB's formula on the two objectives")
            # (a report on a problem without a solution gives no b.y: dualObjective is that of a y that satisfies nothing)
            if said == SCONE_NO_SOLUTION and lower is None:
                continue
            if lower is None or abs(Fraction(lines[2][1]) - Fraction(lower.group(1))) > Fraction(1, 10 ** 30) * max(1, abs(Fraction(lines[2][1]))):
                wrong.append("dualObjective is not the b.y of the report")
        if len(folders) == 2 and not wrong:
            a, b = (sdpb_out_txt(os.path.join(f, "out.txt")) for f in folders)
            for i in (1, 2):
                if (a[i][1] == "inf") != (b[i][1] == "inf") or (a[i][1] != "inf" and abs(Fraction(a[i][1]) - Fraction(b[i][1])) > Fraction(1, 10 ** 220) * max(1, abs(Fraction(b[i][1])))):
                    wrong.append("the two files give two values of %s" % SDPB_KEYS[i].split()[0])
        return wrong, words

    reasons = list(SCONE_REASONS)
    flat_direction = ('{"objective": ["0", "1", "0", "0"], "normalization": ["1", "0", "0", "0"], "PositiveMatrixWithPrefactorArray": [\n'
                      ' {"polynomials": [[[["1"], ["1"], ["0"], ["0"]], [["0"], ["0"], ["1"], ["0"]]], [[["0"], ["0"], ["1"], ["0"]], [["1"], ["-1"], ["0"], ["0"]]]]},\n'
                      ' {"polynomials": [[[["100"], ["0"], ["0"], ["-1"]]]]}]}\n')   # the unit disc in (y1, y2) and y3 <= 100: maximise y1; y3 has no lower end
    said_cases = (
        # name, file, options, exit status, the words (several: whichever of them the report of the run agrees with)
        ("a certified optimum", tiny, ["--gap", "1e-15"], 0, reasons[:1]),
        ("the certificate holds and the gap is not reached", tiny, ["--gap", "1e-40", "--work", "dd"], 1, reasons[1:4]),
        ("no certificate at a point that satisfies the constraints", write("sdpb_out_direction_without_end.json", flat_direction), [], 1, reasons[3:4]),
        ("a constraint is violated", ref_file("tiny_infeasible.json"), DIRECT_OFF, 1, reasons[4:5]),
        ("there is no solution", ref_file("tiny_infeasible.json"), [], 3, reasons[8:9]),
        ("the estimate of --gap-rule distance", tiny, ["--gap-rule", "distance"], 0, reasons[5:7]),
        ("an objective that does not depend on y", ref_file("tiny_e1.json"), ["--objectives", write("sdpb_out_objective_constant.txt", PMP_LIST + "flat: 5 0 0\n")], 0, reasons[:1]),
    )
    for i, (name, file, opts, want, allowed) in enumerate(said_cases):
        one, two = os.path.join(work, "said_%d_out" % i), os.path.join(work, "said_%d_outDir" % i)
        code, out = pmp(file, opts + ["--out", one, "--outDir", two, "--writeSolution", "y"])
        sub = "flat" if "--objectives" in opts else ""
        wrong, words = what_is_said(code, out, [os.path.join(one, sub), os.path.join(two, sub)])
        if code != want or words not in allowed:
            wrong.append("exit status %d with the words '%s'" % (code, words))
        case(not wrong, "out.txt, " + name, f"exit {code}, terminateReason \"{words}\" in both files" + ("; " + "; ".join(wrong) if wrong else ""), out)
    # a native file (only --out writes for it): nothing to optimise, and a run without certificate
    for name, text, want, allowed in (
            ("the equalities fix every variable", "scone-cone-problem 3\nn 1\nobjective 1 2\nE -3 1\nL 5 -1\n", 0, reasons[:1]),
            ("a native file without certificate", "scone-cone-problem 3\nn 3\nobjective 0 0 1 0\nD 1 0 0 1 0 0 1 0 0\nL 100 0 0 -1\n", 1, reasons[3:4])):
        one = os.path.join(work, "said_native_%d" % total)
        code, out = solve(write("sdpb_out_said_%d.cone" % total, text), [], out=one)
        wrong, words = what_is_said(code, out, [one])
        if code != want or words not in allowed:
            wrong.append("exit status %d with the words '%s'" % (code, words))
        case(not wrong, "out.txt, " + name, f"exit {code}, terminateReason \"{words}\"" + ("; " + "; ".join(wrong) if wrong else ""), out)
    # A run that ends before it has a result (a file found infeasible while it is read, exit status 3) leaves both out.txt
    # empty, where an earlier run had left SDPB's words for an optimum; a command line that is refused touches neither.
    one, two = os.path.join(work, "said_0_out"), os.path.join(work, "said_0_outDir")
    before = [read_file(os.path.join(d, "out.txt")) if os.path.exists(os.path.join(d, "out.txt")) else b"" for d in (one, two)]
    refused = pmp(tiny, ["--out", one, "--outDir", two, "--writeSolution", "y,q"])
    untouched = [read_file(os.path.join(d, "out.txt")) for d in (one, two)] == before if all(before) else False
    code, out = pmp(write("sdpb_out_constant_negative.json", negative), ["--out", one, "--outDir", two, "--writeSolution", "y"])
    after = [state(os.path.join(d, "out.txt")) for d in (one, two)]
    case(all(SDPB_OPTIMAL.encode() in b for b in before) and refused[0] == 2 and untouched and code == 3 and after == [b"", b""],
         "out.txt, a file that is infeasible as it is read", f"exit {code}   expected 3; the out.txt of --out and of --outDir after it: {[said(c) for c in after]}   expected empty; "
         f"after a command line that is refused (exit {refused[0]}): {'as they were' if untouched else 'CHANGED'}", out)

    # ---- no out.txt has text after a run that did not write everything it was asked for ----
    # The folder is written first and the two files of --out after it, y.txt before out.txt; whatever ends the run on the
    # way (a folder that the program does not give for the file, exit status 1; a file that cannot be made, or is cut
    # short, exit status 5) leaves both out.txt empty.  Every directory starts with the out.txt of a solved run.
    def last(name, both=True):
        """the directories of a case: that of --out and, with `both`, that of --outDir, each with the out.txt of a solved run"""
        dirs = [os.path.join(work, "last_%s_%s" % (name, kind)) for kind in (("out", "outDir") if both else ("out",))]
        for d in dirs:
            os.makedirs(d)
            write(os.path.join(d, "out.txt"), kept["out.txt"])
        return dirs

    # (emptied by this run: the out.txt that was put there had the words)
    empty = lambda *dirs: SDPB_OPTIMAL.encode() in kept["out.txt"] and all(state(os.path.join(d, "out.txt")) == b"" for d in dirs)
    not_either = "Nothing is written into the directory of --out either"
    # the folder is not given for the file: a bilinear basis with X asked, a sample scaling that is not positive, and
    # more variables eliminated through pairs of opposite blocks than the multipliers of the pairs are computed for
    # (maximise y1 on -1 <= y1 <= 1 with y1 = y2 = ... = y1002, every equality written as two opposite 1 x 1 blocks)
    scaled = read_file(tiny).decode().replace('{\n      "polynomials": [\n        [ [["3"]', '{\n      "prefactor": {"constant": "-1", "base": "1", "poles": []},\n      "polynomials": [\n        [ [["3"]', 1)
    many = 1001
    row = lambda coefs: '{"polynomials": [[[' + ", ".join('["%s"]' % coefs.get(k, "0") for k in range(many + 2)) + ']]]}'
    chain = [row({0: "1", 1: "-1"}), row({0: "1", 1: "1"})]
    for k in range(1, many + 1):
        chain += [row({k: "1", k + 1: "-1"}), row({k: "-1", k + 1: "1"})]
    chain = '{"objective": [%s], "normalization": [%s], "PositiveMatrixWithPrefactorArray": [\n%s\n]}\n' % (
        ", ".join('"%d"' % (k == 1) for k in range(many + 2)), ", ".join('"%d"' % (k == 0) for k in range(many + 2)), ",\n".join(chain))
    for i, (name, path, letters, want) in enumerate((
            ("a bilinear basis with X asked", ref_file("tiny_basis.json"), "x,y,z,X", 'the key "bilinearBasis" changes the matrices X and Y of SDPB'),
            ("a sample scaling that is not positive", write("sdpb_out_last_scaling.json", scaled), "y", "is -1, not a positive number"),
            ("more equalities as pairs than x is computed for", write("sdpb_out_last_chain.json", chain), "x,y", "eliminated %d variables with them" % many))):
        one, two = last("unserved_%d" % i)
        code, out = pmp(path, ["--out", one, "--outDir", two, "--writeSolution", letters])
        ok = code == 1 and want in out and "result: optimal" in out and not_either in out and "wrote " not in out and empty(one, two) and not os.path.exists(os.path.join(one, "y.txt"))
        case(ok, "no out.txt with text, " + name, f"exit {code}   expected 1 after the report; the out.txt of --out {said(state(os.path.join(one, 'out.txt')))}, "
             f"that of --outDir {said(state(os.path.join(two, 'out.txt')))}   expected both empty, and no y.txt of --out", out)
    # ---- a sample scaling that is not positive, in every run on a matrix file ----
    # SDPB imposes the block times its sample scaling: with a scaling that is negative, zero or no number the file is
    # another problem for SDPB, and the run says so and ends with exit status 1 after its report, without --outDir, with
    # --out alone (which then writes nothing) and with --eval-y.  A positive scaling changes nothing.
    said_of = "What this run reports is said of the blocks without that factor, and is not a result for the file as SDPB reads it."
    keyed = lambda name, key: write("sdpb_out_scaling_%s.json" % name, read_file(tiny).decode().replace(
        '{\n      "polynomials": [\n        [ [["3"]', '{\n      %s,\n      "polynomials": [\n        [ [["3"]' % key, 1))
    plain_args = [] if preset else None   # (the runs without a folder leave out a SCONE_TEST_ARGS that names one)
    for name, key, want in (
            ("negative", '"sampleScalings": ["-1"]', "is -1, not a positive number"),
            ("zero", '"sampleScalings": ["0"]', "is 0, not a positive number"),
            ("a text that is not a number", '"sampleScalings": ["one"]', 'its key "sampleScalings" is not a list of numbers with a first entry'),
            ("a prefactor that is negative at the sample point", '"prefactor": {"constant": "-1", "base": "1", "poles": []}', "is -1, not a positive number")):
        code, out = pmp(keyed("n%d" % total, key), [], args=plain_args)
        case(code == 1 and "result: optimal" in out and "block 1 (counting from 0): " in out and want in out and out.rstrip("\n").endswith(said_of),
             "a sample scaling that is not positive, without --outDir: " + name, f"exit {code}   expected 1 after the report, with the block and the reason", out)
    negative_scaling = keyed("negative", '"sampleScalings": ["-1"]')
    one, = last("scaling_out", both=False)
    code, out = pmp(negative_scaling, ["--out", one], args=plain_args)
    case(code == 1 and said_of in out and "Nothing is written into the directory of --out: " in out and "wrote " not in out and empty(one) and not os.path.exists(os.path.join(one, "y.txt")),
         "a sample scaling that is not positive, with --out alone", f"exit {code}   expected 1; out.txt {said(state(os.path.join(one, 'out.txt')))}   expected empty, and no y.txt", out)
    code, out = pmp(negative_scaling, ["--eval-y", write_y("sdpb_out_scaling.y.txt", ["0.5", "0.25"])], args=plain_args)
    case(code == 1 and "is -1, not a positive number" in out and said_of in out, "a sample scaling that is not positive, with --eval-y", f"exit {code}   expected 1 and the block", out)
    code, out = pmp(keyed("positive", '"sampleScalings": ["3"]'), [], args=plain_args)
    case(code == 0 and "result: optimal" in out and "sample scaling" not in out, "a sample scaling that is positive, without --outDir: solved as without it", f"exit {code}   expected 0 and no word about it", out)
    # a file of the folder cannot be made (a directory stands where its y.txt goes): nothing is written for --out
    one, two = last("folder_file")
    os.makedirs(os.path.join(two, "y.txt"))
    code, out = pmp(tiny, ["--gap", "1e-15", "--out", one, "--outDir", two, "--writeSolution", "y,z"])
    ok = code == 5 and os.path.join(two, "y.txt") + ": Is a directory\n" in out and not_either in out and "wrote " not in out and empty(one, two) and not os.path.exists(os.path.join(one, "y.txt"))
    case(ok, "no out.txt with text, a file of the folder cannot be made", f"exit {code}   expected 5 after the report; the out.txt of --out {said(state(os.path.join(one, 'out.txt')))}, "
         f"that of --outDir {said(state(os.path.join(two, 'out.txt')))}   expected both empty, and no y.txt of --out", out)
    # the folder is complete and y.txt of --out cannot be made: the out.txt of the folder is emptied again, and a line says so
    one, two = last("out_file")
    os.makedirs(os.path.join(one, "y.txt"))
    code, out = pmp(tiny, ["--gap", "1e-15", "--out", one, "--outDir", two, "--writeSolution", "y,z"])
    ok = (code == 5 and os.path.join(one, "y.txt") + ": Is a directory\n" in out and os.path.join(two, "out.txt") + " is emptied again" in out and "wrote " not in out and empty(one, two)
          and sdpb_files(two) == ["c_minus_By/c_minus_By.json", "iterations.json", "out.txt", "y.txt", "z.txt"])
    case(ok, "no out.txt with text, y.txt of --out cannot be made after the folder", f"exit {code}   expected 5 after the report; the out.txt of --out "
         f"{said(state(os.path.join(one, 'out.txt')))}, that of --outDir {said(state(os.path.join(two, 'out.txt')))}   expected both empty, the second emptied again", out)
    # --out alone: a matrix file, a native file that is solved, and one whose equalities fix every variable
    for name, start in (("a matrix file", [SCONE, "--pmp", tiny]), ("a native file", [SCONE, "--cone", disc]),
                        ("a native file whose equalities fix every variable", [SCONE, "--cone", write("sdpb_out_last_fixed.cone", "scone-cone-problem 3\nn 1\nobjective 1 2\nE -3 1\nL 5 -1\n")])):
        one, = last("alone_%d" % total, both=False)
        os.makedirs(os.path.join(one, "y.txt"))
        code, out = run(start + ["--quiet", "--threads", "2"] + ([] if preset else TEST_ARGS) + ["--out", one])
        ok = code == 5 and "result: " in out and os.path.join(one, "y.txt") + ": Is a directory\n" in out and "wrote " not in out and empty(one)
        case(ok, "no out.txt with text, --out alone and y.txt cannot be made: " + name, f"exit {code}   expected 5 after the report; out.txt {said(state(os.path.join(one, 'out.txt')))}   expected empty", out)
    # A file that is cut short: a limit on the size of a file (RLIMIT_FSIZE, its signal ignored) makes a write fail as a
    # full disk does.  No limit below two kilobytes is set (the runs are at --prec 4096, so the file that is cut is longer):
    # the OpenMP runtime of some systems writes a file of one kilobyte of its own at the start, which a smaller limit
    # leaves empty in the temporary folder, and a later program with the same process number stops on it.
    try:
        import resource
        import signal
        limits = hasattr(resource, "RLIMIT_FSIZE") and hasattr(signal, "SIGXFSZ")
    except ImportError:
        limits = False

    def limited(cmd, most):
        """a run in which no file can grow beyond `most` bytes: exit status and everything it printed"""
        def within():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (most, most))
        res = subprocess.run(cmd, capture_output=True, preexec_fn=within)
        return res.returncode, (res.stdout + res.stderr).decode("utf-8", "replace")

    size = lambda *parts: os.path.getsize(os.path.join(*parts))
    if limits:
        # --out alone: y.txt fits and out.txt does not.  The run ends with exit status 5, out.txt is empty and y.txt whole.
        whole = os.path.join(work, "last_whole")
        start = [SCONE, "--pmp", tiny, "--quiet", "--threads", "2"] + ([] if preset else TEST_ARGS) + ["--gap", "1e-15", "--prec", "4096", "--out"]
        first = run(start + [whole])
        most = (size(whole, "y.txt") + size(whole, "out.txt")) // 2 if first[0] == 0 else 0
        one, = last("cut_out", both=False)
        code, out = limited(start + [one], most) if most >= 2048 else (None, "the limit would be %d bytes, below two kilobytes: the run was not made" % most)
        ok = (first[0] == 0 and 2048 <= size(whole, "y.txt") < most < size(whole, "out.txt") and code == 5 and os.path.join(one, "out.txt") + ": the file could not be written: " in out
              and "wrote " not in out and empty(one) and state(os.path.join(one, "y.txt")) == read_file(os.path.join(whole, "y.txt")))
        case(ok, "no out.txt with text, the out.txt of --out is cut short", f"exit {code}   expected 5 with no file above {most} bytes; out.txt {said(state(os.path.join(one, 'out.txt')))}"
             "   expected empty, and y.txt whole", out)
        # --outDir next to --out: every file fits but the out.txt of the folder, which is its last.  (One block of one
        # entry at 4096 bits: the four long numbers of that out.txt make it the largest file of the two places.)
        lone = write("sdpb_out_last_one_block.json", '{"objective": ["0", "1"], "normalization": ["1", "0"], "PositiveMatrixWithPrefactorArray": [{"polynomials": [[[["1"], ["-1"]]]]}]}\n')
        whole = [os.path.join(work, "last_whole_out"), os.path.join(work, "last_whole_outDir")]
        opts = lambda dirs: ["--prec", "4096", "--out", dirs[0], "--outDir", dirs[1], "--writeSolution", "y"]
        first = pmp(lone, opts(whole))
        sizes = {os.path.join(base, f): size(base, f) for d in whole for base, _, files in os.walk(d) for f in files} if first[0] == 0 else {}
        longest = sizes.pop(os.path.join(whole[1], "out.txt"), 0)
        most = (max(sizes.values(), default=0) + longest) // 2
        one, two = last("cut_folder")
        code, out = (limited([SCONE, "--pmp", lone, "--quiet", "--threads", "2"] + TEST_ARGS + opts([one, two]), most) if most >= 2048
                     else (None, "the limit would be %d bytes, below two kilobytes: the run was not made" % most))
        ok = (first[0] == 0 and max(sizes.values(), default=0) < most < longest and most >= 2048 and code == 5 and os.path.join(two, "out.txt") + ": the file could not be written: " in out
              and not_either in out and "wrote " not in out and empty(one, two) and not os.path.exists(os.path.join(one, "y.txt")))
        case(ok, "no out.txt with text, the out.txt of the folder is cut short", f"exit {code}   expected 5 with no file above {most} bytes; the out.txt of --out "
             f"{said(state(os.path.join(one, 'out.txt')))}, that of --outDir {said(state(os.path.join(two, 'out.txt')))}   expected both empty", out)
    else:
        NOT_RUN.append("(2 cases on an out.txt that is cut short were not run: this system has no limit on the size of a file to set)")

    # ---- nor after a run that ends at its start because one of its two places cannot be prepared ----
    # With --out and --outDir together the run prepares both places when it starts and empties both out.txt before it
    # ends for either (exit status 5 where a place cannot be made or written to).  The file has no feasible point: the
    # words of an earlier run would speak for another problem.
    infeasible = ref_file("tiny_infeasible.json")
    blocker = write("sdpb_out_start_a_file", "not a directory\n")

    def in_its_place(d):   # a directory stands where the out.txt of d goes
        os.remove(os.path.join(d, "out.txt"))
        os.makedirs(os.path.join(d, "out.txt"))

    for name, spoil, line in (
            ("a directory where the out.txt of the folder goes", lambda one, two: (in_its_place(two), (one, two))[1], lambda one, two: os.path.join(two, "out.txt") + ": Is a directory\n"),
            ("a directory where the out.txt of --out goes", lambda one, two: (in_its_place(one), (one, two))[1], lambda one, two: "cannot write " + os.path.join(one, "out.txt") + ": Is a directory\n"),
            ("the folder of --outDir lies under a file", lambda one, two: (one, os.path.join(blocker, "sub")), lambda one, two: two + ": Not a directory\n"),
            ("the directory of --out lies under a file", lambda one, two: (os.path.join(blocker, "sub"), two), lambda one, two: "cannot write " + os.path.join(one, "out.txt") + ": Not a directory\n")):
        one, two = spoil(*last("start_%d" % total))
        code, out = pmp(infeasible, ["--out", one, "--outDir", two, "--writeSolution", "y"])
        left = [state(os.path.join(d, "out.txt")) if os.path.isfile(os.path.join(d, "out.txt")) else None for d in (one, two)]   # (the two places that the run names)
        ok = SDPB_OPTIMAL.encode() in kept["out.txt"] and code == 5 and out == line(one, two) and all(c in (None, b"") for c in left) and b"" in left
        case(ok, "no out.txt with text after a run that ends at its start, " + name, f"exit {code}   expected 5 and one line, before the file is read; the out.txt of --out "
             f"{said(left[0])}, that of --outDir {said(left[1])}   expected empty where there is a file", out)
    # --objectives: the out.txt of one label cannot be emptied (a directory stands there); those of the other label and
    # of both labels in the directory of --out are emptied all the same
    one, two = last("start_objectives")
    for d in (one, two):
        for label in ("up", "across"):
            os.makedirs(os.path.join(d, label))
            write(os.path.join(d, label, "out.txt"), kept["out.txt"])
    in_its_place(os.path.join(two, "up"))
    code, out = pmp(ref_file("tiny_e1.json"), ["--out", one, "--outDir", two, "--writeSolution", "y", "--objectives", write("sdpb_out_start_objectives.txt", PMP_LIST + "up: 1 4 4\nacross: 0 1 0\n")])
    left = [state(os.path.join(d, sub, "out.txt")) for d, sub in ((one, ""), (one, "up"), (one, "across"), (two, ""), (two, "across"))]
    case(SDPB_OPTIMAL.encode() in kept["out.txt"] and code == 5 and out == os.path.join(two, "up", "out.txt") + ": Is a directory\n" and left == [b""] * 5,
         "no out.txt with text after a run that ends at its start, with --objectives",
         f"exit {code}   expected 5 and one line; the five other out.txt of the two places: {[said(c) for c in left]}   expected empty", out)
    # a place in which no new file can be made, with an out.txt that can be written: emptied, like that of the other place
    # (not as root, for whom no folder is closed)
    if os.geteuid() != 0:
        for name, which in (("the folder of --outDir is closed", 1), ("the directory of --out is closed", 0)):
            dirs = last("start_closed_%d" % which)
            os.chmod(dirs[which], 0o555)
            try:
                code, out = pmp(infeasible, ["--out", dirs[0], "--outDir", dirs[1], "--writeSolution", "y"])
            finally:
                os.chmod(dirs[which], 0o755)
            case(code == 5 and out == "cannot write a new file in %s: Permission denied\n" % dirs[which] and empty(*dirs),
                 "no out.txt with text after a run that ends at its start, " + name, f"exit {code}   expected 5 and one line; the out.txt of --out "
                 f"{said(state(os.path.join(dirs[0], 'out.txt')))}, that of --outDir {said(state(os.path.join(dirs[1], 'out.txt')))}   expected both empty", out)

    # ---- nor in the folder of --outDir after a run on a native file ----
    # No folder is written for a native file, and the run says so; but an out.txt with text that a run on a matrix file
    # left in the folder is emptied when the run starts, whatever its end, and nothing else is changed or made there.
    note = "NOTE: --outDir is for a matrix file (--pmp): nothing is written to '%s' for a native file. Use --out DIR, which writes out.txt and y.txt.\n"
    for name, text, want in (
            ("a file without a feasible point", "scone-cone-problem 3\nn 1\nobjective 1 0\nL -1 1\nL -1 -1\n", 3),
            ("a file that is refused", "# a comment\nscone-cone-problem 3\nn 1\nobjective 1 0\nL 1 -1\n", 1),
            ("a file that is solved", DISC, 0)):
        one, two = last("native_%d" % total)
        code, out = solve(write("sdpb_out_native_%d.cone" % total, text), ["--outDir", two], out=one)
        own = state(os.path.join(one, "out.txt")) or b""
        ok = (code == want and out.count(note % two) == 1 and empty(two) and os.listdir(two) == ["out.txt"]
              and (SDPB_OPTIMAL.encode() in own and own != kept["out.txt"] if want == 0 else own == b""))
        case(ok, "no out.txt with text in the folder of --outDir after a run on a native file, " + name,
             f"exit {code}   expected {want}; the out.txt of --outDir {said(state(os.path.join(two, 'out.txt')))}   expected empty, that of --out {said(own)}"
             f"   expected {'the result of this run' if want == 0 else 'empty'}; the folder holds {sorted(os.listdir(two))}   expected out.txt alone", out)
    # with --objectives the out.txt in the folders of the labels are emptied as well; the folder of another name is left alone
    one, two = last("native_objectives")
    for label in ("up", "across", "other"):
        os.makedirs(os.path.join(two, label))
        write(os.path.join(two, label, "out.txt"), kept["out.txt"])
    code, out = solve(disc, ["--outDir", two, "--objectives", write("sdpb_out_native_objectives.txt", CONE_LIST + "up: 0 1 0\nacross: 0 0 1\n")], out=one)
    left = [state(os.path.join(two, sub, "out.txt")) for sub in ("", "up", "across")]
    untouched = state(os.path.join(two, "other", "out.txt")) == kept["out.txt"]
    nothing_made = sorted(os.listdir(two)) == ["across", "other", "out.txt", "up"] and all(os.listdir(os.path.join(two, label)) == ["out.txt"] for label in ("up", "across", "other"))
    case(SDPB_OPTIMAL.encode() in kept["out.txt"] and code == 0 and out.count(note % two) == 1 and left == [b""] * 3 and untouched and nothing_made,
         "no out.txt with text in the folder of --outDir after a run on a native file, with --objectives",
         f"exit {code}   expected 0; the out.txt of the folder and of its two labels: {[said(c) for c in left]}   expected empty; that of another folder "
         f"{'as it was' if untouched else 'CHANGED'}; {'nothing made' if nothing_made else 'SOMETHING MADE'} in the folder", out)
    # an out.txt there that the program may not open for writing: the run ends at its start, with exit status 5 and the
    # name of the file, and the out.txt of --out is emptied all the same (not as root, who may open every file)
    if os.geteuid() != 0:
        one, two = last("native_closed")
        os.chmod(os.path.join(two, "out.txt"), 0o444)
        try:
            code, out = solve(disc, ["--outDir", two], out=one)
        finally:
            os.chmod(os.path.join(two, "out.txt"), 0o644)
        case(code == 5 and out == note % two + os.path.join(two, "out.txt") + ": Permission denied\n" and state(os.path.join(two, "out.txt")) == kept["out.txt"] != b"" and empty(one),
             "an out.txt in the folder of --outDir that may not be opened, with a native file", f"exit {code}   expected 5 at the start, with the NOTE and one line that names the file; "
             f"the out.txt of --out {said(state(os.path.join(one, 'out.txt')))}   expected empty", out)

    # ---- the labels of an objectives file, as the start of the run reads them ----
    # The out.txt in the folders of the labels are emptied before the problem is read, up to the first line whose label
    # cannot name a folder (or holds a control character); a line refused later, for a number that cannot be read, does
    # not end that reading.
    for name, second, said_line, emptied in (
            ("a number that cannot be read", "mid: 6 x 5", "line 3: 'x' is not a number (objective 'mid')", ("up", "mid", "last")),
            ("a label that cannot name a folder", "a/b: 6 -4 5", "line 3: the label 'a/b' cannot name a directory", ("up",))):
        one, two = last("labels_%d" % total)
        for d in (one, two):
            for label in ("up", "mid", "last"):
                os.makedirs(os.path.join(d, label))
                write(os.path.join(d, label, "out.txt"), kept["out.txt"])
        code, out = pmp(tiny, ["--out", one, "--outDir", two, "--writeSolution", "y", "--objectives", write("sdpb_out_labels_%d.txt" % total, PMP_LIST + "up: 6 -4 5\n%s\nlast: 6 -4 5\n" % second)])
        left = {label: [state(os.path.join(d, label, "out.txt")) for d in (one, two)] for label in ("up", "mid", "last")}
        as_read = all(left[label] == ([b""] * 2 if label in emptied else [kept["out.txt"]] * 2) for label in left)
        case(code == 1 and said_line in out and "result:" not in out and empty(one, two) and as_read,
             "the labels of an objectives file are read up to a label that names no folder: the second line has " + name,
             f"exit {code}   expected 1 before any result; the out.txt of the labels up, mid, last in the two places: {[[said(c) for c in left[label]] for label in ('up', 'mid', 'last')]}"
             f"   expected empty for {list(emptied)} and as it was for the others", out)

    # ---- an equality written as two opposite blocks, in a file whose normalisation is a unit vector ----
    # The reader takes the two blocks for the equality they state (only where the normalisation is a unit vector) and
    # eliminates a variable with it: y.txt and z.txt hold all the variables of the file, c_minus_By all its blocks, and of
    # 3 - 5 y1 >= 0 and -6 + 10 y1 >= 0 the binding one gets the multiplier that the eliminated variable asks for.
    text = read_file(ref_file("tiny_e1.json")).decode()
    pair = text.replace('{ "polynomials": [ [ [["3"], ["-5"], ["0"]] ] ] },', '{ "polynomials": [ [ [["3"], ["-5"], ["0"]] ] ] },\n    { "polynomials": [ [ [["-6"], ["10"], ["0"]] ] ] },', 1)
    flipped = pair.replace('"objective": ["1", "4", "4"]', '"objective": ["1", "-4", "4"]', 1)   # (maximise 1 - 4 y1 + 4 y2: the multiplier of the equality changes sign)
    for name, data, optimum, x_pair in (("the first block of the pair is the binding one", pair, Fraction(33, 5), ("1/5", "0")),
                                        ("the second block of the pair is the binding one", flipped, Fraction(9, 5), ("0", "7/10"))):
        path = write("sdpb_out_pair_%d.json" % total, data)
        out_dir = os.path.join(work, "pair_%d" % total)
        code, out = pmp(path, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y,z,X,Y"])
        ok = pair != text and flipped != pair and code == 0 and "1 pair of opposite 1 x 1 blocks is read as an equality" in out and os.path.exists(os.path.join(out_dir, "x_3.txt"))
        what = "no folder"
        if ok:
            mine_out = dict(sdpb_out_txt(os.path.join(out_dir, "out.txt")))
            ys, zs = sdpb_table(os.path.join(out_dir, "y.txt"))[2], sdpb_table(os.path.join(out_dir, "z.txt"))[2]
            xs = [Fraction(sdpb_table(os.path.join(out_dir, "x_%d.txt" % j))[2][0]) for j in (0, 1)]
            resid, b, comp = sdpb_multiplier_equation(path, out_dir)
            resid = max(abs(v) for v in resid)
            exact_y = third("3/5", "4/5")
            ok = (mine_out[SDPB_KEYS[0]] == '"%s"' % SDPB_OPTIMAL and abs(Fraction(mine_out[SDPB_KEYS[2]]) - optimum) <= 2 * SDPB_GAP * optimum
                  and len(ys) == 2 and zs == ["1"] + ys and all(abs(Fraction(v) - e) <= SDPB_CLOSE for v, e in zip(ys, exact_y))
                  and [len(blk) for blk in sdpb_blocks(out_dir)] == [1, 1, 3, 6] and all(abs(u - Fraction(v)) <= SDPB_CLOSE for u, v in zip(xs, x_pair))
                  and min(xs) >= 0 and resid <= Fraction(1, 10 ** 12) * max(abs(v) for v in b) and -SDPB_GAP * 10 <= comp <= SDPB_GAP * 10)
            what = f"x of the two blocks of the pair {[float(v) for v in xs]}, expected {list(x_pair)}; largest |b_n + sum_j <L_j, dM_j/dy_n>| {float(resid):.1e}; sum_j <L_j, M_j> {float(comp):.1e}"
        case(ok, "an equality as two opposite blocks, unit normalisation: " + name, f"exit {code}; " + what, out)

    # the same in a list: the multipliers belong to the objective of the list.  With the equality y1 is 3/5: the objective y1 is constant, and
    # needs no multiplier but that of the pair
    out_dir = os.path.join(work, "pair_list")
    path = write("sdpb_out_pair_list.json", pair)
    code, out = pmp(path, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y", "--objectives", write("sdpb_out_pair_list.txt", PMP_LIST + "up: 1 4 4\ndown: 1 -4 -4\nacross: 0 1 0\n")])
    for label, row, optimum, constant in (("up", '["1", "4", "4"]', Fraction(33, 5), False), ("down", '["1", "-4", "-4"]', None, False), ("across", '["0", "1", "0"]', Fraction(3, 5), True)):
        ok, what = code == 0 and os.path.exists(os.path.join(out_dir, label, "x_3.txt")), "no folder"
        if ok:
            resid, b, _ = sdpb_multiplier_equation(write("sdpb_out_pair_list_%s.json" % label, pair.replace('"objective": ["1", "4", "4"]', '"objective": ' + row, 1)), os.path.join(out_dir, label))
            resid = max(abs(v) for v in resid)
            others = [Fraction(v) for j in (2, 3) for v in sdpb_table(os.path.join(out_dir, label, "x_%d.txt" % j))[2]]
            bound = Fraction(dict(sdpb_out_txt(os.path.join(out_dir, label, "out.txt")))[SDPB_KEYS[1]])
            ok = resid <= Fraction(1, 10 ** 12) * max(abs(v) for v in b) and (optimum is None or abs(bound - optimum) < Fraction(1, 10 ** 12)) and (max(map(abs, others)) == 0) == constant
            what = f"largest |b_n + sum_j <L_j, dM_j/dy_n>| {float(resid):.1e}; primalObjective {float(bound):.10g}; the multipliers of the other blocks {'are zero' if max(map(abs, others)) == 0 else 'are not zero'}"
        case(ok, "two opposite blocks and a list: the multipliers of the objective " + label, f"exit {code}; " + what, out)

    # ---- several objectives: one folder each ----
    out_dir = os.path.join(work, "objectives")
    code, out = pmp(ref_file("tiny_e1.json"), ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z", "--objectives", write("sdpb_out_objectives.txt", PMP_LIST + "up: 1 4 4\nacross: 0 1 0\n")])
    bounds = [Fraction(x) for x in re.findall(r"bound: b\.y\s+=\s+(\S+)", out)]
    got = [Fraction(dict(sdpb_out_txt(os.path.join(out_dir, lab, "out.txt")))[SDPB_KEYS[2]]) for lab in ("up", "across")] if code == 0 else []
    ok = len(got) == 2 and len(bounds) == 2 and all(abs(u - v) <= Fraction(1, 10 ** 30) for u, v in zip(got, bounds)) and abs(got[0] - Fraction(33, 5)) < Fraction(1, 10 ** 12) and abs(got[1] - Fraction(3, 5)) < Fraction(1, 10 ** 12)
    ok = ok and all(sdpb_files(os.path.join(out_dir, lab)) == ["c_minus_By/c_minus_By.json", "iterations.json", "out.txt", "y.txt", "z.txt"] for lab in ("up", "across"))
    case(ok, "several objectives: a folder for each", f"exit {code}; dualObjective of the two folders {[float(v) for v in got]}   expected 6.6 and 0.6, the bounds of the report", out)

    # ---- iterations.json: one record for every Newton iteration that the report counts ----
    out_dir = os.path.join(work, "iterations")
    code, out = run([SCONE, "--pmp", ref_file("medium.json"), "--threads", "2"] + TEST_ARGS + ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y"])
    counted = sum(int(n) for n in re.findall(r"centred on the path at mu = \S+ in (\d+) Newton iterations", out)) + sum(int(n) for n in re.findall(r"(\d+) path iterations;", out))
    with open(os.path.join(out_dir, "iterations.json")) as f:
        records = json.load(f)
    ok = code == 0 and len(records) == counted > 10 and [r["phase"] for r in records] == sorted([r["phase"] for r in records]) and all("P-obj" in r for r in records if r["phase"] == "path")
    ok = ok and abs(float(records[-1]["D-obj"]) - 1.7376048098122659) < 1e-9 and all(0 < float(r["P-step"]) <= 1 and 0 < float(r["D-step"]) <= 1 for r in records)
    case(ok, "iterations.json has the iterations of the report", f"{len(records)} records; the report counts {counted} (centring and path)", out)

    # ---- the writer alone, on SDPB's own y (--eval-y): SDPB's c_minus_By and z.txt come back ----
    theirs, _ = refs["t_strict"]
    out_dir = os.path.join(work, "evaly_tiny")
    code, out = pmp(tiny, ["--eval-y", os.path.join(theirs, "y.txt"), "--outDir", out_dir])
    ok = code == 0 and os.path.isdir(out_dir) and sdpb_files(out_dir) == ["c_minus_By/c_minus_By.json", "y.txt", "z.txt"]
    worst = 0
    if ok:
        ystrings = sdpb_table(os.path.join(theirs, "y.txt"))[2]
        z, blocks = sdpb_exact_blocks(tiny, ystrings)
        unit = Fraction(1, 2 ** 768)
        got = sdpb_blocks(out_dir)
        # every entry within 2 (number of variables + 4) units of 2^-768 times the size of its terms of the exact one
        # (the bound of the final check on its own rounding, twice: the y that is read is rounded as well)
        worst = max(abs(Fraction(u) - v) / (unit * size) if size else (0 if Fraction(u) == 0 else 10 ** 9) for x, y in zip(got, blocks) for u, (v, size) in zip(x, y))
        zs = sdpb_table(os.path.join(out_dir, "z.txt"))[2]
        # (z.txt and y.txt to 2^-766 of each number, not to the letter: SDPB writes 232 digits, one more than 768 bits hold)
        close = lambda mine, theirs: len(mine) == len(theirs) and all(abs(Fraction(u) - Fraction(v)) <= abs(Fraction(v)) * 4 * unit for u, v in zip(mine, theirs))
        ok = worst <= 2 * (len(z) + 4) and close(zs, sdpb_table(os.path.join(theirs, "z.txt"))[2]) and close(sdpb_table(os.path.join(out_dir, "y.txt"))[2], ystrings)
    case(ok, "--eval-y with SDPB's y gives SDPB's c_minus_By", f"exit {code}; largest distance from the exact c - B.y {float(worst):.2f} units of 2^-768 times the terms; z.txt and y.txt are SDPB's to 2^-766: {ok}", out)
    # The notation, on numbers of every size: the given y comes back as y.txt (tiny_e1: z = (1, y)).  The numbers are ones
    # that 768 bits hold exactly (whole numbers, and powers of two with their full decimal expansion); of any other the
    # 232nd digit, which SDPB writes too, is that of the binary number and not of the decimal one.
    small_power = "-0." + str(5 ** 400).rjust(400, "0")   # -2^-400 = -3.87e-121, with all its 280 digits
    for i, ys in enumerate((["0.0001220703125", "0.00006103515625"], ["-12345.5", "1e231"], ["1e232", small_power], ["3", "0"], ["12345678.625", "-0.5"])):
        out_dir = os.path.join(work, "notation_%d" % i)
        code, out = pmp(ref_file("tiny_e1.json"), ["--eval-y", write_y("sdpb_out_notation_%d.y.txt" % i, ys), "--outDir", out_dir])
        want = [sdpb_number(Fraction(v), sdpb_digits(768) - 1) for v in ys]
        literal = {"0.0001220703125": "0.0001220703125", "0.00006103515625": "6.103515625e-05", "1e231": "1" + "0" * 231, "1e232": "1e+232", "0": "0", "12345678.625": "12345678.625"}
        got = sdpb_table(os.path.join(out_dir, "y.txt"))[2] if os.path.isdir(out_dir) else None
        # (--eval-y ends with 0 where the given y satisfies every constraint, as the first of these points does, and with 1
        # where it does not; the files are written in either case)
        ok = code == (0 if i == 0 else 1) and got == want and all(literal.get(v, w) == w for v, w in zip(ys, want)) and sdpb_table(os.path.join(out_dir, "z.txt"))[2] == ["1"] + want
        ok = ok and (i != 2 or (want[1].startswith("-3." + str(5 ** 400)[1:200]) and want[1].endswith("e-121") and sdpb_significant(want[1]) == 232))
        case(ok, "the notation of %s" % " and ".join(v[:16] for v in ys), f"exit {code}; y.txt holds {[g[:14] + ('...' + g[-6:] if len(g) > 20 else g[14:]) for g in got] if got else None}", out)

    # ---- the three large matrix files ----
    places = [p for p in os.environ.get("SCONE_SDPB_REF_PMP", "").split(os.pathsep) if p]
    missing = skipped = 0
    # (the cases of one file: files and layout, numbers, the binding blocks against each of SDPB's folders, --eval-y,
    # and the multipliers for a file with two folders and at most 900 blocks)
    cases_of = lambda nblocks, labels: 3 + len(labels) + (1 if len(labels) >= 2 and nblocks <= 900 else 0)
    if not all(label in refs for _, _, _, _, labels in SDPB_LARGE for label in labels):
        NOT_RUN.append("(%d cases of the output folder in SDPB's layout on 3 large matrix files were not run: SDPB's folders for them "
                       "are not part of this copy of the tests)" % sum(cases_of(nb, labels) for _, _, _, nb, labels in SDPB_LARGE))
        return failed, total
    for name, size, digest, nblocks, labels in SDPB_LARGE:
        path = None
        for candidate in (os.path.join(p, n) for p in places if os.path.isdir(p) for n in sorted(os.listdir(p))):
            if os.path.isfile(candidate) and os.path.getsize(candidate) == size:
                h = hashlib.sha256()
                with open(candidate, "rb") as f:
                    for chunk in iter(lambda: f.read(1 << 24), b""):
                        h.update(chunk)
                if h.hexdigest() == digest:
                    path = candidate
                    break
        if path is None:
            missing += 1
            skipped += cases_of(nblocks, labels)
            continue
        strict, bits = refs[labels[0]]
        out_dir = os.path.join(work, labels[0])
        code, out = pmp(path, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "y,z"])
        if code != 0 or not os.path.exists(os.path.join(out_dir, "out.txt")):
            case(False, name, f"exit {code}   expected 0 and the folder", out)
            continue
        names = sdpb_files(out_dir)
        # (SDPB's folder was written with x,y,z,X,Y and only four of its files are kept with the tests: the files of the
        # list y,z.  A file of binary fractions printed whole can have fewer digits than SDPB's: the line names it.)
        shorter = []
        wrong = sdpb_layout(out_dir, strict, 768, bits == 768, only=["c_minus_By/c_minus_By.json", "iterations.json", "out.txt", "y.txt", "z.txt"], exact=shorter)
        ok = not wrong and len(sdpb_blocks(out_dir)) == nblocks and sdpb_table(os.path.join(out_dir, "z.txt"))[2] == ["1"] + sdpb_table(os.path.join(out_dir, "y.txt"))[2]
        case(ok, name + ": files and layout", f"{names}; {nblocks} blocks; z.txt is 1 and the lines of y.txt"
             + ("; binary fractions printed whole, with fewer digits than SDPB's: " + ", ".join(shorter) if shorter else "") + ("; " + "; ".join(wrong) if wrong else ""), out)
        wrong, seen = sdpb_numbers(out_dir, strict)
        case(not wrong, name + ": numbers", "largest differences from SDPB's: " + seen + ("; " + "; ".join(wrong) if wrong else ""), out)
        mine_v = sdpb_verdicts(out_dir)
        for label in labels:
            theirs_v = sdpb_verdicts(refs[label][0])
            case(mine_v == theirs_v and len(mine_v[0]) > 100, name + ": binding blocks, against SDPB's " + label,
                 f"by the rule of the outer loop {len(mine_v[0])} of {nblocks}, in SDPB's file {len(theirs_v[0])}: {'the same blocks' if mine_v[0] == theirs_v[0] else 'OTHER BLOCKS'}; "
                 f"by q and the normalised eigenvalue {len(mine_v[1])}, in SDPB's file {len(theirs_v[1])}: {'the same blocks' if mine_v[1] == theirs_v[1] else 'OTHER BLOCKS'}", out)
        # SDPB's own y through the writer: SDPB's c_minus_By to the digits that SDPB's rounding leaves (it computes c - B.y at
        # 768 bits from numbers that pmp2sdp has rounded: 194 to 204 digits of its entries are those of the file)
        out_dir = os.path.join(work, labels[0] + "_evaly")
        code, out = pmp(path, ["--eval-y", os.path.join(strict, "y.txt"), "--outDir", out_dir])
        ok = code == 0 and os.path.isdir(out_dir)
        digits = 0
        if ok:
            got, want = sdpb_blocks(out_dir), sdpb_blocks(strict)
            ok = [len(b) for b in got] == [len(b) for b in want]
            worst = max(abs(Fraction(u) - Fraction(v)) / abs(Fraction(v)) for x, y in zip(got, want) for u, v in zip(x, y) if Fraction(v) != 0) if ok else 1
            digits = -math.log10(float(worst)) if worst > 0 else 233.0
            zs, theirs_y = sdpb_table(os.path.join(out_dir, "z.txt"))[2], sdpb_table(os.path.join(strict, "y.txt"))[2]
            ok = ok and digits >= 180 and zs[0] == "1" and len(zs) == len(theirs_y) + 1 and all(abs(Fraction(u) - Fraction(v)) <= abs(Fraction(v)) * Fraction(4, 2 ** 768) for u, v in zip(zs[1:], theirs_y))
        case(ok, name + ": --eval-y with SDPB's y gives SDPB's c_minus_By", f"exit {code}; every entry agrees with SDPB's to {digits:.0f} digits or more   expected 180; z.txt is 1 and SDPB's y to 2^-766: {ok}", out)
        if len(labels) < 2 or nblocks > 900:
            continue
        # The multipliers of a real file, from the files that are written: complementary to the blocks to the gap, and a bound
        # on the objective at any other feasible point y*, here SDPB's, since
        #     b.y* - b.y = r.(y* - y) + sum_j <L_j, M_j(y)> - sum_j <L_j, M_j(y*)>,   r_n = b_n + sum_j <L_j, dM_j/dy_n>,
        # where the last term is not positive and the first is what the certified gap allows for.
        out_dir = os.path.join(work, labels[0] + "_x")
        code, out = pmp(path, ["--gap", "1e-15", "--outDir", out_dir, "--writeSolution", "x,y"])
        ok = code == 0 and len([n for n in sdpb_files(out_dir) if n.startswith("x_")]) == nblocks
        what = ""
        if ok:
            with decimal.localcontext() as ctx:
                ctx.prec = 5000
                ctx.traps[decimal.Inexact] = True
                resid, b, comp = sdpb_multiplier_equation(path, out_dir, number=decimal.Decimal)
                mine_y = [decimal.Decimal(v) for v in sdpb_table(os.path.join(out_dir, "y.txt"))[2]]
                theirs_y = [decimal.Decimal(v) for v in sdpb_table(os.path.join(strict, "y.txt"))[2]]
                along = sum((r * (u - v) for r, u, v in zip(resid, theirs_y, mine_y)), decimal.Decimal(0))
                room = decimal.Decimal(10) * decimal.Decimal(str(float(SDPB_GAP))) * max(1, abs(decimal.Decimal(dict(sdpb_out_txt(os.path.join(out_dir, "out.txt")))[SDPB_KEYS[2]])))
                ok = 0 <= comp <= room and abs(along) <= room
                what = (f"sum_j <L_j, M_j> {float(comp):.1e}; the residual of the multiplier equation along SDPB's y minus this y {float(along):.1e}; "
                        f"its largest component {float(max(abs(v) for v in resid)):.1e} (objective vector up to {float(max(abs(v) for v in b)):.1e})")
        case(ok, name + ": the multipliers, from x_<j>.txt", f"exit {code}; " + what + f"   expected the first two within {float(room) if ok or what else 0:.0e}", out)
    if missing:
        NOT_RUN.append(f"({skipped} cases of the output folder in SDPB's layout on {missing} of 3 large matrix files were not run: the files are not part of this copy of the tests; "
                       + ("they were not found in the directories of SCONE_SDPB_REF_PMP)" if places else "set SCONE_SDPB_REF_PMP to the directories that hold them)"))
    return failed, total


if __name__ == "__main__":
    main()
