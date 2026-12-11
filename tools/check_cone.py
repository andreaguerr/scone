#!/usr/bin/env python
"""Independent check of a solution against a native cone problem.

    python3 check_cone.py [--eq-tol X] [--bits N] [--boundary LINES] problem.cone y1.txt [y2.txt ...]
    python3 check_cone.py problem.cone

(with a python3 that has the package python-flint)

The second form, the problem file alone, reads the file by the rules of the format and
evaluates nothing: it says in one line that the file obeys them, or stops at the first
line that does not, with the words of the solver (a check of a file before a long run).

Shares no code with the solver, and tests each constraint in its original form,
not in the matrix form the solver uses.  For every y (SDPB y.txt layout: "n 1",
then one number per line, in the variables of the file) it evaluates, in ball
arithmetic:

    U   2 Im(g.y) - |g.y|^2 >= 0                   (|1 + i g.y| <= 1)
    D   eta^2 - |s0 + s.y|^2 >= 0
    L   c0 + p.y >= 0
    E   |c0 + p.y| <= tol * (size of its terms)
    Q   t >= 0 and t^2 - |z|^2 >= 0
    P   the symmetric matrix is positive semidefinite
    H   the Hermitian matrix is positive semidefinite
    C   1 - S^dagger S is positive semidefinite    (largest singular value <= 1)

A verdict is taken on the ball itself: "violated" and "satisfied" are certain,
and a value whose ball does not decide is reported as "undecided at this
precision".  A value that is exactly zero satisfies its constraint.

The working precision is 1000 bits, or what the digits of the y files call for
when that is more: 3.33 bits for each digit, and 64 to spare.  A y of 616 digits,
as the solver writes it at --prec 2048, is checked at 2111 bits; at 1000 bits its
equalities, which are asked to hold to 1e-308, could not be decided.  --bits N
sets the precision by hand; if an equality is then undecided for lack of bits,
the report names the number of bits that decides it.

A record that says nothing about y (every coefficient of a variable is zero) is a
statement about the decimal numbers of the file alone.  If its ball does not
decide, it is decided in exact rational arithmetic: it holds, with equality or by
however little, or it fails by however little.  (The solver does the same, in its
own code.)

The part of D, Q and C that does not depend on y (eta^2 - |s0|^2, the sums
t_k +- Re z_k, 1 - S0^dagger S0) is formed first, and exactly: a decimal number is
an integer times a power of ten, and these are added and multiplied as integers
on their common power of ten, whatever that power is.  Near threshold these
constants cancel (S = 1 + i T with T of size 1e-170) and the slack lives 340
digits below them: formed from rounded numbers it would be lost and every such
record would come out undecided.

An equality cannot hold exactly for a y given with finitely many digits.  It
counts as satisfied when its residual is below tol times the size of its terms;
tol is 10^-(d/2) for a y written with d significant digits, never above 1e-15
(the solver's own rule, 2^-(prec/2)), or the value of --eq-tol.

A record can be an equality in disguise: an inequality that repeats an E record,
an amplitude that the equalities pin to the unitarity circle, a matrix with a
zero on its diagonal next to an entry that depends on y.  It then sits on the
boundary of its cone for every y that satisfies the equalities, and at a y with
finitely many digits its value there is rounding, of either sign: tested as it
stands it comes out violated or undecided.  The solver names these records in its
report.  With --boundary LINES (their line numbers, separated by commas; a-b
stands for every line from a to b) such a record counts as satisfied when it
holds once every term is allowed to be off by tol of its size, the tolerance of
the equalities.  For a matrix that means: each entry may move by tol times the
size of its terms.  Two such moves are tried, the diagonal raised by that much,
and the same with every entry off the diagonal that is zero to within that much
set to zero.  This takes the solver's word for WHICH records these are; without
the option every record is tested as it stands.

The file must obey the rules of the reader (header of src/cone.hpp): what the
solver refuses is refused here, with the same line and the same words.  Slacks
are quoted relative to the size of the constraint, and every ratio is formed in
ball arithmetic: the numbers of a row may lie far outside the range of a float.

Exit status: 0 every constraint and equality holds for every y; 1 something is
violated; 3 nothing is violated but something is undecided; 2 bad usage or a
malformed file; 4 an error of this program itself (its traceback is printed: a
failure of the checker must not pass for the verdict "violated").  With the
problem file alone: 0 if the file obeys the rules of the format, 2 if it does not.
"""
import bisect
import math
import re
import sys
import time
from fractions import Fraction

from flint import acb, arb, ctx

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)   # a number of the file may have any number of digits; Python stops at 4300 unless told

NUMBER = rb"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
ROW = re.compile(rb"[ \t]*(?:" + NUMBER + rb"(?:[ \t]+|$))*")   # numbers separated by spaces or tabs, nothing else
ONE = re.compile(NUMBER)
BLANKS = re.compile(rb"[ \t]+")
LONG_EXPONENT = re.compile(rb"[eE][+-]?[0-9]{8}")
PARTS = re.compile(rb"([+-]?)([0-9]*)\.?([0-9]*)(?:[eE]([+-]?)([0-9]+))?")
COUNT = re.compile(rb"[ \t]*([0-9]{1,18})[ \t]*")
MAX_EXP10 = 100000000     # the range of the solver: d.ddd x 10^E with |E| <= 100000000 (DECIMAL_RANGE of src/cone.hpp)
BEYOND = 10 ** 30         # stands for an exponent field of more than 18 digits: beyond every range
LONG_LINE = 50000000      # a line shorter than this holds no number long enough to leave the range by its digits alone
EXACT_REACH = 20000       # decimal places beyond which exact arithmetic is not tried (EXACT_REACH of the solver)
MALFORMED = "wrong number of entries, or a malformed number"
OUT_OF_RANGE = ("a number outside the range of this program: a number that is not zero must lie between "
                "1e-100000000 and 1e+100000000 in size")
NAMES = dict(U="unitarity", D="disc", L="linear", Q="cone", P="symmetric", H="Hermitian", C="coupled")


def stop(path, line, msg):
    sys.stderr.write(f"{path}, line {line}: {msg}\n" if line else f"{path}: {msg}\n")
    sys.exit(2)


def read_lines(path):
    """The lines of a file as bytes, split at line feeds only (a carriage return counts
    only just before one), as the solver splits them.  Text mode would also split at a
    bare carriage return and would fail on a comment that is not UTF-8."""
    try:
        data = open(path, "rb").read()
    except OSError as e:
        stop(path, None, e.strerror)
    if not data:
        stop(path, None, "the file is empty")
    if not data.endswith(b"\n"):
        stop(path, None, "the file must end with a newline")
    return [ln[:-1] if ln.endswith(b"\r") else ln for ln in data.split(b"\n")[:-1]]


def exp10(tok):
    """Decimal exponent E of a token written as d.ddd x 10^E with d not 0; None for a zero.
    An exponent field of more than 18 digits is beyond every range and is not converted
    (Python refuses to convert more than 4300 digits, and a longer field has no use):
    BEYOND stands for it, with its sign."""
    _, ip, fp, es, ed = PARTS.fullmatch(tok).groups()
    digits = ip + fp
    zeros = len(digits) - len(digits.lstrip(b"0"))
    if zeros == len(digits):
        return None
    field = 0
    if ed:
        ed = ed.lstrip(b"0")
        field = (BEYOND if len(ed) > 18 else int(ed or b"0")) * (-1 if es == b"-" else 1)
    return field + len(ip) - zeros - 1


def malformed_text(text, count):
    """What is wrong with the numbers of a line, in the words of the solver (malformed_text
    of src/cone.hpp): the first word that is no number, quoted as it stands in the file,
    and the number of words of the line where that is not the count it needs.  A byte that
    cannot be printed is shown as \\x and its code; a long word is cut."""
    tok = [t for t in BLANKS.split(text) if t]
    needs = "%d number%s" % (count, "" if count == 1 else "s")
    bad = next((t for t in tok if not ONE.fullmatch(t)), None)
    if bad is not None:
        word, cut = "", False
        for c in bad:
            if len(word) >= 40:
                cut = True
                break
            word += chr(c) if 0x20 <= c < 0x7f else "\\x%02x" % c
        also = ("; and the line holds %d %s where %s %s expected" % (len(tok), "entry" if len(tok) == 1 else "entries", needs, "is" if count == 1 else "are")
                if len(tok) != count else "")
        return "'%s%s' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)%s" % (word, "..." if cut else "", also)
    if len(tok) != count:
        return "expected %s, found %d" % (needs, len(tok))
    return MALFORMED


def tokens(path, here, text, count, before=""):
    """`count` numbers separated by spaces or tabs, and nothing else.  The line is
    checked before arb sees a token: arb, like MPFR, stops reading at a NUL byte.
    A line that does not pass at once is gone through number by number, as the solver
    goes through it, so that the two report the same fault: the first number that is
    missing or malformed, or the first one that is outside the range.  `before`: what
    the message about missing or malformed numbers starts with."""
    tok = text.split() if ROW.fullmatch(text) else None   # (only spaces and tabs are left to split at)
    if tok is not None and len(tok) == count and len(text) < LONG_LINE and not LONG_EXPONENT.search(text):
        return tok   # (only an exponent of eight digits, or a number of fifty million, can leave the range)
    tok = [t for t in BLANKS.split(text) if t]
    for k in range(count):
        if k >= len(tok) or not ONE.fullmatch(tok[k]):
            stop(path, here, before + malformed_text(text, count))
        e = exp10(tok[k])
        if e is not None and abs(e) > MAX_EXP10:
            stop(path, here, OUT_OF_RANGE)
    if len(tok) != count:
        stop(path, here, before + malformed_text(text, count))
    return tok


def count_of(path, here, text, lo, hi, msg):
    m = COUNT.fullmatch(text)
    if not m or not lo <= int(m.group(1)) <= hi:
        stop(path, here, msg)
    return int(m.group(1))


def skipped(ln):
    return ln.startswith(b"#") or not ln.strip(b" \t")


def ball(t):
    return arb(t.decode("ascii"))


# ---- the numbers of the file, exactly ---------------------------------------------------------
# A decimal number is m x 10^e with integers m and e, and so is every sum and product of such
# numbers.  They are kept as pairs (m, e).  Nothing is rounded, and no size is special: the
# pair of 1e-30000 is (1, -30000), where its fraction would have a denominator of 30000 digits.

def decimal(tok):
    """A number of the file as the pair (m, e) of m x 10^e; (0, 0) for a zero, whatever
    exponent it is written with.  (The token has passed tokens(): if it is not zero its
    exponent has nine digits at most.)"""
    sign, ip, fp, es, ed = PARTS.fullmatch(tok).groups()
    m = int(ip + fp)
    if m == 0:
        return 0, 0
    e = int(ed) * (-1 if es == b"-" else 1) if ed else 0
    return (-m if sign == b"-" else m), e - len(fp)


def times(a, b):
    return (a[0] * b[0], a[1] + b[1]) if a[0] and b[0] else (0, 0)


def minus(a):
    return -a[0], a[1]


def total(terms):
    """The sum of pairs (m, e), exactly, as a list of pairs: the first is not zero, each
    further one lies more than EXACT_REACH decimal places below the last digit of the one
    before it, and their sum is the sum asked for.  ([] for a sum that is zero.)

    Numbers that overlap, or lie within EXACT_REACH places of each other, are added as
    integers on their common power of ten: that is where numbers cancel.  A number further
    below is not brought onto that power of ten, which would take an integer of that many
    digits: it starts a new pair.  The first pair therefore gives the sign of the sum,
    and it is the whole sum whenever the numbers are not that far apart."""
    def top(t):   # the place above the first digit of m x 10^e, never too low
        return t[1] + int(0.30103 * t[0].bit_length()) + 1
    groups = []            # [integer, power of ten], the largest numbers first
    for m, e in sorted((t for t in terms if t[0]), key=lambda t: -top(t)):
        if groups and top((m, e)) >= groups[-1][1] - EXACT_REACH:
            acc, at = groups[-1]
            low = min(at, e)
            groups[-1] = [acc * 10 ** (at - low) + m * 10 ** (e - low), low]
        else:
            groups.append([m, e])
    return [(m, e) for m, e in groups if m]


def from_decimal(pairs):
    """the ball of a sum of pairs (m, e), as total() returns it"""
    out = arb(0)
    for m, e in pairs:
        out += arb(m) if e == 0 else arb(m) * arb(10) ** e if e > 0 else arb(m) / arb(10) ** (-e)
    return out


def sign(pairs):
    """the sign of a sum that total() returns: that of its first pair"""
    return 0 if not pairs else 1 if pairs[0][0] > 0 else -1


def fraction(tok):
    """A number of the file as a fraction, for the eliminations that need to divide.  None
    if its power of ten is beyond EXACT_REACH and beyond the length of the token itself
    (the solver's rule): the fraction of 1e-300000 has 300000 digits, and an elimination
    among such numbers is not tried."""
    m, e = decimal(tok)
    if m and abs(e) > EXACT_REACH + len(tok):
        return None
    return Fraction(m * 10 ** e) if e >= 0 else Fraction(m, 10 ** -e)


def read_y(path):
    """The numbers of a y file, as tokens, and the significant digits of the longest: what
    an equality can be asked to hold to, and what the working precision must carry."""
    lines = read_lines(path)
    head = re.fullmatch(rb"[ \t]*([0-9]{1,18})[ \t]+1[ \t]*", lines[0])
    if not head:
        stop(path, 1, 'expected "n 1"')
    n = int(head.group(1))
    if len(lines) < 1 + n:
        stop(path, len(lines), f"{n} numbers announced, {len(lines) - 1} lines follow")
    toks = [tokens(path, 2 + k, lines[1 + k], 1)[0] for k in range(n)]
    digits = 0
    for t in toks:
        _, ip, fp, _, _ = PARTS.fullmatch(t).groups()
        digits = max(digits, len((ip + fp).lstrip(b"0")))
    return toks, digits


def bits_for(digits):
    """the working precision that a y of this many digits calls for: 3.33 bits a digit, and 64 to spare"""
    return int(digits * 3.3219281) + 65


def state_of(x):
    """x must be >= 0:  +1 it certainly is, -1 it certainly is not, 0 undecided."""
    return 1 if x >= 0 else (-1 if x < 0 else 0)


def affine(c0, p, y):
    """c0 + p.y and the size of its terms"""
    acc, mag = c0, abs(c0)
    for a, b in zip(p, y):
        t = a * b
        acc += t
        mag += abs(t)
    return acc, mag


def complex_dot(tok, y):
    """tok: Re p1, Im p1, Re p2, ...  ->  the complex value p.y"""
    acc = acb(0)
    for k, b in enumerate(y):
        acc += acb(ball(tok[2 * k]), ball(tok[2 * k + 1])) * b
    return acc


def complex_size(tok, y):
    """the size of the terms of p.y: sum_k |Re p_k y_k| and sum_k |Im p_k y_k|"""
    re, im = arb(0), arb(0)
    for k, b in enumerate(y):
        re += abs(ball(tok[2 * k]) * b)
        im += abs(ball(tok[2 * k + 1]) * b)
    return re, im


def is_zero(z):
    z = acb(z)
    return z.real.is_zero() and z.imag.is_zero()


def psd(M, d):
    """Is the Hermitian (or real symmetric) d x d matrix of balls positive semidefinite?
    Returns (state, pivot): +1 certainly, -1 certainly not, 0 undecided; pivot is the
    smallest pivot met, or the entry that decided.

    Elimination with pivoting on the diagonal; the pivot is the entry that has kept the
    largest fraction of its original value (the first such entry when several have), so
    the verdict does not depend on the scale of the rows.  A diagonal entry that is
    certainly negative decides.  When no certainly positive pivot is left, what remains
    is positive semidefinite only if it vanishes exactly; otherwise nothing can be said,
    unless a 2 x 2 minor is certainly negative.  (Stopping at the first pivot whose ball
    contains zero, as an elimination in the given order does, calls [[0, 1], [1, 0]]
    undecided.)"""
    A = [[acb(M[i][j]) for j in range(d)] for i in range(d)]
    first = [A[i][i].real.mid() for i in range(d)]
    left = list(range(d))
    low = None
    while left:
        best, k = None, None
        for i in left:
            a = A[i][i].real
            if a < 0:
                return -1, a.mid()
            if a > 0:
                kept = a.mid() / first[i] if first[i] > 0 else arb(1)
                if best is None or kept > best:
                    best, k = kept, i
        if k is None:
            break
        piv = A[k][k].real
        low = piv.mid() if low is None or piv.mid() < low else low
        left.remove(k)
        for i in left:
            if is_zero(A[i][k]):
                continue
            f = A[i][k] / piv
            for j in left:
                if not is_zero(A[k][j]):
                    A[i][j] = A[i][j] - f * A[k][j]
    if all(is_zero(A[i][j]) for i in left for j in left):
        return 1, (arb(0) if left else low)
    for i in left:
        for j in left:
            if j < i:
                off = A[i][j].real * A[i][j].real + A[i][j].imag * A[i][j].imag
                if A[i][i].real * A[j][j].real - off < 0:
                    return -1, -off.sqrt().mid()
    for i in left:
        a = A[i][i].real.mid()
        low = a if low is None or a < low else low
    return 0, low


def no_y(toks):
    """Is every one of these coefficients of a variable zero?"""
    return all(exp10(t) is None for t in toks)


def psd_exact(M, d):
    """Is the real symmetric d x d matrix of fractions positive semidefinite?  +1 positive definite, 0 positive
    semidefinite and singular, -1 neither.  Elimination with pivots on the diagonal; with fractions every positive
    diagonal entry can be the pivot, a negative one decides, and when none is positive what is left must be zero."""
    A = [[Fraction(M[i][j]) for j in range(d)] for i in range(d)]
    left = list(range(d))
    while left:
        if any(A[i][i] < 0 for i in left):
            return -1
        k = next((i for i in left if A[i][i] > 0), None)
        if k is None:
            return 0 if all(A[i][j] == 0 for i in left for j in left) else -1
        left.remove(k)
        for i in left:
            if A[i][k] == 0:
                continue
            f = A[i][k] / A[k][k]
            for j in left:
                A[i][j] -= f * A[k][j]
    return 1


def hermitian_exact(m_re, m_im, d):
    """The same for the Hermitian matrix m_re + i m_im of fractions, through the real symmetric matrix
    [[m_re, -m_im], [m_im, m_re]] of twice the size, which has the same eigenvalues, each twice."""
    big = [[Fraction(0)] * (2 * d) for _ in range(2 * d)]
    for i in range(d):
        for j in range(d):
            big[i][j] = big[d + i][d + j] = m_re[i][j]
            big[d + i][j] = m_im[i][j]
            big[i][d + j] = -m_im[i][j]
    return psd_exact(big, 2 * d)


def line_set(text):
    """The lines named with --boundary, "5,9-12,40", as a sorted list of ranges (first, last)."""
    spans = sorted((int(a), int(b or a)) for a, b in re.findall(r"([0-9]+)(?:-([0-9]+))?", text))
    merged = []
    for a, b in spans:
        if merged and a <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged


def main():
    args = sys.argv[1:]
    eq_tol = None
    bits = None        # --bits: the working precision, by hand
    lists = []         # --boundary: the lines of the records to be judged as equalities in disguise
    while args and args[0].startswith("--"):
        if args[0] == "--eq-tol" and len(args) > 1 and ONE.fullmatch(args[1].encode()):
            eq_tol = args[1]
        elif args[0] == "--bits" and len(args) > 1 and re.fullmatch(r"[0-9]{1,9}", args[1]) and int(args[1]) >= 64:
            bits = int(args[1])
        elif args[0] == "--boundary" and len(args) > 1 and re.fullmatch(r"[0-9]+(-[0-9]+)?(,[0-9]+(-[0-9]+)?)*", args[1]):
            lists.append(args[1])
        else:
            args = []
            break
        args = args[2:]
    if len(args) < 1:
        print(__doc__)
        sys.exit(2)
    t0 = time.time()
    path = args[0]
    yfiles = [(p,) + read_y(p) for p in args[1:]]   # (a fault of a y file comes first, as for the solver's --eval-y)
    lines = read_lines(path)
    # the precision that the y files call for; the balls of y are made at the precision that is used
    need = max([1000] + [bits_for(digits) for _, _, digits in yfiles])
    ctx.prec = need if bits is None else bits
    ys = [(p, [ball(t) for t in toks], digits) for p, toks, digits in yfiles]
    boundary = line_set(",".join(lists))
    starts = [a for a, _ in boundary]

    def named(here):   # is the record at this line named with --boundary?
        k = bisect.bisect_right(starts, here) - 1
        return k >= 0 and here <= boundary[k][1]

    # ---- header: lines 1, 2 and 3, nothing before or between them.  Version 3 alone, whose objective line has the
    # constant first; a file of version 1 or 2 (the constant last) is refused with both edits that update it.
    if not lines[0].startswith(b"scone-cone-problem "):
        stop(path, 1, 'not a scone cone problem: line 1 must be "scone-cone-problem 3" (the objective line is then objective <constant> <v_1> ... '
                      "<v_n>); comments, lines that begin with #, can stand after the three header lines")
    old = COUNT.fullmatch(lines[0][19:])
    if old and 1 <= int(old.group(1)) <= 2:
        stop(path, 1, f"this file is in version {int(old.group(1))} of the cone format, whose objective line ends with its constant; this program "
                      "reads version 3, where the constant comes first: objective <constant> <v_1> ... <v_n>. To update the file, write 3 on line 1 "
                      "and move the last number of line 3 to its front: both, or the file states another problem.")
    count_of(path, 1, lines[0][19:], 3, 3, "unknown version of the cone format (this program reads version 3)")
    if len(lines) < 2 or not lines[1].startswith(b"n "):
        stop(path, 2, "expected: n <number of variables>")
    n = count_of(path, 2, lines[1][2:], 1, 2**31 - 3, "bad number of variables")
    if len(lines) < 3 or not lines[2].startswith(b"objective "):
        stop(path, 3, "expected: objective <constant> <v_1> ... <v_n>")
    if len(lines[2]) - 10 < 2 * n + 1:
        stop(path, 3, "the objective needs n + 1 numbers: " + malformed_text(lines[2][10:], n + 1))
    obj = [ball(t) for t in tokens(path, 3, lines[2][10:], n + 1, "the objective needs n + 1 numbers: ")]
    obj = obj[1:] + obj[:1]   # the constant, the first number of the file, last (obj[n]), as the solver holds it
    # A y of another length cannot be evaluated.  The records are read all the same, without a y: an
    # error of the file comes before this one, as it does for the solver.
    misfit = next(((p, len(y)) for p, y, _ in ys if len(y) != n), None)
    if misfit:
        ys = []

    stats = [dict(nviol=0, nund=0, nedge=0, first_viol=None, first_und=None, worst=None, worst_at=None, nsat=0,
                  neq=0, neq_viol=0, neq_und=0, weq=arb(0), wide=arb(0), count={},
                  tol=arb(eq_tol) if eq_tol is not None else arb(10) ** (-max(digits // 2, 15)))
             for _, _, digits in ys]

    def note(st, kind, state, rel, here, where, relaxed=None, exactly=None):
        """relaxed(tol): does the record hold once its terms may be off by tol of their size?  Asked only for a
        record named with --boundary that does not hold as it stands.
        exactly: for a record that says nothing about y, its verdict in exact arithmetic (+1 or -1), which
        replaces an undecided ball."""
        rel = rel.mid()
        if state == 0 and exactly is not None:
            state = exactly
            if state > 0 and rel < 0:
                rel = arb(0)   # (the midpoint of the ball of a record that holds may lie below zero)
        if state != 1 and relaxed is not None and named(here) and relaxed(st["tol"]):
            state, rel = 1, arb(0)
            st["nedge"] += 1
        if state < 0 and not rel < 0:
            rel = arb(-1)   # violated, with nothing to compare the violation with
        st["count"][kind] = st["count"].get(kind, 0) + 1
        if state < 0:
            st["nviol"] += 1
            st["first_viol"] = st["first_viol"] or here
        elif state == 0:
            st["nund"] += 1
            st["first_und"] = st["first_und"] or here
        if kind != "L" and abs(rel) < 1e-6:
            st["nsat"] += 1
        if st["worst"] is None or rel < st["worst"]:
            st["worst"], st["worst_at"] = rel, where()   # (the text is built only for the record that is kept)

    def show(x):
        return x.str(4, radius=False)

    ln = 3
    records = 0
    while ln < len(lines):
        line = lines[ln]
        here = ln + 1
        ln += 1
        if skipped(line):
            continue
        records += 1
        kind = line[:1].decode("latin-1")
        if len(line) < 2 or line[1:2] != b" " or kind not in "UDLEQPHC":
            stop(path, here, "a record starts with one of U D L E Q P H C followed by a space")
        rest = line[2:]
        if kind == "U":
            tok = tokens(path, here, rest, 2 * n)
            for (p, y, _), st in zip(ys, stats):
                f_ = complex_dot(tok, y)
                q = 2 * f_.imag - (f_.real * f_.real + f_.imag * f_.imag)
                rel = q / abs(f_.imag) if abs(f_.imag) > 0 else arb(0)

                def relaxed(tol):
                    sr, si = complex_size(tok, y)
                    return q + tol * (2 * si + sr * sr + si * si) >= 0
                note(st, "U", state_of(q), rel, here,
                     lambda: f"U line {here}: 2 Im f - |f|^2 = {show(q)}, Im g.y = {show(f_.imag)}, Re g.y = {show(f_.real)}", relaxed)
        elif kind == "D":
            tok = tokens(path, here, rest, 2 * n + 3)
            eta = ball(tok[0])
            if not eta > 0:
                stop(path, here, "the radius of a disc must be positive")
            s0 = acb(ball(tok[1]), ball(tok[2]))
            squares = [times(x, x) for x in map(decimal, tok[:3])]
            exact_k0 = total([squares[0], minus(squares[1]), minus(squares[2])])   # eta^2 - |s0|^2
            k0 = from_decimal(exact_k0)
            # a disc that says nothing about y: |s0| <= eta, on the integers
            exactly = (1 if sign(exact_k0) >= 0 else -1) if no_y(tok[3:]) else None
            for (p, y, _), st in zip(ys, stats):
                w = complex_dot(tok[3:], y)
                # eta^2 - |s0 + w|^2 with the constant part first
                q = k0 - 2 * (s0.real * w.real + s0.imag * w.imag) - (w.real * w.real + w.imag * w.imag)

                def relaxed(tol):
                    sr, si = complex_size(tok[3:], y)
                    size = abs(s0.real) + abs(s0.imag) + sr + si
                    return q + tol * (eta * eta + size * size) >= 0
                note(st, "D", state_of(q), q / (eta * eta), here, lambda: f"D line {here}: eta^2 - |S|^2 = {show(q)}, eta = {show(eta)}", relaxed,
                     exactly)
        elif kind in ("L", "E"):
            tok = tokens(path, here, rest, n + 1)
            c0 = ball(tok[0])
            p_ = [ball(x) for x in tok[1:]]
            for (pth, y, _), st in zip(ys, stats):
                acc, mag = affine(c0, p_, y)
                rel = abs(acc) / mag if mag > 0 else None
                if kind == "L":
                    note(st, "L", state_of(acc), acc / mag if rel is not None else arb(0), here,
                         lambda: f"L line {here}: value = {show(acc)}, terms of size {show(mag)}", lambda tol: acc + tol * mag >= 0)
                    continue
                st["neq"] += 1
                if rel is None:   # every term may vanish: the residual has nothing to be compared with
                    st["neq_und"] += 0 if acc.is_zero() else 1
                    continue
                if rel > st["tol"]:
                    st["neq_viol"] += 1
                elif not rel <= st["tol"]:
                    st["neq_und"] += 1
                    if rel.rad() > st["wide"]:
                        st["wide"] = rel.rad()   # how well the residuals that are not decided are known
                if rel.mid() > st["weq"]:
                    st["weq"] = rel.mid()
        elif kind == "Q":
            tok = tokens(path, here, rest, 3 * n + 3)
            tq, zq = tok[:n + 1], tok[n + 1:]
            # a = t + Re z and c = t - Re z from the exact sums and differences of their coefficients
            pairs = [(decimal(a), decimal(b)) for a, b in zip(tq, zq[0::2])]
            ca = [from_decimal(total([t, z])) for t, z in pairs]
            cc = [from_decimal(total([t, minus(z)])) for t, z in pairs]
            im0 = ball(zq[1])
            imp = [ball(x) for x in zq[3::2]]
            # a cone that says nothing about y: t_0 >= |z_0|, on the integers
            exactly = None
            if no_y(tq[1:]) and no_y(zq[2:]):
                (tc, zr), zi = pairs[0], decimal(zq[1])   # t_0, Re z_0, Im z_0
                inside = total([times(tc, tc), minus(times(zr, zr)), minus(times(zi, zi))])   # t_0^2 - |z_0|^2
                exactly = 1 if tc[0] >= 0 and sign(inside) >= 0 else -1
            for (pth, y, _), st in zip(ys, stats):
                a, sa = affine(ca[0], ca[1:], y)
                c, sc = affine(cc[0], cc[1:], y)
                b, sb = affine(im0, imp, y)
                t, q = (a + c) / 2, a * c - b * b    # t and t^2 - |z|^2
                st_t, st_q = state_of(t), state_of(q)
                state = -1 if (st_t < 0 or st_q < 0) else (1 if (st_t > 0 and st_q > 0) else 0)
                zn = (((a - c) / 2) ** 2 + b * b).sqrt()
                # (t - |z|) / (|t| + |z|), which is (t^2 - |z|^2) / (t + |z|)^2 for t >= 0 and -1 for t < 0
                if t.mid() < 0:
                    rel = arb(-1)
                else:
                    den = t.mid() + zn.mid()
                    rel = q / (den * den) if den > 0 else arb(0)
                note(st, "Q", state, rel, here, lambda: f"Q line {here}: t = {show(t)}, |z| = {show(zn)}, t^2 - |z|^2 = {show(q)}",
                     lambda tol: t + tol * (sa + sc) / 2 >= 0 and q + tol * (sa * sc + sb * sb) >= 0, exactly)
        else:   # P, H, C
            d = count_of(path, here, rest, 1, 64, "matrix size must be between 1 and 64")
            need_lines = d * (d + 1) // 2
            if ln + need_lines > len(lines):
                stop(path, here, "the file ends inside this matrix record")
            for k in range(need_lines):   # (the shape of the record comes before its numbers, as for the solver)
                if skipped(lines[ln + k]):
                    stop(path, ln + k + 1, "blank or comment line inside a matrix record")
            entries = {}
            for i in range(d):
                for j in range(i + 1):
                    etok = tokens(path, ln + 1, lines[ln], n + 1 if kind == "P" else 2 * n + 2)
                    if kind == "H" and i == j and any(exp10(t) is not None for t in etok[1::2]):
                        stop(path, ln + 1, "a diagonal entry of a Hermitian matrix must be real")
                    entries[(i, j)] = etok
                    ln += 1
            lower = [(i, j) for i in range(d) for j in range(i + 1)]
            if kind == "C":   # the part of 1 - S^dagger S that does not depend on y, exactly
                s0 = {ij: acb(ball(e[0]), ball(e[1])) for ij, e in entries.items()}
                S0 = [[s0[(max(i, j), min(i, j))] for j in range(d)] for i in range(d)]
                x0 = {ij: (decimal(e[0]), decimal(e[1])) for ij, e in entries.items()}
                X0 = [[x0[(max(i, j), min(i, j))] for j in range(d)] for i in range(d)]

                def constant(i, j):   # entry (i, j) of 1 - S0^dagger S0: its real and its imaginary part
                    re, im = [(1, 0)] if i == j else [], []
                    for k in range(d):
                        (a, b), (c, e) = X0[k][i], X0[k][j]   # conj(a + i b) (c + i e) = (a c + b e) + i (a e - b c)
                        re += [minus(times(a, c)), minus(times(b, e))]
                        im += [minus(times(a, e)), times(b, c)]
                    return acb(from_decimal(total(re)), from_decimal(total(im)))
                K0 = [[constant(i, j) for j in range(d)] for i in range(d)]
            # A block that says nothing about y, on the fractions: the symmetric matrix of P, the Hermitian one of H,
            # 1 - S0^dagger S0 for C.
            exactly = None
            if all(no_y(entries[ij][1 if kind == "P" else 2:]) for ij in lower):
                ex0 = {ij: [fraction(t) for t in entries[ij][:1 if kind == "P" else 2]] for ij in lower}
                if all(f is not None for v in ex0.values() for f in v):
                    def part(i, j, k):   # real (k = 0) or imaginary (k = 1) part of entry (i, j) of the matrix of the file
                        if kind == "P":
                            return ex0[(max(i, j), min(i, j))][0] if k == 0 else Fraction(0)
                        v = ex0[(max(i, j), min(i, j))][k]
                        return -v if kind == "H" and k == 1 and i < j else v   # H: the entry above the diagonal is the conjugate
                    if kind == "C":   # 1 - S0^dagger S0 for the symmetric S0
                        m_re = [[(i == j) - sum(part(k, i, 0) * part(k, j, 0) + part(k, i, 1) * part(k, j, 1) for k in range(d))
                                 for j in range(d)] for i in range(d)]
                        m_im = [[-sum(part(k, i, 0) * part(k, j, 1) - part(k, i, 1) * part(k, j, 0) for k in range(d))
                                 for j in range(d)] for i in range(d)]
                    else:
                        m_re = [[part(i, j, 0) for j in range(d)] for i in range(d)]
                        m_im = [[part(i, j, 1) for j in range(d)] for i in range(d)]
                    exactly = 1 if hermitian_exact(m_re, m_im, d) >= 0 else -1
            for (pth, y, _), st in zip(ys, stats):
                # M: the matrix at y.  size(i, j): the size of the terms of its entry (i, j), real part and imaginary part.
                if kind == "P":
                    both = {ij: affine(ball(e[0]), [ball(x) for x in e[1:]], y) for ij, e in entries.items()}
                    M = [[acb(both[(max(i, j), min(i, j))][0]) for j in range(d)] for i in range(d)]

                    def size(i, j):
                        return both[(max(i, j), min(i, j))][1], arb(0)
                elif kind == "H":
                    low = {ij: acb(ball(e[0]), ball(e[1])) + complex_dot(e[2:], y) for ij, e in entries.items()}
                    M = [[low[(i, j)] if i >= j else low[(j, i)].conjugate() for j in range(d)] for i in range(d)]

                    def size(i, j):
                        e = entries[(max(i, j), min(i, j))]
                        sr, si = complex_size(e[2:], y)
                        return abs(ball(e[0])) + sr, abs(ball(e[1])) + si
                else:   # 1 - S^dagger S for the complex symmetric S = S0 + S1(y)
                    low = {ij: complex_dot(e[2:], y) for ij, e in entries.items()}
                    S1 = [[low[(max(i, j), min(i, j))] for j in range(d)] for i in range(d)]
                    M = [[K0[i][j] - sum((S0[k][i].conjugate() * S1[k][j] + S1[k][i].conjugate() * S0[k][j]
                                          + S1[k][i].conjugate() * S1[k][j] for k in range(d)), acb(0))
                          for j in range(d)] for i in range(d)]

                    def size(i, j):   # delta_ij + sum_k |S_ki| |S_kj|, each S taken at the size of its terms
                        col = [[abs(S0[k][c].real) + abs(S0[k][c].imag) + sum(complex_size(entries[(max(c, k), min(c, k))][2:], y))
                                for k in range(d)] for c in (i, j)]
                        s = (i == j) + sum(a * b for a, b in zip(*col))
                        return s, s

                def relaxed(tol):
                    # Each entry may move by tol times the size of its terms.  First the diagonal alone, raised by
                    # that much.  Then also every entry off the diagonal that is zero to within that much, set to
                    # zero: the row of a diagonal entry that has no terms at all, [[1, y1 + y2], [y1 + y2, 0]],
                    # comes into the cone in no other way.
                    raised = [[M[i][j] + (tol * size(i, i)[0] if i == j else 0) for j in range(d)] for i in range(d)]
                    if psd(raised, d)[0] == 1:
                        return True

                    def negligible(i, j):
                        sr, si = size(i, j)
                        z = acb(M[i][j])
                        return abs(z.real) <= tol * sr and abs(z.imag) <= tol * si
                    cleared = [[acb(0) if i != j and negligible(max(i, j), min(i, j)) else raised[i][j] for j in range(d)] for i in range(d)]
                    return psd(cleared, d)[0] == 1
                state, piv = psd(M, d)
                # 1 - S^dagger S has the natural size one; a P or H block is measured by its largest diagonal entry
                scale = arb(1) if kind == "C" else max(abs(acb(M[i][i]).real.mid()) for i in range(d))
                rel = piv / scale if scale > 0 else arb(-1 if state < 0 else 0)
                what = "smallest pivot of 1 - S^dagger S" if kind == "C" else "smallest pivot / largest diagonal entry"
                note(st, kind, state, rel, here, lambda: f"{kind} record at line {here}: {what} = {show(rel)}", relaxed, exactly)

    if misfit:
        stop(misfit[0], None, f"{misfit[1]} entries, the problem has {n} variables")
    if not yfiles:   # the problem file alone: every line was read by the rules of the format, and nothing was evaluated
        print(f"{path}: the file obeys the rules of the format: {n} variable{'s' if n != 1 else ''}, {records} record{'s' if records != 1 else ''}. "
              "No y file was given: nothing was evaluated.")
        sys.exit(0)
    status = 0
    for (p, y, digits), st in zip(ys, stats):
        val = obj[n]
        for a, b in zip(obj, y):
            val += a * b
        total_ = sum(st["count"].values())
        what = " + ".join(f"{c} {NAMES[k]}" for k, c in st["count"].items())
        print(f"\n{p}")
        print(f"  objective                 = {val.str(25, radius=False)}")
        print(f"  constraints violated      = {st['nviol']} of {total_}  ({what})" + (f", the first at line {st['first_viol']}" if st["nviol"] else ""))
        if st["nund"]:
            print(f"  undecided at {ctx.prec} bits    = {st['nund']}  (the value's ball contains zero; the first at line {st['first_und']})")
            if ctx.prec < bits_for(digits):   # (the precision was set by hand, below what this y calls for)
                print(f"    this y is written with {digits} digits, which call for {bits_for(digits)} bits: --bits {bits_for(digits)} may decide more")
        if st["nedge"]:
            print(f"  on the boundary (--boundary) = {st['nedge']}  (they hold once their terms may be off by {st['tol'].str(3, radius=False)} of their size)")
        print(f"  saturated (relative slack < 1e-6) = {st['nsat']}")
        if st["worst"] is not None:
            print(f"  smallest relative slack   = {st['worst'].str(4, radius=False)}   [{st['worst_at']}]")
        if st["neq"]:
            print(f"  equalities not satisfied  = {st['neq_viol']} of {st['neq']}"
                  + (f", {st['neq_und']} undecided" if st["neq_und"] else "")
                  + f"  (residual above {st['tol'].str(3, radius=False)} of the size of its terms; largest {st['weq'].str(2, radius=False)})")
            if st["neq_und"] and st["wide"] > st["tol"] / 4:
                # the residual is known no better than the tolerance asks: the bits by which it falls short, and 32 to spare
                enough = ctx.prec + math.ceil(float((st["wide"] / st["tol"]).log() / arb(2).log())) + 32
                print(f"    undecided: at {ctx.prec} bits the residual of an equality is known only to within {st['wide'].str(2, radius=False)}"
                      f" of the size of its terms, too coarsely for this tolerance: --bits {enough} decides")
        if st["nviol"] or st["neq_viol"]:
            status = 1
        elif (st["nund"] or st["neq_und"]) and status == 0:
            status = 3
    print(f"\ndone in {time.time() - t0:.0f} s, in ball arithmetic at {ctx.prec} bits")
    sys.exit(status)


if __name__ == "__main__":
    try:
        main()
    except Exception:   # (sys.exit is not an Exception: the verdicts and the refusals above pass through)
        import traceback
        traceback.print_exc()
        sys.exit(4)
