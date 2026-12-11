#!/usr/bin/env python3
"""Write a problem in scone's native format from Python.

    from scone_write import Problem              (with the folder tools/ on sys.path)

    p = Problem(4)                               # four unknowns, y1 ... y4
    p.objective([0, 0, 0, 1])                    # maximise y4
    p.unitarity([(1, 0), (0, 1), 0, 0])          # |1 + i g.y| <= 1 with g = (1, i, 0, 0)
    p.disc(1, 0, [(0, 1), 0, 1, 0])              # |s_0 + s.y| <= r with r = 1, s_0 = 0, s = (i, 0, 1, 0)
    p.linear_inequality("0.4", [0, -1, 0, 0])    # 0.4 - y2 >= 0
    p.linear_inequality(0, [0, 0, 1, 0])         # y3 >= 0
    p.linear_equality(0, [2, 1, 1, -1])          # 2 y1 + y2 + y3 - y4 = 0
    p.write("problem.cone")

    python3 scone_write.py                       the self-test of this file: one line per case

The file that these lines write is examples/01_toy/problem.cone without its comments.
docs/FORMAT.md defines the format; docs/WRITING.md has a smaller example with its result, and one
example of each kind of constraint.  Only the Python standard library is used.

THE PROBLEM.  Problem(unknowns, digits=None, machine_numbers=True): `unknowns` is their
number n, or a list of n names.  Without names they are called y1 ... yn, as in
docs/FORMAT.md.  A problem is: maximise constant + v.y over real y, subject to constraints
that are affine in y.  One method for each kind of record:

    objective(v, constant=0, label=None)       maximise constant + v.y
    unitarity(g)                               U   |1 + i g.y| <= 1,                g a complex row
    disc(r, s0, s)                             D   |s_0 + s.y| <= r,                s_0 and s complex, r > 0
    linear_inequality(c0, p)                   L   c_0 + p.y >= 0
    linear_equality(c0, p)                     E   c_0 + p.y = 0
    second_order_cone(t0, t, z0, z)            Q   t_0 + t.y >= |z_0 + z.y|,       t real, z complex
    symmetric_matrix(entries)                  P d a real symmetric d x d matrix is positive semidefinite
    hermitian_matrix(entries)                  H d a complex Hermitian d x d matrix is positive semidefinite
    coupled_channels(entries)                  C k a complex symmetric k x k matrix has its largest singular value <= 1
    comment(text)                              a line that begins with #
    write(path, objectives=None)               writes the file; text() returns it as a string

ROWS.  A row (v, g, s, p, t, z) is a list of n numbers in the order of the unknowns, or a
dictionary {name: number} that names the unknowns whose number is not zero.

MATRICES.  `entries` is the matrix as a list of d rows of d entries, or its lower triangle
as rows of 1, 2, ..., d entries.  An entry is a number (a constant), or a pair (c_0, p) of a
constant and a row: the entry is c_0 + p.y.  A matrix given in full must be symmetric
(symmetric_matrix, coupled_channels) or Hermitian (hermitian_matrix): entry by entry, exactly.

NUMBERS.  Every number is written with the digits that it is given with.  No number passes
through a machine number on its way to the file.

    int                         as it is
    str                         a decimal number as the format writes it, "-1.5" or "2.5e-7",
                                copied digit for digit; or a fraction "p/q" of two whole numbers
    decimal.Decimal             as it is, with every digit
    fractions.Fraction          its decimal expansion, in full if that expansion ends
    mpmath's mpf, python-flint's arb (its midpoint) and arf, sympy's Float
                                its decimal expansion in full: the number is a whole number
                                times a power of two, so the expansion ends
    float                       the shortest decimal number that gives the same float back
                                (16 or 17 digits); see MACHINE NUMBERS

A complex number is a real number of this list, a pair (real part, imaginary part), a
Python complex (two floats), or an object with .real and .imag (mpmath's mpc,
python-flint's acb).

DIGITS.  The expansion of a number of 1000 bits has about 1000 digits, where about 300
tell it from its neighbours; and 1/3 has no expansion that ends.  Problem(n, digits=N)
writes a fraction or a multi-precision number with at most N significant digits: one that
has more is rounded to N, to nearest.  Give N as the digits in which the numbers were
computed and a few more (with mpmath: the mp.dps at which they were computed, plus 5,
whatever mp.dps is when the file is written).  Without `digits` nothing is rounded, and a
fraction such as 1/3 stops the script with a message that asks for it.  Numbers given as
int, str or Decimal are never rounded.  When write() has rounded numbers it says how many,
in one line on the standard error.

MACHINE NUMBERS.  A float holds 16 digits.  If the rows of a problem were computed with
more, a float in them has lost the rest before this file sees it (docs/FORMAT.md, "Numbers
written with few digits", says what that costs).  write() therefore says once, on the
standard error, how many floats it was given and where the first one stood.  With
Problem(n, machine_numbers=False) a float stops the script instead, with the record and the
entry.

ERRORS OF USE stop the script with a UseError that names the item: a row of the wrong
length, a name that is no unknown or is used twice, a missing objective, a radius that is
not positive, a matrix that is not symmetric, an unknown that is in no constraint.

SEVERAL OBJECTIVES.  Each call of objective() adds one.  The first is line 3 of the problem
file: the word "objective", the constant, then the numbers of v.  With more than one,
write(path, objectives=FILE) also writes FILE for the option --objectives of scone, which then
solves each of them: the line "scone-objectives 3", then one objective on each line, the
constant first, as on line 3.

write_y(path, y) writes a point y in the layout of y.txt, for the option --eval-y.

The licence is MIT; see LICENSE.
"""
import re
import sys
from decimal import Decimal
from fractions import Fraction

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)   # a number may have any number of digits; Python stops at 4300 unless told

NUMBER = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")   # a number of the format (docs/FORMAT.md)
PARTS = re.compile(r"([+-]?)([0-9]*)\.?([0-9]*)(?:[eE]([+-]?[0-9]+))?")
RATIO = re.compile(r"([+-]?[0-9]+)[ \t]*/[ \t]*([0-9]+)")                        # "p/q"
ZERO = re.compile(r"[+-]?(?:0+\.?0*|\.0+)(?:[eE][+-]?[0-9]+)?")                    # a number that is zero
MAX_EXP10 = 100000000   # the range of scone: a number that is not zero, d.ddd x 10^E with d not 0, has |E| <= MAX_EXP10
MAX_SIZE = 64           # the largest matrix record
KINDS = dict(U="unitarity", D="disc", L="linear inequality", E="linear equality", Q="second-order cone",
             P="symmetric matrix", H="Hermitian matrix", C="coupled channels")


class UseError(ValueError):
    """An error of use.  Its message names the item at fault."""


class _Bad(Exception):
    """a number that cannot be written; the caller adds where it stands"""


def decimal_text(m, e):
    """The whole number m times 10^e, as the format writes a number, with every digit: 0.4, -1200, 2.5e-7."""
    if m == 0:
        return "0"
    sign, digits = ("-" if m < 0 else ""), str(abs(m))
    zeros = len(digits) - len(digits.rstrip("0"))
    if zeros:
        digits, e = digits[:-zeros], e + zeros
    point = len(digits) + e          # the number of digits in front of the decimal point
    if 0 <= e <= 20:
        return sign + digits + "0" * e
    if e > 20:
        return sign + digits + "e" + str(e)
    if point > 0:
        return sign + digits[:point] + "." + digits[point:]
    if point > -6:
        return sign + "0." + "0" * -point + digits
    return sign + digits[0] + ("." + digits[1:] if len(digits) > 1 else "") + "e" + str(point - 1)


def rounded(x, digits):
    """The fraction x, which is not zero, rounded to `digits` significant digits, to nearest and to the even
    digit in a tie: the pair (m, e) of m x 10^e."""
    num, den = abs(x.numerator), x.denominator
    e = len(str(num)) - len(str(den))                   # 10^(e-1) < num / den < 10^(e+1)
    if (num < den * 10 ** e) if e >= 0 else (num * 10 ** -e < den):
        e -= 1                                          # now 10^e <= num / den < 10^(e+1)
    shift = digits - 1 - e
    top, bottom = (num * 10 ** shift, den) if shift >= 0 else (num, den * 10 ** -shift)
    m, rest = divmod(top, bottom)
    if 2 * rest > bottom or (2 * rest == bottom and m % 2):
        m += 1
    return (m if x > 0 else -m), -shift


def value_of(text):
    """A number of the format as the pair (m, e) of m x 10^e with m not a multiple of ten; (0, 0) for a zero.
    Two texts state the same number exactly when their pairs are the same."""
    sign, whole, frac, exp = PARTS.fullmatch(text).groups()
    digits = (whole + frac).lstrip("0")
    if not digits:
        return 0, 0
    kept = digits.rstrip("0")
    e = (int(exp) if exp else 0) - len(frac) + len(digits) - len(kept)
    return (-int(kept) if sign == "-" else int(kept)), e


def is_zero(text):
    return ZERO.fullmatch(text) is not None


def in_range(text):
    """Does scone read this number?  One that is not zero must lie between 1e-100000000 and 1e+100000000."""
    if len(text) < 9:
        return True
    sign, whole, frac, exp = PARTS.fullmatch(text).groups()
    digits = whole + frac
    lead = len(digits) - len(digits.lstrip("0"))
    if lead == len(digits):
        return True
    if exp and len(exp.lstrip("+-").lstrip("0")) > 18:
        return False
    return abs((int(exp) if exp else 0) + len(whole) - lead - 1) <= MAX_EXP10


def binary(x):
    """The pair (man, exp) of a multi-precision number man x 2^exp of mpmath, python-flint or sympy; None if x
    is none of these.  They are recognised by what they offer, so that this file imports none of them."""
    if hasattr(x, "_mpf_"):                       # mpmath's mpf, sympy's Float: (sign, mantissa, exponent, bits)
        sign, man, exp, _ = x._mpf_
        if not man and exp:
            raise _Bad("an infinity, or not a number")
        return (-int(man) if sign else int(man)), int(exp)
    if hasattr(x, "man_exp"):                     # python-flint: arb, of which the midpoint is taken, and arf
        if hasattr(x, "mid"):
            if not x.is_finite():
                raise _Bad("an infinity, or not a number")
            x = x.mid()
        try:
            man, exp = x.man_exp()
        except (ValueError, OverflowError):
            raise _Bad("an infinity, or not a number")
        return int(man), int(exp)
    return None


def is_row(p):
    return isinstance(p, dict) or (hasattr(p, "__len__") and not isinstance(p, (str, bytes)))


def ordinal(k):
    return "%d%s" % (k, "th" if 10 <= k % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(k % 10, "th"))


class Problem:
    """A problem in the native format: the unknowns, one objective or several, and the records in the order
    in which they are added.  See the top of this file."""

    def __init__(self, unknowns, digits=None, machine_numbers=True):
        if isinstance(unknowns, bool) or isinstance(unknowns, (str, bytes)):
            raise UseError("the unknowns: give their number, or a list of their names")
        if isinstance(unknowns, int) or hasattr(unknowns, "__index__"):
            self.names, self._named = ["y%d" % (k + 1) for k in range(int(unknowns))], False
        else:
            self.names, self._named = list(unknowns), True
            for k, name in enumerate(self.names):
                if not isinstance(name, str) or not name or name != name.strip() or "\n" in name or "\r" in name:
                    raise UseError("the unknowns: the %s name, %r, is not a name (a text without blanks around it)" % (ordinal(k + 1), name))
        self.n = len(self.names)
        if self.n < 1:
            raise UseError("the unknowns: a problem has at least one unknown")
        self._index = {}
        for k, name in enumerate(self.names):
            if name in self._index:
                raise UseError("the unknowns: the name '%s' is used twice, for unknown %d and for unknown %d" % (name, self._index[name] + 1, k + 1))
            self._index[name] = k
        if digits is not None and (isinstance(digits, bool) or not isinstance(digits, int) or digits < 1):
            raise UseError("digits: a whole number of significant digits, 1 or more (or None: nothing is rounded)")
        self.digits = digits
        self.machine_numbers = machine_numbers
        self._lines = []                  # the records and the comments, as the lines of the file
        self._records = 0
        self._used = [False] * self.n     # does a constraint mention this unknown?
        self._objectives = []             # (label or None, the numbers of the line)
        self._machine = [0, None]         # floats that were given: how many, and where the first stood
        self._rounded = [0, None]         # numbers that were rounded to `digits`
        self._said = False

    # ---- numbers ------------------------------------------------------------------------------------------

    def _real(self, x):
        """one real number as the text that is written"""
        if isinstance(x, bool):
            raise _Bad("True or False where a number is expected")
        if isinstance(x, int):
            return str(x)
        if isinstance(x, str):
            text = x.strip()
            if NUMBER.fullmatch(text):
                if not in_range(text):
                    raise _Bad("'%s' is outside the range of scone: a number that is not zero must lie between 1e-100000000 and "
                               "1e+100000000 in size" % (text if len(text) < 60 else text[:40] + "..."))
                return text
            ratio = RATIO.fullmatch(text)
            if not ratio or int(ratio.group(2)) == 0:
                raise _Bad("'%s' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7, or as a fraction of two "
                           "whole numbers, as in 1/3)" % (x if len(x) < 60 else x[:40] + "..."))
            return self._fraction(Fraction(int(ratio.group(1)), int(ratio.group(2))))
        if isinstance(x, Decimal):
            if not x.is_finite():
                raise _Bad("an infinity, or not a number")
            return str(x)
        if isinstance(x, float):
            if x != x or x in (float("inf"), float("-inf")):
                raise _Bad("an infinity, or not a number")
            if not self.machine_numbers:
                raise _Bad("the machine number %r (a float), and this problem was made with machine_numbers=False" % float(x))
            self._machine[0] += 1
            return float.__repr__(x)
        if isinstance(x, Fraction):
            return self._fraction(x)
        pair = binary(x)
        if pair is not None:
            man, exp = pair
            return self._fraction(Fraction(man << exp) if exp >= 0 else Fraction(man, 1 << -exp))
        if hasattr(x, "numerator") and hasattr(x, "denominator") and not isinstance(x, complex):   # other rationals and whole numbers
            try:
                return self._fraction(Fraction(int(x.numerator), int(x.denominator)))
            except (TypeError, ValueError):
                pass
        raise _Bad("a number of the type %s, which this writer does not know: give it as an int, a Fraction, a Decimal, or a "
                   "decimal string printed with all its digits" % type(x).__name__)

    def _fraction(self, x):
        """A fraction as its decimal expansion: in full if it ends and has no more than `digits` digits, rounded
        to `digits` significant digits otherwise."""
        if x.numerator == 0:
            return "0"
        den = x.denominator
        twos = (den & -den).bit_length() - 1
        rest, fives = den >> twos, 0
        while rest % 5 == 0:
            rest, fives = rest // 5, fives + 1
        if rest == 1:                                    # the denominator is a product of twos and fives: the expansion ends
            k = max(twos, fives)
            m = x.numerator * 10 ** k // den
            if self.digits is None or len(str(abs(m)).rstrip("0")) <= self.digits:
                return decimal_text(m, -k)
        elif self.digits is None:
            shown = "%d/%d" % (x.numerator, den)
            raise _Bad("%s has no decimal expansion that ends: make the problem with Problem(..., digits=N), and such a number is "
                       "written rounded to N significant digits" % (shown if len(shown) < 60 else shown[:40] + "..."))
        self._rounded[0] += 1
        return decimal_text(*rounded(x, self.digits))

    def _complex(self, x):
        """one complex number as the two texts that are written: real part, imaginary part"""
        if isinstance(x, (tuple, list)):
            if len(x) != 2:
                raise _Bad("a complex number is a pair (real part, imaginary part), and this one has %d entries" % len(x))
            return self._real(x[0]), self._real(x[1])
        if not isinstance(x, (int, str, Decimal, float, Fraction)) and binary(x) is None and hasattr(x, "real") and hasattr(x, "imag"):
            return self._real(x.real), self._real(x.imag)
        return self._real(x), "0"

    def _number(self, x, where, complex_number=False):
        """A number with the place where it stands, for the messages: the text of a real number, or the two
        texts of a complex one joined by a blank."""
        before = self._machine[0], self._rounded[0]
        try:
            text = " ".join(self._complex(x)) if complex_number else self._real(x)
        except _Bad as bad:
            raise UseError("%s: %s" % (where, bad)) from None
        self._noted(before, where)
        return text

    def _noted(self, before, where):
        """remember where the first machine number and the first rounded number stood"""
        if self._machine[0] > before[0] and self._machine[1] is None:
            self._machine[1] = where
        if self._rounded[0] > before[1] and self._rounded[1] is None:
            self._rounded[1] = where

    def _row(self, p, where, complex_row=False):
        """A row as the list of the n texts that are written (each the two parts of a complex number, for a
        complex row), and the list of the unknowns whose number is not zero."""
        convert = self._complex if complex_row else self._real
        texts = ["0 0" if complex_row else "0"] * self.n
        before = self._machine[0], self._rounded[0]
        if isinstance(p, dict):
            items = []
            for name, x in p.items():
                if name not in self._index:
                    raise UseError("%s: %r is not an unknown of this problem" % (where, name))
                items.append((self._index[name], x))
        elif is_row(p):
            if len(p) != self.n:
                raise UseError("%s has %d number%s, and the problem has %d unknown%s"
                               % (where, len(p), "" if len(p) == 1 else "s", self.n, "" if self.n == 1 else "s"))
            items = enumerate(p)
        else:
            raise UseError("%s: a row is a list of %d numbers in the order of the unknowns, or a dictionary {name: number}" % (where, self.n))
        seen = []
        for k, x in items:
            try:
                t = convert(x)
            except _Bad as bad:
                raise UseError("%s, entry %d (%s): %s" % (where, k + 1, self.names[k], bad)) from None
            if complex_row:
                if not (is_zero(t[0]) and is_zero(t[1])):
                    seen.append(k)
                t = t[0] + " " + t[1]
            elif not is_zero(t):
                seen.append(k)
            texts[k] = t
        self._noted(before, where)
        return texts, seen

    # ---- the objective, the records ---------------------------------------------------------------------

    def objective(self, v, constant=0, label=None):
        """maximise constant + v.y.  To minimise a function, maximise its negative.  A second call adds a
        second objective; `label` names an objective in the file of write(path, objectives=FILE).  The file
        writes the constant first, whatever the order of the arguments."""
        where = "the objective" if not self._objectives else "the %s objective" % ordinal(len(self._objectives) + 1)
        if label is not None:
            if (not isinstance(label, str) or not label or label != label.strip() or label in (".", "..") or label.startswith("#")
                    or any(c in label for c in "/:\n\r")):
                raise UseError("%s: %r cannot be a label: a label names the folder of a result; it is a text without '/', ':' and "
                               "line ends, with no blank at either end, that does not begin with '#' and is neither '.' nor '..'" % (where, label))
        name = label if label is not None else "obj%d" % len(self._objectives)
        for k, (other, _) in enumerate(self._objectives):
            taken = other if other is not None else "obj%d" % k
            if taken.lower() == name.lower():
                raise UseError("%s: the label '%s' is used twice (the %s objective has '%s'; labels must differ in more than the case "
                               "of their letters, and an objective without a label is called obj and its place, counting from 0)"
                               % (where, name, ordinal(k + 1), taken))
        texts, _ = self._row(v, where + ": the row v")
        constant = self._number(constant, where + ": the constant")      # (read after the row, so that the notes name the same first place)
        self._objectives.append((label, " ".join([constant] + texts)))    # written first, as on line 3 of a file of version 3

    def comment(self, text=""):
        """a comment: one line that begins with #, or several if the text has line ends"""
        for line in str(text).split("\n"):
            self._lines.append(("# " + line.rstrip("\r")).rstrip())

    def _record(self, letter):
        self._records += 1
        return "the %s record (%s)" % (ordinal(self._records), KINDS[letter])

    def _add(self, line, used):
        self._lines.append(line)
        for k in used:
            self._used[k] = True

    def unitarity(self, g):
        """U: |1 + i g.y| <= 1, the unitarity of one partial wave with the amplitude T = g.y and S = 1 + i T.
        g is a complex row."""
        where = self._record("U")
        texts, used = self._row(g, where + ": the row g", True)
        self._add("U " + " ".join(texts), used)

    def disc(self, r, s0, s):
        """D: |s_0 + s.y| <= r, with s_0 complex, s a complex row and the radius r > 0."""
        where = self._record("D")
        radius = self._number(r, where + ": the radius r")
        if is_zero(radius) or radius.lstrip().startswith("-"):
            raise UseError("%s: the radius of a disc must be positive, and this one is %s" % (where, radius))
        centre = self._number(s0, where + ": s_0", True)
        texts, used = self._row(s, where + ": the row s", True)
        self._add("D " + " ".join([radius, centre] + texts), used)

    def linear_inequality(self, c0, p):
        """L: c_0 + p.y >= 0."""
        where = self._record("L")
        constant = self._number(c0, where + ": the constant c_0")
        texts, used = self._row(p, where + ": the row p")
        self._add("L " + " ".join([constant] + texts), used)

    def linear_equality(self, c0, p):
        """E: c_0 + p.y = 0.  scone eliminates one unknown with it, exactly."""
        where = self._record("E")
        constant = self._number(c0, where + ": the constant c_0")
        texts, used = self._row(p, where + ": the row p")
        self._add("E " + " ".join([constant] + texts), used)

    def second_order_cone(self, t0, t, z0, z):
        """Q: t_0 + t.y >= |z_0 + z.y|, with t_0 and the row t real, z_0 and the row z complex."""
        where = self._record("Q")
        left = self._number(t0, where + ": t_0")
        t_texts, t_used = self._row(t, where + ": the row t")
        right = self._number(z0, where + ": z_0", True)
        z_texts, z_used = self._row(z, where + ": the row z", True)
        self._add("Q " + " ".join([left] + t_texts + [right] + z_texts), t_used + z_used)

    def _matrix(self, letter, entries):
        """The lines of a P, H or C record.  `entries`: the matrix in full, or its lower triangle."""
        where = self._record(letter)
        complex_entries = letter != "P"
        if not is_row(entries) or isinstance(entries, dict) or not all(is_row(r) and not isinstance(r, dict) for r in entries):
            raise UseError("%s: give the matrix as a list of its rows, each a list of entries" % where)
        rows = [list(r) for r in entries]
        d = len(rows)
        if not 1 <= d <= MAX_SIZE:
            raise UseError("%s: the matrix has %d rows, and the size of a matrix record lies between 1 and %d" % (where, d, MAX_SIZE))
        full = all(len(r) == d for r in rows)
        if not full:
            for i, r in enumerate(rows):
                if len(r) != i + 1:
                    raise UseError("%s: row %d of the matrix has %d entr%s: give all %d rows with %d entries each, or the lower "
                                   "triangle, row i with its i entries up to the diagonal" % (where, i + 1, len(r), "y" if len(r) == 1 else "ies", d, d))
        got, used = {}, []
        for i in range(d):
            for j in range(d if full else i + 1):
                place = "%s: entry (%d, %d)" % (where, i + 1, j + 1)
                e = rows[i][j]
                c0, p = e if isinstance(e, (tuple, list)) and len(e) == 2 and is_row(e[1]) else (e, {})
                try:
                    constant = self._number(c0, place + ", the constant c_0", complex_entries)
                except UseError as bad:
                    raise UseError("%s (an entry of a matrix is a number, or a pair (c_0, p) of a constant and a row)" % bad) from None
                texts, seen = self._row(p, place + ", the row p", complex_entries)
                got[(i, j)] = [constant] + texts
                used += seen
        for i in range(d):
            for j in range(i + 1):
                mine = [value_of(t) for t in " ".join(got[(i, j)]).split()]
                if letter == "H" and i == j and any(m for (m, _) in mine[1::2]):
                    raise UseError("%s: entry (%d, %d): an entry on the diagonal of a Hermitian matrix is real, and this one has an "
                                   "imaginary part" % (where, i + 1, j + 1))
                if full and i != j:
                    other = [value_of(t) for t in " ".join(got[(j, i)]).split()]
                    if letter == "H":
                        other = [(-m, e) if k % 2 else (m, e) for k, (m, e) in enumerate(other)]
                    if mine != other:
                        raise UseError("%s: entry (%d, %d) is not %s entry (%d, %d): the matrix is not %s"
                                       % (where, i + 1, j + 1, "the complex conjugate of" if letter == "H" else "equal to", j + 1, i + 1,
                                          "Hermitian" if letter == "H" else "symmetric"))
        self._lines.append("%s %d" % (letter, d))
        for i in range(d):
            for j in range(i + 1):
                self._lines.append(" ".join(got[(i, j)]))
        for k in used:
            self._used[k] = True

    def symmetric_matrix(self, entries):
        """P d: a real symmetric d x d matrix whose entries are affine in y must be positive semidefinite."""
        self._matrix("P", entries)

    def hermitian_matrix(self, entries):
        """H d: a complex Hermitian d x d matrix whose entries are affine in y must be positive semidefinite.
        M_ji is the complex conjugate of M_ij, and the entries on the diagonal are real."""
        self._matrix("H", entries)

    def coupled_channels(self, entries):
        """C k: a complex symmetric k x k matrix S(y), S_ji = S_ij, must have its largest singular value at
        most 1: the unitarity of k coupled channels."""
        self._matrix("C", entries)

    # ---- the file ---------------------------------------------------------------------------------------

    def text(self):
        """the problem file, as a string"""
        if not self._objectives:
            raise UseError("no objective: call objective(v, constant) before the file is written")
        if not self._records:
            raise UseError("no constraint: a problem has at least one record")
        for k, used in enumerate(self._used):
            if not used:
                raise UseError("the unknown %s (number %d) is in no constraint: every unknown must appear in a constraint, and scone "
                               "refuses a file in which one does not" % (self.names[k], k + 1))
        head = ["scone-cone-problem 3", "n %d" % self.n, "objective " + self._objectives[0][1]]
        if self._named and self.names != ["y%d" % (k + 1) for k in range(self.n)]:   # the names, in comments of about a hundred characters
            line = "# The unknowns, in the order of the columns:"
            for k, name in enumerate(self.names):
                word = " y%d = %s%s" % (k + 1, name, "," if k + 1 < self.n else "")
                if len(line) + len(word) > 100 and line != "#":
                    head.append(line)
                    line = "#"
                line += word
            head.append(line)
        return "\n".join(head + self._lines) + "\n"

    def write(self, path, objectives=None):
        """Write the problem file, and the file of objectives if `objectives` names one.  Returns the notes
        that were printed: the lines about machine numbers and about rounded numbers."""
        text = self.text()
        if len(self._objectives) > 1 and objectives is None:
            raise UseError("%d objectives were given, and a problem file holds one: write(path, objectives=FILE) also writes FILE "
                           "with all of them, for the option --objectives of scone" % len(self._objectives))
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        if objectives is not None:
            with open(objectives, "w", encoding="utf-8", newline="\n") as f:
                f.write("scone-objectives 3\n" + "".join("%s%s\n" % (label + ": " if label is not None else "", numbers) for label, numbers in self._objectives))
        notes = self.notes()
        if notes and not self._said:
            self._said = True
            sys.stderr.write("".join(note + "\n" for note in notes))
        return notes

    def notes(self):
        """what write() says once: how many machine numbers were given, and how many numbers were rounded"""
        out = []
        if self._machine[0]:
            out.append("scone_write: %d of the numbers given %s (Python floats, 16 or 17 digits), the first in %s. Each is written "
                       "with the digits that it has. If the rows were computed with more digits, the others were lost before "
                       "this file was written (docs/FORMAT.md, \"Numbers written with few digits\")."
                       % (self._machine[0], "was a machine number" if self._machine[0] == 1 else "were machine numbers", self._machine[1]))
        if self._rounded[0]:
            out.append("scone_write: %d number%s more than %d digits, or no decimal expansion that ends, the first in %s: written "
                       "rounded to %d significant digits (digits=%d)."
                       % (self._rounded[0], " has" if self._rounded[0] == 1 else "s have", self.digits, self._rounded[1], self.digits, self.digits))
        return out

    def write_y(self, path, y):
        """Write a point y in the layout of y.txt (a line "n 1", then the n numbers, one on a line), for the
        option --eval-y of scone."""
        if not is_row(y) or isinstance(y, dict) or len(y) != self.n:
            raise UseError("the point y: a list of %d numbers in the order of the unknowns" % self.n)
        lines = ["%d 1" % self.n] + [self._number(x, "the point y, entry %d (%s)" % (k + 1, self.names[k])) for k, x in enumerate(y)]
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(lines) + "\n")


# ---- the self-test ------------------------------------------------------------------------------------------

EXAMPLE_1 = """scone-cone-problem 3
n 4
objective 0 0 0 0 1
# A problem with four unknowns y1, y2, y3, y4, written by hand.  Line 3 says: maximise y4.
#
# Record U, unitarity.  With the amplitude T = y1 + i y2, the S-matrix element S = 1 + i T
# must satisfy |S| <= 1.  The record holds the complex row g of T = g.y, here g = (1, i, 0, 0),
# as pairs "real part, imaginary part".  In the plane (y1, y2) this is the disc of radius 1
# around the point (0, 1).
U 1 0 0 1 0 0 0 0
# Record D, a disc with a centre and a radius: |s_0 + s.y| <= r.  Here r = 1, s_0 = 0 and
# s = (i, 0, 1, 0), that is |y3 + i y1| <= 1.  The radius is the first number of the record.
D 1 0 0 0 1 0 0 1 0 0 0
# Records L, linear inequalities c_0 + p.y >= 0.  Here 0.4 - y2 >= 0 and y3 >= 0.
L 0.4 0 -1 0 0
L 0 0 0 1 0
# Record E, a linear equality c_0 + p.y = 0.  Here 2 y1 + y2 + y3 - y4 = 0.
E 0 2 1 1 -1
"""


def example_1():
    """examples/01_toy/problem.cone, byte for byte: the records and the comments of that file"""
    p = Problem(4)
    p.objective([0, 0, 0, 1])
    p.comment("A problem with four unknowns y1, y2, y3, y4, written by hand.  Line 3 says: maximise y4.\n\n"
              "Record U, unitarity.  With the amplitude T = y1 + i y2, the S-matrix element S = 1 + i T\n"
              "must satisfy |S| <= 1.  The record holds the complex row g of T = g.y, here g = (1, i, 0, 0),\n"
              "as pairs \"real part, imaginary part\".  In the plane (y1, y2) this is the disc of radius 1\n"
              "around the point (0, 1).")
    p.unitarity([(1, 0), (0, 1), 0, 0])
    p.comment("Record D, a disc with a centre and a radius: |s_0 + s.y| <= r.  Here r = 1, s_0 = 0 and\n"
              "s = (i, 0, 1, 0), that is |y3 + i y1| <= 1.  The radius is the first number of the record.")
    p.disc(1, 0, [(0, 1), 0, 1, 0])
    p.comment("Records L, linear inequalities c_0 + p.y >= 0.  Here 0.4 - y2 >= 0 and y3 >= 0.")
    p.linear_inequality(Fraction(2, 5), [0, -1, 0, 0])
    p.linear_inequality(0, [0, 0, 1, 0])
    p.comment("Record E, a linear equality c_0 + p.y = 0.  Here 2 y1 + y2 + y3 - y4 = 0.")
    p.linear_equality(0, [2, 1, 1, -1])
    return p


def each_record():
    """The eight files of docs/FORMAT.md, "One example of each record": name, the text of the page, the problem."""
    out = []
    p = Problem(2)
    p.objective([0, 1])
    p.unitarity([1, (0, 1)])
    out.append(("unitarity", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nU 1 0 0 1\n", p))
    p = Problem(2)
    p.objective([1, 0])
    p.disc("0.5", ("-0.3", 0), [1, (0, 1)])
    out.append(("disc", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 0.5 -0.3 0 1 0 0 1\n", p))
    p = Problem(2)
    p.objective([1, 1])
    p.linear_inequality(0, [1, 0])
    p.linear_inequality(0, {"y2": 1})
    p.linear_inequality(3, [-1, -2])
    out.append(("linear inequalities", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nL 0 1 0\nL 0 0 1\nL 3 -1 -2\n", p))
    p = Problem(2)
    p.objective({"y1": 1})
    p.disc(1, 0, [1, (0, 1)])
    p.linear_equality(0, [1, -1])
    out.append(("linear equality", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nD 1 0 0 1 0 0 1\nE 0 1 -1\n", p))
    p = Problem(2)
    p.objective([1, 0])
    p.second_order_cone(1, [-1, 0], 0, [1, (0, 1)])
    out.append(("second-order cone", "scone-cone-problem 3\nn 2\nobjective 0 1 0\nQ 1 -1 0 0 0 1 0 0 1\n", p))
    p = Problem(1)
    p.objective([1])
    y = (0, [1])
    p.symmetric_matrix([[1, y, 0], [y, 1, y], [0, y, 1]])
    out.append(("symmetric matrix", "scone-cone-problem 3\nn 1\nobjective 0 1\nP 3\n1 0\n0 1\n1 0\n0 0\n0 1\n1 0\n", p))
    p = Problem(2)
    p.objective([1, 1])
    p.hermitian_matrix([[1], [(0, [1, (0, 1)]), 1]])
    out.append(("Hermitian matrix", "scone-cone-problem 3\nn 2\nobjective 0 1 1\nH 2\n1 0 0 0 0 0\n0 0 1 0 0 1\n1 0 0 0 0 0\n", p))
    p = Problem(2)
    p.objective([0, 1])
    w = (0, [1, (0, 1)])
    p.coupled_channels([["0.5", w], [w, "0.5"]])
    out.append(("coupled channels", "scone-cone-problem 3\nn 2\nobjective 0 0 1\nC 2\n0.5 0 0 0 0 0\n0 0 1 0 0 1\n0.5 0 0 0 0 0\n", p))
    return out


def selftest():
    """Every kind of record against the files of docs/FORMAT.md, the numbers of every type, and the errors of
    use.  Prints one line per case; returns the number of cases that failed."""
    import io
    import os
    import tempfile
    failed = total = 0

    def case(ok, name, what=""):
        nonlocal failed, total
        total += 1
        failed += 0 if ok else 1
        print("%s %-44s %s" % ("ok  " if ok else "FAIL", name, what))

    def number(x, digits=None, **more):
        """the text that a problem with one unknown writes for the number x"""
        p = Problem(1, digits=digits, **more)
        p.objective([1])
        p.linear_inequality(x, [1])
        return p.text().split("\n")[3].split()[1], p

    def refused(make, *words):
        """does make() stop with a UseError whose message holds these words?"""
        try:
            make()
        except UseError as bad:
            return all(w in str(bad) for w in words), str(bad)
        return False, "no error"

    case(example_1().text() == EXAMPLE_1, "the file of examples/01_toy", "byte for byte, with its comments")
    for name, text, p in each_record():
        case(p.text() == text, "docs/FORMAT.md: " + name, "the file of the page")

    # the numbers
    long_decimal = "-0." + "123456789" * 40 + "e-170"
    big = 7 ** 3000
    for name, x, digits, want in (
            ("a whole number", -12, None, "-12"),
            ("a whole number of 2536 digits", big, None, str(big)),
            ("a decimal string, digit for digit", long_decimal, None, long_decimal),
            ("a string with blanks around it", "  +1.50E+3 ", None, "+1.50E+3"),
            ("a Decimal with its digits", Decimal("1.2500"), None, "1.2500"),
            ("a Decimal of 400 digits", Decimal("0." + "7" * 400), None, "0." + "7" * 400),
            ("a fraction that ends", Fraction(-3, 8), None, "-0.375"),
            ("a fraction that ends, small", Fraction(1, 2 ** 30), None, "9.31322574615478515625e-10"),
            ("a fraction as a string", "7/20", None, "0.35"),
            ("a fraction rounded to 30 digits", Fraction(2, 3), 30, "0." + "6" * 29 + "7"),
            ("a fraction rounded, a tie to even", Fraction(125, 1000), 2, "0.12"),
            ("a fraction rounded upwards to a power of ten", Fraction(99995, 1000), 4, "100"),
            ("a large fraction", Fraction(10 ** 40, 7), 5, "14286e35"),
            ("a small fraction", Fraction(1, 7 * 10 ** 40), 5, "1.4286e-41"),
            ("zero as a fraction", Fraction(0, 5), None, "0")):
        got, _ = number(x, digits)
        case(got == want, "numbers: " + name, "" if got == want else "written %s, expected %s" % (got[:60], want[:60]))
    got, p = number(0.1)
    note = p.notes()
    case(got == "0.1" and len(note) == 1 and "1 of the numbers given was a machine number" in note[0] and "the 1st record (linear inequality)" in note[0],
         "numbers: a float is written and noted", got)
    got, p = number(1e-05)
    case(got == "1e-05" and float(got) == 1e-05, "numbers: a small float", got)
    got, p = number(Fraction(1, 3), 12)
    note = p.notes()
    case(got == "0.333333333333" and len(note) == 1 and "rounded to 12 significant digits" in note[0], "numbers: a rounded number is noted", got)
    got, p = number(Fraction(1, 4), 12)
    case(got == "0.25" and not p.notes(), "numbers: nothing is said of exact numbers", got)
    stream, sys.stderr = sys.stderr, io.StringIO()
    try:
        folder = tempfile.mkdtemp()
        p = Problem(2)
        p.objective([1.5, 0])
        p.disc(1, 0, [1, 1j])
        p.write(os.path.join(folder, "a.cone"))
        p.write(os.path.join(folder, "a.cone"))
        said = sys.stderr.getvalue()
    finally:
        sys.stderr = stream
    case(said.count("\n") == 1 and "3 of the numbers given were machine numbers" in said and "the objective: the row v" in said,
         "numbers: machine numbers are said once", said.strip()[:50] + "...")
    with open(os.path.join(folder, "a.cone")) as f:
        case(f.read() == "scone-cone-problem 3\nn 2\nobjective 0 1.5 0\nD 1 0 0 1 0 0.0 1.0\n", "numbers: a Python complex", "two floats")
    for name, x, words in (
            ("a fraction that does not end, without digits", Fraction(1, 3), ("1/3 has no decimal expansion that ends", "digits=N")),
            ("True is no number", True, ("True or False",)),
            ("an infinity", float("inf"), ("an infinity",)),
            ("not a number", float("nan"), ("an infinity, or not a number",)),
            ("a Decimal infinity", Decimal("Infinity"), ("an infinity",)),
            ("text that is no number", "1.5*^-5", ("'1.5*^-5' is not a number",)),
            ("a fraction over zero", "1/0", ("'1/0' is not a number",)),
            ("a number outside the range", "1e100000001", ("outside the range of scone",)),
            ("an unknown type", object(), ("of the type object",)),
            ("a list where a number stands", [1, 2], ("of the type list",))):
        ok, msg = refused(lambda: number(x), "the 1st record (linear inequality): the constant c_0", *words)
        case(ok, "numbers refused: " + name, msg[:70])
    ok, msg = refused(lambda: number(0.5, machine_numbers=False), "the machine number 0.5", "machine_numbers=False")
    case(ok, "numbers refused: a float, when asked", msg[:70])
    got, _ = number("1e100000000")
    case(got == "1e100000000", "numbers: the largest of the range", got)

    # multi-precision numbers of other packages, where they are installed
    try:
        import mpmath
        with mpmath.workprec(400):
            third = mpmath.mpf(1) / 3
            small = mpmath.mpf(3) / 2 ** 70
            z = mpmath.mpc(1, 2) / 8
        got, _ = number(third)
        exact = Fraction(*third._mpf_[1:2]) * Fraction(2) ** third._mpf_[2]
        case(Fraction(got) == exact and len(got) > 390, "numbers: mpmath's mpf, in full", "%d digits" % (len(got) - 2))
        got, p = number(third, 100)
        case(got == "0." + "3" * 100 and len(p.notes()) == 1, "numbers: mpmath's mpf, digits=100", got[:12] + "...")
        got, _ = number(small)
        case(Fraction(got) == Fraction(3, 2 ** 70), "numbers: a power of two times 3", got[:24] + "...")
        got, _ = number(small, 80)
        case(Fraction(got) == Fraction(3, 2 ** 70), "numbers: exact if within digits", "")
        p = Problem(1)
        p.objective([1])
        p.unitarity([z])
        case(p.text().split("\n")[3] == "U 0.125 0.25", "numbers: mpmath's mpc", p.text().split("\n")[3])
        ok, msg = refused(lambda: number(mpmath.inf), "an infinity")
        case(ok, "numbers refused: mpmath's infinity", msg[:70])
    except ImportError:
        print("     (mpmath is not installed: its numbers were not tried)")
    try:
        import flint
        saved, flint.ctx.prec = flint.ctx.prec, 300
        try:
            ball = flint.arb(1) / 3
            w = flint.acb(1, -2) / 4
        finally:
            flint.ctx.prec = saved
        man, exp = ball.mid().man_exp()
        got, _ = number(ball)
        case(Fraction(got) == Fraction(int(man)) * Fraction(2) ** int(exp), "numbers: python-flint's arb, its midpoint in full", "%d digits" % (len(got) - 2))
        got, _ = number(ball, 80)
        case(got == "0." + "3" * 80, "numbers: python-flint's arb, digits=80", got[:12] + "...")
        got, _ = number(flint.fmpq(-7, 8))
        case(got == "-0.875", "numbers: python-flint's fmpq", got)
        got, _ = number(flint.fmpz(10) ** 30)
        case(got == "1e30", "numbers: python-flint's fmpz", got)
        p = Problem(1)
        p.objective([1])
        p.unitarity([w])
        case(p.text().split("\n")[3] == "U 0.25 -0.5", "numbers: python-flint's acb", p.text().split("\n")[3])
        ok, msg = refused(lambda: number(flint.arb("inf")), "an infinity")
        case(ok, "numbers refused: python-flint's infinity", msg[:70])
    except ImportError:
        print("     (python-flint is not installed: its numbers were not tried)")

    try:
        import sympy
        got, _ = number(sympy.Rational(-3, 8))
        case(got == "-0.375", "numbers: sympy's Rational", got)
        got, _ = number(sympy.Float("0.1", 60), 30)
        case(got == "0.1", "numbers: sympy's Float, digits=30", got)
        ok, msg = refused(lambda: number(sympy.sqrt(2)), "of the type Pow")
        case(ok, "numbers refused: sympy's square root of two", msg[:70])
    except ImportError:
        print("     (sympy is not installed: its numbers were not tried)")

    # rows, names, matrices
    p = Problem(["a", "b", "c"])
    p.objective({"c": 1}, constant="2.5")
    p.linear_inequality(1, {"a": -1, "c": Fraction(1, 2)})
    p.disc(2, (0, 1), {"b": (1, -1)})
    want = ("scone-cone-problem 3\nn 3\nobjective 2.5 0 0 1\n# The unknowns, in the order of the columns: y1 = a, y2 = b, y3 = c\n"
            "L 1 -1 0 0.5\nD 2 0 1 0 0 1 -1 0 0\n")
    case(p.text() == want, "rows: dictionaries and names", "the names in a comment")
    p = Problem(2)
    p.objective([1, 0])
    e = ((1, 0), [(0, 1), 2])
    p.hermitian_matrix([[2, ((1, 0), [(0, -1), 2])], [e, (3, {"y2": 1})]])
    case(p.text() == "scone-cone-problem 3\nn 2\nobjective 0 1 0\nH 2\n2 0 0 0 0 0\n1 0 0 1 2 0\n3 0 0 0 1 0\n", "matrices: a Hermitian matrix in full")
    p = Problem(1)
    p.objective([1])
    p.symmetric_matrix([[("1.0", ["2.50"]), 3], [3, 4]])
    case(p.text().endswith("P 2\n1.0 2.50\n3 0\n4 0\n"), "matrices: 3 and 3.0 are the same entry")

    # errors of use: each stops with a message that names the item
    def with_records(n=2):
        p = Problem(n)
        p.objective([1] * n)
        p.linear_inequality(1, [1] * n)
        return p
    def no_objective():
        p = Problem(1)
        p.linear_inequality(0, [1])
        p.text()

    def no_constraint():
        p = Problem(1)
        p.objective([1])
        p.text()

    def unused():
        p = Problem(2)
        p.objective([1, 1])
        p.linear_inequality(0, [1, "0.0"])
        p.text()

    def label_twice():
        p = with_records()
        p.objective([1, 0], label="Up")
        p.objective([0, 1], label="up")

    def two_objectives_one_file():
        p = with_records()
        p.objective([0, 1])
        p.write(os.path.join(folder, "b.cone"))

    for name, make, words in (
            ("a row of the wrong length", lambda: with_records().linear_inequality(0, [1, 2, 3]),
             ("the 2nd record (linear inequality): the row p has 3 numbers, and the problem has 2 unknowns",)),
            ("a number in a row", lambda: with_records().disc(1, 0, [1, "x"]), ("the 2nd record (disc): the row s, entry 2 (y2): 'x' is not a number",)),
            ("a name that is no unknown", lambda: with_records().linear_equality(0, {"y3": 1}), ("the 2nd record (linear equality): the row p: 'y3' is not an unknown",)),
            ("a name used twice", lambda: Problem(["a", "b", "a"]), ("the name 'a' is used twice, for unknown 1 and for unknown 3",)),
            ("no unknown", lambda: Problem(0), ("at least one unknown",)),
            ("a missing objective", no_objective, ("no objective",)),
            ("no constraint", no_constraint, ("no constraint",)),
            ("an unknown in no constraint", unused, ("the unknown y2 (number 2) is in no constraint",)),
            ("a radius that is zero", lambda: with_records().disc("0.0", 0, [1, 1]), ("the radius of a disc must be positive",)),
            ("a radius that is negative", lambda: with_records().disc(-1, 0, [1, 1]), ("the radius of a disc must be positive, and this one is -1",)),
            ("a matrix that is not symmetric", lambda: with_records().symmetric_matrix([[1, (0, [1, 0])], [(0, [1, 1]), 1]]),
             ("the 2nd record (symmetric matrix): entry (2, 1) is not equal to entry (1, 2): the matrix is not symmetric",)),
            ("a matrix that is not Hermitian", lambda: with_records().hermitian_matrix([[1, (0, [(0, 1), 0])], [(0, [(0, 1), 0]), 1]]),
             ("entry (2, 1) is not the complex conjugate of entry (1, 2)",)),
            ("a Hermitian diagonal that is not real", lambda: with_records().hermitian_matrix([[(1, [(0, 1), 0])]]),
             ("entry (1, 1): an entry on the diagonal of a Hermitian matrix is real",)),
            ("a matrix of 65 rows", lambda: with_records().symmetric_matrix([[1] * (i + 1) for i in range(65)]), ("the matrix has 65 rows", "between 1 and 64")),
            ("a ragged matrix", lambda: with_records().symmetric_matrix([[1, 2, 3], [2, 1], [3, 1, 1]]), ("row 1 of the matrix has 3 entries",)),
            ("a complex entry in a symmetric matrix", lambda: with_records().symmetric_matrix([[(1, 2)]]), ("entry (1, 1), the constant c_0", "of the type tuple")),
            ("a label used twice", label_twice, ("the label 'up' is used twice", "the 2nd objective has 'Up'")),
            ("a label that names no folder", lambda: with_records().objective([1, 0], label="a/b"), ("'a/b' cannot be a label",)),
            ("two objectives and one file", two_objectives_one_file, ("2 objectives were given", "objectives=FILE")),
            ("a point of the wrong length", lambda: with_records().write_y(os.path.join(folder, "y.txt"), [1]), ("the point y: a list of 2 numbers",)),
            ("digits that are no number of digits", lambda: Problem(1, digits=0), ("digits: a whole number",)),
            ("a string for a row", lambda: with_records().linear_inequality(0, "12"), ("a row is a list of 2 numbers",))):
        ok, msg = refused(make, *words)
        case(ok, "errors of use: " + name, msg[:80])

    # several objectives, and a point
    p = with_records()
    p.objective([0, 1], constant=Fraction(1, 2), label="second")
    p.objective([1, -1])
    p.write(os.path.join(folder, "c.cone"), objectives=os.path.join(folder, "c.objectives"))
    with open(os.path.join(folder, "c.objectives")) as f:
        case(f.read() == "scone-objectives 3\n0 1 1\nsecond: 0.5 0 1\n0 1 -1\n", "several objectives: the file of --objectives")
    p.write_y(os.path.join(folder, "y.txt"), [Fraction(1, 4), "-2"])
    with open(os.path.join(folder, "y.txt")) as f:
        case(f.read() == "2 1\n0.25\n-2\n", "a point in the layout of y.txt")
    for name in os.listdir(folder):
        os.remove(os.path.join(folder, name))
    os.rmdir(folder)
    print("%d of %d cases passed" % (total - failed, total))
    return failed


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(__doc__)
        sys.exit(0 if sys.argv[1] in ("-h", "--help") else 2)
    sys.exit(1 if selftest() else 0)
