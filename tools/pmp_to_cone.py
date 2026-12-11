#!/usr/bin/env python3
"""Write an SDPB matrix file as a problem in scone's native format.

    python3 pmp_to_cone.py FILE.json OUT.cone [--check] [--objectives IN OUT] [--points N] [--seed S] [--no-comments]

FILE.json is the JSON file that SDPB's pmp2sdp reads and that scone reads with --pmp, with every
polynomial a constant (docs/FORMAT.md, "SDPB matrix files").  OUT.cone states the same problem in
the native format (docs/FORMAT.md), in which an equality is an equality and a disc is a disc.
docs/WRITING.md has an example.  Only the Python standard library is used.  What is promised: of
a file that scone --pmp itself reads, OUT.cone is the same problem, or the file is refused with
one line that says why.  Of a file that scone --pmp does not read, nothing is promised.

NUMBERS.  Every decision below is taken on the decimal numbers of the file, exactly, and a number
that is copied is copied digit for digit.  The few numbers that are computed (the radius and the
centre of a disc, half the difference of two entries) are sums and halves of numbers of the file,
written with every digit.  Nothing is rounded.  Every text that stands where a number is expected is
tested by itself: it must be a decimal number, as in -1.5 or 2.5e-7, with nothing in front of it but
blanks, which scone --pmp passes over.  The empty text, "1/3", "inf", and a number written with an
escape of JSON (\\u0031 for the digit 1) are refused, as scone --pmp refuses them.

THE VARIABLES.  The file has variables z_0 ... z_N, and its normalization says normalization.z = 1.
- If the normalization is a unit vector, one component equal to 1 and the others 0, it fixes that
  variable at 1.  The unknowns y of OUT.cone are the other variables in their order, as in the
  y.txt of SDPB and of scone --pmp, and the coefficients of the fixed variable are the constants.
- Otherwise the unknowns of OUT.cone are all the variables z_0 ... z_N, and the normalization is
  written as the first record, E -1 n_0 ... n_N.  No number is divided, and scone eliminates the
  equality itself, exactly.  y.txt then holds z_0 ... z_N; the y of SDPB is that list without the
  variable with the largest component of the normalization, which the summary names.

THE KEYS.  Three keys are read at the top of the file: "objective", "normalization" and
"PositiveMatrixWithPrefactorArray", the list of the blocks.  A file in which one of them stands twice
is refused: it does not say which of the two is meant (scone --pmp would take the last list of
blocks, and refuses the file for the other two).  The other keys at the top are passed over.  The
name of a key is compared as it stands in the file, between its quotes, as scone --pmp compares it.

THE BLOCKS, in the order of the file, counted from 0.  With a unit normalization "the constant" of
an entry is its coefficient of the fixed variable, and an entry "does not depend on the unknowns"
when all its other coefficients are zero.  Example: the 2 x 2 block [[1 + y1, y2], [y2, 1 - y1]]
is the disc |y1 + i y2| <= 1 and is written as the record D 1 0 0 1 0 0 1, not as a matrix.  For
every block the records are tried in this order, and the first whose exact test holds is written:
a 1 x 1 block is L; a 2 x 2 block is tried as a disc, U or D; a 2k x 2k block with k >= 2 as
coupled channels, C k; a block of even size, 2 x 2 included, as a Hermitian matrix, H k; any block
that is left is the matrix P d.
- A 1 x 1 block is a linear inequality, L.
- Two 1 x 1 blocks of which one is minus a positive multiple of the other, coefficient by
  coefficient, are the equality they state, E, written where the first of the two stands.
- A 2 x 2 block [[a, b], [b, c]] is a disc exactly when a + c does not depend on the unknowns and
  its constant is positive: for every unknown the coefficient of a plus that of c is zero.  It is
  then written as D with the radius r = (a + c) / 2 and S = (a - c) / 2 + i b, the constraint
  |S| <= r.  If moreover r = 1 and the constant of S is 1, it is written as U, with g = -i times
  the row of S.  (With a normalization that is not a unit vector the test is: the row of a + c is
  2 r times the normalization, with r > 0 a number whose decimal expansion ends.)
- A 2k x 2k block [[A, B], [B, R]] with k >= 2 is written as C k, coupled channels, exactly when
  A + R is twice the unit matrix and does not depend on the unknowns, and B is symmetric: it is
  then 1 + [[Re S, Im S], [Im S, -Re S]] with S = (A - R) / 2 + i B.
- A 2k x 2k block, k >= 1, is written as H k exactly when it is the real form [[A, -B], [B, A]]
  of a Hermitian matrix M = A + i B.  Example, with one unknown: [[1, 0, 0, y1], [0, 1, -y1, 0],
  [0, -y1, 1, 0], [y1, 0, 0, 1]] is that form of M = [[1, -i y1], [i y1, 1]], and is written as
  H 2 with the three lines "1 0 0 0", "0 0 0 1", "1 0 0 0" for M_00 = 1, M_10 = i y1, M_11 = 1.
  The test, on the numbers of the file: the block is symmetric as the file gives it; its lower
  right quarter equals its upper left quarter A; its lower left quarter B is antisymmetric,
  B_ji = -B_ij, with zeros on its diagonal.  "Equals" and "minus" are meant entry by entry and,
  within an entry, number by number: the constant and the coefficient of every unknown.  The
  record holds M_ij = A_ij + i B_ij for i >= j in the order of docs/FORMAT.md, A from the upper
  left quarter and B from the lower left one, every number as the file has it; the imaginary
  parts on the diagonal, which are zero, are written as 0.  H k has k^2 constraint rows where
  P 2k has k (2k + 1), 9 against 21 for k = 3; k^2 is also what scone --pmp counts for such a
  block of a matrix file when its entries are independent.
- Any other block of size 2 to 64 is written as P d with the entries of its lower triangle.  A
  2 x 2 block that is a disc only up to the rounding of the file, its two diagonal entries
  opposite in the unknowns to eight digits or more and not exactly, is written as P 2, and the
  summary names it.  So is a symmetric 2k x 2k block that has the real form only up to the
  rounding of the file: every two numbers that the test above compares agree to eight digits
  or more, and not all of them exactly; it is written as P 2k.  A block of more than 64 rows
  is refused.
- A block with a polynomial of degree one or more is refused: the constraint is polynomial in a
  variable and has to be sampled first.  A coefficient of degree one or more must be the number
  zero, as for scone --pmp.

What the order decides.  A 2 x 2 block [[a, 0], [0, a]] is a real form with k = 1: where it
passes the test of a disc, a being a positive constant, it is written as D with S = 0, and
otherwise as H 1.  A block of four rows or more that is both coupled channels and a real form is
the unit matrix at every point that satisfies the normalization, and is written as C k.

Of a block that is not symmetric the lower triangle is taken, as scone --pmp does, and the
summary says so; such a block can be written as a disc, as coupled channels or as P d, and is
never written as H k.  A block in which the key "polynomials" stands twice is refused: it does
not say which of the two matrices is meant.  (scone --pmp reads both and keeps the last, and
refuses the file if it cannot read the first.)

THE SAMPLE SCALING.  The other keys of a block are passed over, with one exception.  SDPB imposes a
block times its sample scaling, which is the constraint of the block only if that scaling is a
positive number, and scone --pmp gives no result for a file in which it is not (docs/LIMITS.md,
"Matrix files").  The scaling is "sampleScalings"[0] if the block has that key; otherwise its
prefactor (key "prefactor" or "DampedRational") constant * base^x / the product of (x - pole) at
x = "samplePoints"[0], or at 0; 1 if it has no prefactor.  Of one of these four keys that stands
twice the last counts, as for scone --pmp, and of the two spellings of the prefactor the one that
stands last.  A block is refused if its scaling is zero or negative, or if one of these keys cannot
be read: "samplePoints" or "sampleScalings" that is no list of decimal numbers with a first entry
(also where the key is not used), a prefactor that is no object {"base": ..., "constant": ...,
"poles": [...]} of decimal numbers (where it is used: next to "sampleScalings" it is not).  It is
also refused where the signs of its numbers do not show that the scaling is positive: a base that
is zero or negative at a sample point other than 0, and numbers beyond what scone --pmp holds (one
of these numbers beyond 1e1000000 or below 1e-1000000 in size, a prefactor whose value can lie
beyond 1e100000000 or below 1e-100000000), which it may read as an infinity or as zero.

A POLE NEXT TO THE SAMPLE POINT.  A factor x - pole that is below 1e-16 in size counts as +1e-16,
as in SDPB.  This tool subtracts the two decimal numbers exactly; scone --pmp subtracts them
rounded to --prec bits.  Example: the sample point 3 and the pole 3.0000000000000001.  The
difference is -1e-16 exactly, which is not below 1e-16 in size, so the factor is negative; scone
--pmp at 768 bits finds a size a hair below 1e-16 and takes the factor for +1e-16.  A block is
therefore refused, its scaling not shown to be positive, if one of its poles lies above its sample
point by 1e-16 to within the margin of 1e-22, that is by 0.999999e-16 to 1.000001e-16.  Outside
this margin the two agree, for every sample point that this tool computes with (below 1e8 in size)
and every --prec that scone takes (101 bits or more): two numbers below 1e8 in size, each rounded
to 101 bits, move their difference by less than 2e8 x 2^-101 = 7.9e-23.  One case inside the margin
is decided all the same: the sample point 0, or none, with a pole of 1e-16 or more.  Nothing is
subtracted there; scone --pmp compares the pole with 1e-16, each rounded once and in the same way,
and finds "not below" as this tool does.

SEVERAL OBJECTIVES.  A file for the option --objectives of scone holds one objective on each line
after its first line (docs/FORMAT.md, "Two more files that scone reads").  A file for a matrix file
begins with the line "scone-matrix-objectives 1", and each line after it has one number for each
variable z_0 ... z_N; a file for the native file begins with the line "scone-objectives 3", and
each line after it has the constant and then the numbers of the unknowns, as line 3 of OUT.cone.
scone refuses a file of the one kind given with a problem file of the other kind, at its first
line.  Example: with z_0 fixed, "largest: 0 0 0 0 1" maximises z_4 in both files, and only the
first lines differ; with z_4 fixed, "a: 1 2 3 4 5" of the matrix file is "a: 5 1 2 3 4" for
OUT.cone.  --objectives IN OUT writes the file IN of the matrix file as the file OUT for OUT.cone:
with a unit normalization the number of the fixed variable goes to the front, where the constant
stands; otherwise the constant 0 is put in front.  Labels, comments and empty lines stay on their
lines.  IN must begin with the line "scone-matrix-objectives 1", as for scone --pmp, and is refused
otherwise, with the words of scone --pmp.

--check reads OUT.cone back from the disc and evaluates both files at N random points (3 by
default) that satisfy the normalization, with fractions: the objective, and every block against
its record.  A linear row and its block have the same value; a matrix record P has the entries of
its block; the entries of a record H k, put together as [[A, -B], [B, A]], and those of a record
C k, put together as 1 + [[Re S, Im S], [Im S, -Re S]], are the entries of the block; a disc has
the trace of its block equal to 2 r and the determinant of its block equal to r^2 - |S|^2, the two
numbers that decide both constraints; the second block of an equality is the first times the
negative number that was found.  The first difference is printed with its block and its line, and
the exit status is then 1.  With --objectives the two files of objectives are read back and
compared at the same points.  The files are read back as scone reads them: OUT.cone in version 3
alone, whose objective has its constant first, and each file of objectives with the first line of
its kind; a file that scone would refuse is a difference, printed in the words of scone.

By default a comment before every record names its block.  --no-comments leaves them out.

Exit status: 0 the file is written (and, with --check, the two files agree); 1 the matrix file or
the file of objectives is refused, with one line that names the block or the line, and nothing is
written; or --check found a difference; 2 a bad command line.

The licence is MIT; see LICENSE.
"""
import json
import os
import random
import re
import sys
from fractions import Fraction
from math import gcd

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)   # a number may have any number of digits; Python stops at 4300 unless told

ONE = r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"       # a number, as docs/FORMAT.md defines it
NUMBER = re.compile(ONE)
ZERO = re.compile(r"[+-]?(?:0+\.?0*|\.0+)(?:[eE][+-]?[0-9]+)?")      # a number that is zero
PARTS = re.compile(r"([+-]?)([0-9]*)\.?([0-9]*)(?:[eE]([+-]?[0-9]+))?")
BLANKS = re.compile(r"[ \t\n\r]*")
CONTROL = re.compile(r"[\x00-\x08\x0a-\x1f\x7f]")                    # a control character other than a tab
TOP_KEYS = ("objective", "normalization", "PositiveMatrixWithPrefactorArray")
SCALING_KEYS = ("sampleScalings", "samplePoints", "prefactor", "DampedRational")
MAX_SIZE = 64        # the largest matrix record of the native format
FAR = 1000000        # numbers further apart than this many decimal places are not added exactly
NEARLY = 8           # digits that two numbers must share for "a disc up to rounding" and "a real form up to rounding"
TINY = (1, -16)      # a factor x - pole of a prefactor that is below 1e-16 in size counts as +1e-16
MARGIN = (1, -22)    # a pole above the sample point by 1e-16 to within 1e-22: the sign of x - pole is decided by a rounding
HELD = 100000000     # a prefactor is computed only where it stays between 1e-100000000 and 1e100000000 in size, which scone holds
ME = "pmp_to_cone.py"


class Refused(Exception):
    """the matrix file cannot be converted; the message names the block"""


class TooFar(Exception):
    """two numbers of an exact sum lie too many decimal places apart"""


# ---- the numbers of the file, exactly: a decimal number is a whole number times a power of ten -----------

def dec(tok):
    """A number of the file as the pair (m, e) of m x 10^e with m not a multiple of ten; (0, 0) for a zero.
    Two numbers are equal exactly when their pairs are.  The text must be a number: every caller has tested it."""
    sign, whole, frac, exp = PARTS.fullmatch(tok).groups()
    digits = (whole + frac).lstrip("0")
    if not digits:
        return 0, 0
    kept = digits.rstrip("0")
    e = (int(exp) if exp else 0) - len(frac) + len(digits) - len(kept)
    return (-int(kept) if sign == "-" else int(kept)), e


def pair(m, e):
    """the pair of m x 10^e, with the zeros at the end of m moved into e"""
    if m == 0:
        return 0, 0
    while m % 10 == 0:
        m, e = m // 10, e + 1
    return m, e


def add(a, b):
    if not a[0] or not b[0]:
        return a if a[0] else b
    if abs(a[1] - b[1]) > FAR:
        raise TooFar()
    low = min(a[1], b[1])
    return pair(a[0] * 10 ** (a[1] - low) + b[0] * 10 ** (b[1] - low), low)


def neg(a):
    return -a[0], a[1]


def mul(a, b):
    return pair(a[0] * b[0], a[1] + b[1])


def half(a):
    return pair(a[0] * 5, a[1] - 1)


def scale(a):
    """the place of the first digit of a number that is not zero: 10^(scale - 1) <= |a| < 10^scale"""
    return len(str(abs(a[0]))) + a[1]


def larger(a, b):
    """is |a| > |b|, exactly"""
    if not a[0] or not b[0]:
        return bool(a[0])
    if scale(a) != scale(b):
        return scale(a) > scale(b)
    low = min(a[1], b[1])
    return abs(a[0]) * 10 ** (a[1] - low) > abs(b[0]) * 10 ** (b[1] - low)


def fraction(a):
    if abs(a[1]) > FAR:
        raise TooFar()
    return Fraction(a[0] * 10 ** a[1]) if a[1] >= 0 else Fraction(a[0], 10 ** -a[1])


def text(a):
    """The pair (m, e) as the format writes a number, with every digit: 0.4, -1200, 2.5e-7."""
    m, e = a
    if m == 0:
        return "0"
    sign, digits = ("-" if m < 0 else ""), str(abs(m))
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


def brief(a):
    """the pair (m, e) for a message: with every digit if these are 40 characters or fewer, otherwise its first 30"""
    t = text(a)
    return t if len(t) <= 40 else "%s... (%d digits)" % (t[:30], len(str(abs(a[0]))))


def ending(x):
    """A fraction whose decimal expansion ends, as the pair (m, e); None if it does not end."""
    den = x.denominator
    twos = (den & -den).bit_length() - 1
    rest, fives = den >> twos, 0
    while rest % 5 == 0:
        rest, fives = rest // 5, fives + 1
    if rest != 1:
        return None
    k = max(twos, fives)
    return pair(x.numerator * 10 ** k // den, -k)


def opposite(x, y):
    """are the two numbers of the file opposite, x + y = 0, exactly"""
    if x == "-" + y or y == "-" + x:
        return True
    a, b = dec(x), dec(y)
    return a[0] == -b[0] and (a[1] == b[1] or not a[0])


def same(x, y):
    return x == y or dec(x) == dec(y)


def is_zero(x):
    return ZERO.fullmatch(x) is not None


def shown(tok):
    tok = repr(tok) if not isinstance(tok, str) else "'%s'" % tok
    return tok if len(tok) < 60 else tok[:40] + "...'"


# ---- reading the matrix file ----------------------------------------------------------------------------

def no_constant(word):
    raise Refused("'%s' stands where a number is expected" % word)


class Pairs(list):
    """a JSON object as the list of its (key, value), in the order of the file: a key that stands twice is twice in it"""


DECODER = json.JSONDecoder(parse_float=str, parse_int=str, parse_constant=no_constant)
ORDERED = json.JSONDecoder(parse_float=str, parse_int=str, parse_constant=no_constant, object_pairs_hook=Pairs)


def value(data, at, decoder=DECODER):
    """the JSON value that begins at or behind the place `at`, and the place behind it; numbers stay text"""
    at = BLANKS.match(data, at).end()
    try:
        return decoder.raw_decode(data, at)
    except json.JSONDecodeError as bad:
        raise Refused("the file is not JSON at character %d: %s" % (bad.pos, bad.msg)) from None
    except RecursionError:
        raise Refused("the file is nested too deeply to be a matrix file") from None


def sign_at(data, at, want, what):
    at = BLANKS.match(data, at).end()
    if at >= len(data) or data[at] not in want:
        raise Refused("the file is not JSON at character %d: expected %s" % (at, what))
    return at


def closes(data, at, sign):
    """does the closing sign of an empty list or object stand at or behind the place `at`"""
    at = BLANKS.match(data, at).end()
    return data[at:at + 1] == sign


def key_at(data, at):
    """The name of a key that begins at or behind the place `at`, and the place behind its colon.  The name is
    the text that stands between its quotes in the file: scone --pmp compares that text, so a key written with
    an escape of JSON is another key for it, and for this tool."""
    start = sign_at(data, at, '"', "the name of a key")
    end = value(data, start)[1]
    return data[start + 1:end - 1], sign_at(data, end, ":", "':'") + 1


class Block:
    """What is read of one block: whether it has the key "polynomials", whether that key stands twice in it, the
    value of the key, whether a backslash stands in the text of that value, and its keys of the sample scaling
    in the order of the file, each as (key, value, whether a backslash stands in the text of the value)."""

    def __init__(self):
        self.has, self.twice, self.polynomials, self.backslash, self.scaling = False, False, None, False, []


def block_at(data, at):
    """the block that begins at or behind the place `at`, and the place behind it"""
    block = Block()
    at = BLANKS.match(data, at).end()
    if data[at:at + 1] != "{":
        return block, value(data, at)[1]          # no JSON object: a block without the key "polynomials"
    at += 1
    if closes(data, at, "}"):
        return block, BLANKS.match(data, at).end() + 1
    while True:
        key, at = key_at(data, at)
        begin = BLANKS.match(data, at).end()
        if key in SCALING_KEYS:
            one, at = value(data, begin, ORDERED)
            block.scaling.append((key, one, data.find("\\", begin, at) >= 0))
        else:
            one, at = value(data, begin)
            if key == "polynomials":
                block.twice = block.has
                block.has, block.polynomials, block.backslash = True, one, data.find("\\", begin, at) >= 0
        at = sign_at(data, at, ",}", "',' or '}'") + 1
        if data[at - 1] == "}":
            return block, at


def walk(data, block):
    """Go through the top level of the file once.  Returns its keys "objective" and "normalization", and the
    places at which the blocks begin.  block(keys, number, block) is called for every block, with the keys
    that were read before the list of blocks; it returns False to say that it cannot use the block yet.
    A key of the three that are read is refused if it stands twice."""
    keys, places, done, seen = {}, None, True, set()
    at = sign_at(data, 0, "{", "'{'") + 1
    if not closes(data, at, "}"):
        while True:
            key, at = key_at(data, at)
            if key in TOP_KEYS:
                if key in seen:
                    raise Refused("the key \"%s\" stands twice at the top of the file, which does not say which of the two is meant" % key)
                seen.add(key)
            if key == "PositiveMatrixWithPrefactorArray":
                places = []
                at = sign_at(data, at, "[", "the list of blocks, '['") + 1
                if closes(data, at, "]"):
                    at = BLANKS.match(data, at).end() + 1
                else:
                    while True:
                        at = BLANKS.match(data, at).end()
                        places.append(at)
                        one, at = block_at(data, at)
                        done = block(keys, len(places) - 1, one) is not False and done
                        at = sign_at(data, at, ",]", "',' or ']'") + 1
                        if data[at - 1] == "]":
                            break
            else:
                begin = BLANKS.match(data, at).end()
                one, at = value(data, begin)
                if key in TOP_KEYS:
                    if data.find("\\", begin, at) >= 0:
                        raise Refused("%s: a backslash stands in it, and scone --pmp does not read a number that is written with an escape "
                                      "of JSON (\\u0031 for the digit 1)" % key)
                    keys[key] = one
            at = sign_at(data, at, ",}", "',' or '}'") + 1
            if data[at - 1] == "}":
                break
    return keys, places, done


def numbers_of(row, what):
    """a list of numbers of the top level, as their texts"""
    if not isinstance(row, list) or not row:
        raise Refused("the matrix file has no %s, or one that is no list of numbers" % what)
    for k, tok in enumerate(row):
        if not isinstance(tok, str) or not NUMBER.fullmatch(tok):
            raise Refused("%s: its entry %d, %s, is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)" % (what, k, shown(tok)))
    return row


def constants(entry, nz, where):
    """The nz constants of one entry of a block, as the texts of the file.  A polynomial is a list of
    coefficients, of which those of degree one and above must be the number zero; a number alone, and an
    empty list for zero, are read as scone --pmp reads them.  Every text is tested by itself: it is a number,
    with nothing in front of it but blanks."""
    if not isinstance(entry, list) or len(entry) != nz:
        raise Refused("%s: it holds %s where one polynomial for each of the %d variables is expected"
                      % (where, "%d polynomials" % len(entry) if isinstance(entry, list) else "no list", nz))
    if all(p.__class__ is list and len(p) == 1 for p in entry):
        out = [p[0] for p in entry]
    else:
        out = []
        for k, p in enumerate(entry):
            if isinstance(p, list):
                for degree, high in enumerate(p[1:], 1):
                    if not isinstance(high, str) or not NUMBER.fullmatch(high.lstrip(" ")):
                        raise Refused("%s, variable %d: %s is not a number" % (where, k, shown(high)))
                    if not is_zero(high.lstrip(" ")):
                        raise Refused("%s, variable %d: a polynomial of degree %d or more (its coefficient of degree %d is %s). This "
                                      "constraint is polynomial in a variable and has to be sampled first: scone, and this tool, take "
                                      "constraints at given points only (docs/LIMITS.md, \"Problems it does not take\")"
                                      % (where, k, degree, degree, shown(high)))
                out.append(p[0] if p else "0")
            else:
                out.append(p)
    try:
        if all(map(NUMBER.fullmatch, out)):          # every text by itself: the common case, a number as it stands
            return out
    except TypeError:                                # (something that is no text: named below)
        pass
    for k, t in enumerate(out):
        if t.__class__ is not str:
            raise Refused("%s, variable %d: %s is not a number" % (where, k, shown(t)))
        out[k] = t.lstrip(" ")                       # (scone --pmp passes over blanks in front of a number)
        if not NUMBER.fullmatch(out[k]):
            raise Refused("%s, variable %d: %s is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)" % (where, k, shown(t)))
    return out


def number_list(one, backslash):
    """The numbers of a key of the sample scaling as pairs (m, e).  None if the value is not a list of decimal
    numbers as scone --pmp reads it there: each a number as it stands, without blanks and without an escape.
    A number beyond 1e1000000 or below 1e-1000000 in size is too far: scone --pmp may hold it as an infinity
    or as zero."""
    if backslash or one.__class__ is not list:
        return None
    out = []
    for tok in one:
        if tok.__class__ is not str or not NUMBER.fullmatch(tok):
            return None
        out.append(dec(tok))
        if out[-1][0] and abs(scale(out[-1])) > FAR:
            raise TooFar()
    return out


def scaling_refused(keys):
    """Why a block with these keys of the sample scaling is refused; None if its scaling is a positive number.
    The rules are those of the top of this file, "THE SAMPLE SCALING" and "A POLE NEXT TO THE SAMPLE POINT".  The
    sign of a prefactor is decided on the signs of its numbers: where they do not decide it (a base that is not
    positive at a sample point other than 0, numbers too far apart to be subtracted exactly, a number beyond
    1e1000000 or below 1e-1000000 in size, a prefactor that scone --pmp may hold as zero or as an infinity, a
    pole above the sample point by 1e-16 to within 1e-22) the scaling is not shown to be positive."""
    prefactor = points = scalings = None
    for item in keys:                             # (of a key that stands twice, and of the two spellings, the last counts)
        if item[0] == "samplePoints":
            points = item
        elif item[0] == "sampleScalings":
            scalings = item
        else:
            prefactor = item
    which = "its sample scaling (the prefactor at the sample point, or \"sampleScalings\") is "
    x = (0, 0)
    try:
        if points is not None:
            got = number_list(points[1], points[2])
            if not got:
                return "its key \"samplePoints\" is not a list of decimal numbers with a first entry"
            x = got[0]
        if scalings is not None:
            got = number_list(scalings[1], scalings[2])
            if not got:
                return "its key \"sampleScalings\" is not a list of decimal numbers with a first entry"
            return None if got[0][0] > 0 else which + "not a positive number"
        if prefactor is None:
            return None
        unread = "its key \"%s\" is not a prefactor of the form {\"base\": ..., \"constant\": ..., \"poles\": [...]} with decimal numbers" % prefactor[0]
        if prefactor[2] or prefactor[1].__class__ is not Pairs:
            return unread
        constant, base, poles = (0, 0), (0, 0), []    # (a prefactor without its constant or its base has zero there, as in SDPB)
        for name, one in prefactor[1]:
            if name in ("constant", "base"):
                got = number_list([one], False)
                if got is None:
                    return unread
                if name == "constant":
                    constant = got[0]
                else:
                    base = got[0]
            elif name == "poles":
                poles = number_list(one, False)
                if poles is None:
                    return unread
        if not constant[0]:
            return which + "not a positive number"
        if x[0] and base[0] <= 0:
            return which + "not shown to be a positive number"
        negative = constant[0] < 0
        places = abs(scale(constant)) + 1         # a bound on the decimal places of the prefactor, in front of or behind the point
        if x[0]:
            if scale(x) > 8:
                raise TooFar()
            places += 10 ** max(scale(x), 0) * (abs(scale(base)) + 1)
        for pole in poles:
            delta = add(x, neg(pole))
            if delta[0] < 0 and -16 <= scale(delta) <= -15:
                # The pole lies above the point by about 1e-16.  Within MARGIN of 1e-16 the sign of the factor is decided
                # by a rounding: scone --pmp rounds x and the pole before it subtracts them.  With x = 0 nothing is
                # subtracted, and a pole of 1e-16 or more is "not below 1e-16" for scone --pmp at every precision.
                above = add(neg(delta), neg(TINY))        # (pole - x) - 1e-16
                if not larger(above, MARGIN) and (x[0] or above[0] < 0):
                    return which + ("not shown to be a positive number: its pole %s lies above the sample point %s by 1e-16 to within "
                                    "1e-22, where the sign of the factor x - pole is decided by a rounding" % (brief(pole), brief(x)))
            if larger(TINY, delta):               # (a factor below 1e-16 in size counts as +1e-16)
                places += 17
                continue
            if delta[0] < 0:
                negative = not negative
            places += abs(scale(delta)) + 1
        if places > HELD:
            raise TooFar()
    except TooFar:
        return which + "not shown to be a positive number"
    return which + "not a positive number" if negative else None


# ---- the conversion -------------------------------------------------------------------------------------

class Conversion:
    """The records of the native file, one item for each block: {kind, blocks, lines, about}."""

    def __init__(self, objective, normalization):
        self.objective = numbers_of(objective, "objective")
        self.norm = numbers_of(normalization, "normalization")
        if len(self.objective) != len(self.norm):
            raise Refused("objective and normalization have different lengths, %d and %d" % (len(self.objective), len(self.norm)))
        self.nz = len(self.norm)
        values = [dec(t) for t in self.norm]
        if not any(m for m, _ in values):
            raise Refused("the normalization is a vector of zeros")
        self.pivot = 0                    # the variable that pmp2sdp removes: the largest component, the first of them
        for k, v in enumerate(values):
            if larger(v, values[self.pivot]):
                self.pivot = k
        self.unit = sum(1 for m, _ in values if m) == 1 and values[self.pivot] == (1, 0)
        self.n = self.nz - 1 if self.unit else self.nz
        if self.n < 1:
            raise Refused("the file has no variable besides the one that the normalization fixes: there is nothing to solve")
        self.normdec = values
        self.items = []
        self.singles = {}                 # 1 x 1 blocks by the direction of their row: [(side, number of the item, row / direction or None)]
        self.notes = []

    # a row of the file, the numbers of one entry for all variables, as the numbers of a record
    def split(self, row):
        """(constant, coefficients of the unknowns)"""
        if self.unit:
            return row[self.pivot], row[:self.pivot] + row[self.pivot + 1:]
        return "0", row

    def affine(self, row):
        constant, rest = self.split(row)
        return constant + " " + " ".join(rest)

    def unknowns(self):
        """the places, in a row of the file, of the coefficients of the unknowns"""
        return [k for k in range(self.nz) if not (self.unit and k == self.pivot)]

    def held(self, a, c, want):
        """Does the row a + c state the constant `want` on the points that satisfy the normalization?  `want` is a
        fraction, or None: any constant, which is returned.  False if a + c depends on the unknowns."""
        if self.unit:
            if not all(opposite(a[k], c[k]) for k in self.unknowns()):
                return False
            total = fraction(add(dec(a[self.pivot]), dec(c[self.pivot])))
        else:   # a + c must be a multiple of the normalization: (a_k + c_k) n_p = (a_p + c_p) n_k for every k
            p = self.pivot
            sums = [add(dec(a[k]), dec(c[k])) for k in range(self.nz)]
            if any(mul(sums[k], self.normdec[p]) != mul(sums[p], self.normdec[k]) for k in range(self.nz)):
                return False
            total = fraction(sums[p]) / fraction(self.normdec[p])
        return total if want is None else total == want

    def centre(self, a, c, b):
        """The complex affine function (a - c) / 2 + i b as the numbers of a record: "Re c0 Im c0", then
        "Re p_k Im p_k" for every unknown.  It is used where a + c does not depend on the unknowns: with a unit
        normalization the coefficient of an unknown in (a - c) / 2 is then its coefficient in a, as the file has it."""
        if self.unit:
            p = self.pivot
            return [text(half(add(dec(a[p]), neg(dec(c[p]))))) + " " + b[p]] + [a[k] + " " + b[k] for k in self.unknowns()]
        return ["0 0"] + [text(half(add(dec(a[k]), neg(dec(c[k]))))) + " " + b[k] for k in range(self.nz)]

    def block(self, number, one):
        """one block of the file: an item with its kind and its lines"""
        where = "block %d (counting from 0)" % number
        if not one.has:
            raise Refused("%s has no key \"polynomials\"" % where)
        if one.twice:
            raise Refused("%s: the key \"polynomials\" stands twice in it, which does not say which of the two matrices is meant" % where)
        why = scaling_refused(one.scaling)
        if why:
            raise Refused("%s: %s. SDPB imposes the block times its sample scaling, which is the constraint of the block only if that "
                          "scaling is a positive number, and scone --pmp gives no result for such a file" % (where, why))
        if one.backslash:
            raise Refused("%s: a backslash stands in its key \"polynomials\", and scone --pmp does not read a number that is written "
                          "with an escape of JSON (\\u0031 for the digit 1)" % where)
        rows = one.polynomials
        if not isinstance(rows, list) or not rows or not all(isinstance(r, list) for r in rows):
            raise Refused("%s: \"polynomials\" is no matrix" % where)
        d = len(rows)
        if any(len(r) != d for r in rows):
            raise Refused("%s: its matrix is not square: %d rows, and a row of %d entries" % (where, d, next(len(r) for r in rows if len(r) != d)))
        if d > MAX_SIZE:
            raise Refused("%s has %d rows, and a matrix record of the native format has at most %d (docs/FORMAT.md)" % (where, d, MAX_SIZE))
        entry = {(i, j): constants(rows[i][j], self.nz, "%s, entry (%d, %d)" % (where, i, j)) for i in range(d) for j in range(i + 1)}
        symmetric = True
        for i in range(d):
            for j in range(i + 1, d):
                upper = constants(rows[i][j], self.nz, "%s, entry (%d, %d)" % (where, i, j))
                if upper != entry[(j, i)] and not all(same(x, y) for x, y in zip(upper, entry[(j, i)])):
                    self.notes.append("%s is not symmetric (entries (%d, %d) and (%d, %d) differ): its lower triangle is taken, as scone --pmp "
                                      "does; pmp2sdp refuses such a file" % (where, i, j, j, i))
                    symmetric = False
                    break
            else:
                continue
            break
        item = dict(blocks=[number], about="")
        notes = []            # what is said of the block if it ends as a matrix, P d
        try:
            kind = self.kind(d, entry, item, where, symmetric, notes)
        except TooFar:
            kind = None
            notes = ["%s: its numbers lie more than %d decimal places apart, too far to be added exactly: it is written as a "
                     "matrix, P %d" % (where, FAR, d)]
        if kind is None:
            item.update(kind="P", lines=["P %d" % d] + [self.affine(entry[(i, j)]) for i in range(d) for j in range(i + 1)])
            self.notes += notes
        self.items.append(item)

    def kind(self, d, entry, item, where, symmetric, notes):
        """Fill the item if the block is a linear row, a disc, coupled channels or a Hermitian matrix in real form, in
        this order; None if it is to be a matrix P d, and `notes` then holds what the summary says of it."""
        if d == 1:
            row = entry[(0, 0)]
            item.update(kind="L", lines=["L " + self.affine(row)])
            self.single(row, len(self.items), where)
            return "L"
        if d == 2:
            a, b, c = entry[(0, 0)], entry[(1, 0)], entry[(1, 1)]
            twice = self.held(a, c, None)
            if twice is False:
                self.nearly(a, c, item, where, notes)
            else:
                radius = ending(twice / 2) if twice > 0 else None
                if radius is not None:
                    numbers = self.centre(a, c, b)
                    if self.unit and radius == (1, 0) and numbers[0].split()[0] == "1" and is_zero(b[self.pivot]):
                        # |1 + i g.y| <= 1 with i g = the row of S: Re g = Im s = b, Im g = -Re s = -a = c
                        item.update(kind="U", lines=["U " + " ".join(b[k] + " " + c[k] for k in self.unknowns())])
                        return "U"
                    item.update(kind="D", lines=["D " + text(radius) + " " + " ".join(numbers)])
                    return "D"
                notes.append("%s: the sum of its two diagonal entries does not depend on the unknowns and is %s: it is written as a "
                             "matrix, P 2" % (where, "not positive" if twice <= 0 else "a number whose half has no decimal expansion that ends"))
        elif d % 2 == 0 and self.coupled(d // 2, entry):
            k = d // 2
            lines = ["C %d" % k]
            for i in range(k):
                for j in range(i + 1):
                    lines.append(" ".join(self.centre(entry[(i, j)], entry[(k + i, k + j)], entry[(k + i, j)])))
            item.update(kind="C", lines=lines)
            return "C"
        if d % 2 == 0 and symmetric:
            k = d // 2
            if self.real_form(k, entry):
                # M_ij = A_ij + i B_ij for i >= j: A_ij from the upper left quarter, B_ij from the lower left one; on the
                # diagonal B_ii is zero, and the format asks for zeros there
                lines = ["H %d" % k]
                for i in range(k):
                    for j in range(i + 1):
                        (re0, re), (im0, im) = self.split(entry[(i, j)]), self.split(entry[(k + i, j)])
                        if i == j:
                            im0, im = "0", ["0"] * len(im)
                        lines.append(" ".join([re0 + " " + im0] + [x + " " + y for x, y in zip(re, im)]))
                item.update(kind="H", lines=lines, about="")
                del notes[:]
                return "H"
            self.nearly_real(k, entry, item, where, notes)
        return None

    def coupled(self, k, entry):
        """Is the 2k x 2k block [[A, B], [B, R]] coupled channels: B symmetric, A + R twice the unit matrix?"""
        for i in range(k):
            for j in range(i):          # the lower left quarter B is symmetric
                if not all(same(x, y) for x, y in zip(entry[(k + i, j)], entry[(k + j, i)])):
                    return False
        for i in range(k):
            for j in range(i + 1):      # A + R is twice the unit matrix
                if self.held(entry[(i, j)], entry[(k + i, k + j)], Fraction(2 if i == j else 0)) is not True:
                    return False
        return True

    def real_form(self, k, entry):
        """Is the lower triangle of a symmetric 2k x 2k block that of [[A, -B], [B, A]]: the lower right quarter equal
        to the upper left one, the lower left quarter antisymmetric with zeros on its diagonal?  Number by number:
        the constant and the coefficient of every unknown, as the file has them."""
        for i in range(k):
            if not all(map(is_zero, entry[(k + i, i)])):
                return False
            for j in range(i + 1):
                if not all(same(x, y) for x, y in zip(entry[(i, j)], entry[(k + i, k + j)])):
                    return False
            for j in range(i):
                if not all(opposite(x, y) for x, y in zip(entry[(k + i, j)], entry[(k + j, i)])):
                    return False
        return True

    def nearly_real(self, k, entry, item, where, notes):
        """Note a symmetric 2k x 2k block that has the real form only up to rounding: every two numbers that
        real_form() compares agree to NEARLY digits or more, and not all of them exactly."""
        least = None

        def agree(x, y, sign, i, j, i2, j2, variable):
            """do x and sign * y agree exactly, or to NEARLY digits or more?  The nearest miss is kept."""
            nonlocal least
            a, b = dec(x), dec(y)
            if sign < 0:
                b = neg(b)
            if a == b or (not a[0] and not b[0]):
                return True
            if not a[0] or not b[0]:
                return False                # (one of the two is zero and the other is not: no digit agrees)
            lost = max(scale(a), scale(b)) - scale(add(a, neg(b)))
            if lost < NEARLY:
                return False
            if least is None or lost < least[0]:
                least = (lost, i, j, i2, j2, variable)
            return True

        try:
            for i in range(k):
                if not all(map(is_zero, entry[(k + i, i)])):
                    return
                for j in range(i + 1):
                    if not all(agree(x, y, 1, i, j, k + i, k + j, v) for v, (x, y) in enumerate(zip(entry[(i, j)], entry[(k + i, k + j)]))):
                        return
                for j in range(i):
                    if not all(agree(x, y, -1, k + i, j, k + j, i, v) for v, (x, y) in enumerate(zip(entry[(k + i, j)], entry[(k + j, i)]))):
                        return
        except TooFar:
            return
        if least is not None:
            item["about"] = "the real form of a Hermitian matrix only up to rounding, written as a matrix"
            notes.append("%s is the real form [[A, -B], [B, A]] of a Hermitian matrix only up to the rounding of the file: its parts agree to "
                         "%d digits and not exactly (the nearest miss is between entries (%d, %d) and (%d, %d), at variable %d of the file). It is "
                         "written as a matrix, P %d. If a Hermitian matrix was meant, write the four parts from the same numbers"
                         % ((where,) + least + (2 * k,)))

    def nearly(self, a, c, item, where, notes):
        """Note a 2 x 2 block that is a disc only up to rounding: with a unit normalization, every sum of the two
        diagonal coefficients of an unknown is at least NEARLY digits below the coefficients themselves."""
        if not self.unit:
            return
        least, at = None, None
        for k in self.unknowns():
            x, y = dec(a[k]), dec(c[k])
            if not x[0] and not y[0]:
                continue
            total = add(x, y)
            if not total[0]:
                continue
            lost = max(scale(x) if x[0] else scale(y), scale(y) if y[0] else scale(x)) - scale(total)
            if least is None or lost < least:
                least, at = lost, k
        if least is not None and least >= NEARLY:
            item["about"] = "a disc only up to rounding, written as a matrix"
            notes.append("%s is a disc only up to the rounding of the file: its two diagonal entries are opposite in the unknowns to "
                         "%d digits and not exactly (the nearest miss is at variable %d of the file). It is written as a matrix, P 2. "
                         "If a disc was meant, write the two entries from the same numbers" % (where, least, at))

    def single(self, row, place, where):
        """Remember a 1 x 1 block by the direction of its row: the whole numbers without a common factor to which
        its numbers are proportional, with a positive first one, and the sign that was taken out."""
        values = [dec(t) for t in row]
        exps = [e for m, e in values if m]
        if not exps:
            return
        if max(exps) - min(exps) > FAR:
            self.notes.append("%s: its numbers lie more than %d decimal places apart; it is not compared with the other 1 x 1 blocks" % (where, FAR))
            return
        low = min(exps)
        whole = [m * 10 ** (e - low) if m else 0 for m, e in values]
        common = 0
        for w in whole:
            common = gcd(common, w)
        side = 1 if next(w for w in whole if w) > 0 else -1
        self.singles.setdefault(tuple(side * w // common for w in whole), []).append((side, place, side * common * Fraction(10) ** low if abs(low) <= FAR else None))

    def pairs(self):
        """Two opposite 1 x 1 blocks become the equality they state, where the first of them stands."""
        for same_direction in self.singles.values():
            plus = [s for s in same_direction if s[0] > 0]
            minus = [s for s in same_direction if s[0] < 0]
            for (_, i, fi), (_, j, fj) in zip(plus, minus):
                first, second = (i, j) if i < j else (j, i)
                ratio = (fj / fi if i < j else fi / fj) if fi is not None and fj is not None else None
                one, two = self.items[first], self.items[second]
                one.update(kind="E", lines=["E" + one["lines"][0][1:]], blocks=[one["blocks"][0], two["blocks"][0]], ratio=ratio)
                self.items[second] = None
        self.items = [item for item in self.items if item is not None]

    def write(self, path, source, comments):
        """Write the native file.  Returns the count of each kind of record."""
        self.pairs()
        constant, coefficients = self.split(self.objective)
        out = ["scone-cone-problem 3", "n %d" % self.n, "objective " + " ".join([constant] + coefficients)]   # version 3: the constant first
        last = self.nz - 1
        if comments:
            out.append("# Written by tools/pmp_to_cone.py from the SDPB matrix file %s: variables z_0 ... z_%d, %d blocks." % (source, last, self.count))
            if self.unit:
                rest = [k for k in range(self.nz) if k != self.pivot]
                out.append("# The normalization of that file fixes z_%d = 1: its coefficients are the constants here, and the unknowns" % self.pivot)
                out.append("# y_1 ... y_%d are the other variables in their order, z_%d ... z_%d." % (self.n, rest[0], rest[-1]))
            else:
                out.append("# The normalization of that file is not a unit vector: the unknowns y_1 ... y_%d are all its variables" % self.n)
                out.append("# z_0 ... z_%d, and the normalization is the equality of the next line." % last)
        if not self.unit:
            out.append("E -1 " + " ".join(self.norm))
        counts = {}
        for item in self.items:
            if comments:
                blocks = item["blocks"]
                out.append("# block %d%s" % (blocks[0], "" if len(blocks) == 1 else " and block %d: two opposite 1 x 1 blocks, the equality they state" % blocks[1])
                           + (": " + item["about"] if item["about"] else ""))
            item["line"] = len(out) + 1
            out += item["lines"]
            counts[item["kind"]] = counts.get(item["kind"], 0) + 1
            if item["kind"] == "P":
                size = item["lines"][0]
                counts[size] = counts.get(size, 0) + 1
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(out) + "\n")
        self.lines = len(out)
        return counts


def read(data):
    """Read the matrix file.  Returns the conversion, with every block as its record, and the places of the blocks."""
    state = {}

    def block(keys, number, one):
        if "conversion" not in state:
            if "objective" not in keys or "normalization" not in keys:
                return False                      # the two keys stand behind the blocks: these are read a second time
            state["conversion"] = Conversion(keys["objective"], keys["normalization"])
        state["conversion"].block(number, one)
        return True

    keys, places, done = walk(data, block)
    if "objective" not in keys or "normalization" not in keys:
        raise Refused("the matrix file has no objective, or no normalization")
    if places is None:
        raise Refused("the matrix file has no PositiveMatrixWithPrefactorArray")
    conversion = state.get("conversion") or Conversion(keys["objective"], keys["normalization"])
    if not done:
        for number, at in enumerate(places):
            conversion.block(number, block_at(data, at)[0])
    if not places:
        raise Refused("the matrix file has no block: nothing bounds the objective")
    conversion.count = len(places)
    return conversion, places


def convert(data, source, path, comments):
    """Read the matrix file and write the native file.  Returns the conversion, the places of the blocks and the
    count of each kind of record."""
    conversion, places = read(data)
    return conversion, places, conversion.write(path, source, comments)


# ---- line 1 of a native file and of a file of objectives, by the rules of scone and with its words -------------
# Version 3 of the native format writes the objective with its constant first, as every record writes its constants;
# versions 1 and 2 wrote it last.  A native file of version 1 or 2, and a file of objectives without the first line of
# its kind (written for scone 0.1, whose objectives for a native file end with their constant), are refused at line 1,
# never read in another order: src/cone.hpp (scan), src/sdpb_out.hpp (list_head), src/main.cpp (objectives_first_line).

COUNT = re.compile(r"[ \t]*([0-9]{1,18})[ \t]*")     # a whole number alone, with blanks or tabs around it, as scone reads a version


def native_head(lines):
    """Lines 1 to 3 of a native file, without their line ends, as scone reads them: version 3 alone.  None, or the number
    of the line that scone refuses and its words."""
    if not lines[0].startswith("scone-cone-problem "):
        return 1, ('not a scone cone problem: line 1 must be "scone-cone-problem 3" (the objective line is then objective <constant> <v_1> ... '
                   "<v_n>); comments, lines that begin with #, can stand after the three header lines")
    version = COUNT.fullmatch(lines[0], 19)
    if version and 1 <= int(version.group(1)) <= 2:
        return 1, ("this file is in version %d of the cone format, whose objective line ends with its constant; this program reads version 3, "
                   "where the constant comes first: objective <constant> <v_1> ... <v_n>. To update the file, write 3 on line 1 and move the last "
                   "number of line 3 to its front: both, or the file states another problem." % int(version.group(1)))
    if not version or int(version.group(1)) != 3:
        return 1, "unknown version of the cone format (this program reads version 3)"
    if len(lines) < 2 or not lines[1].startswith("n "):
        return 2, "expected: n <number of variables>"
    count = COUNT.fullmatch(lines[1], 2)
    if not count or not 1 <= int(count.group(1)) <= 2 ** 31 - 3:
        return 2, "bad number of variables"
    if len(lines) < 3 or not lines[2].startswith("objective "):
        return 3, "expected: objective <constant> <v_1> ... <v_n>"
    return None


def list_head(line):
    """Line 1 of a file of objectives, without the CR of a CR LF, as scone judges it: "cone" for "scone-objectives 3", the
    first line of a list for a native file (--cone); "matrix" for "scone-matrix-objectives 1", that of a list for a matrix
    file (--pmp): the word, a blank, then the number, with blanks or tabs around it.  "unknown" for one of the two words
    and a blank followed by anything else; None for any other line.  A line that holds a colon is never a first line: it
    is an objective with a label, as scone 0.1 read "scone-objectives 3: 3 4 0"."""
    if ":" in line:
        return None
    for word, want, kind in (("scone-objectives ", 3, "cone"), ("scone-matrix-objectives ", 1, "matrix")):
        if line.startswith(word):
            number = COUNT.fullmatch(line, len(word))
            return kind if number and int(number.group(1)) == want else "unknown"
    return None


def list_word(line):
    """A line 1 that is no first line (list_head gives None) but is meant as one, misspelled, as scone judges it: after
    an optional byte order mark and blanks it is not a comment, it holds no colon, and it names one of the two words
    ("scone-objectives<TAB>3", a byte order mark before "scone-objectives 3").  "matrix" or "cone" by the word; None for
    any other line.  No list of scone 0.1 has such a line 1: 0.1 refuses the word as a number."""
    if ":" in line:
        return None
    rest = (line[1:] if line.startswith("\ufeff") else line).lstrip(" \t")
    if rest.startswith("#"):
        return None
    if "scone-matrix-objectives" in rest:
        return "matrix"
    if "scone-objectives" in rest:
        return "cone"
    return None


def list_refused(line, native, later=()):
    """What scone says of line 1 of a file of objectives for a native file (native=True) or for a matrix file; None
    where it reads on.  `later`: the lines after line 1, which are looked at only where line 1 is no first line.  The
    words for a list of scone 0.1 tell how to move its numbers, which in a list written constant first would change
    its meaning without a word; so they are not given where something shows a list of this version: a first line
    misspelled (list_word), or a first line on a later line (after a comment or a blank line)."""
    head = list_head(line)
    want = "cone" if native else "matrix"
    if head == want:
        return None
    if head is None:
        seen, at = list_word(line), 0
        if seen is None:
            for number, raw in enumerate(later, 2):
                kind = list_head(raw[:-1] if raw.endswith("\r") else raw)
                if kind in ("cone", "matrix"):
                    seen, at = kind, number
                    break
        if seen == want:
            return ('the line "%s" must be line 1 of the list, alone, with nothing before it (not even a comment or a blank line) and one blank '
                    "between the word and the %s%s. Put it there and change nothing else: %s"
                    % ("scone-objectives 3" if native else "scone-matrix-objectives 1", "3" if native else "1",
                       "; here it stands at line %d" % at if at else "",
                       "the objectives after it are read constant first." if native
                       else "each line after it is read as one number for each variable of the matrix file, in the file's order."))
        if seen is not None:
            if native:
                return ('this list names "scone-matrix-objectives"%s, the first line of a list for a matrix file (--pmp), whose numbers are those '
                        'of the variables of the matrix file; a list of objectives for a cone problem (--cone) begins with the line "scone-objectives '
                        '3", alone on line 1, and each objective after it is written constant first: [label:] <constant> <v_1> ... <v_n>.'
                        % (" at line %d" % at if at else ""))
            return ('this list names "scone-objectives"%s, the first line of a list for a cone problem (--cone); a list of objectives for a '
                    'matrix file (--pmp) begins with the line "scone-matrix-objectives 1", alone on line 1, and each line after it has one number '
                    "for each variable of the matrix file, in the file's order." % (" at line %d" % at if at else ""))
    if head == "unknown":
        return ('unknown version of the list of objectives (with %s this program reads a list that begins with the line "%s")'
                % (("--cone", "scone-objectives 3") if native else ("--pmp", "scone-matrix-objectives 1")))
    if native and head == "matrix":
        return ('"scone-matrix-objectives 1" begins a list for a matrix file (--pmp), whose numbers are those of the variables of the matrix file; '
                'a list of objectives for a cone problem (--cone) begins with the line "scone-objectives 3", and each objective after it is written '
                "constant first: [label:] <constant> <v_1> ... <v_n>.")
    if native:
        return ('a list of objectives for a cone problem begins with the line "scone-objectives 3", and each objective after it is written constant '
                "first: [label:] <constant> <v_1> ... <v_n>. A list without that line is not read, as its objectives may end with their "
                "constant: to use it, move the constant of each line to its front and add the line, both together. A list "
                "written for a matrix file (--pmp) is not a list for a cone problem.")
    if head == "cone":
        return ('"scone-objectives 3" begins a list for a cone problem (--cone); a list of objectives for a matrix file (--pmp) begins with the '
                'line "scone-matrix-objectives 1", and each line after it has one number for each variable of the matrix file, in the '
                "file's order.")
    return ('a list of objectives for a matrix file (--pmp) begins with the line "scone-matrix-objectives 1", and each line after it has one '
            "number for each variable of the matrix file, in the file's order. A list without that line is not read. If it was written for "
            "this matrix file, add the line and change nothing else; a list written for a cone problem "
            "(--cone) is not a list for a matrix file, and adding the line does not make it one.")


# ---- several objectives: the file of --objectives ---------------------------------------------------------

def objectives_of(path, count, what, native):
    """A file of objectives as scone reads it (docs/FORMAT.md, "Two more files that scone reads"): for a native file
    (native=True) its line 1 is "scone-objectives 3", for a matrix file "scone-matrix-objectives 1", and any other
    line 1 is refused with the words of scone (a file without any line holds no objective).  For every line after
    line 1: (the line, what stands in front of its numbers, the texts of its numbers); the numbers are None for an
    empty line, a line of blanks and a comment.  An objective must have `count` numbers."""
    with open(path, "rb") as f:
        raw = f.read()
    try:
        lines = raw.decode("utf-8").split("\n")
    except UnicodeDecodeError:
        raise Refused("the file is not text") from None
    if lines[-1] == "":
        lines.pop()
    out = []
    for number, line in enumerate(lines, 1):
        if line.endswith("\r"):
            line = line[:-1]
        if CONTROL.search(line):
            raise Refused("line %d: a control character in this line; numbers are separated by blanks and tabs only" % number)
        if number == 1:
            words = list_refused(line, native, lines[1:])
            if words:
                raise Refused("line 1: " + words)
            continue
        if not line.strip(" \t") or line.lstrip(" \t").startswith("#"):
            out.append((line, "", None))
            continue
        colon = line.find(":")
        numbers = [tok for tok in line[colon + 1:].replace("\t", " ").split(" ") if tok]     # (blanks and tabs separate, nothing else)
        for tok in numbers:
            if not NUMBER.fullmatch(tok):
                raise Refused("line %d: %s is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)" % (number, shown(tok)))
        if len(numbers) != count:
            raise Refused("line %d: this objective has %d number%s, and it needs %d: %s" % (number, len(numbers), "" if len(numbers) == 1 else "s", count, what))
        out.append((line, line[:colon + 1], numbers))
    return out


def objectives_for(conversion, path):
    """The lines of the file of objectives for the native file, from the file `path` of the matrix file, and how
    many objectives it holds.  Line 1, "scone-matrix-objectives 1" in `path`, is "scone-objectives 3"; each
    objective is split as line 3 of the native file is: the constant, then the numbers of the unknowns."""
    out, count = ["scone-objectives 3"], 0
    for line, head, numbers in objectives_of(path, conversion.nz, "one for each of the variables z_0 ... z_%d of the matrix file" % (conversion.nz - 1),
                                             False):
        if numbers is None:
            out.append(line)
            continue
        constant, coefficients = conversion.split(numbers)
        out.append((head + " " if head else "") + " ".join([constant] + coefficients))
        count += 1
    if not count:
        raise Refused("the file holds no objective")
    return out, count


# ---- --check: both files at random points, with fractions ---------------------------------------------------

def read_native(path):
    """The native file as it stands on the disc: n, the numbers of the objective (the constant first), and the
    records as (letter, line, rows of numbers), read by the rules of docs/FORMAT.md for the kinds that this tool
    writes.  Version 3 alone: a file whose lines 1 to 3 scone refuses, among them a file of version 1 or 2, whose
    objective ends with its constant, raises Refused with the words of scone, "PATH, line K: ..."."""
    with open(path, encoding="utf-8", newline="") as f:
        text = f.read()
    if not text:
        raise Refused("%s: the file is empty" % path)
    if not text.endswith("\n"):
        raise Refused("%s: the file must end with a newline" % path)
    lines = [line[:-1] if line.endswith("\r") else line for line in text.split("\n")[:-1]]   # (a CR counts only before the LF)
    bad = native_head(lines)
    if bad:
        raise Refused("%s, line %d: %s" % (path, bad[0], bad[1]))
    n = int(lines[1].split()[1])
    records, at = [], 3
    while at < len(lines):
        line = lines[at]
        at += 1
        if not line.strip() or line.startswith("#"):
            continue
        letter, rest = line[0], line[2:].split()
        if letter in "PHC":
            d = int(rest[0])
            records.append((letter, at, [lines[at + k].split() for k in range(d * (d + 1) // 2)]))
            at += d * (d + 1) // 2
        else:
            records.append((letter, at, [rest]))
    return n, lines[2].split()[1:], records


def random_points(conversion, points, seed):
    """`points` random points that satisfy the normalization: the variables z of the matrix file, and the
    unknowns y of the native file at the same points."""
    nz, unit, pivot = conversion.nz, conversion.unit, conversion.pivot
    rng = random.Random(seed)
    norm = [Fraction(t) for t in conversion.norm]
    zs = []
    for _ in range(points):
        z = [Fraction(rng.randint(-60, 60), rng.randint(1, 12)) for _ in range(nz)]
        z[pivot] = (1 - sum(norm[k] * z[k] for k in range(nz) if k != pivot)) / norm[pivot]
        zs.append(z)
    return zs, [[z[k] for k in range(nz) if not (unit and k == pivot)] for z in zs]


def check(data, places, conversion, path, points, seed):
    """Evaluate the matrix file and the native file at random points.  Returns the differences, as texts.  A native
    file that scone would refuse at lines 1 to 3 is one difference: scone's words."""
    try:
        n, objective, records = read_native(path)
    except Refused as bad:
        return [str(bad)], 0
    nz = conversion.nz
    zs, ys = random_points(conversion, points, seed)
    found = []

    def value_at(numbers, y):          # c0 + p.y for the numbers "c0 p1 ... pn"
        return Fraction(numbers[0]) + sum(Fraction(t) * x for t, x in zip(numbers[1:], y) if t != "0")

    def complex_at(numbers, y):        # the same for "Re c0 Im c0 Re p1 Im p1 ...": (real part, imaginary part)
        return value_at(numbers[0::2], y), value_at(numbers[1::2], y)

    def differ(item, line, what):
        if len(found) < 5:
            found.append("block %d of the matrix file and the record at line %d of the native file: %s" % (item["blocks"][0], line, what))

    if n != conversion.n or len(objective) != n + 1:
        return ["the native file has %d unknowns and %d numbers in its objective; %d and %d were written" % (n, len(objective), conversion.n, conversion.n + 1)], 0
    full = [Fraction(t) for t in conversion.objective]
    for z, y in zip(zs, ys):
        if sum(a * b for a, b in zip(full, z)) != Fraction(objective[0]) + sum(Fraction(t) * x for t, x in zip(objective[1:], y)):
            found.append("the objective of the matrix file and line 3 of the native file differ at a point that satisfies the normalization")
            break
    if not conversion.unit:
        letter, line, rows = records.pop(0)
        if letter != "E" or any(value_at(rows[0], y) != 0 for y in ys):
            found.append("the record at line %d is not the normalization of the matrix file" % line)
    if len(records) != len(conversion.items):
        return found + ["the native file holds %d records where %d were written" % (len(records), len(conversion.items))], 0
    compared = 0
    for item, (letter, line, rows) in zip(conversion.items, records):
        if letter != item["kind"] or line != item["line"]:
            differ(item, line, "a record %s where %s was written at line %d" % (letter, item["kind"], item["line"]))
            continue
        blocks = []
        for number in item["blocks"]:
            one = block_at(data, places[number])[0].polynomials
            d = len(one)
            blocks.append({(i, j): [Fraction(t) for t in constants(one[i][j], nz, "block %d" % number)] for i in range(d) for j in range(i + 1)})
        d = max(i for i, _ in blocks[0]) + 1
        for z, y in zip(zs, ys):
            m = {ij: sum(a * b for a, b in zip(row, z)) for ij, row in blocks[0].items()}     # the block at this point
            compared += 1
            if letter == "L":
                if m[(0, 0)] != value_at(rows[0], y):
                    differ(item, line, "the block is %s and the linear row is %s at the same point" % (m[(0, 0)], value_at(rows[0], y)))
            elif letter == "E":
                first, second = value_at(rows[0], y), sum(a * b for a, b in zip(blocks[1][(0, 0)], z))
                if m[(0, 0)] != first or item["ratio"] is None or item["ratio"] >= 0 or second != item["ratio"] * first:
                    differ(item, line, "the two blocks are not the equality and its negative multiple")
            elif letter in "UD":
                if letter == "U":
                    t = value_at(["0"] + rows[0][0::2], y), value_at(["0"] + rows[0][1::2], y)     # T = g.y
                    r, s = Fraction(1), (1 - t[1], t[0])                                             # S = 1 + i T
                else:
                    r, s = Fraction(rows[0][0]), complex_at(rows[0][1:], y)
                trace, det = m[(0, 0)] + m[(1, 1)], m[(0, 0)] * m[(1, 1)] - m[(1, 0)] ** 2
                if r <= 0 or trace != 2 * r or det != r * r - s[0] * s[0] - s[1] * s[1]:
                    differ(item, line, "trace %s and determinant %s of the block, 2 r = %s and r^2 - |S|^2 = %s of the disc"
                           % (trace, det, 2 * r, r * r - s[0] * s[0] - s[1] * s[1]))
            elif letter == "P":
                at = 0
                for i in range(d):
                    for j in range(i + 1):
                        if len(rows) != d * (d + 1) // 2 or m[(i, j)] != value_at(rows[at], y):
                            differ(item, line, "entry (%d, %d) differs" % (i, j))
                        at += 1
            elif letter == "H":   # H k: the block is [[A, -B], [B, A]] for the Hermitian matrix A + i B of the record
                k, at = d // 2, 0
                if d % 2 or len(rows) != k * (k + 1) // 2:
                    differ(item, line, "a record H of %d entries for a block of %d rows" % (len(rows), d))
                    continue
                for i in range(k):
                    for j in range(i + 1):
                        re, im = complex_at(rows[at], y)
                        at += 1
                        if m[(i, j)] != re or m[(k + i, k + j)] != re or m[(k + i, j)] != im or m[(k + j, i)] != -im:
                            differ(item, line, "entry (%d, %d) of the Hermitian matrix does not give the block back" % (i, j))
            else:   # C k: the block is 1 + [[Re S, Im S], [Im S, -Re S]]
                k, at = d // 2, 0
                for i in range(k):
                    for j in range(i + 1):
                        re, im = complex_at(rows[at], y)
                        at += 1
                        if m[(i, j)] != (i == j) + re or m[(k + i, k + j)] != (i == j) - re or m[(k + i, j)] != im or m[(k + j, i)] != im:
                            differ(item, line, "entry (%d, %d) of S does not give the block back" % (i, j))
    return found, compared


def check_objectives(conversion, source, path, points, seed):
    """Read the two files of objectives back from the disc and compare them at the points of check(): the
    labels, and the value of every objective.  Returns the differences, as texts, and the count of objectives.  A
    file that scone would refuse is one difference, in the words of scone where it has words for it ("PATH, line 1: ...")."""
    read = []
    for name, count, what, native in ((source, conversion.nz, "one for each variable of the matrix file", False),
                                      (path, conversion.n + 1, "the constant, then one for each unknown of the native file", True)):
        try:
            read.append([(head, numbers) for _, head, numbers in objectives_of(name, count, what, native) if numbers is not None])
        except Refused as bad:
            return [("%s, %s" if str(bad).startswith("line ") else "%s: %s") % (name, bad)], 0
    ours, theirs = read
    if len(ours) != len(theirs):
        return ["%s holds %d objectives and %s holds %d" % (source, len(ours), path, len(theirs))], 0
    zs, ys = random_points(conversion, points, seed)
    found = []
    for k, ((head, full), (label, numbers)) in enumerate(zip(ours, theirs), 1):
        if head.strip(" \t") != label.strip(" \t"):
            found.append("objective %d has the label '%s' in %s and '%s' in %s" % (k, head, source, label, path))
        elif any(sum(Fraction(t) * x for t, x in zip(full, z)) != Fraction(numbers[0]) + sum(Fraction(t) * x for t, x in zip(numbers[1:], y))
                 for z, y in zip(zs, ys)):
            found.append("objective %d of %s and of %s differ at a point that satisfies the normalization" % (k, source, path))
    return found[:5], len(ours)


# ---- the command ----------------------------------------------------------------------------------------

USAGE = "usage: python3 %s FILE.json OUT.cone [--check] [--objectives IN OUT] [--points N] [--seed S] [--no-comments]\n" % ME


def main(argv):
    args, options = [], dict(check=False, points=3, seed=1, comments=True, objectives=None)
    k = 0
    while k < len(argv):
        word = argv[k]
        if word == "--check":
            options["check"] = True
        elif word == "--no-comments":
            options["comments"] = False
        elif word in ("--points", "--seed") and k + 1 < len(argv) and re.fullmatch(r"[0-9]{1,9}", argv[k + 1]):
            options[word[2:]] = int(argv[k + 1])
            k += 1
        elif word == "--objectives" and k + 2 < len(argv) and not argv[k + 1].startswith("--") and not argv[k + 2].startswith("--"):
            options["objectives"] = (argv[k + 1], argv[k + 2])
            k += 2
        elif word in ("-h", "--help"):
            print(__doc__)
            return 0
        elif word.startswith("--"):
            sys.stderr.write("%s: unknown option '%s', or an option without its value: --points N, --seed S, --objectives IN OUT "
                             "(--help prints the options)\n" % (ME, word))
            return 2
        else:
            args.append(word)
        k += 1
    if len(args) != 2 or (options["check"] and options["points"] < 1):
        sys.stderr.write(USAGE)
        return 2
    source, path = args
    names = [source, path] + list(options["objectives"] or ())
    for i, one in enumerate(names):
        for two in names[i + 1:]:
            if os.path.realpath(one) == os.path.realpath(two):
                sys.stderr.write("%s: '%s' and '%s' name one file: a file that is read would be written over. Nothing is read or written.\n" % (ME, one, two))
                return 2
    try:
        with open(source, "rb") as f:
            data = f.read().decode("utf-8")
    except (OSError, UnicodeDecodeError) as bad:
        sys.stderr.write("%s: %s: %s\n" % (ME, source, getattr(bad, "strerror", None) or "the file is not text"))
        return 1
    try:
        conversion, places = read(data)
    except Refused as bad:
        sys.stderr.write("%s: %s: %s. Nothing is written.\n" % (ME, source, bad))
        return 1
    objectives = None
    if options["objectives"]:
        try:
            objectives = objectives_for(conversion, options["objectives"][0])
        except Refused as bad:
            said = str(bad)       # (the words of scone on a line 1 may end with their own full stop)
            sys.stderr.write("%s: %s: %s%s Nothing is written.\n" % (ME, options["objectives"][0], said, "" if said.endswith(".") else "."))
            return 1
        except OSError as bad:
            sys.stderr.write("%s: %s: %s\n" % (ME, options["objectives"][0], bad.strerror))
            return 1
    try:
        counts = conversion.write(path, os.path.basename(source), options["comments"])
    except OSError as bad:
        sys.stderr.write("%s: %s: %s\n" % (ME, path, bad.strerror))
        return 1
    if objectives:
        try:
            with open(options["objectives"][1], "w", encoding="utf-8", newline="\n") as f:
                f.write("\n".join(objectives[0]) + "\n")
        except OSError as bad:
            sys.stderr.write("%s: %s: %s\n" % (ME, options["objectives"][1], bad.strerror))
            return 1
    c = conversion
    print("%s: %d variables z_0 ... z_%d, %d block%s" % (source, c.nz, c.nz - 1, len(places), "" if len(places) == 1 else "s"))
    if c.unit:
        print("  the normalization fixes z_%d = 1: %d unknown%s, the other variable%s in their order (the y of SDPB)" % (c.pivot, c.n, "" if c.n == 1 else "s", "" if c.n == 1 else "s"))
    else:
        print("  the normalization is not a unit vector: it is written as an E record, and the %d unknowns are all the variables z" % c.n)
        print("  (SDPB and scone --pmp remove z_%d: their y is the y of this file without its entry %d)" % (c.pivot, c.pivot + 1))
    names = (("U", "unitarity"), ("D", "disc"), ("C", "coupled channels"), ("H", "Hermitian matrix, from its real form"), ("L", "linear inequality"),
             ("E", "equality, from two opposite 1 x 1 blocks"), ("P", "matrix"))
    said = ["%d %s (%s)" % (counts[k], k, name) for k, name in names if counts.get(k)]
    sizes = ", ".join("%d of size %s" % (v, k[2:]) for k, v in sorted(counts.items(), key=lambda kv: int(kv[0][2:]) if kv[0].startswith("P ") else 0) if k.startswith("P "))
    records = len(c.items) + (0 if c.unit else 1)
    print("  wrote %s: %d unknown%s, %d record%s, %d lines: %s%s"
          % (path, c.n, "" if c.n == 1 else "s", records, "" if records == 1 else "s", c.lines, ", ".join(said), ": " + sizes if sizes else ""))
    if objectives:
        moved = "its number of z_%d first, where the constant stands" % c.pivot if c.unit else "the constant 0 put in front"
        print("  wrote %s: the line \"scone-objectives 3\", then the %s of %s, %swith %s"
              % (options["objectives"][1], "objective" if objectives[1] == 1 else "%d objectives" % objectives[1], options["objectives"][0],
                 "" if objectives[1] == 1 else "each ", moved))
    else:
        print("  several objectives: a file for --objectives that was written for the matrix file is not one for %s; --objectives IN OUT "
              "converts it" % path)
    for note in c.notes[:20]:
        print("  note: %s." % note)
    if len(c.notes) > 20:
        print("  note: and %d more of the same kinds." % (len(c.notes) - 20))
    if options["check"]:
        found, compared = check(data, places, conversion, path, options["points"], options["seed"])
        if found:
            for line in found:
                print("  check: DIFFERENT: %s" % line)
            return 1
        print("  check: the objective and %d block%s against %d record%s at %d random point%s that satisfy the normalization, with fractions: "
              "no difference (%d comparisons)" % (len(places), "" if len(places) == 1 else "s", len(c.items), "" if len(c.items) == 1 else "s",
                                                  options["points"], "" if options["points"] == 1 else "s", compared))
        if objectives:
            found, count = check_objectives(conversion, options["objectives"][0], options["objectives"][1], options["points"], options["seed"])
            if found:
                for line in found:
                    print("  check: DIFFERENT: %s" % line)
                return 1
            print("  check: the %s of %s against %s of %s at the same points: no difference"
                  % ("objective" if count == 1 else "%d objectives" % count, options["objectives"][0], "that" if count == 1 else "those", options["objectives"][1]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
