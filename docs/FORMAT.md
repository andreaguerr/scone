# The input: the native format, and SDPB's matrix files

scone reads a problem in one of two forms.

- `build/scone --cone FILE` reads the **native format**, a text file (a **cone file**) with one
  record for each constraint. It is the recommended input, and most of this page describes it.
- `build/scone --pmp FILE` reads the JSON file that SDPB's `pmp2sdp` takes as its input, here
  called a **matrix file**, provided every polynomial in it is a constant. The section
  "SDPB matrix files" below says what is accepted and what is refused.

Both state the same kind of problem:

    maximise  b_0 + b.y   over real y = (y_1, ..., y_n)

subject to a list of constraints, each of which is affine in y: every quantity below is a
number plus a linear combination of the unknowns. A dot is a sum over the unknowns,
`p.y = p_1 y_1 + ... + p_n y_n`. The objective b_0 + b.y has a constant b_0 and a row
b = (b_1, ..., b_n). To minimise a function, maximise its negative.

What scone writes is described in `docs/OUTPUT.md`.

## The native file

    scone-cone-problem 3
    n <number of variables>
    objective <b_0> <b_1> ... <b_n>
    <records, in any order>

These three header lines are lines 1, 2 and 3 of the file: nothing stands before them,
not even a comment. Line 1 names the format, and its 3 is the version of the format; a
file whose line 1 names another version is refused at line 1. Line 2 gives the number n
of unknowns, and line 3 the objective: the n + 1 numbers of b_0 + b.y, the quantity to
maximise, constant first. After the header come the records, one for each constraint,
and comments: a line whose first character is `#`. A complex number is written as two
numbers, its real part and then its imaginary part.

Wherever a quantity has a constant, the constant comes first: c + p.y is written
`c p_1 ... p_n`, in the objective as in every record. A complete file, for two unknowns:

    scone-cone-problem 3
    n 2
    objective 0 0 1
    U 1 0 0 1
    L 1.5 0 -1

Line 3 is b_0 = 0 and b = (0, 1): maximise y2. The record `U` is a unitarity disc with the
row g = (1, i), so that S = 1 + i g.y = (1 - y2) + i y1 must have |S| <= 1, and the record
`L` is the linear inequality 1.5 - y2 >= 0. The maximum is 1.5. With these lines in
`example.cone`, the command `build/scone --cone example.cone --out result` ends with the
line `verdict: optimal, certified` and exit status 0, and writes the solution and the two
bounds on the optimum into the folder `result` (`docs/OUTPUT.md`).

The table lists the eight kinds of record. A record begins with the letter of its kind and
a space. For `U`, `D`, `L`, `E` and `Q` the numbers of the constraint follow on the same
line. A matrix record, `P`, `H` or `C`, takes one line for its letter and its size, and then
one line for each entry of the lower triangle of the matrix.

| record | constraint | numbers on the line, in this order | how many |
|---|---|---|---|
| `U` | unitarity in its elastic form: `\|1 + i g.y\| <= 1`, with g a complex row | `Re g_1 Im g_1 ... Re g_n Im g_n` | 2n |
| `D` | disc: `\|s_0 + s.y\| <= r`, with s_0 and s complex and the radius r > 0 | `r  Re s_0 Im s_0  Re s_1 Im s_1 ... Re s_n Im s_n` | 2n + 3 |
| `L` | linear inequality: `c_0 + p.y >= 0` | `c_0 p_1 ... p_n` | n + 1 |
| `E` | linear equality: `c_0 + p.y = 0` | `c_0 p_1 ... p_n` | n + 1 |
| `Q` | second-order cone: `t_0 + t.y >= \|z_0 + z.y\|`, with t real and z complex | `t_0 t_1 ... t_n  Re z_0 Im z_0 ... Re z_n Im z_n` | 3n + 3 |
| `P d` | a real symmetric d x d matrix M whose entries are affine in y must be positive semidefinite | the line `P d`, then one line `c_0 p_1 ... p_n` for each entry M_ij = c_0 + p.y with i >= j, in the order (1,1), (2,1), (2,2), (3,1), (3,2), (3,3), ... | d(d+1)/2 lines of n + 1 |
| `H d` | the same for a complex Hermitian d x d matrix M | the line `H d`, then one line `Re c_0 Im c_0 Re p_1 Im p_1 ... Re p_n Im p_n` for each entry M_ij with i >= j, in the same order | d(d+1)/2 lines of 2n + 2 |
| `C k` | coupled channels: a complex symmetric k x k matrix S(y) must have its largest singular value at most 1 | the line `C k`, then the entries S_ij with i >= j, laid out as for `H` | k(k+1)/2 lines of 2n + 2 |

Positive semidefinite means: no negative eigenvalue. For example, with n = 2 the four lines

    P 2
    1 1 0
    0 0 1
    1 -1 0

state that the matrix M = [[1 + y1, y2], [y2, 1 - y1]] is positive semidefinite, that is
y1^2 + y2^2 <= 1. The three lines after the first are the entries M_11, M_21 and M_22,
each as a constant followed by the coefficients of y1 and y2.

In `H` the entry M_ji is the complex conjugate of M_ij, and the entries on the diagonal
are real: their imaginary parts must be written as zeros. In `C` the matrix is symmetric,
S_ji = S_ij, without a conjugate.

The size, d for `P` and `H` and k for `C`, is the number after the letter, a whole number
from 1 to 64: a `P` record states a real matrix of at most 64 x 64, an `H` or a `C` record
a complex matrix of at most 64 x 64, which the solver holds as a real matrix of twice the
size, at most 128 x 128.

The paper (arXiv:2612.18881) lists the same records in its Appendix A, with the letters alpha for
y, f for g, eta for r, tau for t and c for c_0.

## A complete small file

This is `examples/01_toy/problem.cone`: four unknowns, one record of each of the four
common kinds, and a comment before every record.

    scone-cone-problem 3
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

The command

    build/scone --cone examples/01_toy/problem.cone --out out

solves it. The exact maximum is 13/5, at y = (4/5, 2/5, 3/5, 13/5). With the default gap
of 1e-12 the report gives the two bounds

    bound: b.y                         = 2.599999999995829642881657438531701652412e+00
    upper bound on the optimum         = 2.600000000000433624119355818101024438391e+00

its last line is `verdict: optimal, certified`, the exit status is 0, and `out/y.txt`
holds the four components of y (`docs/OUTPUT.md`). The digits beyond the gap differ from
one machine to the next.

## One example of each record

Each of these is a complete file. The stated maximum is exact; scone finds it to the gap
that was asked for.

Unitarity. With g = (1, i), the amplitude is g.y = y1 + i y2 and the record says
y1^2 + (y2 - 1)^2 <= 1. The maximum of y2 is 2.

    scone-cone-problem 3
    n 2
    objective 0 0 1
    U 1 0 0 1

A disc with a centre and a radius: |(y1 - 0.3) + i y2| <= 0.5. The maximum of y1 is 0.8.

    scone-cone-problem 3
    n 2
    objective 0 1 0
    D 0.5 -0.3 0 1 0 0 1

Linear inequalities: y1 >= 0, y2 >= 0 and 3 - y1 - 2 y2 >= 0. The maximum of y1 + y2
is 3.

    scone-cone-problem 3
    n 2
    objective 0 1 1
    L 0 1 0
    L 0 0 1
    L 3 -1 -2

An equality: on the unit disc with y1 = y2, the maximum of y1 is 1 / sqrt 2.

    scone-cone-problem 3
    n 2
    objective 0 1 0
    D 1 0 0 1 0 0 1
    E 0 1 -1

A second-order cone: 1 - y1 >= |y1 + i y2|. The maximum of y1 is 1/2.

    scone-cone-problem 3
    n 2
    objective 0 1 0
    Q 1 -1 0 0 0 1 0 0 1

A real symmetric matrix: [[1, y, 0], [y, 1, y], [0, y, 1]] is positive semidefinite for
|y| <= 1 / sqrt 2. One unknown; six lines for the entries (1,1), (2,1), (2,2), (3,1),
(3,2), (3,3).

    scone-cone-problem 3
    n 1
    objective 0 1
    P 3
    1 0
    0 1
    1 0
    0 0
    0 1
    1 0

A Hermitian matrix: [[1, conj w], [w, 1]] with w = y1 + i y2 is positive semidefinite
for |w| <= 1. The maximum of y1 + y2 is sqrt 2. The second entry line is M_21 = w.

    scone-cone-problem 3
    n 2
    objective 0 1 1
    H 2
    1 0 0 0 0 0
    0 0 1 0 0 1
    1 0 0 0 0 0

Coupled channels: S = [[1/2, w], [w, 1/2]] with w = y1 + i y2 has the singular values
|1/2 + w| and |1/2 - w|. The maximum of y2 is sqrt(3) / 2.

    scone-cone-problem 3
    n 2
    objective 0 0 1
    C 2
    0.5 0 0 0 0 0
    0 0 1 0 0 1
    0.5 0 0 0 0 0

## What the records are for

- `U` is the unitarity of one partial wave at one energy: with the amplitude T = g.y and
  S = 1 + i T, it says |S| <= 1, that is 2 Im T >= |T|^2. The row g holds the whole
  coefficient of i: with another normalisation of the amplitude, S = 1 + 2 i rho T' with
  a phase-space factor rho, say, the factor 2 rho goes into g. `U` is `D` with r = 1,
  s_0 = 1 and s = i g.
- `D` covers what `U` does not: a fixed part of the amplitude (a pole of given residue,
  a subtraction), which goes into s_0; an inelasticity profile |S| <= r(s); and an
  off-diagonal amplitude |T| <= 1.
- `L` is a positivity condition or any other linear inequality.
- `E` is a sum rule, a threshold condition, or any other linear equality. A
  normalisation is one too: 2 y1 + y2 = 1 is `E -1 2 1`.
- `Q` bounds the length of a complex number that depends on y by a real quantity that
  also depends on y. Dual formulations of bootstrap problems lead to it.
- `P` and `H` are small matrix inequalities: for instance the unitarity of two coupled
  channels written as one Hermitian 4 x 4 block.
- `C k` is the unitarity of k coupled channels, 1 - S^dagger S >= 0, stated on the
  k x k matrix S itself.

## What the reader requires

Anything else is an error: the run stops with exit status 1 and one line that names the
file and the line.

- A line ends with a line feed, or with a carriage return and a line feed. The file ends
  with a line feed. A line can be as long, and a file as large, as the memory allows.
- Nothing may come before or between the three header lines. A file that begins with a
  comment is refused, and the message says what line 1 must be: `line 1: not a scone
  cone problem: line 1 must be "scone-cone-problem 3" (the objective line is then
  objective <constant> <v_1> ... <v_n>); comments, lines that begin with #, can stand
  after the three header lines`. The first comment can stand on line 4.
- Line 1 is `scone-cone-problem 3`. A file whose line 1 names another version of the
  format is refused at line 1, and the message names the version that this program
  reads, 3.
- After the header, empty lines, lines of blanks and lines whose first character is `#`
  are skipped between records. Inside a `P`, `H` or `C` record, from its header line to
  its last entry line, such a line is an error. A comment cannot follow the numbers on
  the line of a record.
- A keyword (`scone-cone-problem`, `n`, `objective`) or the letter of a record is the
  first character of its line and is followed by a space. Numbers are separated by spaces
  or tabs.
- The version, `n` and the sizes `d` and `k` are whole numbers, written with digits
  alone: `n 02` is read, `n +2` is refused. Further spaces may stand before the number,
  and only spaces and tabs may follow it on the line: `n 2 x` is refused. `d` and `k`
  lie between 1 and 64.
- A number is an optional sign, digits with an optional point (at least one digit) and an
  optional exponent `e` or `E` with its own optional sign: `-0.5`, `3`, `+1`, `1.`, `.5`,
  `1.25e-170`. It may have any number of digits. A number that is not zero, written as
  d.ddd x 10^E with a first digit d other than 0, needs E between -100000000 and
  100000000: the solver squares what it reads, and the squares must stay within the
  range of its arithmetic, about 1e-323228496 to 1e+323228496. A fraction `1/3`,
  Mathematica's `1.5*^-5`, `inf`, `nan` and any other text are errors.
- `r > 0` in `D`. The diagonal entries of `H` have zero imaginary parts.
- Every unknown must appear in a constraint, and at least one inequality must depend
  on y.

The messages, for a file `p.cone` whose line 4 is the record at fault:

| what is wrong | message |
|---|---|
| a number is missing or one too many: `D 1 0 0 1 0 0` with n = 2 | `p.cone, line 4: expected 7 numbers, found 6` |
| text that is no number: `D 1 0 0 1/3 0 0 1` | `p.cone, line 4: '1/3' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)` |
| a comment after the numbers: `D 1 0 0 1 0 0 1 # no` | `p.cone, line 4: '#' is not a number (...); and the line holds 9 entries where 7 numbers are expected` |
| a tab after the letter, a blank before it, or another letter | `p.cone, line 4: a record starts with one of U D L E Q P H C followed by a space` |
| the last line has no line feed | `p.cone: the file must end with a newline` |
| a comment or an empty line before or inside the header | `p.cone, line 1: not a scone cone problem: line 1 must be "scone-cone-problem 3" ...`, `line 2: expected: n <number of variables>`, `line 3: expected: objective <constant> <v_1> ... <v_n>` |
| another version on line 1, such as `scone-cone-problem 4` | `p.cone, line 1: unknown version of the cone format (this program reads version 3)` |
| the objective has n numbers, without the constant | `p.cone, line 3: the objective needs n + 1 numbers: expected 3 numbers, found 2` |
| a radius that is zero or negative | `p.cone, line 4: the radius of a disc must be positive` |
| an empty line inside a matrix record | `p.cone, line 6: blank or comment line inside a matrix record` |
| `P 65` | `p.cone, line 4: matrix size must be between 1 and 64` |
| a diagonal entry of `H` with an imaginary part | `p.cone, line 7: a diagonal entry of a Hermitian matrix must be real` |
| a number such as `1e100000001` | `p.cone, line 4: a number outside the range of this program: ...` |
| an unknown that is in no inequality | `variable 3 of the file (counting from 1): no inequality constraint depends on it. Every variable must appear in a constraint.` |
| no inequality at all, or none once the equalities are used | `p.cone: no inequality constraint depends on y: nothing bounds the objective` |

In a message, a byte that cannot be printed (a minus sign or a blank that is not ASCII, a
NUL, a carriage return inside a line) is shown as `\x` and its code, and a long word is
cut.

**Checking a file before a long run.** The checker of solutions, `tools/check_cone.py
FILE y.txt` (`docs/INSTALL.md`), reads FILE by the same rules and refuses it with the
same words, before it looks at the solution. Given the problem file alone,

    python3 tools/check_cone.py problem.cone

it reads the file and evaluates nothing. For a file that obeys the rules it prints one
line, `problem.cone: the file obeys the rules of the format: 2 variables, 1 record. No
y file was given: nothing was evaluated.`, and ends with exit status 0; for a file that
does not, it prints the line that the solver would print and ends with exit status 2.
The line says that the file is written by the rules of this page. It does not say that
the problem has a solution, nor that every unknown is in a constraint: the solver
tests those. The checker needs the Python package `python-flint`, in this form too.

## What is done with the file before the solve

The numbers of the file are decimal strings, that is fractions. Whether a number of the
file is zero, and what sign it has, therefore has an exact answer, and the reader takes
its decisions on those exact numbers: nothing is called zero that is not zero in the
file, however small it is. The solve itself works with the numbers rounded to `--prec`
bits (768 by default, about 231 decimal digits). Each thing that the reader does to the
file is one line at the head of the report (`docs/OUTPUT.md`).

**Equalities are eliminated.** Each `E` record removes one unknown: the file of the
section above has 4 unknowns and one `E` record, and the report says `1 equalities
eliminated 1 of the 4 variables`. The solution is written in the unknowns of the file all
the same. Three special cases:

- An equality that follows from the others is not used, and the report names its line:
  `line 6: this equality follows from the others, exactly: it is not used`.
- Equalities that contradict each other end the run as infeasible, with exit status 3:
  `line 6: this equality contradicts the others (they leave of it: 0 = 1.00000e+00): the
  problem is infeasible`.
- If the equalities fix every unknown, there is nothing to optimise. The one point that
  they leave is checked against every constraint and written as the solution: `result:
  the equalities fix every variable, and that point satisfies every constraint: it is
  the optimum`, exit status 0.

**Two opposite inequalities are read as the equality they state.** SDPB has no equality,
and a file made from an SDPB input writes `c + a.y = 0` as the two records
`c + a.y >= 0` and `-(c + a.y) >= 0`, possibly with a positive factor between them:
`L 0 1 -1` and `L 0 -2 2` both say y1 = y2. The reader finds such pairs of `L` records
(and of `P 1` or `H 1` records, and pairs of opposite `P` or `H` matrices of the same
kind and size), exactly, and the report says which lines they are: `1 pair of opposite
inequalities is read as an equality, c + a.y >= 0 and -(c + a.y) >= 0 as c + a.y = 0:
lines 5 and 6`. If the two rows are opposite up to a constant of the wrong sign, as in
`L 0 1 -1` and `L -1 -2 2`, no y satisfies both and the run ends as infeasible (exit
status 3) with both lines.

**A record that does not depend on y** is dropped if it holds (`1 record does not depend
on y: it holds and is dropped (line 5)`) and ends the run if it does not: `line 5: this
constraint does not depend on y, and it does not hold: the problem is infeasible`, exit
status 3.

**A part of a record that is zero for every y is removed**: a row and a column of zeros
in a `P` or `H` record, a closed channel in `C`, an inequality that repeats an equality.

**An equality in disguise is imposed as one**, and the report says so: the block
[[1, y1], [y1, 0]] holds only where y1 = 0, and `U` with a real row g only where
g.y = 0.

### Numbers written with few digits

The file is taken at its word. A file whose numbers were printed with 6 digits is solved
as the problem that those 6 digits state, to the gap asked. scone does not guess what
the numbers were before they were rounded, and no line of the report says that the
digits of the file are few. Three consequences.

- **The bound is that of the rounded problem.** It is as far from the bound of the
  problem you meant as the rounding of the input moves it, whatever `--gap` is. The
  run ends "optimal ... certified", with exit status 0, all the same: the certificate
  is about the file.
- **In a basis that cancels, the rounding of the input is multiplied by the
  cancellation.** Write the numbers with as many digits as you want in the answer and,
  on top of these, as many as the cancellation depth that the report prints. Example:
  `python3 examples/05_cancelling_basis/make_problem.py 20` writes a problem whose
  answer is 40^20 / 20! = 4.5193420e13 and whose report says `cancellation depth of
  the basis ~ 2^44 (1e13)`. As the script writes it, in exact decimals of up to 40
  digits, the two bounds enclose that answer. With every number of the file rounded to
  a machine number and written with 17 significant digits the run is certified at
  4.5246019e13, which is right to 3 digits; with 8 digits it is certified at 3.48e11,
  which is wrong by a factor of 130.
  So the numbers that a script computes and prints in machine numbers, 16 or 17 digits,
  are not enough for such a basis. Compute the rows in the precision in which the
  ansatz has to be evaluated, and write all the digits: more digits cost nothing but
  the size of the file. Where the basis cancels little, the same rule holds with a
  small depth: on `examples/03_two_particles_2d`, whose depth is 2^7 (1e2), rounding
  every number to 8 digits moves the bound from 4.8391907 to 4.8391858, in the sixth
  digit, and rounding to 16 digits moves it by less than the gap of 1e-12.
- **Two rows that are opposite only to the digits that were printed are not a pair.**
  The rows `L 0 0.333333333333 -1` and `L 0 -0.333333333333 1.000000000001` were
  perhaps meant as the equality y2 = y1 / 3; as written they bound a wedge between two
  lines whose slopes differ in the twelfth digit, and scone solves that problem. On a
  wedge that is very thin an interior-point iteration can fail to converge. The same
  holds for one of the two rows written with fewer digits than the other: `L 0
  0.33333333 -1` next to `L 0 -1 3` is a wedge too, and on the unit disc the largest
  y1 in it is 0, at its apex, where the equality would give 0.9487. Write an equality
  as an `E` record, or as two rows with the same digits.

### A coefficient that cancels, and a coefficient taken for zero

When an equality is substituted into a row, two large terms can cancel. Exact arithmetic
decides whether what is left is zero. What is left can also be so small that the numbers
rounded to `--prec` bits do not hold it; then the run stops and names the precision that
would. Example: with the equality `E 0 1 -1` (y1 = y2), the row

    L 1 1 -1.000...0001        (the last 1 in the 267th decimal place)

becomes 1 - 1e-267 y1 >= 0. At 768 bits nothing of that coefficient is above the
rounding of its two terms, and the run ends with exit status 1 and

    line 6: once the equalities are substituted, the coefficients of this record cancel to
    within 0 bits of their rounding at --prec 768: too little is left of them (68 bits are
    needed). Raise --prec, to 975 or more.

With `--prec 975` the file is solved. A coefficient that cancels exactly is another
matter: with `L 1 1 -1` the row becomes 1 >= 0, does not depend on y, and is dropped.

Exact arithmetic has two limits. Numbers whose decimal exponent is beyond 20000 in size
are not turned into fractions. And a system of equalities whose elimination in fractions
would exceed a fixed allowance of work is eliminated in rounded numbers
(`docs/DEVELOPING.md`, `SCONE_EXACT_WORK`). In both cases the report says so:

    the equalities are eliminated in rounded numbers, each with a bound on its error, not
    in fractions: a number of line 5 has a decimal exponent beyond 20000 in size, where
    the reader does not compute in fractions

Every number then carries a bound on its error. A coefficient that is not larger than
its own bound is **taken for zero and keeps the bound**, and the certificate counts that
bound in the two bounds that it prints (`docs/CERTIFICATE.md`). Two things to know about
this case:

- The report has no line that names the record in which a coefficient was taken for
  zero. If the bound matters, the run ends without a certificate (exit status 1), and the
  paragraph `why no certificate` of the report says that what the multipliers miss is
  what the reader hands on.
- The reader does not take a decision that would rest on such a number. A record that
  then seems not to depend on y at all, or to hold for no y, stops the run with its
  line (exit status 1): rounded numbers cannot tell "vanishes" from "nearly vanishes".

A number that the solver knows to few digits for any of these reasons can also make a
run end with exit status 1 and two true bounds that are far apart; the report then names
the `--prec` that holds more of it (`docs/LIMITS.md`).

## Units and scales

Write the rows in the units in which they are computed. Nothing has to be rescaled to
help the solver: its change of variables takes care of the size of the unknowns. A
linear row divided by its largest coefficient, as inputs for SDPB often have it, is
solved as well.

- An amplitude near threshold can be as small as it is: `S = 1 + i T` with T of size
  1e-170 keeps its slack, and so does a fixed part s_0 = 1 - 1e-340 next to r = 1,
  because the constants `r - Re s_0` and their like, in `D`, `Q` and on the diagonal of
  `C`, are formed exactly before anything is rounded, by the reader and by the final
  check alike (by the final check in `Q` when its coefficients too can be summed
  exactly).
- A factor common to the whole file does no harm: a file written throughout at 1e155 or
  at 1e-300 is solved like the same file at scale one.
- A constraint written at a scale far from that of the others is handled too: each row
  gets a weight of its own in the change of variables. Without the weights
  (`--row-weights off`), and where only such a constraint sees some direction, the run
  stops beyond a factor of about 1e150 and names the record. See `docs/LIMITS.md`,
  "Scales".

## SDPB matrix files (`--pmp`)

`build/scone --pmp FILE` reads the JSON file that `pmp2sdp` takes as its input. SDPB calls it
a polynomial matrix program, PMP, and scone's messages about such a file say "PMP" too.
`docs/SDPB.md` describes the switch from SDPB as a whole; this section is about the
reading.

**What is read.** The keys `objective`, `normalization` and
`PositiveMatrixWithPrefactorArray` at the top, and in every block the key `polynomials`:
a d x d matrix whose entries hold one polynomial for each variable of the file, each
polynomial a list of coefficients. The file has variables z_0, ..., z_N; it asks to
maximise objective.z subject to normalization.z = 1 and, for every block j, to the
matrix sum_k z_k M_jk being positive semidefinite. The smallest file of this kind, the
unit disc |z_1 + i z_2| <= z_0 with z_0 = 1 and the maximum of z_1 + z_2, which is
sqrt 2:

    {"objective": ["0", "1", "1"],
     "normalization": ["1", "0", "0"],
     "PositiveMatrixWithPrefactorArray": [
       {"polynomials": [[[["1"], ["0"], ["1"]],  [["0"], ["1"], ["0"]]],
                        [[["0"], ["1"], ["0"]],  [["1"], ["0"], ["-1"]]]]}]}

The other keys of a block (`DampedRational` or `prefactor`, `samplePoints`,
`sampleScalings`, `bilinearBasis` and the reduced ones) do not change the problem that
is solved. They are used only where SDPB uses them for the files of its output folder
(`docs/OUTPUT.md`, "The folder of `--outDir DIR`"). Other keys at the top are passed over.
One case ends the run: a block whose sample scaling is not a positive number. SDPB
imposes the block times that factor, which is then another constraint than the one
that scone solves, so a solve says so and ends with exit status 1 after its report
(`docs/LIMITS.md`, "Matrix files").

**Every polynomial must be a constant.** This is the form that an S-matrix bootstrap
problem has once unitarity and positivity are imposed at chosen energies: each block is
one sample. A file with a polynomial of degree one or more is refused:

    PMP parse error at byte 203: polynomial of degree > 0: only degree-0 (sampled) programs are supported

Whether a coefficient of degree one or above is zero is decided on the number as the
file has it: a coefficient of `1e-400` is not zero, and the file is refused. Constraints
that are polynomial in a continuous variable, the form for which SDPB was built, must be
sampled by whoever writes the file. A position in a matrix file is given as a count of
bytes from the start of the file, not as a line: such files are often one long line.

**The normalization.** One variable is removed through `normalization.z = 1`: the one
with the largest component of `normalization` in size (the first of them, if several
are equally large), as `pmp2sdp` does. The variables that are left are y, in their
order. With `normalization` (1, 0, 0), y is (z_1, z_2); with (0, 1, 0) it is (z_0, z_2);
with (2, -4, 1) it is (z_0, z_2) and z_1 follows from the other two.

A normalization that is not a unit vector is accepted, and the file is solved: (2, 0, 0)
fixes z_0 = 1/2, and (1, 0.5, 0) ties z_0 to z_1. Two things are done only for a unit
vector, that is one component equal to 1 and all others 0, such as (1, 0, ..., 0):

- two opposite 1 x 1 blocks are read as the equality they state (below);
- every coefficient is taken from the file as it stands. With another normalization
  each coefficient is a difference of two terms; where the two cancel it is computed
  again from the decimal numbers of the file, exactly, so that a coefficient is zero
  only if it is zero in the file.

**Two opposite 1 x 1 blocks are read as the equality they state**, as in the native
format: the blocks `[[[["0"], ["1"], ["-1"]]]]` and `[[[["0"], ["-2"], ["2"]]]]` say
z_1 = z_2, and the report has the line `1 pair of opposite 1 x 1 blocks is read as an
equality, v.z >= 0 and -v.z >= 0 as v.z = 0: blocks 1 and 2, counting from 0`. Blocks
are counted from 0, in the order of the file. With a normalization that is not a unit
vector the pair is found and left as it stands; the report says so, and the run is then
usually not solved, because the feasible set has no interior (`docs/SDPB.md`, "An
equality written as two opposite rows"). Opposite blocks of size 2 or more are not
looked for.

**Blocks that do not depend on the variables.** A block of constants is dropped if it is
positive semidefinite (`1 constant blocks dropped (0 of them NOT positive
semidefinite)`), and ends the run as infeasible if it is not (exit status 3). A block of
constants that is singular exactly, written in decimal fractions that are rounded when
they are read, such as [[1, 0.3], [0.3, 0.09]], is neither: the run stops with exit
status 1 and `block 1 (counting from 0): this block does not depend on the variables,
and 768 bits do not decide whether it is positive semidefinite. Raise --prec. (If the
block is singular exactly as the file gives it, no precision decides it.)` With binary
fractions, [[1, 0.5], [0.5, 0.25]], it is seen to hold. Leave such a block out of the
file.

**Where the reading is more lenient than `pmp2sdp`.** Tried against `pmp2sdp` 3.1.0:

- numbers without quotes, `[1]` for `["1"]`, are read; `pmp2sdp` refuses the file;
- of a block that is not symmetric the lower triangle is read; `pmp2sdp` refuses the
  file;
- a polynomial with a second coefficient that is zero, `["1", "0"]`, is read as the
  constant 1. `pmp2sdp` reads it as a polynomial of degree one; SDPB then finds the
  same optimum, and its output folder has another layout: for a 2 x 2 block, 6 numbers
  in `c_minus_By` and in `x_0.txt`, where scone writes 3.

A file without `normalization` is refused by both: scone refuses it when it reads it,
and with SDPB 3.1.0 `pmp2sdp` converts it and `sdpb` then stops with a failed assertion.

**What is refused**, each with exit status 1 unless another is named:

| the file | message |
|---|---|
| a polynomial of degree one or more | `PMP parse error at byte N: polynomial of degree > 0: only degree-0 (sampled) programs are supported` |
| no `objective`, no `normalization`, or the two of different lengths | `PMP file: objective/normalization missing or of different lengths` |
| a `normalization` of zeros | `PMP file: zero normalization vector` |
| no `PositiveMatrixWithPrefactorArray` | `PMP file has no PositiveMatrixWithPrefactorArray` |
| a block without `polynomials` | `PMP parse error at byte N: block without "polynomials"` |
| an entry with more or fewer polynomials than the file has variables | `PMP parse error at byte N: matrix entry with the wrong number of variables` |
| rows of different lengths; a matrix that is not square | `PMP parse error at byte N: ragged matrix`; `... non-square matrix` |
| a number that is no decimal number: `"1/3"`, `"1*^0"`, `"inf"` | `PMP parse error: bad number '1/3'` |
| text that is not JSON, or a file that ends early | `PMP parse error at byte N: expected '{'`; `... unterminated array/object` |
| a variable that is in no block | `variable 4 of the file (counting from 1): no inequality constraint depends on it. Every variable must appear in a constraint.` |
| a block of constants that is not positive semidefinite | `FILE, block 1 (counting from 0): this block does not depend on the variables, and it is not positive semidefinite: the problem is infeasible`, exit status 3 |
| two opposite 1 x 1 blocks with a constant of the wrong sign between them | `FILE, block 1 (counting from 0): this block and block 2 cannot both hold: ... the problem is infeasible`, exit status 3 |

Matrix files are a path for comparison and for existing pipelines. The native format
states more (equalities, discs with their two rows, coupled channels), lets the reader
decide more exactly, and takes the faster of the two ways to compute the change of
variables in more cases: a matrix file with blocks of both kinds takes it, under the
default, only where the scales of its rows, with their weights, lie within 2^40 of each other, and a native
file can keep it beyond, up to a limit that its run measures (`docs/HOW_IT_WORKS.md`,
section 2; `docs/SDPB.md`, "Speed"). `docs/SDPB.md`, "From a matrix file to the native
format", has the rules to go from one to the other.

## Two more files that scone reads

`--objectives FILE`: a list of objectives, each solved over the same constraints. Line 1
of the list says for which kind of problem file it is written: `scone-objectives 3` for a
native file (`--cone`), `scone-matrix-objectives 1` for a matrix file (`--pmp`), alone on
the line and with nothing before it, not even a comment. Then one objective on each line,
an optional `label:` and then the numbers of an objective as the problem file has them,
separated by blanks or tabs. For a native file these are n + 1 numbers, the constant
first and then the n coefficients, as on line 3 of the file:
`[label:] <b_0> <b_1> ... <b_n>`; for a matrix file, one number for each variable of the
file, N + 1 in all. Empty lines, and lines whose first character other than a blank is
`#`, are skipped. Lines without a label are called `obj0`, `obj1`, ..., counted from 0
over all objectives. No two labels may be the same, also not up to the case of their
letters, and a label has no `/`. The objective of the problem file itself is then not
solved. A list whose line 1 is not the first line of its kind, or is that of the other
kind, is refused at line 1, with exit status 1. Example, for a native file with n = 2:

    scone-objectives 3
    first: 0 1 0
    0 0 1

solves the maximum of y1 under the label `first` and the maximum of y2 under the label
`obj1`. When every objective is certified and the run ends with exit status 0, its last
line is `verdict: optimal, certified`.

`--eval-y FILE`: a first line `<n> 1`, then the n numbers of y, separated by blanks, tabs
or line ends: the layout of `y.txt`. For a matrix file n is the number of variables that
the normalization leaves, the n of its `y.txt`.

These two are files that a user writes. `--hot-start DIR` reads a binary file that an
earlier run of scone has written (`docs/OPTIONS.md`, "Starting from an earlier run").

## The files that scone writes

`--out DIR` writes `DIR/y.txt`, in the layout that `--eval-y` reads (a line `<n> 1`,
then the n components of y, one on a line), and `DIR/out.txt`, seven lines `key =
value;` with the keys of SDPB's `out.txt`. For a matrix file, `--outDir DIR` writes the
whole output folder of SDPB. Both are described file by file in `docs/OUTPUT.md`.
`--save-start DIR` writes the two files from which a later run on a similar problem can go
on (`docs/OPTIONS.md`, "Starting from an earlier run").

## Exit status

| status | meaning |
|---|---|
| 0 | solved: the result is certified (for `--objectives`: every objective) |
| 1 | a run that did not end as solved, or a file that is refused |
| 2 | a bad command line |
| 3 | no y satisfies the constraints: the file shows it when it is read, or its numbers show it when a centring meets constraints that cannot hold together, or the multipliers of the run prove it |
| 5 | a folder or a file of the output cannot be written: a folder is tested before any work, a file of the result can fail when the result is there |

With `--eval-y` nothing is solved: the status is 0 if the given y satisfies every
constraint of the file, and 1 if a constraint is violated or `--prec` bits do not decide
one. `docs/OUTPUT.md` has the full table, with what `out.txt` says in each case.
