# What "optimal, certified" means

scone maximises a linear function b.y of the unknowns y under the constraints of the
input file. This page says exactly what a run has established when it ends with the
line

    result: optimal to the requested tolerance, certified at high precision: ...

and exit status 0; what the other endings establish; and what none of them covers. The
page uses three words throughout. A point y is *feasible* when it satisfies every
constraint of the file. The *optimum* is the largest value that b.y takes on feasible
points. `--prec` is the number of bits at which the data are held and the checks of this
page are made: 768 by default, about 231 decimal digits.

## The claim

A certified run has established two things, both at `--prec` bits and neither on the
word of the iteration that produced the numbers:

1. the y that is written is feasible;
2. no feasible point has an objective above the printed upper bound.

The report prints the two numbers that follow from them:

    bound: b.y                         = 2.599999999995829642881657438531701652412e+00
    upper bound on the optimum         = 2.600000000000433624119355818101024438391e+00

(these are the two lines of one run of `examples/01_toy`, whose optimum is 13/5; the
digits beyond the gap differ from one machine to the next). The optimum of the problem
that the file states lies between them. They differ by less than the gap
that was asked: the relative gap, (upper bound - b.y) / max(1, |upper bound| + |b.y|),
is below `--gap`, which is 1e-12 by default. This is SDPB's formula for its
`dualityGap`, applied to the two bounds.

## The two printed numbers

**`bound: b.y` is a bound from below.** It is the objective at the y that is written,
less an allowance for what the evaluation of that objective leaves open: the rounding of
its products at `--prec` bits, the rounding of the y that is written, and what the
reader knows of an objective that it has rewritten (when it eliminates equalities, or
substitutes the normalization of a matrix file). For an ordinary file the allowance
shows in about the 230th digit. Because y is feasible, the optimum is at least this
number.

**`upper bound on the optimum`** is the number of the theorem below, with every
allowance added.

**Both are rounded to the safe side when they are printed.** The last digit of the
bound from below is rounded downwards, and the last digit of the upper bound upwards,
in the 40 digits of the report and in the some 230 digits of `out.txt`
(`dualObjective` and `primalObjective`). The digits that are printed are therefore
bounds themselves. Two small files show it. Maximise y under 1 - 3y >= 0: the optimum
is 1/3, and the report prints an upper bound of `3.333...334e-01`. A problem whose
equalities fix the value 1 - 1e-50 prints

    bound: b.y                         = 9.999999999999999999999999999999999999999e-01
    upper bound on the optimum         = 1.000000000000000000000000000000000000000e+00

Where the allowance of b.y is large enough to be seen next to the gap, a line under
`bound: b.y` gives the value as it was evaluated and what was subtracted from it.

## How the first claim is established

After the solve the input file is read again, and every constraint is evaluated in its
original form at the y that is written. Nothing that the solver derived is used: not
its elimination of the equalities, not its change of variables. Every value carries a
bound on its rounding error. A constraint counts as satisfied, or as violated, only when
that bound decides; otherwise it is "undecided", and the run is not a success. An
equality counts as satisfied when what is left of it is below 2^-(prec/2) of the size of
its terms. The line `feasibility of y, re-evaluated from the input file at 768 bits`
gives the count.

## How the second claim is established

Write the problem as: maximise b.y subject to s = c + A y in K. Here A is the matrix
whose rows are the rows of all constraints, c holds their constants, and K is a product
of cones of positive semidefinite matrices: the *slack* s_j of constraint j is a small
symmetric matrix that must be positive semidefinite (a linear inequality is a 1 x 1
matrix; `docs/HOW_IT_WORKS.md` lists the matrix of every record). A *multiplier* is a
positive definite matrix x_j for each constraint, and x.s is the sum over the
constraints of the traces of the products x_j s_j; it is never negative. At the optimum
of a well-behaved problem there are multipliers with A^T x + b = 0 and x.s = 0; they
are what SDPB calls x and X. Short of the optimum, define

    e     = A^T x + b      what the multipliers miss of their equation
    lam   = a lower bound on the smallest eigenvalue of every x_j
    sigma = a lower bound on the smallest singular value of A:  |A u| >= sigma |u|
    eta   = |e| / (sigma lam)

**Theorem.** Let y be feasible, with slacks s. If eta <= 1, every feasible point y*
has

    b.y* <= b.y + (1 + eta) x.s.

The proof takes three lines. With s* the slacks of y*, there is the identity
b.(y* - y) = e.(y* - y) + x.s - x.s*. The length of y* - y is at most
|A (y* - y)| / sigma, and |A (y* - y)| is at most (x.s + x.s*) / lam, because in every
block x^(1/2) (s* - s) x^(1/2) is the difference of two positive semidefinite matrices
whose traces are x.s* and x.s. Together: b.(y* - y) <= (1 + eta) x.s - (1 - eta) x.s*,
and the last term can be dropped when eta <= 1.

**How scone uses it.** It asks for eta <= 1/2, where the theorem needs 1, and declares
a run solved only if b.y + (1 + eta) x.s, with its allowances, is within the gap of the
bound from below. It takes the multipliers of the last iterate and, where they miss
their equation by too much, corrects them while keeping them inside the cone (the
report counts the "correction solves"). Then every quantity of the theorem is evaluated
afresh at `--prec` bits, each with a bound on its rounding. Only y and the multipliers
come from the iteration, and the theorem holds for any positive definite multipliers,
so their origin does not matter. No option moves the limit of 1/2.

**A second form, for a constraint that is far from active.** Such a constraint has a
tiny multiplier, and lam, the smallest eigenvalue of all, is then tiny although no
direction depends on that constraint. The theorem also holds with every block counted
at the smallest eigenvalue lam_j of its own multiplier: eta = |e| / mu, where mu^2 is
a lower bound on the smallest eigenvalue of the sum over the blocks of
lam_j^2 A_j^T A_j, and A_j holds the rows of block j. scone tries this form when the
first gives an eta above 1/2, and the report then says "(eta is |e| / mu here". The
unit disc |y1 + i y2| <= 1 next to the row 1e100000000 + y1 >= 0, which is nowhere
near active, is certified in this way: for the maximum of y1 + y2, lam is 9e-100000014
and mu is 5e-15.

**What the theorem does not need.** No distance to the optimum is estimated, and no
size of the feasible set is assumed: the set may be unbounded. An eta of at most 1 also
proves that the objective is bounded, so a problem whose objective grows without bound
cannot end as "optimal".

## The smallest example, with numbers

One unknown: maximise y under 1 - y >= 0 and y >= 0. The optimum is 1. As a file:

    scone-cone-problem 3
    n 1
    objective 0 1
    L 1 -1
    L 0 1

Here b = 1, the slacks are s_1 = 1 - y and s_2 = y, the matrix A is the column (-1, 1),
so |A u| = 1.414 |u| and sigma = 1.414, and for two positive multipliers x_1, x_2

    e = -x_1 + x_2 + 1.

*By hand.* Take the feasible point y = 0.999, with slacks (0.001, 0.999).

- The multipliers (1.0002, 0.0004) give e = 0.0002, lam = 0.0004 and
  eta = 0.0002 / (1.414 x 0.0004) = 0.354, below 1/2. Their x.s is
  1.0002 x 0.001 + 0.0004 x 0.999 = 0.0013998, and the theorem gives
  0.999 + 1.354 x 0.0013998 = 1.000895. The optimum, 1, lies between 0.999 and 1.000895.
- The multipliers (0.5, 0.0001) have a small x.s as well, 0.0006. Adding it to b.y, as a
  duality gap is usually read, would give 0.9996 as an "upper bound", which is below the
  optimum. They miss their equation by e = 0.5001, so eta = 0.5001 / (1.414 x 0.0001),
  about 3500: far above 1/2, and no bound is claimed. This is what eta is for.

*By the program.* `build/scone --cone FILE` on the five lines above ends certified,
with

    bound: b.y                         = 9.999999999997263348905356040722866593483e-01
    upper bound on the optimum         = 1.000000000000256884080371454357954160707e+00
    relative gap 2.653e-13  (in units of the objective: 5.31e-13 the complementarity xh.s of the certifying multipliers, ...
    certificate at 768 bits: eta = 1.58e-19 (limit 0.5), lam = 3.63e-13, sigma = 1.00e+00, |e| = 5.74e-32, 0 correction solves

(the digits beyond the gap differ from one machine to the next). The two bounds are
5.31e-13 apart, which is x.s, since eta is negligible; divided by
max(1, 1.0000 + 0.9999) this is the relative gap 2.653e-13. In the units of the file
the multipliers of this run are 1 + 2.57e-13 and 2.57e-13. The report prints lam and
sigma in the solver's own variables, in which the rows of A are orthonormal, so that
sigma is 1.00, and in which the objective vector has length one, so that lam, 3.63e-13,
is 1.414 times the 2.57e-13 of the file. (The report calls these "the units in which
the constraints stood before the solver brought them to unit size": the solver's
variables, before a second step that scales every block for the iteration.) eta is a
ratio and does not depend on these units, and neither do the two bounds.

Where the rows have no weights in the change of variables, as here, the sigma of a
report is 1.00 whenever the file has a linear row. A file in
which every constraint is a disc or a unitarity record prints `sigma = 1.41e+00`, the
square root of 2: the two rows of a disc, the real and the imaginary part of its
amplitude, each stand in two entries of its 2 x 2 matrix, and the length of A u counts
every entry. Where the rows have weights (`--row-weights`, the line `each row enters
that inner product with a weight of its own` of the report) it is the weighted rows that
are orthonormal, and sigma, which is about the rows themselves, is another number. If
the bound on it that follows from the weighted rows is below 1/64, sigma is computed
from a factorisation in its place. The report says which of the two it was, "from the
orthonormal rows of the change of variables" or "from a factorisation of the rows as the
solver holds them", and the next section says what the second means.

The paragraph "What is proved." of the report then lists what |e| consists of: 5.74e-32
as evaluated from the rows at 768 bits, plus 1.72e-230 for the rounding of that
evaluation, 2.70e-79 for what the rows that the solver holds can differ from the rows of
the file, and 2.58e-231 for what the objective vector that it holds can differ from
that of the file. The next section says where these come from.

## Which errors are counted

The claim is about the constraints and the objective **of the file**. Between the
decimal numbers of the file and the numbers on which the theorem is evaluated the
program rounds, eliminates and changes variables. Each of these steps hands on a bound,
and each bound is added on the side that weakens the claim: to |e|, to the upper bound,
against sigma, or against the bound from below. They are bounded term by term, which
means that every rounding has its own bound and the bounds are added up:

- the rounding of the numbers of the file to `--prec` bits, and what an elimination of
  equalities leaves of them: a coefficient that is what is left of two terms of 1e60
  is known to the rounding of those terms, not to the rounding of its own size, and is
  counted so;
- the objective, which is reduced through the equalities in exact fractions wherever
  rounded numbers would leave doubt;
- in a matrix file, the substitution of the normalization. And the storage of a block:
  a 2 x 2 block that states a disc has three entries and is built from two rows, so
  the reader keeps the two rows. It takes two entries for multiples of each other when
  they are so to 2^-256 (at the default precision); if they are not multiples exactly, the part of the block that
  is thereby left out is measured and counted;
- the change of variables, when exact integer products compute it (the default where
  it applies): each row that the solver holds is the row of the file in the new
  variables to 2^-261 of its size;
- the operations that bring every block to unit size;
- the evaluation of A^T x + b, of x.s and of b.y at `--prec` bits, and the eigenvalue
  bounds lam, which come from an elimination in numbers with error bounds;
- the rounding of the y that is written.

**Three things are covered by a standard estimate of their rounding, and not by a bound
on every term:**

1. **the change of variables, when Gram-Schmidt computes it.** What the rows that the
   solver holds can differ from the rows of the file is then the usual first-order
   bound on the backward error of an orthogonalisation.
2. **the lower bounds sigma and mu, when they come from a factorisation in the
   arithmetic of the iteration.** That is the case for mu always, and for sigma where
   the change of variables does not leave orthonormal rows: under `--metric unitarity`
   where it leaves rows out, and in many runs in which the rows have weights
   (`--row-weights`, the default). If such a bound were too
   high by a factor f, the true eta would be f times the printed one, and the printed one
   is as a rule many orders of magnitude below its limit: below 1e-9 in
   `examples/03_two_particles_2d`, where the limit is 0.5. A run with `--row-weights off`
   takes sigma from the orthonormal rows.
3. **the unknowns that the equalities of a native file eliminate, when they are
   computed again for the y that is written.** This concerns every native file with an
   `E` record. Each `E` record removes one unknown, and the solver works with the
   others. When y is written, the removed unknowns are computed from the others and
   rounded to `--prec` bits (the 231st digit). The check of y against the file uses
   those rounded numbers, and the theorem is evaluated on the unrounded ones; for the
   difference between the two nothing is added to the bounds.

The limit of 1/2 on eta, where the theorem needs 1, is a margin. It is not a bound on
these three. No file is known on which one of them makes a bound wrong.

The report says which of the three apply to a run. The first: the line
`preconditioning` says "change of variables by Gram-Schmidt". The second: the report
says "(eta is |e| / mu here", or says of sigma "(from a factorisation of the rows as the
solver holds them)" where it otherwise says "(from the orthonormal rows of the change of
variables)". The third: the head of the report says "N equalities eliminated ...". In
the run of the example above none of the three applies.

So this is a numerical certificate with stated allowances, not a formal proof.

## What the verdict does not say

It gives an interval for the optimum of the problem as the file states it. It says
nothing about

- **the physics that the file leaves out.** Unitarity imposed at sampled energies is
  unitarity at those energies. Whether the amplitudes are unitary in between, and
  whether the ansatz is large enough, are questions about the file.
- **the solution y beyond the bound.** The objective fixes y to the gap along one
  direction only. Along the others two correct solvers can differ by much more: by the
  square root of the gap where the binding constraints are curved, and without limit
  where the optimum is not unique.

`docs/OPTIONS.md`, "Options for tests and comparisons", describes an option,
`--gap-rule distance`, with which a run can end with exit status 0 and the words
"optimal ... by the ESTIMATE of --gap-rule distance". That is not this certificate, and
the line says so.

## Two exact verdicts that need no multipliers

- *The objective does not depend on y.* Every feasible point is then optimal. The line
  reads `... certified at high precision: the objective does not depend on y, and y
  satisfies every constraint`.
- *The equalities fix every unknown.* The one point that there is is checked against the
  file, and the line reads `the equalities fix every variable, and that point satisfies
  every constraint: it is the optimum`. Both bounds are printed; they are the ends of
  the interval in which the value is known, and the same number where it is known
  exactly.

## Exit status 3: no y satisfies the constraints

A run ends with exit status 3 only when it has proved that no y satisfies the
constraints of the file. There are two kinds of proof. One is made with multipliers, at
`--prec` bits, on the way to the optimum. Its report has the line

    result: NO SOLUTION: no y satisfies the constraints of the file, proved at 768 bits (see below)

with the numbers of the proof below it. The other is made in exact arithmetic on the
decimal numbers of the file. It prints one message, which ends with the words "the
problem is infeasible", and no line `result:`. A file for which both exist ends with the
one that comes first. The objective plays no part in either proof.

### Three rows, by hand

The inequalities y1 >= 1, y2 >= 1 and y1 + y2 <= 1 cannot hold together. As a file:

    scone-cone-problem 3
    n 2
    objective 0 1 1
    L -1 1 0
    L -1 0 1
    L 1 -1 -1

The slacks are s_1 = y1 - 1, s_2 = y2 - 1 and s_3 = 1 - y1 - y2, and their sum is -1 for
every y. Where the constraints hold no slack is negative, and neither is their sum. So
there is no such y. The weights 1, 1, 1 of this sum are multipliers x with A^T x = 0, and
the sum is x.s, which is then the same number, x.c, for every y. The proof with
multipliers is always of this kind: positive weights with which the constraints add up to
a negative number. (The weight of a disc or of a matrix is a positive definite matrix, and
its term in the sum is the trace of a product.)

*With weights that are a little off.* The multipliers of an iteration do not cancel y
exactly. Take the weights 1, 1 and 1.1. The sum is now -0.9 - 0.1 (y1 + y2), which is
positive where y1 + y2 < -9. The proof holds all the same: a y that far out has large
slacks, and if none of them is negative their sum is large too, larger than what the
small remainder 0.1 (y1 + y2) can make up. In numbers, suppose that y satisfies the
constraints, and write |s| for the root of the sum of the squares of its slacks.

- Every weight is at least 1 and no slack is negative, so x.s is at least |s|.
- At y = 0 the slacks are (-1, -1, 1), of length 1.732. From there to y they change by
  A y, whose length is at least |y| for these three rows. So |y| <= |s| + 1.732.
- Hence x.s = -0.9 - 0.1 (y1 + y2) <= -0.9 + 0.1414 |y| <= -0.655 + 0.1414 |s|.

Together |s| <= -0.655 + 0.1414 |s|, which no length satisfies.

### The theorem

Here x are multipliers, as before, and e is A^T x alone, without the b of the
certificate. lam and sigma are the lower bounds defined above, and eta is again
|e| / (sigma lam). Let y0 be any point and s0 = c + A y0 its slacks, and let |s| be the
root of the sum of the squares of all entries of all blocks, the length in which sigma is
measured.

**Theorem.** If eta <= 1 and

    x.s0 + |e| |s0| / sigma < 0,

then no y satisfies the constraints.

The proof is that of the three rows. Suppose that y satisfies the constraints, with
slacks s. In every block the trace of x_j s_j is at least lam times the trace of s_j, and
the trace of a positive semidefinite matrix is at least the root of the sum of the
squares of its entries: so lam |s| <= x.s. From y0 to y the slacks change by A (y - y0),
so x.s = x.s0 + e.(y - y0), and |y - y0| is at most |s - s0| / sigma, hence at most
(|s| + |s0|) / sigma. Together

    lam |s| <= x.s = x.s0 + e.(y - y0) <= x.s0 + |e| (|s| + |s0|) / sigma,

that is, (1 - eta) lam |s| <= x.s0 + |e| |s0| / sigma. For eta <= 1 the left side is not
negative, and the right side is: there is no such y.

With the weights 1, 1 and 1.1 and y0 = 0, lam and sigma are 1, |e| = eta = 0.1414, and the
number is -0.9 + 0.1414 x 1.732 = -0.655. With e = 0 the theorem is the statement with
which this section begins.

**How scone uses it.** After its first steps the multipliers of a path satisfy
A^T x + b = 0, so that e is -b. Where the constraints have no solution the multipliers
grow without bound (`docs/HOW_IT_WORKS.md`, section 3), and e becomes small against them.
When the numbers of the iteration look like a proof, the program takes the multipliers of
that iterate, with y0 the y of the same iterate, evaluates every number of the theorem at
`--prec` bits, and asks for eta <= 1/2, as in the certificate. With several objectives
the first path on which this succeeds ends the run. The three rows above end so, after
two iterations:

    multipliers x inside the cone are exhibited, those of [dd] after 2 path iterations, that no solution allows (...):
      |e| <= 1.00e+00 for e = A^T x, and x.(c + A y0) <= -6.67e+01 at y0, the y of that iterate;
      eta = |e| / (sigma lam) <= 1.51e-02 (limit 0.5), lam = 6.63e+01 a lower bound on the smallest eigenvalue of every multiplier, ...

These numbers are in the solver's variables, in which the rows are orthonormal and b has
length one. In those of the file the multipliers of this iterate are 54.14, 54.14 and
55.14, at y0 = (0.6665, 0.6665); for the same rows in a matrix file, `--outDir` with
`--writeSolution x,y` writes them. A reader can put them into the theorem: e = (-1, -1),
lam = 54.14, sigma = 1, x.s0 = -54.47, and the number is -53.65. In these variables eta is
0.026 in the place of 0.015; either is a proof.

The last line of the proof in the report names the constraints with the largest
multipliers, each with its share of the sum of the traces of all multipliers: here the
three rows, with a third each. For this line every constraint is first brought to unit
size, so that a factor in front of a constraint does not count. In a file with thousands
of constraints this is where to look for the contradiction.

**Multipliers that are raised first.** The multipliers of an iterate can lie so close to
the boundary of the cone that lam is too small for a proof. The 2 x 2 multiplier of a
violated disc, for example, is nearly of rank one. The program then adds a small
multiple of the unit matrix to every multiplier, corrects the result so that A^T x is
zero to many digits, and evaluates the theorem for what comes out. The report says "made
from those of [dd]" in the place of "those of [dd]". The unit disc `D 1 0 0 1 0 0 1` with
the row `L -3 1 1`, which says y1 + y2 >= 3, ends so, with an eta of about 1e-31.

**A second form, for a constraint that is far from active.** As in the certificate, every
block can be counted at the smallest eigenvalue lam_j of its own multiplier. |s| is then
the root of the sum of lam_j^2 |s_j|^2, and with the mu of the certificate and
eta = |e| / mu the same proof gives |s| <= x.s <= x.s0 + eta (|s| + |s0|). So no y
satisfies the constraints if eta <= 1 and x.s0 + eta |s0| < 0. The program tries this form
when the first proves nothing. The three rows next to a fourth, `L 1e100 1 0`, which says
y1 >= -1e100 and is nowhere near active, end so, with mu = 1.25e+09 and "eta = |e| / mu <=
7.97e-10".

**What is allowed for rounding.** The numbers carry the allowances of the section "Which
errors are counted", each on the side that weakens the claim: |e|, x.s0 and |s0| are
bounds from above, with the rounding of their evaluation and what the rows and constants
that the solver holds can differ from those of the file; lam, sigma and mu are bounds
from below. Of the three things that are covered by a standard estimate the first two can
apply here as well, and the report shows it in the same way: it says of sigma where it
comes from, and the second form, with mu, always rests on the second of them. The third
does not apply: the y that such a run writes is y0, and nothing is claimed of it.

**What the proof does not need.** No size of y is assumed: a solution far out is excluded
like any other. y0 can be any point, and the theorem holds for any multipliers inside the
cone, so nothing rests on the iteration that they come from.

**Where it cannot work.**

- *Next to a direction without end.* Let u be a direction, not zero, along which no
  constraint ever comes nearer to being violated: A u lies in the cone K. Then
  e.u = x.(A u) is at least lam |A u|, which is at least sigma lam |u|. So |e| >= sigma lam
  and eta >= 1, in the second form as well: no choice of the multipliers meets the limit
  of 1/2. For example, add to the three rows a third unknown and the row y3 >= 0, and
  maximise y1 + y2 - y3:

      L -1 1 0 0
      L -1 0 1 0
      L 1 -1 -1 0
      L 0 0 0 1

  The first three rows contradict each other as before, but y3 can grow for ever, and the
  third component of A^T x is the multiplier of the fourth row itself. The run ends with
  exit status 1. (By hand the theorem, which allows eta = 1, just reaches this example:
  the weights 1, 1, 1, 1 and y0 = (2/3, 2/3, 0) give eta = 1 and the number -0.42.) With
  a fifth row, y3 <= 1e6, the run ends with exit status 3: a bound on such a direction,
  even a wide one, lets the proof work, for the file with that bound. (In exact numbers a
  direction of this kind is all that can keep eta above 1/2. Where there is none, a
  problem without a solution always has multipliers inside the cone with A^T x = 0 and
  x.c < 0.)
- *Where the constraints miss a solution by less than the iteration can resolve.* Two unit
  discs whose centres are 2 + 1e-40 apart end with exit status 3. At 2 + 1e-60 they end
  with exit status 1 under the default `--work`, and with exit status 3 under
  `--work dd,mp192/dd,mp384`.
- *In the run of `--direct off`,* which does not try it (a hot start before that run does),
  and under `--gap-rule distance`.

### The four ways in exact arithmetic

These proofs are made in exact arithmetic on the decimal numbers of the file, as
fractions; no rounded number takes part in them, so "fails by 1e-240" is as infeasible as
"fails by 1". The run prints one message, with the lines (or, for a matrix file, the
blocks) and the words "the problem is infeasible". There are four ways to it. (The
*centring* of the fourth is the search for a point inside every constraint with which
some runs begin: `docs/HOW_IT_WORKS.md`, section 3.)

| what the file contains | example | the message names |
|---|---|---|
| a record that no y satisfies by itself: one that does not depend on y, or no longer once the equalities are used, and does not hold; in a native file also a matrix whose diagonal shows it for every y | `L -1 0 0`, which says -1 >= 0; a matrix of constants with a negative eigenvalue; the matrix [[-1, y1], [y1, y2]] | its line |
| equalities that contradict each other | `E 0 1 0` and `E 1 1 0`: y1 = 0 and y1 = -1 | the line of the second |
| two opposite inequalities with a constant of the wrong sign between them | `L 0 1 -1` and `L -1 -2 2`: y1 - y2 >= 0 and y1 - y2 <= -1/2 | both lines |
| constraints of which a centring finds a combination with positive weights that is zero for every y, while one of them cannot be zero | the unit disc `D 1 0 0 1 0 0 1` with `L -2 1 0`, which says y1 >= 2, under `--direct off` | their lines |

The first three are found when the file is read. The fourth is found by a centring, when
the slacks of some constraints shrink together: it then asks, in fractions, whether a
combination of those constraints with positive weights vanishes identically. If one
does, each term of it must be zero at a feasible point; a disc, a unitarity record or a
record of coupled channels whose weight is positive definite cannot be zero, because the
trace of its matrix is the same positive number for every y. With y1 >= 1 in place of
y1 >= 2 the disc and the row touch at one point: the problem is feasible, and the run
ends with exit status 1 and the advice to write these constraints as equalities
(`docs/LIMITS.md`).

A run centres under `--direct off` and under `--gap-rule distance`, for a list of
objectives, and where the direct start has given no result. So the disc with y1 >= 2
ends in the fourth way under either of these two options or with `--objectives`, and
otherwise by its multipliers. (`--no-center` takes the centring away: next to one of the
two options the disc ends with exit status 1.) The disc with y1 >= 1 + 1e-60 ends in the
fourth way under the defaults too: that is less than the path can resolve, and fractions
have no such limit.

The fourth way is a test, not a search. The combinations of the constraints that
vanish for every y form a linear space; the centring computes one basis of that space
and examines its members one by one. A combination with positive weights that is a sum
of several members, and none of them alone, is not found. Two discs that do not meet,
`D 1 0 0 1 0 0 1` and `D 1 -3 0 1 0 0 1` (the unit discs around 0 and around 3), are
such a case: a combination with positive definite weights exists, and this test does not
find it. The multipliers of the path do: under the defaults the two discs end with exit
status 3, after 4 iterations where y1 + y2 is maximised.

### Exit status 1 leaves the question open

Exit status 3 is a proof. A problem without a solution for which neither kind of proof is
found ends with exit status 1 and the line `NOT converged`, at a y that violates
constraints. The three rows next to y3 >= 0 end in this way, and so do, under `--direct
off`, the three rows alone and the two discs. For a matrix file the fourth way is not
tried. The report of such a run does not use the word infeasible: it says where the
centring failed, counts the violated constraints in the line `feasibility of y`, and
says in the paragraph "why no certificate" that either the problem has no solution or
the iteration stopped before it reached one. It does not decide which.

## When a run ends without the certificate

Such a run, unless it has proved that there is no solution (the section before this
one), ends with exit status 1 and says which of the two claims it has. The report prints
one paragraph that starts "why no certificate", and that paragraph names a remedy
wherever the numbers of the run establish one. The cases, by the line `result:`.

**`NOT solved to the requested tolerance: the certificate holds, and its upper bound is
not within the gap asked`.** Both claims hold, and both printed bounds are proved: the
optimum lies between them. They are only further apart than `--gap` asks. The paragraph
"why no certificate within the gap asked" says why:

- *The iteration stopped before the end of the path at its iteration limit.* The
  program names a larger `--maxit`. `examples/01_toy` with `--maxit 3` ends with two
  proved bounds 1.7e-6 apart, 2.5999989 and 2.6000007, and the sentence "a larger
  --maxit lets it go on".
- *The last entry of the precision ladder came to the end of its digits.* The ladder is
  the option `--work` (`docs/HOW_IT_WORKS.md`). The program names the ladder that goes
  further, for example `--work dd,mp256`. With the default ladder it adds such an
  entry by itself, so this is met only with a `--work` that was given:
  `examples/03_two_particles_2d` with `--gap 1e-25 --work dd` ends in this way, with
  bounds that agree to 21 digits.
- *An allowance of the two bounds is larger than the gap leaves room for.* No further
  iteration changes that. The paragraph names the largest part of the allowance and the
  option that makes it smaller: a higher `--prec`, with the number of bits, where the
  part is what the reader knows of the objective or of the rows; `--ortho gs` where it
  is the 2^-261 of the exact products of the change of variables.

**`NOT solved: no certificate. y satisfies every constraint, so b.y is a bound from
below; no upper bound is established`.** The first claim holds and the second does not.
`bound: b.y` is a valid bound from below, the report prints `upper bound on the optimum
= none`, and nothing says how far the optimum lies above the bound. The paragraph "why
no certificate" gives eta, lam and |e| and one of these reasons:

- *What the multipliers miss is a rounding or an allowance.* The remedy is named: "A
  higher --prec makes it smaller: --prec N", or "--ortho gs holds them to the bits of
  --prec". Example: maximise y1 - 1e-100 y2 with |y1| <= 1 and y2 >= -1. The optimum,
  1 + 1e-100, has a multiplier of 1e-100, and the certificate then needs the rows to
  better than the 2^-261 = 3e-79 of the exact products. The run ends without a
  certificate at the right b.y, the report names `--ortho gs`, and with that option the
  file is certified.
- *The reader of a matrix file left too much of a block out.* The report names the
  block and says that no `--prec` changes that; the native format keeps every row.
- *The problem itself has no multipliers of the kind that the theorem needs,* or only
  ones too small for the precision. The paragraph says so, and that no option changes
  it. There are three kinds: a direction of the feasible set along which the objective
  does not change, an optimum that is approached and never attained, and an optimum on
  a face of the feasible set that is very long. `docs/LIMITS.md` has an example of each.
- *The objective may have no bound.* The iteration then travels: `bound: b.y` is a
  number such as 1e+350, and the paragraph says "the objective may have no bound along
  a direction of the feasible set". In the file a constraint is missing.
- *The iteration stopped before the end of the path,* with multipliers that are not near
  a solution of their equation. Nothing is named, because the numbers of the run do not
  say what would help; a line "a likely reason of the failure" names a constraint
  written at a scale far from the others, if there is one.
- *The multipliers were lost at the last digits of an entry of the ladder.* The
  paragraph says "the iteration lost them at the last digits of [dd]", with the entry in
  the brackets. Where the program names a ladder with one more entry, pass it. It does
  not always name one: a ladder that ends in multiple precision, such as
  `--work dd,mp256`, or the default ladder, is then the remedy (`docs/LIMITS.md`, "The
  precision ladder and the fast QR route").

**`NOT converged to the requested tolerance`, `the iteration converged but the
high-precision checks FAILED`.** Neither claim is established. As a rule the line
`feasibility of y` counts constraints that are violated at the y that is printed; then
`bound: b.y` bounds nothing, because the bound from below needs a feasible y. Either
the problem has no solution, or the iteration stopped too early; the report says where
it stopped. The other way to these lines is a multiplier that lies outside its cone,
which the line `multipliers` counts: if the line `feasibility of y` then counts 0
constraints violated and none undecided, `bound: b.y` is a valid bound from below all
the same. In both cases the report prints `upper bound on the optimum = none`.

A report of the first kind can also say "the multipliers pass the certificate", and
then adds that nothing follows from that without a y that satisfies the constraints.
It is indeed no good news about the problem. The theorem bounds the optimum from a
feasible y; with a y that violates
constraints its multipliers bound nothing. For a problem without a solution that is not
recognised as one they are a common outcome: the three rows next to y3 >= 0 of the
section "Exit status 3" end with these words.

**`the iteration converged, but y is NOT verified: the precision does not decide every
constraint (raise --prec)`**, and the like for equalities that are satisfied to fewer
digits than the check asks. No constraint is found violated, and `--prec` bits do not
decide all of them. The remedy is in the line: a higher `--prec`.

**`the equalities fix every variable, ...; the objective there is NOT known to the gap
asked (raise --prec)`.** The point is feasible, and the two numbers that are printed
enclose its objective; they are further apart than the gap.

## The verdicts in one table

| y against the file | the upper bound | the line `result:` begins | exit status |
|---|---|---|---|
| feasible | proved, within the gap | `optimal to the requested tolerance, certified at high precision` | 0 |
| feasible | proved, not within the gap | `NOT solved to the requested tolerance: the certificate holds` | 1 |
| feasible | none | `NOT solved: no certificate` | 1 |
| a constraint is violated, or a multiplier lies outside its cone | none | `NOT converged to the requested tolerance`, or `the iteration converged but the high-precision checks FAILED` | 1 |
| a constraint is undecided at `--prec` bits | none | `the iteration converged, but y is NOT verified` | 1 |
| the one point that the equalities leave is feasible | the value itself | `the equalities fix every variable, and that point satisfies every constraint` | 0, or 1 if the value is not known to the gap |
| no y is feasible, as multipliers prove | none | `NO SOLUTION: no y satisfies the constraints of the file, proved at 768 bits` | 3 |
| no y is feasible, as the numbers of the file prove in exact arithmetic | | no line `result:`; a message that ends "the problem is infeasible" | 3 |

A run that ends with exit status 0 in the first row (every objective) or in the row of
the one point that the equalities leave ends with the line `verdict: optimal, certified`,
after its results; no other row has that line.

In `out.txt` an upper bound is a number only in the rows where it is proved; otherwise
`primalObjective` and `dualityGap` are `inf`, and SDPB's words `found primal-dual
optimal solution` are written only in the rows of exit status 0 (`docs/OUTPUT.md`,
`docs/SDPB.md`).
`docs/OUTPUT.md` lists every line `result:`.
