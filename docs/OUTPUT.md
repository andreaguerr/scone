# What scone writes: the report, the two bounds, the output files

scone prints a report on the standard output and, when asked, writes files:

- `--out DIR` writes two files, `out.txt` and `y.txt`, for either kind of input;
- `--outDir DIR` writes, for an SDPB matrix file (`--pmp`), the output folder that SDPB
  writes for that file, in SDPB's layout.

**The rule for a script.** Test the exit status, and give each run a folder of its own
or delete the folder before the run. The exit status is 0 for "optimal, certified", 1
for any other failure, 2 for a bad command line, 3 for a file shown to be infeasible,
and 5 for an output file that cannot be written. After a solve:

- Exit status 0: the problem is solved and the result is certified (the solution is
  checked against the input file, and its upper bound proved, at high precision). Every
  file that the run writes is written, `out.txt` last. Such a run, when every objective
  is certified, ends its report with the line `verdict: optimal, certified`.
- Exit status 1: the run did not end as solved, or the file was refused. Read `out.txt`
  first: with text, it says how the run ended and which bounds are proved, and the
  other files of the run are complete next to it; an `out.txt` without text, or none,
  means that the run left no result.
- Any other exit status: do not use the files in the folder; the result of this run can
  be missing or incomplete.

A folder that is used again keeps the files of the earlier run, other than `out.txt`,
that the new run does not write, also after exit status 0: its `z.txt`, for instance,
when the new run is asked for `y.txt` and not for `z.txt` (`--writeSolution`, below).
After exit status 2 or 5 it can keep the `out.txt` of the earlier run too, with its
text. With `--objectives`, which solves for several objectives in one run, every
objective has a folder and an `out.txt` of its own. The sections "How a run can end"
and "Exit status, in one table", at the end of this page, have every case, and the one
option, kept for comparisons, with which 0 does not mean certified.

This page goes through the report from top to bottom, with the report of
`examples/01_toy` as the example (`examples/01_toy/expected_output.txt`), then says what
the two printed bounds are, then describes the files, and ends with one table: every way
a run can end, with its exit status and what `out.txt` says. Times are shown as `...`
on this page. The numbers are those of one run. On another machine every number at the
level of rounding differs: the residual columns of the two tables, `eta`, `|e|`, the
allowances, and the digits of the two bounds and of y beyond the gap. (On Linux with
GCC and on macOS with Apple clang the two bounds of the example agree in their first 25
digits; the gap asks for 12.)

Three words first.

- A **block** is one constraint as the solver holds it: a small real symmetric matrix
  that must be positive semidefinite. A linear row is a 1 x 1 block, a disc or a
  second-order cone a 2 x 2 block, a matrix record a larger one
  (`docs/HOW_IT_WORKS.md`, section 1).
- A **constraint row** is one affine function a.y of the unknowns that enters a block. A
  linear row is one row. A disc has two, the real and the imaginary part of its
  amplitude. A symmetric d x d matrix has up to d (d + 1) / 2.
- An **entry of `--work`** is one arithmetic in which iterations are run: `dd`
  (double-double: two machine numbers for one number of about 32 digits) first, and
  `mp192/dd` (192 bits, with factorisations in double-double) if `dd` does not arrive.
  Every line of the iteration starts with the entry in brackets, `[dd]`. The report also
  calls the run of one entry a stage.

Two lines about the reading of the file are printed on the standard error, before the
report, unless `--quiet` is given. For the example: `1 equalities: 1 variables
eliminated, 0 equalities not used` and `read 4 blocks: 1 unitarity; 1 discs; 2 linear; 6
rows, 3 variables`. They say what lines 4 and 5 of the report say. `--quiet` also leaves
out the two tables of the iteration.

## The head

    scone 0.3.0: problem.cone
      threads 2; --prec 768 bits: the precision of the data and of the final checks (...)
      native cone problem; metric from all constraint rows, in the units of the file
      1 equalities eliminated 1 of the 4 variables
      variables 3; blocks 4 (1x1: 2, 2x2: 2, larger: 0); constraint rows 6
      block reduction: 0 blocks depend on fewer amplitudes than matrix entries (0 rows saved of 6)
      read + reduce: ...
      preconditioning: ... (change of variables by exact products modulo primes: ...); metric from 4 bounding blocks (6 rows); cancellation depth of the basis ~ 2^0 (1e0)

| line | what it says |
|---|---|
| `scone 0.3.0: problem.cone` | the version of the program, which `build/scone --version` also prints, and the input file as it was named on the command line. Every report begins with this line: keep it with a result |
| `threads`, `--prec` | the number of threads, and the precision at which the file is held and the answer is checked |
| `native cone problem; metric from ...` | the input format, and the rows over which the change of variables sums its inner product (`--metric`). A matrix file has no such line |
| `each row enters that inner product with a weight of its own, from 2^-100 to 2^-1 (--row-weights off: without them)` | only where the rows have weights (`--row-weights`, `docs/HOW_IT_WORKS.md`, section 2, "A weight for each row"): the smallest and the largest number by which a row is multiplied. For the example above there is no such line: all its weights would lie within 2^12 of one, and then none is used |
| `1 equalities eliminated 1 of the 4 variables` | each equality removed one unknown. Lines of the same kind may follow, one for each thing that the reader did to the file: a pair of opposite inequalities read as an equality, a record that does not depend on y and was dropped (`docs/FORMAT.md`, "What is done with the file before the solve") |
| `the weights of the rows are not used: 1 row of raised weight sees a direction that no other row sees, and the file was read again without them` | after the change of variables: the weights were given up, for the reason that the line says, and the run is that of `--row-weights off` from there on |
| `variables 3; blocks 4 (...); constraint rows 6` | the problem as the solver holds it: the unknowns left after the equalities, the blocks by size, and the rows |
| `block reduction` | how many blocks are built from fewer independent rows than they have entries, and how many rows that saves. A 2 x 2 block of a matrix file that states a disc has three entries and two independent rows. In a native file a disc is stored with its two rows from the start, and the count is 0 |
| `read + reduce` | the time of the reading |
| `preconditioning` | the one-time change of variables: its time, and which of the two ways computed it (`docs/HOW_IT_WORKS.md`, section 2). If it was Gram-Schmidt, a line `Gram-Schmidt because ...` gives the reason, and, in a run that measured a limit beyond 2^40, what was measured. A line `exact products kept beyond their first limit of 2^40: ...` says that the exact products were used on a file whose scales lie further apart than 2^40, with the spread of the scales, the line that stands furthest out, the bound that was measured and the limit that it gives; `from a second computation with 120 bits` in it means that the file was read twice |
| `NOTE: this is the second attempt on this file. ...` | only in the report of a second attempt (`docs/HOW_IT_WORKS.md`, section 2; `docs/SDPB.md`, "A second attempt on a matrix file"). It stands as the third line, and says what the attempt before it did and what this one does differently: `In this attempt no block is taken for bounding` on a matrix file, `In this attempt the exact products of the change of variables are kept only while the scales of the file lie within 2^40` after exact products kept beyond 2^40. Read the result, the exit status and the files from the last report. The run that follows a run of the default on a matrix file with blocks of both kinds, below the NOTE of the next row, has no such line: it is the run of the same command line under `--metric unitarity`, and only the second attempt of that run, where it makes one, has the line |
| `NOTE: the run above read this file with its inner product over all rows (--metric all): ...` | a line of its own, before the head of a report, after a run under the default on a matrix file with blocks of both kinds that did not end with a certificate within the gap asked, or stopped in its change of variables: it says which blocks the reader took for bounding and how their rows entered the inner product, and that everything below it is the output of the same command line under `--metric unitarity`, that run's own second attempt included (`docs/SDPB.md`, "A second attempt on a matrix file", quotes it whole). Read the result, the exit status and the files from the last report |
| `NOTE: in the run above each row of the constraints entered the inner product of the change of variables at a size of its own (--row-weights on, the default), ...` | a line of its own, before the head of a report, after a run with weights of the rows that ended without a certificate within the gap asked, or stopped in its change of variables: everything below it is the output of the same command line with `--row-weights off`, its own second attempts included. It can follow a run on either kind of file. Read the result, the exit status and the files from the last report |
| `NOTE: --row-weights on has no effect in this run: ...` | only where the option was named on the command line and cannot apply: the line says why |
| `NOTE: the developer setting ... is in force` | a variable of `docs/DEVELOPING.md` was set: the run is not the solver as this page describes it |
| `metric from 4 bounding blocks (6 rows)` | the blocks and rows over which the inner product of the change of variables is summed. For a native file these are all of them. For a matrix file they are the blocks that bound the size of an amplitude, such as discs (the report also calls them norm-bounded), as the reader took them for bounding: under `--metric unitarity`, and under the default for a file in which the reader took every block or none (`metric from 0 bounding blocks (0 rows)`, or `metric from all 5 rows` where the rows have weights: the inner product is then over all rows) |
| `metric from all 129 rows (--metric all: the 78 rows of 39 bounding blocks, in the frame in which they bound the unknowns, and the 51 rows of the 8 other blocks)` | the same, for a matrix file with blocks of both kinds under the default, `--metric all`: the inner product is over all rows, the bounding blocks in the frame in which they bound the unknowns and every other block with its own rows (`docs/SDPB.md`, "A second attempt on a matrix file"; `docs/OPTIONS.md`, `--metric`) |
| `cancellation depth of the basis ~ 2^0 (1e0)` | how many bits (in parentheses: decimal digits) the unknowns of the file cancel against each other in the constraint rows. `--prec` must be well above it: a WARNING is printed when the depth is more than 60% of `--prec` |

## The first table: centring

    [dd] centring:  it   decrement   resid(s)   resid(x)  centrality          step-s step-x    |y|      time

The iteration starts by moving to a point well inside all constraints: a point of the
central path. The multipliers are the dual variables of the problem, one small matrix
x_j for each block; the block itself, evaluated at y, is called its slack s_j. The
central path is the curve of points at which every product x_j s_j is the same multiple
mu of the unit matrix; it ends at the optimum, where mu is zero.

| column | meaning |
|---|---|
| `it` | the number of the iteration |
| `decrement` | the Newton decrement: the length of the next Newton step, measured in the metric of the problem at the current point. The point counts as centred when it is below 0.1 |
| `resid(s)` | the largest entry of s - (c + A y): how far the slacks that are carried differ from the constraints evaluated at y |
| `resid(x)` | the largest component of A^T x + b: what the multipliers miss of their equation |
| `centrality` | the smallest and the largest eigenvalue of the products x_j s_j, divided by mu. Both are 1 on the central path |
| `step-s`, `step-x` | the fraction of the Newton step that was taken, for y and the slacks and for the multipliers. It is below 1 when the full step would leave the cone |
| `\|y\|` | the length of y in the solver's variables |
| `time` | seconds since this table began |

## The second table: along the path to the optimum

    [dd]  it      mu           c.x                   b.y          cert.gap     rho    A^Tx+b  c+Ay-s   step-y step-x    time

| column | meaning |
|---|---|
| `mu` | the complementarity x.s (the sum of the traces of the products x_j s_j) divided by the total size of the blocks. It goes to zero at the optimum |
| `c.x` | the objective of the multipliers, which SDPB calls the primal objective. Once the multipliers satisfy their equation it lies above the optimum and comes down to it |
| `b.y` | the objective of the file at the current y, as the iteration evaluates it |
| `cert.gap` | the relative gap that this point could claim if it were offered to the certificate now: (1 + rho) x.s, relative to max(1, the sizes of the two bounds) |
| `rho` | how far the multipliers are from satisfying their equation A^T x + b = 0: the size of what they miss, r = A^T x + b, measured against the multipliers themselves, sqrt(r^T M^-1 r) with M = A^T (x (x) x) A. A number without units, which plays in the iteration the part that eta plays in the certificate. It has nothing to do with the option `--rho`. A point is offered to the certificate when `cert.gap` is below `--gap` and `rho` is at most 1/2 |
| `A^Tx+b` | the largest component of A^T x + b |
| `c+Ay-s` | the largest entry of c + A y - s |
| `step-y`, `step-x` | the fractions of the step that were taken |
| `time` | seconds since this table began |

The tests of the iteration are cheap and provisional. The verdict rests on the
certificate and on the check against the file, which follow.

## After the tables

    [dd] centred on the path at mu = 3.735e+00 in 4 Newton iterations
    [dd] path following: target reached after 10 iterations; stage time ... (path: scaling ..., Schur ..., Cholesky ..., rest ...)

One or two lines for each entry of `--work` sum up what it did: where the centring
ended, how the path ended (`target reached`, or the reason why the entry stopped), and
where its time went (the scaling of the blocks, the Schur complement, its factorisation,
the rest). Lines that may follow:

- `the last iterations factorised through QR (Schur complement too ill-conditioned for
  Cholesky)`: the matrix of the Newton system became too ill-conditioned for a Cholesky
  factor, and the factor was taken from the scaled rows instead (`docs/HOW_IT_WORKS.md`,
  section 5). A line `... factorisations through QR ...` then counts how the factors
  were computed (`--qr`, `docs/OPTIONS.md`).
- `the certificate holds at 768 bits (eta = ...), and its upper bound is not within the
  gap asked (relative gap ...): not yet`, then `this entry goes on from that point`: a
  point was offered, the certificate holds there, and the path goes on because the gap is
  not yet reached.
- `the certificate at 768 bits refuses this point`: a point passed the cheap test and
  not the certificate; the path goes on.
- `One more entry is added to the ladder, mp384 (multiprecision throughout; --work
  dd,mp192/dd,mp384 names the ladder)`: the default `--work` came to the end of its
  digits at a point where the certificate holds and the gap is not yet reached, and
  scone goes on with more bits. It does so only when `--work` was not given.

`examples/03_two_particles_2d` with `--gap 1e-60` shows the first, the second and the
last of these lines.

Where the path from the generic start ends without a result that the run can report as
solved, after it showed the sign of a solution far from the start
(`docs/HOW_IT_WORKS.md`, section 3, "A solution far from the start"), these lines follow
as well:

- `NOTE: the path from the generic start has ended after 200 iterations without a result
  that the run can report as solved.` Then what the program saw on that path (`25
  iterations in a row, the iterations 89 to 113 of the entry [dd], at each of which c +
  A y - s was below 1e-12 ... rho was above 10 ... and both step lengths were below
  0.2`), the starting slack that is tried next (`The generic start is made again, from
  the first entry of --work, with the starting slack 1e+06; nothing of the path above is
  used.`), and where the lines of that start end. This NOTE stands once for an
  objective, after the lines of its first path from the generic start.
- `[dd] generic start ...: ended by the watch after 96 iterations (the next NOTE says
  what it saw)`: on a larger start, the entry was ended because it showed the sign again
  for 25 iterations in a row. It stands in the place of the line that says how an entry
  ended.
- `NOTE: the path from the generic start with the starting slack 1e+06 is left after 96
  iterations ...`, where the watch has ended its entry of `--work`, or the same NOTE with `ended after` and the
  reason why the start gave no result: one NOTE for every larger start that gave no
  result, each followed by the starting slack that is tried next. After the third it
  says `No larger starting slack is tried`, and that the generic start is now made once
  more as the run made it first: the lines of the first path are then repeated (times
  apart), and the result of this objective follows them.
- `NOTE: this result is that of the generic start with the starting slack 1e+06.
  Before it the generic start was made 1 time without a result that the run can report
  as solved ...`: after the line of the path iterations, where a larger start gave the
  result.
- `NOTE: for this objective the generic start was made 5 times. ...`: after the line of
  the path iterations, where no larger start gave a result and the result is that of the
  first start made again.

The line `N path iterations` counts the start that gave the result (and a path from a
centred point before it); the NOTEs carry the iterations of the other starts. A report
without these NOTEs is the report of a run in which no larger start was made.

The output of a run can hold up to three reports, and on a matrix file up to four
(`docs/HOW_IT_WORKS.md`, section 2; `docs/SDPB.md`, "A second attempt on a matrix
file"). One NOTE stands between two of them, and the lines of the result are those below
the last line that begins `scone 0.3.0:`.

## The result

    result: optimal to the requested tolerance, certified at high precision: no point that satisfies the constraints has an objective above the upper bound (see below)
      bound: b.y                         = 2.599999999999103981654908774515202599887e+00
      upper bound on the optimum         = 2.600000000000481272622984190258033887190e+00
      relative gap 2.649e-13  (in units of the objective: 1.38e-12 the complementarity xh.s of the certifying multipliers, 1.51e-28 for eta
        and for rounding)
      certificate at 768 bits: eta = 1.10e-16 (limit 0.5), lam = 5.82e-15, sigma = 1.00e+00, |e| = 6.40e-31, 0 correction solves (...)
        What is proved.  ...
      feasibility of y, re-evaluated from the input file at 768 bits: 0 of 4 constraints violated
        (2 discs, 2 linear; 2 saturated; smallest relative slack 1.28e-14 at line 13)
        1 equalities: 0 not satisfied; largest residual relative to its terms 0.0e+00
      multipliers: 0 of 4 outside the cone
      |y|: 1.523e+00 in the solver's variables, max 2.600e+00 in the original basis
      10 path iterations; solve ... + checks ...
      wrote out/out.txt and y.txt

    time: read ... + precondition ... + 1 objective(s) ... = ...
    verdict: optimal, certified

| line | what it says |
|---|---|
| `result:` | how the run ended, in words; the section "Every line `result:`" lists every one |
| `bound: b.y` | the bound from below: the objective of the file at the y that is written, the constant of the objective included, less a small allowance, with its last digit rounded downwards. If y satisfies the constraints, the optimum is at least this. The next section has the details |
| `upper bound on the optimum` | the number that the certificate proves, with its last digit rounded upwards: no y that satisfies the constraints has a larger objective. `none`, with the reason, if nothing is proved |
| `relative gap` | (upper bound - bound) / max(1, \|upper bound\| + \|bound\|), on the two numbers above. In parentheses its two parts, in units of the objective: the complementarity xh.s of the multipliers xh that certify, and what eta and rounding add |
| `certificate at 768 bits` | the four numbers of the certificate (`docs/CERTIFICATE.md`): `eta`, which must be at most 0.5; `lam`, a lower bound on the smallest eigenvalue of every multiplier; `sigma`, a lower bound on the smallest singular value of the constraint rows; `\|e\|`, what the multipliers miss of their equation. A correction solve is one linear solve that moved the multipliers of the iteration closer to their equation |
| `What is proved.` | the same in words, with the terms that add up to `\|e\|` and the allowances that were added to the upper bound and subtracted from b.y. A line `(eta is \|e\| / mu here ...)` says that the certificate weighed every block with its own multiplier. The paragraph ends by saying where the certifying multipliers xh came from: "those of the iteration, as they are" when the multipliers of the last iterate passed unchanged, or "corrected for what these miss of their equation" when the certificate first moved them closer to their equation. The certificate holds for the xh that came out, whichever it was |
| `feasibility of y` | the file was read again and every constraint evaluated at the y that is written: how many are violated and, on a further line, how many are undecided because their slack is below what `--prec` resolves |
| `(2 discs, 2 linear; 2 saturated; smallest relative slack ... at line 13)` | the constraints by kind. `saturated` counts the constraints other than linear rows whose slack is below 1e-6 of their size: they are active at this solution. Then the constraint that is closest to its boundary, with its line in the file. The relative slack is (2 Im T - \|T\|^2) / \|Im T\| for `U`, with T = g.y; 1 - \|S\|^2 / r^2 for `D`; the value over the size of its terms for `L`; (t - \|z\|) / (\|t\| + \|z\|) for `Q`; the smallest pivot over the largest diagonal entry for `P`, `H` and `C` |
| `1 equalities: 0 not satisfied; ...` | the `E` records at y, with the largest residual relative to the size of its terms |
| for a matrix file: `0 of 6 blocks violated`, then `(smallest pivot of a block, relative to its largest diagonal entry: ..., in block 4, counting from 0)` | the same check on the blocks of the matrix file. The pivot is the number that decides the sign of a block in an elimination. If two opposite 1 x 1 blocks were read as an equality, two more lines name them and say that they hold as an equality does, to 2^-384 of the size of their terms at 768 bits |
| `multipliers: 0 of 4 outside the cone` | the multipliers that certify are positive semidefinite, each checked with a bound on its rounding |
| `why no certificate` | printed only when the run is not solved: the numbers that stood in the way and, where they show one, the remedy. In a run whose y violates constraints the paragraph says that either the problem has no solution or the iteration stopped before it reached one. Where it adds "The multipliers of this point do pass the certificate", it also says that nothing follows from that: the certificate bounds the optimum only from a y that satisfies the constraints (`docs/CERTIFICATE.md`, "When a run ends without the certificate") |
| `\|y\|: ... in the solver's variables, max ... in the original basis` | the length of the solution after the change of variables, and the largest component of y in the unknowns of the file |
| `10 path iterations; solve ... + checks ...` | the iterations of the second table over all entries, and the times of the iteration and of the final checks |
| `wrote out/out.txt and y.txt` | the two files of `--out`. The folder of `--outDir` has a line of its own after this one: `wrote DIR: the output folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json and the files of --writeSolution x,y)`, with the list as it was given. Each line is printed when everything that it names is written, and not otherwise |
| `time:` | the times of the reading, of the change of variables and of the solves |
| `verdict: optimal, certified` | the last line of a run that ends with exit status 0 and whose every objective is certified (the first two rows of "Every line `result:`", below, and the row of equalities that fix every variable whose value is known to the gap). A run that ends in another way has no such line, also one whose result is certified and that then ends with exit status 5 or 1 because a file of the result cannot be written or the folder of `--outDir` is not given for the file ("How a run can end", below): its line `result:`, or a message, says how it ended |

A line that starts with `NOTE:` or `WARNING:` says in a full sentence what about the
file or the run deserves attention.

## The two bounds

Every result has two numbers, and what is printed of them can be relied on digit by
digit.

**`bound: b.y`, the bound from below.** scone evaluates the objective of the file at the
y that it writes. From that value it subtracts an allowance for everything that the
evaluation leaves open: the rounding of the products v_k y_k at `--prec` bits, the
rounding of the y that is written, and what the reader knows of an objective that it
has reduced through equalities or through the normalization of a matrix file. For an ordinary file at 768 bits this allowance is in
the 230th digit: in the example, 2.3e-230. The result is then printed with its last
digit rounded downwards. So, whenever the line
`feasibility of y` counts 0 constraints violated and none undecided, the optimum is at
least the number that is printed, to its last digit.

**`upper bound on the optimum`.** The certificate exhibits multipliers xh inside the
cone and bounds what they miss of their equation. It proves that every point y* that
satisfies the constraints has b.y* <= b.y + (1 + eta) xh.s (`docs/CERTIFICATE.md`). The
upper bound is that number with its own allowances added, printed with its last digit
rounded upwards. The report of the example gives these allowances as 3.02e-78 in all,
far below the gap. No point that satisfies the constraints has an objective above the
number that is printed.

**What "optimal, certified" asserts.** The line `result: optimal to the requested
tolerance, certified at high precision` is printed only when three things hold
together, and the exit status is then 0 unless the run ends in another way ("How a run
can end", below, has the cases):

1. the y that is written satisfies every constraint of the file, read again and
   evaluated at `--prec` bits with a bound on every rounding;
2. the certificate holds at that precision: multipliers inside the cone, eta at most
   1/2;
3. the two printed bounds are within `--gap` of each other: (upper bound - bound) /
   max(1, |upper bound| + |bound|) < `--gap`.

The optimum of the problem that the file states then lies between the two printed
numbers. No distance to the optimum and no size of the feasible set is estimated. In
the example the exact optimum is 13/5 = 2.6, and the report encloses it between
2.599999999999103... and 2.600000000000481.... This is a numerical certificate with
stated allowances, not a formal proof: three things in it are covered by a standard
estimate of their rounding, and not by a bound on every term. `docs/CERTIFICATE.md`,
"Which errors are counted", names them, and `docs/LIMITS.md` lists what the
certificate does not cover.

Three things follow from the rounding and are worth knowing before reading a number.

- *An exact value is printed as an interval.* Maximise y subject to 1 - 3 y >= 0: the
  optimum is 1/3, and the upper bound is printed as `3.333...334e-01`, its last digit
  rounded upwards. An objective that is the constant 7 is reported as the bound
  `6.999...999e+00` and the upper bound `7.000...001e+00`. A bound from below that the
  solver finds to be 1 is printed as `9.999...999e-01`. This is intended: the digits that
  are printed are bounds, not the nearest decimal number.
- *Where the allowance can be seen, it is shown.* When what was subtracted from b.y is
  more than a thousandth of what `--gap` leaves room for, four lines under `bound: b.y`
  give the value as it was evaluated and what was subtracted. The unit disc at `--prec
  110 --gap 1e-30` shows them: `(b.y as it is evaluated is 1.4142135623730950488e+00,
  and the objective of the file at this y is known to within 4.95e-32 of that: ...)`.
- *A number that the solver knows to few digits gives bounds that are far apart, not a
  wrong bound.* If the objective or a row is what an elimination leaves of terms that are
  1e200 times larger, the allowances are large; the run then ends with exit status 1 and
  two true bounds, and the report names the `--prec` that holds more of it
  (`docs/FORMAT.md`, "A coefficient that cancels, and a coefficient taken for zero").

Where the equalities of a native file fix every unknown, there is one point and nothing
to optimise. The report then prints the value of the objective at that point twice, as
`bound: b.y` and as `upper bound on the optimum`: the two ends of the interval in which
the value is known, which are the same number when it is known exactly.

## Every line `result:`

| the line begins | exit status | does y satisfy the file? | upper bound |
|---|---|---|---|
| `optimal to the requested tolerance, certified at high precision: no point that satisfies the constraints has an objective above the upper bound` | 0 | yes | proved, within `--gap` |
| `optimal to the requested tolerance, certified at high precision: the objective does not depend on y, and y satisfies every constraint` | 0 | yes | the constant itself |
| `NOT solved to the requested tolerance: the certificate holds, and its upper bound is not within the gap asked` | 1 | yes | proved; further from the bound than `--gap` asks |
| `NOT solved: no certificate.  y satisfies every constraint, so b.y is a bound from below; no upper bound is established` | 1 | yes | none |
| `NOT converged to the requested tolerance` | 1 | no, or a multiplier is outside its cone | none |
| `the iteration converged but the high-precision checks FAILED` | 1 | no, or a multiplier is outside its cone: a point that the iteration took for the optimum did not pass the checks | none |
| `the iteration converged, but y is NOT verified: the precision does not decide every constraint (raise --prec)` | 1 | not decided | none |
| `the iteration converged, but y satisfies the equalities to fewer digits than the final check asks (raise --prec)` | 1 | not decided | none |
| `the equalities fix every variable, and that point satisfies every constraint: it is the optimum` | 0 | yes | the value itself: one point only satisfies the equalities |
| `the equalities fix every variable, and that point satisfies every constraint; the objective there is NOT known to the gap asked (raise --prec)` | 1 | yes | the upper end of the interval in which the value is known |
| `the equalities fix every variable, but the high-precision checks of that point FAILED` | 1 | no: the problem has no solution | none |
| `optimal ... by the rule --gap-rule distance`, `optimal ... by the ESTIMATE of --gap-rule distance` | 0 | yes | only with `--gap-rule distance`: an estimate of that rule, not this certificate (`docs/OPTIONS.md`) |
| `the iteration converged, but the gap is NOT verified: the precision does not decide whether every multiplier is in its cone (raise --prec)` | 1 | yes | only with `--gap-rule distance`: none |

A run that ends with exit status 0 under the default rule ends with the line
`verdict: optimal, certified`: one whose every objective ends with one of the first two
lines of this table, below the line `time:`, and one whose equalities fix every variable
at a point that satisfies every constraint, with the objective known to the gap, below
its result. The lines of exit status 0 of `--gap-rule distance` are not followed by it,
and neither is a run that ends with exit status 5 or 1 after its result because a file
of the result cannot be written or the folder of `--outDir` is not given for the file
("How a run can end", below).

A run that ends with exit status 3 (infeasible) or with a file that is refused prints no
line `result:`. It prints one sentence that names the file and the line or the block,
on the standard error.

Whatever the line `result:` says: when the line `feasibility of y` counts 0 constraints
violated and none undecided, `bound: b.y` is a valid bound from below. With
`--objectives`, the lines from `result:` on are printed once for each objective, under a
line `=== objective 2/4  label`.

## The files of `--out DIR`

`--out DIR` works with `--cone` and with `--pmp`. It writes two files.

`DIR/y.txt`: a first line `<n> 1`, then the n components of y, one on a line, in the
unknowns of the file and in the order of the file. This is the layout of SDPB's `y.txt`.
For the example:

    4 1
    7.9999999999930877184669674421...e-01
    3.9999999999957550624089249548...e-01
    6.0000000000091093172062279060...e-01
    2.5999999999991039816549087745...e+00

`DIR/out.txt`: seven lines `key = value;`, the keys of SDPB's `out.txt` in SDPB's order.
For the example:

    terminateReason = "found primal-dual optimal solution";
    primalObjective = 2.6000000000004812726229841902...e+00;
    dualObjective   = 2.5999999999991039816549087745...e+00;
    dualityGap      = 2.64863647706831844980022187610e-13;
    primalError     = 6.395302643e-31;
    dualError       = 0.000000e+00;
    Solver runtime  = ...;

| key | value |
|---|---|
| `terminateReason` | SDPB's words `"found primal-dual optimal solution"` only for a result that is certified (a row of exit status 0 in "How a run can end"). Every other ending has words of its own; the last section of this page lists them |
| `dualObjective` | the number that the report prints as `bound: b.y`, with all its digits: the bound from below, last digit rounded downwards |
| `primalObjective` | the upper bound on the optimum, last digit rounded upwards, where the run has one to give; `inf` where no upper bound is established |
| `dualityGap` | \|primalObjective - dualObjective\| / max(\|primalObjective\| + \|dualObjective\|, 1), SDPB's formula, on these two numbers; `inf` where `primalObjective` is `inf` |
| `primalError` | what the multipliers behind `primalObjective` miss of their equation. With a certificate these are the certifying multipliers, and the number counts every allowance. It is not SDPB's quantity of this name |
| `dualError` | the largest residual of the slacks in the last entry of `--work`. It is not SDPB's quantity of this name |
| `Solver runtime` | the time of the solve, in seconds with three decimals |

The two objectives and the components of y are written in exponent notation with all
the digits of `--prec` (231 at 768 bits). The folder of `--outDir`, below, writes the
same quantities in SDPB's notation.

How the folder is handled:

- `DIR` is made, if the folder above it exists, and tested for writing as soon as the
  command line has been read, before the file is opened. A folder that cannot be written
  ends the run at once with exit status 5 and one line: `cannot write DIR/out.txt: No
  such file or directory`, or `cannot write a new file in DIR: Permission denied`.
- An `out.txt` that an earlier run left in `DIR` is emptied when the run starts. So,
  after a run that got that far, an `out.txt` with text is that of this run. Not every
  run gets that far: a command line that is refused (exit status 2) touches nothing,
  and an `out.txt` that cannot be opened for writing, a file without write permission
  for instance, keeps its text, while the run ends with exit status 5 and the line
  `cannot write DIR/out.txt: Permission denied`. After either, the `out.txt` of an
  earlier run is still there as it was: a script tests the exit status, or deletes
  `DIR` before the run. The `y.txt` of an earlier run is left alone until this run
  writes its own.
- A second attempt (`docs/HOW_IT_WORKS.md`, section 2; `docs/SDPB.md`, "A second
  attempt on a matrix file"), the run without weights of the rows that follows one with
  them, and the run of a matrix file under `--metric unitarity` that follows a run of
  the default, start as every run starts: every `out.txt` that
  the run before wrote, in `DIR`, in the folder of `--outDir` and in the folders of the
  labels, is emptied before the input file is read, and the new run writes its own
  files when it has a result. So after them an `out.txt` with text is that of the last
  run that wrote one, with its `y.txt` next to it; an empty `out.txt` means that the
  last run ended before it wrote, and the `y.txt` can then be that of an earlier run.
- The two files are written when the run has a result, whatever the verdict: `y.txt`
  first and `out.txt` last, so that an `out.txt` with text has the `y.txt` of the same
  run next to it. A run that ends before that (a file that is refused, a problem found
  infeasible when it is read, a run that is stopped) writes neither; `DIR` then exists,
  and is empty if it was new.
- A file that cannot be written when the result is there ends the run with exit status
  5, after the report, with one line that names the file and the reason: `DIR/y.txt: Is
  a directory` where a directory stands in the place of `y.txt`, and `DIR/y.txt: the
  file could not be written: ...`, with the reason that the system gives, where the file
  cannot be written whole, as on a full disk. No `out.txt` with text is left then (one
  of an earlier run was emptied at the start, and none is written), and the report has
  no line `wrote` for these two files.
- With `--objectives` each objective has its own folder, `DIR/<label>/`, with its own two
  files.
- `--eval-y` does not touch `DIR`.

## The folder of `--outDir DIR`

`--outDir DIR` (also `-o DIR` and `--outDir=DIR`) is SDPB's option. For a matrix file it
writes the output folder that SDPB writes for the same file: SDPB's file names, layout,
variables, signs and notation of numbers. `--writeSolution LIST` (also
`--writeSolution=LIST`) is SDPB's option too: which of `x`, `y`, `z`, `X`, `Y` are
written, separated by commas; an empty list `""` for none; the default is `x,y`, as in
SDPB. `docs/SDPB.md` compares the folder with SDPB's own, file by file, on three
problems.

In this section the matrix file has variables z_0, ..., z_N and J blocks, numbered from
0 in the order of the file. y is z without the variable that the normalization fixes
(`docs/FORMAT.md`, "SDPB matrix files").

| file | written | content |
|---|---|---|
| `out.txt` | always: emptied when the run starts, written last | seven lines `key = value;`, as above, the numbers in SDPB's notation |
| `c_minus_By/c_minus_By.json` | always | `{"c_minus_By": [[...], [...], ...]}`: one list for each block of the file, in the order of the file. The list holds the block evaluated at the solution, sum_k z_k M_jk: its upper triangle, column by column, as strings. A 1 x 1 block has 1 number, a 2 x 2 block 3, a 4 x 4 block 10. The block is multiplied by its sample scaling, as in SDPB. That factor is the number of `sampleScalings` if the block has this key; otherwise the prefactor of the block (`constant` times `base` to the power x, divided by x minus each pole) at the sample point that the block names, or at x = 0 when it names none; and 1 for a block with neither key |
| `iterations.json` | always | a list with one record for each iteration: `iteration`, `total_time`, `iter_time`, `mu`, `P-obj`, `D-obj`, `gap`, `p-err`, `D-err`, `P-step`, `D-step`, and two keys that SDPB does not have: `phase` (`centring` or `path`; a centring record has no objectives and no gap) and `stage`, the entry of `--work`. Where the generic start was made more than once (`docs/HOW_IT_WORKS.md`, section 3), the list holds the iterations of the start that gave the result (and of the centring and a path from a centred point before it), as the line `N path iterations` of the report counts them |
| `y.txt` | `y` | a line `<N> 1`, then y: the N variables that the normalization leaves, one on a line |
| `z.txt` | `z` | a line `<N+1> 1`, then all the variables of the file |
| `x_<j>.txt` | `x` | for block j, j = 0, ..., J - 1: a line `<p> 1`, then the multiplier of the block, its upper triangle column by column with the entries off the diagonal doubled; p = d (d + 1) / 2 for a d x d block |
| `X_matrix_<2j>.txt` | `X` | for block j: a line `<d> <d>`, then the multiplier as a full matrix, row by row. The number in the name is twice the number of the block: 0, 2, 4, ... |
| `Y_matrix_<2j>.txt` | `Y` | for block j: a line `<d> <d>`, then the block at the solution as a full matrix, row by row: the numbers of `c_minus_By` |

The numbers are written as SDPB writes them: in plain decimal notation, `0.5999...`, and
with an exponent only when they are small, `8.0841...e-05`. At 768 bits a number has
about 232 digits, and fewer where it ends earlier: as in SDPB's notation, the zeros at
the end of a number are not written. The y of a run whose change of variables the exact
products computed is a binary number of fewer bits than `--prec`, written as the program
holds it, and its digits end where its bits end: after about 180 in most runs of the
tests, in which the iteration ends in double-double, the first entry of the default
`--work`, at the default `--prec`; further where the iteration goes on to a wider entry,
up to all of them (`y.txt` of `--out`, in another notation, writes as many digits as
always, the last of them zeros where the number ends earlier). So do those of z, and
those of the blocks where the numbers of the file are binary fractions. Under the default,
`--metric all`, that includes a matrix file with blocks of both kinds whose rows, with
their weights, lie within 2^40 of each other, whose change of variables version 0.1.0 computed by
Gram-Schmidt. The digits of y beyond those that the gap fixes are not part of the result
(`docs/SDPB.md`, "The solution y"). z and the blocks are those of the final check, which
reads the file again and evaluates every block at `--prec` bits at the y that is
written: the matrices of `c_minus_By` are the ones behind the line `0 of J blocks
violated` of the report. A block that binds at the optimum has a zero eigenvalue there,
which is how a script that adds and removes constraints between solves finds the binding
ones.

**What each number of `out.txt` means here, and where that is not SDPB's meaning.**

| key | in SDPB | in scone |
|---|---|---|
| `terminateReason` | why the iteration stopped: `found primal-dual optimal solution`, `maxIterations exceeded`, `maxComplementarity exceeded` and others | SDPB's words `found primal-dual optimal solution` only for a certified result; otherwise one of seven sentences of scone's own, none of which contains SDPB's words (last section) |
| `dualObjective` | the objective of the file at y, as evaluated | a **bound from below**: the objective of the file at the y of `y.txt`, less its allowance, last digit rounded downwards. It is not b.y as evaluated; the difference is in the 230th digit for an ordinary file. If you compute objective.z from `z.txt` yourself, expect a number that is larger by that much |
| `primalObjective` | the objective of SDPB's primal vector x, as evaluated; it bounds the optimum from above only as far as x satisfies its equation | a **proved upper bound** on the optimum, last digit rounded upwards; `inf` where none is established. For a certified run it differs from SDPB's number by less than the gap |
| `dualityGap` | \|primal - dual\| / max(\|primal\| + \|dual\|, 1) | the same formula on scone's two numbers: the width of the proved interval. `inf` where `primalObjective` is `inf` |
| `primalError` | the largest entry of the residual of the primal equation, at SDPB's precision | what the multipliers behind `primalObjective` miss of their equation, in the solver's variables, with every allowance. Not comparable with SDPB's thresholds |
| `dualError` | the largest entry of the residual of the dual equation | the largest residual of the slacks in the last entry of `--work`; `0` at a solution. Not comparable with SDPB's thresholds |
| `Solver runtime` | whole seconds of the solve | whole seconds since the program started |

A script that reads a number from `primalObjective` or `dualityGap` must expect the word
`inf` in a run that is not certified.

**Which files `--writeSolution` writes.** For `examples/02_toy_sdpb`, a file with 6
blocks:

| the list | files in `DIR` |
|---|---|
| not given (the default `x,y`) | `out.txt`, `iterations.json`, `c_minus_By/c_minus_By.json`, `y.txt`, `x_0.txt` to `x_5.txt` |
| `y,z` | `out.txt`, `iterations.json`, `c_minus_By/c_minus_By.json`, `y.txt`, `z.txt` |
| `""` | `out.txt`, `iterations.json`, `c_minus_By/c_minus_By.json` |
| `x,y,z,X,Y` | all of the above, and `X_matrix_0.txt`, `X_matrix_2.txt`, ..., `X_matrix_10.txt`, `Y_matrix_0.txt`, ..., `Y_matrix_10.txt` |

`y` and `z` are one small file each. Each of `x`, `X` and `Y` is one file for every block
of the matrix file: for a file with 5,571 blocks the list `x,y,z,X,Y` makes 16,718
files. On a network file system making thousands of small files can take longer than the
solve. A script that does not read the multipliers should pass `--writeSolution y,z`.
Another letter in the list is a bad command line: `bad value 'y,w' of --writeSolution: a
list of x, y, z, X and Y, separated by commas`, exit status 2. `--writeSolution` without
`--outDir` is refused in the same way.

**What happens to the files of an earlier run.**

- `DIR` is made, with the folders above it if they are missing, and its `out.txt` is
  emptied, as soon as the command line has been read and before the matrix file is
  opened. `out.txt` is written last, when every other file is there.
- So, after a run that got as far as emptying it, an `out.txt` with text is that of
  this run, and its folder is complete. An `out.txt`
  that is empty (0 bytes) is that of a run that did not get to a result: the file was
  refused, not found, or found infeasible while it was read, the run was stopped, or it
  is still going. A script asks for an `out.txt` that is not empty, not for one that
  exists.
- The other files of an earlier run that this run does not write stay where they are. A
  first run with `x,y,z,X,Y` and a second with `y` leave the `x_<j>.txt`, the matrices
  and `z.txt` of the first run next to the `y.txt` of the second. SDPB does the same. A
  folder that is used again is best deleted first.
- A command line that is refused (exit status 2) touches nothing. A `DIR` that cannot be
  made or written ends the run at once with exit status 5 and its name: `ro/sub:
  Permission denied`, `cannot write a new file in DIR: Permission denied`, `afile: not a
  directory`.
- **After exit status 2 or 5 the `out.txt` of an earlier run can still be there with its
  text.** After 2 it always is, since nothing was touched. After 5 it is when `out.txt`
  itself could not be opened for writing (a folder whose files are closed to writing; a
  second line, `DIR/out.txt: Permission denied`, then follows the first); a `DIR` that
  is closed to new files while its `out.txt` can be written has that `out.txt` emptied
  before the run ends. SDPB ends with exit status 0 whenever it writes its folder, so a
  script written for it may test neither the exit status nor the age of the folder, and
  would read the earlier result as that of this run. Test the exit status, or delete
  the folder before each run.
- A symbolic link in the place of `out.txt` is followed: the file that it names is
  emptied when the run starts and, where the run writes an `out.txt`, written when the
  result is there, also when that file lies outside `DIR`, and the link stays. The same
  holds for the `out.txt` of `--out`.
- With `--out` next to `--outDir` both places are prepared, and the `out.txt` of both
  emptied, when the run starts, before the run ends for either. Where one of the two
  cannot be made or written, the run ends with exit status 5 before the file is read,
  and an `out.txt` that an earlier run left in the other place is empty.
- When the result is there, the folder of `--outDir` is written first, its `out.txt`
  last; then `y.txt` of `--out`; then `out.txt` of `--out`. A file of the folder that
  cannot be written then (for instance, a directory stands in its place) ends the
  run with exit status 5, after the report, with a line that names the file: `DIR/y.txt:
  Is a directory`. The `out.txt` of the folder stays empty, nothing is written into the
  directory of `--out`, and a second line says so: `Nothing is written into the
  directory of --out either: its out.txt says how a run ended, and this run ends with
  exit status 5.` The other way round, when the folder is complete and a file of `--out`
  cannot be written, the `out.txt` of the folder is emptied again, with the line
  `DIR/out.txt is emptied again: the run ends with exit status 5.` So after a run that
  ended by itself (not one that was stopped from outside), an `out.txt` with text, in
  either place, says that this run wrote everything it was asked for; with
  `--objectives`, everything of that objective, and a run that ends at a later
  objective leaves the `out.txt` of the objectives before it as they were written.
- The report names what was written, one line for each place, when everything of that
  place is there: `wrote DIR/out.txt and y.txt` for `--out`, then `wrote DIR: the output
  folder in SDPB's layout (out.txt, iterations.json, c_minus_By/c_minus_By.json and the
  files of --writeSolution x,y)` for the folder, with the list as it was given (with an
  empty list the line ends `c_minus_By/c_minus_By.json)`). Where a run ends because a
  file could not be written, or because the folder is not given for the file, the
  report has neither line for that objective, and `--eval-y` has none.
- `--out` and `--outDir` must name two different folders; the same name for both is a
  bad command line (exit status 2).

**With other options.**

- `--objectives`: one folder for each objective, `DIR/<label>/`, each a complete folder
  with its own `out.txt`, which says how that objective ended (the last section), and
  its own line `wrote DIR/<label>: ...` in the report.
- `--eval-y FILE`: nothing is solved. `y.txt`, `z.txt` and `c_minus_By/c_minus_By.json`
  of the given y are written, whatever the list, and no `out.txt`; one that is there is
  removed. This turns the y of any solver into the blocks at that y.
- `--cone`: the two options are accepted and write nothing, not even the folder. One
  line on the standard error says so: `NOTE: --outDir is for a matrix file (--pmp):
  nothing is written to 'DIR' for a native file. Use --out DIR, which writes out.txt and
  y.txt.` One thing is done to a `DIR` that is there: an `out.txt` with text in it, which
  an earlier run on a matrix file left, is emptied when the run starts, so that the words
  of that run do not stand for this one. No other file of `DIR` is changed.
- A block with a bilinear basis or a reduced scaling of its own (`bilinearBasis`,
  `reducedPrefactor`, `reducedSampleScalings`) changes SDPB's matrices X and Y in a way
  that scone does not follow. With `X` or `Y` in the list such a file ends with exit
  status 1, one line that names the block, and an empty `out.txt`, although the report
  still shows the result of the solve; without `X` and `Y` the folder is written. A block whose sample scaling is not positive is refused in the
  same way with any list. In both cases an `--out` that is given next to `--outDir`
  writes nothing either, and a line on the standard error says so.
- The numbers of the folder do not depend on the number of threads, with two
  exceptions: the times in `iterations.json`, and the last digits of `primalObjective`
  and `dualityGap` in `out.txt`, because the certificate adds its sums thread by
  thread, and the allowance for their rounding counts the threads. On a file with 5,571
  blocks, 4 threads against 40:
  `y.txt`, `z.txt` and `c_minus_By.json` are the same byte for byte, `dualObjective` is
  the same, `primalObjective` is the same in its first 229 digits of 233, and
  `dualityGap` in its first 217.

## How a run can end: exit status and `terminateReason`

Both files, the `out.txt` of `--outDir` and that of `--out`, follow one rule. SDPB's
words `found primal-dual optimal solution` are written only for a result that is
certified, and for the two cases with nothing to optimise that end with exit status 0.
`primalObjective` is a number only where an upper bound on the optimum is established;
otherwise it is `inf`, and so is `dualityGap`. `dualObjective` is always the number that
the report prints as `bound: b.y`.

| how the run ends | exit status | `terminateReason` | `primalObjective`, `dualityGap` |
|---|---|---|---|
| certified: y satisfies every constraint, the certificate holds, its bound is within `--gap`; also when the objective does not depend on y | 0 | `found primal-dual optimal solution` | the certified upper bound; the certified gap, below `--gap` |
| the certificate holds, its bound is not within `--gap` (for instance at the limit of `--maxit`) | 1 | `not converged: the bounds are proved, the gap is not reached` | the certified upper bound; the gap between the two proved bounds |
| no certificate at a y that satisfies every constraint (for instance an objective without a bound) | 1 | `not converged: no certificate, no upper bound is established` | `inf`; `inf` |
| a constraint is violated at y, or the precision does not decide it | 1 | `not converged: y is not shown to satisfy the constraints` | `inf`; `inf`. Here `dualObjective` is not a bound either |
| both bounds are proved and within the gap, and the solver's own evaluation of the constraints does not confirm the point that the check against the file accepts | 1 | `not converged: the bounds are proved, the point is not confirmed by the solver's own check` | the certified bound and gap |
| the equalities of a native file fix every unknown, the point satisfies every constraint, the value is known to the gap (only `--out` writes for a native file) | 0 | `found primal-dual optimal solution` | the upper end of the interval in which the value is known; the gap on that interval, 0 where the value is exact |
| the same, with the value known less well than the gap asks | 1 | `not converged: the bounds are proved, the gap is not reached` | the upper end of that interval (`dualObjective`: its lower end) |
| the same, and the point fails the check | 1 | `not converged: y is not shown to satisfy the constraints` | `inf`; `inf` |
| `--gap-rule distance`, a run that this rule ends as solved | 0 | `solved by the estimate of --gap-rule distance, not certified`, or `solved by --gap-rule distance with the diameter of the feasible set, not certified` | the estimate of that rule; the gap on it |
| `--gap-rule distance`, not solved, at a y that satisfies every constraint | 1 | `not converged under --gap-rule distance: no upper bound is established` | `inf`; `inf` |
| the problem is infeasible, as the file shows when it is read, or as the centring shows on a native file | 3 | no line: the `out.txt` of `--outDir` is empty; `--out` writes none and empties one that an earlier run left | |
| a file that is refused; a matrix file for which the folder is not given (a bilinear basis with `X` or `Y`, a sample scaling that is not positive) | 1 | no line, as above, in either place: an `--out` next to `--outDir` writes nothing | |
| a run that is stopped by a signal | that of the signal: 143 after SIGTERM | for a run that can write all its files: no line, as above, with two exceptions: a signal in the first instants, before the run has emptied the `out.txt` of an earlier run, leaves that file with its text; and once the run has written an `out.txt`, that file and the files written before it are whole, and it has the line of the result that the run had reached | |
| a bad command line | 2 | nothing is touched | |
| a folder that cannot be made or written, found when the run starts, before the file is read | 5 | no line, in either place: with `--out` next to `--outDir` both are prepared, and the `out.txt` of both emptied, before the run ends for either | |
| a file of the result that cannot be written when the result is there (a directory in its place, a full disk): the report has its `result:` line, the run ends after it | 5 | no line, in either place: the `out.txt` of the folder is empty, or emptied again; `--out` writes no `out.txt` | |

For a run with one objective that ends by itself, exit status 0 and SDPB's words go
together under the default rule: a script that looks for `found primal-dual optimal
solution` in an `out.txt` that the run wrote finds it exactly after the runs that end
with exit status 0. The one exception is `--gap-rule distance`, a rule that is kept for
comparisons: its runs can end with exit status 0 and words of their own. A run that is
ended from outside after its files are written (by a signal, or by the system when the
run prints into a pipe whose reader has gone, as after `| head -1`) leaves them whole and
has the exit status of the signal: so a script that wants the files of a finished run
tests the exit status, and one that reads SDPB's words in an `out.txt` knows that the
run that wrote it reached and certified that result.

With `--objectives` the words go with the objective and its folder, and the exit status
with all objectives together. Each objective has its own `out.txt`, which says how that
objective ended, and the exit status is 0 only if every objective ends in a row of exit
status 0. So after a run in which one objective is certified and another is not, the
exit status is 1, the `out.txt` of the certified objective has SDPB's words all the
same, and that of the other has the sentence of its row. A script that runs several
objectives reads the `out.txt` of each label.

Examples of the rows, each tried with this version:

- the unit disc as a matrix file, `--maxit 3`: exit status 1, `terminateReason = "not
  converged: the bounds are proved, the gap is not reached";`, and two objectives that
  enclose sqrt 2: 1.41421356231... and 1.41421356240...;
- maximise z_1 subject to 1 - z_1 >= 0 and z_2 >= 0, an objective that is constant along
  z_2: exit status 1, `not converged: no certificate, no upper bound is established`,
  `primalObjective = inf;`, `dualObjective = 0.9999...;`;
- two opposite 1 x 1 blocks under the normalization (1, 0.5, 0), which are left as they
  stand: exit status 1, `not converged: y is not shown to satisfy the constraints`,
  `primalObjective = inf;`;
- a block y1 >= 0 next to a block -1 - y1 >= 0: exit status 3, one line on the standard
  error, an `out.txt` of 0 bytes and no other file.

## Exit status, in one table

The exit status is 0 for "optimal, certified", 1 for any other failure, 2 for a bad
command line, 3 for a file shown to be infeasible, and 5 for an output file that cannot
be written. In more detail:

| status | meaning |
|---|---|
| 0 | solved: the result is certified, or one of the two cases with nothing to optimise (for `--objectives`: every objective). With `--gap-rule distance` also a run that this rule ends as solved. Under the default rule such a run ends with the line `verdict: optimal, certified` |
| 1 | a run that did not end as solved, or a file that is refused |
| 2 | a bad command line. Nothing is read and nothing is written. Also an objectives file that gives one label twice: that is found when the run has started, and the `out.txt` in the folders of its labels are empty afterwards |
| 3 | the problem is infeasible: as the file shows when it is read (a constraint without y that fails, equalities or two opposite inequalities that contradict each other), or, for a native file, as its numbers show when the centring meets constraints that cannot hold together. Other infeasible problems end with exit status 1 |
| 5 | a folder or a file of the output cannot be written: a folder when the run starts, before the file is read; a file of the result when the result is there, after the report. The `out.txt` of that result has no text then, in either place; an `out.txt` of an earlier run that could not be opened for writing keeps its text |

With `--eval-y` nothing is solved. The exit status is 0 if the given y satisfies every
constraint of the file, and 1 if a constraint is violated, an equality is missed, or
`--prec` bits do not decide one; the last line of the report says which: `--eval-y: this
y satisfies every constraint of the file (exit status 0)`. Where the reader does not
take the file the status is the reader's, 1 or 3.
For a matrix file with a block whose sample scaling is not positive the status is 1
whatever the y, with the message of such a file (`docs/LIMITS.md`, "Matrix files").
