# Limits of this version

scone never ends a run as solved on a guess. Where it cannot finish, it ends with exit
status 1 and says what it found; where it has proved that the problem has no solution,
it ends with exit status 3. This page lists what the program does not
do, where it stops, and what each kind of ending means. `docs/CERTIFICATE.md` says what
a solved run has established. Some messages of the program point to the section
"Limits" of `README.md`; that section points here.

Unless it says otherwise, an example of this page is a file of a few lines in the
native format (`docs/FORMAT.md`), and what is said of it was seen with this version of
the program. Two words are used throughout: a point y is *feasible* when it satisfies every
constraint of the file, and the *optimum* is the largest value of the objective on
feasible points.

## Problems it does not take

- **Constraints that are polynomial in a continuous variable.** This is the form of
  the conformal bootstrap, and the form for which SDPB was built: a matrix of
  polynomials in x that must be positive semidefinite for every x >= 0. scone takes
  constraints at given points only. Such a constraint has to be sampled, at points
  chosen by whoever writes the input, and what happens between the points has to be
  checked afterwards, outside scone. A matrix file with a polynomial of degree one or
  more is refused (exit status 1, "polynomial of degree > 0"), however small the
  coefficient of that degree: a coefficient of 1e-400 is not taken for zero.

  What a sampled problem of this kind then does was tried on three public inputs of
  SDPB, lower bounds on the central charge of a conformal field theory in three
  dimensions, with every polynomial constraint sampled at fixed points, and with the
  solver of version 0.2.0, which is that of `--direct off --row-weights off` in this
  one. The one with 20 unknowns (2,680 rows) and the one with 54 unknowns (4,578 rows)
  end certified. The one with two correlators, 274 unknowns and 37,452 rows, ends
  certified as well, by a larger start: the centring (the search for a point inside
  every constraint, with which that run begins) fails, the path from the generic start
  uses its 200 iterations in double-double and stops without progress at 192 bits, and
  the generic start made again with the starting slack 1e6 arrives
  (`docs/HOW_IT_WORKS.md`, section 3, "A solution far from the start"). Its certified
  interval holds -1.0565033, the optimum that SDPB reports for the same file. These
  three were not run again with the *direct start* of this version, which begins the
  path at once, without a centring. A smaller problem cut out of the last one, with 49
  unknowns, 3,777 rows and another objective, was: the direct start alone certifies it,
  in 47 iterations. And the optimum of a sampled file is itself no bound on anything
  until positivity between the sample points has been checked.
- **A few large matrices.** scone is written for thousands of small constraints. A
  matrix record of the native format has at most 64 rows and columns (`P d`, `H d` and
  `C k` with d and k from 1 to 64). The work of a run grows steeply with the size of
  such a record, in the change of variables (the line `preconditioning` of the report)
  and in the iteration alike, as files with one unknown and one `P` record of size 8,
  16 and 32 show, and the problems that scone is written for have small blocks.
- **Unknowns attached to one sample point.** An unknown that appears in one constraint
  only (a slack variable per energy in a dual formulation, a spectral density given by
  its values) is stored like any other, as a full column. The answer is right; the cost
  grows as if every such unknown appeared in every constraint.

## Sizes and memory

- **What was run.** Of the problems of the paper (arXiv:2612.18881), the largest that were
  run with version 0.2.0 are the last three of the table below, and all end certified
  with its default options, those of `--direct off --row-weights off` in this version.
  Unknowns and rows are counted as the report counts them,
  after the equalities (`docs/OUTPUT.md`, "The head"). The dual bound has the most
  unknowns, 2,087; 2,000 unknowns of its file are each the value of a function at one
  energy ("Unknowns attached to one sample point", above). The pion problems have the
  most rows, 39,000 each, and the input file of the largest is 4.86 GB. The two-particle
  problem with M = 256 has the most entries of (rows) x (unknowns). The conformal
  problem above, 274 unknowns and 37,452 rows, ends certified after a larger start.
- **How the time grows with the size.** The numbers of this item are those of version
  0.2.0, and of this one with `--direct off --row-weights off`. By default this version
  makes fewer iterations: the weights of the rows shorten the centring of many of these
  problems, and the direct start does without one. On problems with many partial waves
  the number falls to about a half or less. The runs of version 0.2.0 with the default
  options and one thread per core on 31 files of the problems of the paper made 42 to
  229 iterations each, centring and path together, and each file made the same number
  in every run, on two kinds of node, with 40 and with 64 threads. The problem decides
  that number more than its size does: the single-scalar bootstrap problems of the
  paper made 76 iterations at 131 unknowns and 111 at 815, and its pion problems 229 at
  113 unknowns and 193 at 418. By its count of operations an iteration grows like
  (rows) x (unknowns)^2 (`docs/HOW_IT_WORKS.md`, section 5). With every core of the
  node, the time of an iteration in double-double grew far more slowly than that on the
  single-scalar and pion problems, largely because a small problem does not keep all
  the cores busy, and along the single-scalar problems the growth steepened toward the
  largest. For larger problems, expect the time of an iteration to grow like
  (rows) x (unknowns)^2: that is an inference from this steepening, not a measurement.
  What the size does not tell is how many iterations near the optimum factorise through
  QR, and whether the run needs entries of the ladder beyond double-double
  (`docs/HOW_IT_WORKS.md`, sections 4 and 5). Both depend on the problem (the dual bound
  of the table below went on to two entries beyond double-double), and either can
  change the time of a run several times over. The paper has the times; the report of
  a run prints its own (`docs/OUTPUT.md`, "The result").
- **Memory.** The input is text, and all constraint rows are held in memory at `--prec`
  bits: about 130 bytes for each entry of the matrix (rows) x (unknowns) at the default
  768 bits. The peak of a whole run was 2.5 to 8.2 times that in the runs of version
  0.1.0 on the 31 files above, each with every core of its node (40 or 64 threads): 330
  to 820 bytes for each entry with native files, and 620 to 1,060 with matrix files
  (`--pmp`). This version reads a native file as 0.1.0 did. Under its default it reads a
  matrix file with blocks of both kinds over all its rows, and that can take more
  memory: on the matrix files of the problems of the paper that both versions solved,
  each run with 64 threads on the same node as the run of 0.1.0 on the same file, the
  peak was up to about 1.45 times that of 0.1.0 on the smaller single-scalar files, and
  at most about 1.15 times on the others. Five of the 31 files, and a file made for this
  table:

  | the problem | unknowns | rows | the rows at 768 bits | peak of the run |
  |---|---|---|---|---|
  | a file made for this table: 2,600 linear rows and 40 discs | 80 | 2,680 | 28 MB | 77 MB |
  | a bootstrap problem | 401 | 10,809 | 0.56 GB | 2.3 GB |
  | a bootstrap problem | 815 | 14,987 | 1.6 GB | 6.6 GB |
  | the largest pion problem | 418 | 39,000 | 2.1 GB | 9.8 GB |
  | the two-particle problem with M = 256 | 1,278 | 28,124 | 4.7 GB | 12.2 GB |
  | the dual bound with 2,087 unknowns | 2,087 | 12,636 | 3.4 GB | 15.5 GB |

  (The first file has by chance the number of rows of the smallest conformal problem
  above, which has 20 unknowns; they are two files. The peaks of the other five are
  the larger of those with 40 and with 64 threads.)

  The change of variables by exact products (`docs/HOW_IT_WORKS.md`) holds its result
  next to the rows until it has checked it; on the first of these files the run with
  `--ortho gs` peaks at 58 MB.
- **Reading twice, or three times.** When the exact products are discarded because
  the scales of the file are too far apart ("Scales", below), the file is read a second
  time. When they are computed a second time with 120 bits, the file is read a second
  time for that, and a third time if that result is discarded as well. No second copy
  of the rows is kept. **The second computation needs more memory than a run that
  discards the exact products**: at its peak, which lies inside the change of
  variables, 4.6 GB against 3.9 GB on the two-particle problem with M = 128 of the
  paper (64 threads), and 12.2 GB against 11.3 GB with M = 256. Where the system
  refuses a block of that computation, scone starts itself
  again with the exact products kept within 2^40 (on Linux with the GNU C library; a
  line that begins `NOTE: the run above began a second computation` stands between the
  two reports). Where the system or a job ends the process from outside for the memory
  that it uses, nothing follows: `--ortho gs` computes the change of variables by
  Gram-Schmidt from the start, which needs less.
- **Where the input lies.** The file is read in full before the solve, and once more by
  the final check. The runs of the problems of the paper above read their input from
  memory (a RAM disk). With the input of 4.86 GB read from a network file system
  instead, only the reading took longer: the iterations, the y that was written and the
  time of the rest of the run were the same. A file on a RAM disk takes memory of its
  own, for as long as it is there.
- **No binary format, and no checkpoint of a run that is stopped.** A run reads its
  problem from the text file every time, and a run that is stopped leaves nothing to
  continue from. A run that has ended certified can leave its path for a later run on a
  similar problem ("The hot start", below). With `--objectives` several objectives share
  one reading and one change of variables.
- **Numbers.** A number of a native file that is not zero, written d.ddd x 10^E with a
  first digit d other than 0, needs E from -100000000 to 100000000 (`docs/FORMAT.md`,
  "What the reader requires"); the program's message gives this range in round terms,
  between 1e-100000000 and 1e+100000000 in size. `--prec` goes from 101 to 16777216
  bits, `--threads` from 1 to 4096; a value outside its range ends the run at once with
  exit status 2.

## What the reader does to the file

Before the solve the reader changes the problem in ways that do not change its
solutions. It decides them in exact arithmetic on the decimal numbers of the file, as
fractions, so nothing is called zero that is not zero in the file.

**What it does and reports**, each with the lines concerned in the head of the report:

- it eliminates the equalities (`E` records), and names an equality that follows from
  the others and is not used;
- it reads two opposite inequalities, c + a.y >= 0 and -(c + a.y) >= 0, as the equality
  they state: "1 pair of opposite inequalities is read as an equality ...: lines 5 and
  6". This is how an equality is written for SDPB. In a matrix file the same is done
  for two opposite 1 x 1 blocks;
- it drops a record that does not depend on y and holds;
- it removes a direction on which the matrix of a record vanishes for every y (a matrix
  padded with zeros);
- it imposes an equality that hides in a record: [[1, y1], [y1, 0]] is positive
  semidefinite only where y1 = 0;
- it divides one scale out of the solver's variables when every constraint shows it: "a
  scale common to all constraints is removed" (where the rows have no weights: with
  them, below under "Scales", such a scale never enters those variables);
- it stores a block of a matrix file by fewer rows than it has entries, where entries
  are multiples of each other (the line `block reduction` counts such blocks);
- it turns to rounded numbers, each with a bound on its error, where fractions are out
  of reach: "the equalities are eliminated in rounded numbers ...". That happens when a
  number of an equality has a decimal exponent beyond 20000 in size, and when the
  equalities are too many or too long for a fixed allowance of exact work. 44 dense
  equalities with numbers of 135 digits in 400 unknowns are beyond that allowance; 7 in
  131 unknowns are far within it.

**What it does without a word:**

- the numbers are taken with the digits that they have. A file written with too few
  digits is another problem, and scone solves and certifies that problem: no line of
  the report says that the digits of the input are fewer than the cancellation of the
  basis asks for. With every number rounded to a machine number, 16 or 17 digits, a
  problem whose basis cancels 13 digits is certified at a value that is right to 3
  digits (`docs/FORMAT.md`, "Numbers written with few digits", has the example and the
  rule);
- repeated constraints are kept as they stand;
- two rows that are opposite only to the digits that were printed (each divided by its
  own largest coefficient before it was written with 45 digits, say) are not a pair.
  The file says that they differ, and the reader does not guess that they were meant
  to be equal. What they bound is a wedge as thin as their difference, and the run
  succeeds or fails as on any thin set;
- in a matrix file: a polynomial whose second coefficient is the number zero is read
  as a constant; of a block that is not symmetric the lower triangle is taken; numbers
  without quotes are read; the prefactor and the sample scaling of a block are not
  multiplied into it (see "Matrix files");
- where the equalities are eliminated in rounded numbers, a coefficient that is not
  above the bound of its own computation is set to zero and keeps that bound. No note
  names the record. The certificate counts the bound, so the price, if there is one, is
  a run that ends without a certificate and says that what the multipliers miss is
  "what the numbers that the reader hands on can differ from the numbers of the file".

**What it refuses** (exit status 1, with the line or the block): a file that breaks a
rule of the format (`docs/FORMAT.md`); an unknown that no constraint mentions ("Every
variable must appear in a constraint"); a file without any inequality that depends on
y; and, where it works in rounded numbers, anything that would rest on a number that is
zero only to rounding. In that last case the message names the `--prec` that decides
it ("Raise --prec, to 856 or more"), or says that no precision does.

## A run ends as solved only with a certificate

`docs/CERTIFICATE.md` says what the certificate is: multipliers, strictly inside their
cones, that satisfy their equation closely enough. Three kinds of problems have no such
multipliers, at any precision or at the precision asked. The run then ends with exit
status 1 and the line `result: NOT solved: no certificate`, at a feasible y. It prints
`bound: b.y`, which is a valid bound from below (in the three examples that follow it
agrees with the optimum to more than 35 digits), and no upper bound. The paragraph "why
no certificate" gives the numbers and names the three kinds. Such a run has made at
least two attempts, the direct start and after it the run of `--direct off`
(`docs/HOW_IT_WORKS.md`, section 3): on the first example below about 400 iterations in
all, centring and path together, where `--direct off` alone takes about 360.

- *A direction of the feasible set along which the objective does not change.* Maximise
  y1 with y1 <= 1 and y2 >= 0: the maximum 1 is reached along a half line. The row
  y2 >= 0 would need the multiplier zero, which is not inside the cone. No precision
  and no option changes that.
- *An optimum that is not attained.* Maximise -y1 subject to the matrix
  [[y1, 1], [1, y2]] being positive semidefinite, that is y1 y2 >= 1 with both
  positive: the value 0 is approached as y2 runs off, and never reached. The run ends
  at b.y = -2.6e-54. No precision and no option changes that either.
- *An optimum that is not unique, on a face that is very long.* The multipliers that
  certify the optimum are then of the size of the gap divided by the length of the
  face. Maximise p - q with 0 <= p + q <= 1eK and 0 <= p - q <= 1: the optimal points
  fill a segment of length 1eK. The file is certified at K = 50 and at K = 150. At
  K = 250 the multipliers are below what 768 bits hold, and the run ends without a
  certificate.

Only an objective that does not depend on y at all is treated apart: the first
feasible point is the answer.

## Problems without a solution, objectives without bound

- **An objective that grows without bound** is never reported as optimal, because the
  certificate proves that the objective is bounded. Maximise y1 with y1 - y2 >= 0.35
  and y2 >= 0: the run ends with exit status 1 and `NOT solved: no certificate`, at a
  y far out, with `bound: b.y = 1.16e+350` and the sentence "the objective may have no
  bound along a direction of the feasible set". In such a file a constraint is missing.
  Before it ends so, such a run can try the larger starts: where the sign of a far
  solution was recorded on its path from the generic start, the report has the NOTEs of
  four starts that gave no result (that path and three larger starts), and after them
  the lines of that path once more and the result above (`docs/HOW_IT_WORKS.md`,
  section 3).
- **A problem without a solution ends with exit status 3 where scone finds a proof of
  that.** Take the three rows y1 >= 1, y2 >= 1, y1 + y2 <= 1. Their slacks y1 - 1,
  y2 - 1 and 1 - y1 - y2 add up to -1 for every y, so one of them is always negative.
  The multipliers of the path are weights for such a sum. Where there is no solution
  they grow without bound, and as soon as they prove the contradiction, at `--prec`
  bits, the run ends with `result: NO SOLUTION`, here after 2 iterations. Two discs that
  do not meet, `D 1 0 0 1 0 0 1` and `D 1 -3 0 1 0 0 1`, end so after 4 iterations where
  y1 + y2 is maximised, and a matrix file can end so too. Some contradictions show in
  exact arithmetic, when the file is read or during a centring; if such a proof comes
  first, the run ends with the words "the problem is infeasible" and the same exit
  status. `docs/CERTIFICATE.md`, "Exit status 3: no y satisfies the constraints", has
  both kinds of proof.
- **Exit status 1 does not say that there is a solution.** The problems of this item have
  none, and no proof is found.
  - *An unknown that can grow without end.* Add to the three rows a third unknown y3
    with the single row y3 >= 0. As y3 grows, no constraint comes nearer to being
    violated. The proof needs a positive weight for every row, and a sum that changes
    little with y. With a positive weight on y3 >= 0 the sum grows with y3 as fast as
    that term itself, which is more than the proof allows (`docs/CERTIFICATE.md`, "Where
    it cannot work"). With one more row, y3 <= 1e6, the run ends with exit status 3. A
    bootstrap problem without a solution is of this kind when no constraint bounds some
    direction of its unknowns.
  - *A contradiction smaller than the digits of the iteration.* The rows y1 >= 1, y2 >= 1
    and y1 + y2 <= 2 - 1e-K contradict each other for every K. At K = 50 the proof is
    found. At K = 60 it is not: the last entry of the default ladder has 192 bits, 57
    digits. `--work dd,mp192/dd,mp256` finds it there. At K = 80 a longer ladder alone is
    not enough, because the exact products of the change of variables hold the rows to
    3e-79 of their size; `--ortho gs --work dd,mp192/dd,mp384` finds the proof.
  - *A run that does not look for this proof.* Under `--gap-rule distance`, and under
    `--direct off` unless a hot start comes before that run, only a contradiction that
    shows in exact arithmetic ends a run with exit status 3. The three rows and the two
    discs then end with exit status 1.

  The run ends at a y that violates constraints, and the number in its line `bound: b.y`
  then bounds nothing.
  The report says "NOT converged", counts the violated constraints in the line
  `feasibility of y`, and says that either the problem has no solution or the iteration
  stopped before it reached one; it does not decide which. If it adds that "the
  multipliers pass the certificate", that proves nothing without a y that satisfies the
  constraints.
- **Every unknown must appear in a constraint.** A file with an unknown that no
  inequality mentions is refused.

## Constraints that can hold only with equality

An interior-point method needs a point strictly inside every constraint. A file whose
constraints leave no such point is solved only where the reader can restate it.

- **Exact pairs are restated.** Two inequalities of which one is minus a positive
  multiple of the other are read as the equality they state (above). So are two matrix
  records of the same kind and size of which one is minus a positive multiple of the
  other, entry by entry. `U`, `D`, `Q` and `C` records are never half of a pair.
- **Other cases are named, and the problem is then not solved.** Three or more
  inequalities of which a positive combination vanishes (y1 >= 0, y2 >= 0,
  -y1 - y2 >= 0), a pair that is opposite only once other equalities are used, a disc
  that touches a half plane at a point with rational coordinates: the direct start gives
  no result, the centring after it stops, and the report says "Lines 4-6 of the file can
  hold only with equality" and to write them as `E` records. The run ends with exit
  status 1; write the equalities and run again. The advice ends with "If these
  constraints cannot all be zero together, the problem has no solution": where scone has
  a proof of that, the run ends with exit status 3 instead (previous section).
- **Some cases are not found.** The question is decided in fractions, and is not asked
  when the weights of the combination are not fractions, when more than 64 records
  shrink together, when the fractions would take too long, for a record from which the
  reader has removed a direction, or for a matrix file. The centring then runs to its
  limit, and the run ends with exit status 1 without the advice.
- **A pair that is opposite only to the printed digits** is a thin wedge, not an
  equality (see "What the reader does to the file").

## Scales

A factor common to the whole file is harmless: the same three rows written at 1e155 or
at 1e-300 are solved like the file at scale one. A constraint written far from the others
is harmless too under the default, in which each row has a weight of its own in the
change of variables (`--row-weights`; `docs/HOW_IT_WORKS.md`, section 2). The items
below say what each kind of file does without those weights, that is with
`--row-weights off`, and in the run that follows one with weights that failed. (The
versions before 0.3.0 had no weights and no direct start:
`--direct off --row-weights off` repeats the runs of version 0.2.0.)

- **A direction that only a far constraint bounds.** Take 0 <= y1 <= 2 with the upper
  bound written at 1eK times the scale of the other rows, `L 2eK -1eK 0`, next to
  0 <= y2 <= 1, and maximise y1 + y2. With the weights the file is certified, at the
  optimum 3, in 7 iterations at K = 100 and in 8 at K = 154 and at K = 100000. Without
  them it is certified at K = 100 and at K = 153, and at K = 154 it is refused when it
  is read, with the line of the record and the words "Write the constraints in
  comparable units": the iteration squares such numbers, and the squares leave the range
  of machine numbers. The same holds for the maximum of y2 on the unit disc next to the
  row `L 1.5eK 0 -1eK`: without weights solved at K = 153 and refused at K = 154.
- **A far constraint that is not where the iteration starts.** The disc `U 1 0 0 1`
  next to `L 0.5eK 0 -1eK` (y2 <= 0.5, written at 1eK), maximising y1: the optimum is
  0.866. With the weights it is certified in 9 iterations at K = 30, at K = 154 and at
  K = 100000. Without them it takes 46 iterations at K = 30, and about 100, 120 and 140 at
  K = 80, 100 and 120. At K = 154 the last digits of the arithmetic decide: one build
  certifies it after 181 iterations, with an entry that the program adds to its precision
  ladder; another ends with exit status 1 and `NOT solved: no certificate`, at a feasible
  point whose bound is 4e-91: a true bound from below, far from the optimum, with no upper
  bound claimed.
- **A constraint written far below the others.** Without weights, a unitarity record of
  order one next to a row written at 1e300 that contains the same unknowns stops the change of variables, with exit
  status 1 and the message that an unknown "is linearly dependent on the previous ones";
  the message adds that constraints written far below the rest have this effect. With
  them the file is certified.
- **What the weights do not cover.** They are one number for each row, read from sizes.
  A block whose own entries lie many orders of magnitude apart, 1e9 on one diagonal
  entry and 1e-9 on the next, can take more iterations with weights than without. An
  example is the unit disc stated twice, as [[1e9 (1 + y1), y2], [y2, 1e-9 (1 - y1)]]
  and as [[1e-9 (1 + y2), y1], [y1, 1e9 (1 - y2)]]: the maximum of y1 + y2 takes 16
  iterations with them and 6 without. And a feasible set that is very long in one
  direction and thin in another, such as 0 <= p + q <= 1e50 with 0 <= p - q <= 1, is one
  on which the run with weights can end without a certificate; the run without them that
  follows gives the result, in the time of the two. (Here the order of the rows decides
  it: written as p + q >= 0, p + q <= 1e50, p - q >= 0, p - q <= 1, the file is of this
  kind.)
- **Files written at very different scales.** Up to 2^40 (1e12) between the scales of
  a file the exact products are always kept. Beyond that they are kept up to a limit
  that the run measures on them (2^66 to 2^68 in the runs seen, near 2^91 after a second
  computation), if the run has the default rule of the gap, a `--gap` of 1e-30 or
  larger and no `--eval-y`, if the problem file and the file of `--objectives` are
  regular files that can be read again from their beginning (not a pipe; the standard
  input only where the system opens the file behind it anew, as Linux does), if no
  entry of R^-1 that the zeros of the rows show to be zero came out different from
  zero (`docs/HOW_IT_WORKS.md`, section 2), and if the file is not a matrix file with
  blocks of both kinds read under `--metric all`, whose exact products are kept within
  2^40 only ("Matrix files", below). Otherwise Gram-Schmidt computes the change
  of variables, and the report says which line stands apart and what was measured:
  "Gram-Schmidt because line 4 stands too far from the other constraints ...". The rule
  looks at sizes only, so a file with one constraint that is never active goes the same
  way. Where the rows have weights, the scales that count are those that the weights
  leave, and few files are beyond 2^40. A scale that the whole file shows, a file
  written as a whole at 1e155 and read without weights, is compared with 2^40 in every
  case.
- **A run with weights of the rows that fails is made a second time**, without them. The
  result is that of the second run, also where the first had a certificate that missed
  the gap asked and was closer to it, and for every objective of a list, those included
  that the first had certified. It costs the time of both, and a file whose optimum has
  no certificate always pays it. The long face of 1e250 above ("A run ends as solved
  only with a certificate") makes between 500 and 600 iterations in all, depending on
  the build, before it ends with exit status 1, and about a third of that with
  `--row-weights off`. A file that has no solution pays it only where the first run
  finds no proof of that: a run that ends with exit status 3 is not made again. The
  other exceptions are a file whose own numbers show that its constraints can hold only
  with equality, and a run that is ended from outside. The second run needs the files of
  the command line and the executable as they were, as the next item says; where a list
  of objectives comes through a pipe the rows have no weights.
- **A run that kept the exact products beyond 2^40 and fails is made a second time**,
  with the exact products kept within 2^40 (`docs/HOW_IT_WORKS.md`, section 2, "A
  second attempt"). Its cost is that of two runs. A run that is ended from outside (a
  time limit, a memory limit) is not made a second time; with `--ortho gs` the run is
  the one that the second attempt would be. The second attempt needs the executable
  as it was started: if it was removed, replaced, rebuilt or only touched during the
  run, the line on the standard error says that it "is not found as it was when the
  program was started (a regular file with the same device, inode, size and time of
  change)", and the run ends as the first attempt ended.
- **A feasible set that is far thinner than the iteration resolves.** One channel with
  S = 1 - 1e-235 + i (0.1 y1 - 0.02) and |S| <= 1 holds only within 1.4e-116 of
  y1 = 0.2. The reader takes nothing for zero, so the file is read as it stands; the
  run ends with exit status 1 and `NOT converged`, and the line "a likely reason of the
  failure" names the record.

Write the rows in the units in which they are computed, or each row divided by its
largest coefficient; both are fine.

## The change of variables

The exact integer products that compute the change of variables by default
(`--ortho auto`) do not cover everything. Gram-Schmidt at `--prec` bits takes over,
and the line under `preconditioning` says why, in these cases:

- a `--gap` below 3e-67;
- scales further apart than the limit of the run (above);
- an inner product over a part of the rows: `--metric unitarity` with constraints that
  do not bound the size of an amplitude, which on a matrix file means every file that
  has blocks of both kinds, as the two matrix files of `examples/` have (under the
  default, `--metric all`, such a file has its inner product over all rows);
- a cancellation of the basis deeper than the routine was built for, which is about
  2^490. `examples/05_cancelling_basis/make_problem.py 250` writes a problem whose
  cancellation depth is 2^603; with `--prec 2400` the report says "Gram-Schmidt
  because the exact products modulo primes could not certify their result ... beyond
  the range of this routine", and the run ends certified.

No verdict depends on which of the two ran. Their new variables agree to about 2^-70
only, so two runs of the same file with the two ways give the same bound to the gap and
another y beyond it. With Gram-Schmidt the first of the three items of "What the
certificate does not cover" applies.

## The precision ladder and the fast QR route

Both belong to the iteration (`docs/HOW_IT_WORKS.md`); neither can make a result
wrong, because a result is certified from the data at `--prec` bits whatever the
iteration did.

- **At the end of the digits of an entry of `--work`, the path depends on its last
  bits.** How many iterations an entry makes before it hands over, and, at the very
  edge of what a ladder solves, whether the run ends certified or with its certificate
  short of the gap, can then differ between two builds, between `--qr fast` and
  `--qr gs`, and between the direct start and `--direct off`. For example,
  `examples/01_toy` at `--gap 1e-28 --work dd`, built with Apple clang, ends certified by
  the direct start, with a relative gap of 8.9e-29; with `--direct off` it ends with exit
  status 1 and two proved bounds whose relative gap is 1.01e-28. Built with GCC it ends
  certified with either. So a run whose `--gap` lies at the limit of its ladder can end
  with 0 or with 1 for reasons that have nothing to do with the problem. With one more
  entry, `--work dd,mp256`, and with the default ladder, this file is certified at 1e-28
  and at 1e-30 in all these cases. An upper bound is printed only when it is proved, in
  every run.
- **A ladder that ends in double-double can stop short of the gap.** With
  `--work double,dd` or `--work dd` a run can end with
  `NOT solved to the requested tolerance: the certificate holds` and two proved bounds
  that are further apart than the gap; the report names the ladder that finishes.
  `examples/03_two_particles_2d` at `--gap 1e-25 --work dd` ends so and names
  `--work dd,mp256`. The default ladder is extended by the program where it is too
  short; a ladder that is given is left as it is.
- **Such a ladder can also end without any upper bound, after it had one.** The report
  is of the last point of the path. If that point has lost a multiplier to the rounding
  of double-double, the run ends with
  `the iteration converged but the high-precision checks FAILED`, the report prints
  `upper bound on the optimum = none`, `out.txt` holds `primalObjective = inf;`, and no
  ladder is named, although earlier points of the same run had the certificate: the
  lines `the certificate holds at 768 bits ...: not yet` show the gap that was proved
  there, and their bounds are not reported. `examples/01_toy` at
  `--gap 1e-30 --work dd`, built with GCC, ends so, after fifteen such points with a
  relative gap down to 1e-28; built with Apple clang the same command ends with
  `NOT solved to the requested tolerance: the certificate holds` and two proved bounds.
  With `--work dd,mp256`, and with the default ladder, the file is certified at that gap
  in both. `bound: b.y` is a valid bound from below in every one of these runs, because
  y satisfies the file.
- **The fast routine of the QR route (`--qr fast`, the default) is asked from 64
  unknowns and 4 rows for each unknown.** Below that, and where an entry of the ladder
  factorises in multiple precision, a Gram-Schmidt loop computes the factor with either
  value of the option, and the run is the run of `--qr gs` bit for bit. In the
  examples of this release the routine is never asked: the largest has 51 unknowns.
- **What was measured of the routine.** Its factor was compared with a reference
  computed at 640 bits in 1,952,199 calls that it answered, on x86-64 processors of two
  makers, and it was the same bit for bit on 1 to 64 threads. The rule that it is held
  to, an error of at most 8 times that of the Gram-Schmidt loop on the same matrix,
  failed in 36 of these calls, all on matrices of one constructed kind and all with
  exactly 32 columns; with 64 columns and more, where the solver asks, none of 794,675
  calls failed. In version 0.2.0, on a problem with 239 unknowns and 16,640 rows the
  routine answered all 68 factorisations of the run, on one with 815 unknowns all 3,
  and the first of these two ends with the same two bounds to 22 digits under
  `--qr gs`. The routine does not always answer: on the conformal problem with 274
  unknowns it gave a factor in 24 of the 202 factorisations of one entry of the
  ladder, and the loop computed the others. The report counts both, in the lines
  "... factorisations through QR ...".
- **What was not measured.** Matrices with 128 columns or more are 33,807 of those
  calls, so a failure as rare as the one at 32 columns (5 in 100,000) could not have
  been seen at the sizes of large problems. Only the largest entry of the error was
  measured. The routine is long, 2,798 lines, and what is known of its accuracy is
  these measurements, not a proof.
- **What protects the result.** The solver checks every factor that the routine
  returns and takes the loop where the routine gives none or the check refuses it;
  after three such calls in a row it stops asking for the rest of that entry's run.
  That check does not refuse every factor that is worse than the loop's: it is there to
  keep a bad factor from costing iterations, and a factor that is a few times less
  accurate than the loop's passes it. No bound rests on it. The certificate takes the
  factors that it needs from the loop, never from the routine, and y is checked against
  the file. `--qr gs` never asks the routine.
- **Memory of the routine.** It works on a matrix of its own, so one more copy of the
  rows, in double-double numbers (16 bytes for each entry), is held for the time of a
  call.

How long either route takes is not said here; the paper has the measurements
(arXiv:2612.18881).

## The hot start

With `--save-start` a run leaves points of its path in a folder, and with `--hot-start` a
later run on a similar problem goes on from one of them (`docs/OPTIONS.md`, "Starting
from an earlier run"). The examples are made from `examples/03_two_particles_2d`, whose
objective is its first unknown y1; from scratch it takes 16 iterations.

- **It saves iterations, and nothing else.** The file is read in full, its change of
  variables is computed, and the result is checked and certified as in every run.
- **It can cost more than it saves.** That depends on how far the solution moves. Take
  the unitarity conditions at the first, third, ..., fifteenth energy out of the file, 24
  constraints: the optimum is then 493.5 in the place of 4.839, and from the path of that
  run the whole file takes 18 iterations. A path that has not arrived after about as many
  iterations as the earlier run had left at that point, a quarter more and 15, is given
  up: its iterations are lost, and the run goes on from scratch.
- **The number of unknowns must be the same.** Otherwise the folder is not used: `it is a
  path in 45 variables, and this problem has 4`.
- **A constraint is known only in the same digits and with the same blanks.** With every
  number of the file written to 40 digits, where the file has 45, no constraint is
  recognised (`no block of this file was in the file of that run`), and the run starts
  from scratch; the same happens with a second blank between its numbers. So a hot start
  does nothing for a scan over a parameter that changes every constraint.
- **Another objective must be close to the first.** The multipliers of the earlier path
  satisfy the equation of the earlier objective, and a point of it is taken only where
  they nearly satisfy that of the new one. From the path of the file itself the maximum of
  y1 + 1e-6 y2 takes 8 iterations (15 from scratch), and that of y1 + 1e-3 y2 takes 14 (16
  from scratch); for y1 + 1e-2 y2 no point of the path is a start.
- **Only a run whose every objective is certified leaves a path**, and only at its end. A
  run that ends in another way, or is stopped, leaves the folder as it was. Of a list of
  objectives the first that depends on y leaves its path, and it is the one that goes on
  from an earlier path.

## Matrix files (`--pmp`)

The reader of SDPB matrix files is there so that an existing input can be tried
unchanged (`docs/SDPB.md`). The native format is the better statement of a problem.

- **Files it refuses** (exit status 1): a polynomial of degree one or more; a file
  without `normalization`, or with a normalization and an objective of different
  lengths.
- **Prefactors and sample scalings are not applied.** scone imposes the matrix of
  polynomials of a block as the file has it. SDPB imposes that matrix times the
  prefactor of the block at its sample point. For a positive factor the constraint is
  the same. For a factor that is not positive it is not: a solve says so and ends with
  exit status 1 after its report, with or without `--outDir`. Nothing is written to the
  folder of `--outDir` and nothing into the directory of `--out`; with `--eval-y` the
  status is 1 as well, whatever the y. (`--dump-rows`, which solves nothing, is not
  concerned.)
- **Entries of a block that are nearly multiples of each other.** The reader stores a
  block by the independent rows that its entries are built from, and takes an entry
  for dependent on another when the two are multiples to 2^-256 (at the default
  precision). If they are multiples to that accuracy and not exactly, something of the
  block is left out. That part is measured and counted by the certificate. Where it is
  too large the run prints a NOTE that names the block and ends with exit status 1,
  without a certificate, at any `--prec`; it does not end as solved. The native format
  keeps every row.
- **Equalities are recognised only as pairs of opposite 1 x 1 blocks, and only when
  the normalization is a unit vector** (1, 0, ..., 0). With another normalization the
  report names the two blocks and says that they are left as they stand; the feasible
  set then has no interior, and the run is not solved. The same is done, with the reason
  in the report, when a number of such a pair has a decimal exponent beyond 20000 in
  size, when the equalities are beyond the allowance of exact work, or when they fix
  every variable: a matrix file has no elimination in rounded numbers. Opposite blocks
  of size 2 or more are not looked for. Write such a problem in the native format, with
  `E` records.
- **A normalization that is not a unit vector** makes every coefficient a difference
  of two terms, computed in rounded numbers; where the two cancel, the coefficient is
  computed again from the decimal numbers of the file, in fractions. Where that cannot
  be done (a number with a decimal exponent beyond 20000 in size) the run ends with
  exit status 1, names the block and the unknown, and concludes nothing.
- **A block of constants must be positive semidefinite.** One with a negative
  eigenvalue makes the file infeasible (exit status 3). One that is singular exactly as
  the file has it, written with decimal fractions that are rounded when they are read,
  such as [[1, 0.3], [0.3, 0.09]], is neither dropped nor called infeasible: the run
  stops with exit status 1 and names the block. With binary fractions,
  [[1, 0.5], [0.5, 0.25]], the block is seen to hold. A block of size 2 or more that
  the equalities of the file make constant and singular is dropped by the reader, and
  the final check may then leave it undecided.
- **A block with a row and a column of zeros** is solved: the reader takes that
  direction out of the block.
- **Blocks that the reader takes for bounding, and the runs that follow.** The reader
  decides by a test on the numbers of a block whether the block bounds the unknowns. A
  block can pass without bounding anything. Under the default, `--metric all`, the
  inner product of the change of variables is over all rows, and such a block enters it
  in a frame that the rounding of its numbers has chosen; a run on a file with blocks of
  both kinds that does not end with a certificate is made again as under `--metric
  unitarity`. Under `--metric unitarity`, as in version 0.1.0, the change of variables
  is built on the bounding blocks alone, and where a run ends with exit status 1 and no
  upper bound after its bounding blocks left directions of the unknowns unseen, the file
  is solved a second time with no block taken for bounding (`docs/SDPB.md`, "A second
  attempt on a matrix file"). What this does not do:
  - Under `--metric unitarity` it does not help where a block that bounds nothing
    stands next to blocks that do, and together they see every direction: no second
    attempt is made, and the run ends without a certificate. The reading of the default
    can serve such a file: the file of the tests of this kind is certified by it at
    once. The reading without bounding blocks can also be asked for with
    `SCONE_NO_BOUNDING=1` (`docs/DEVELOPING.md`).
  - The attempt with no block taken for bounding is not made after a run that has
    established an upper bound, also one that is not within `--gap`: that bound stands.
    With `--objectives` it is made only if no objective ended with an upper bound. The
    run under `--metric unitarity` that follows a run of the default is made all the
    same, and what it gives replaces what that run gave.
  - Neither reading makes a problem solvable that has no optimum. SDPB's
    mixed-correlator example as a matrix file, with its polynomial blocks sampled on a
    fixed grid, is one: under `--metric unitarity` its second attempt gets through the
    change of variables and ends, rightly, without a certificate ("the objective may
    have no bound along a direction of the feasible set"), and under the default the
    run over all rows that comes before it ends without one as well. This is not the
    native file of the same problem sampled at a list of points, of which "Problems it
    does not take" speaks.
  - It costs the runs that follow, and each of them can end without a certificate as
    well: under the default a file with blocks of both kinds that is not certified is
    solved twice, or three times, and once more if its rows had weights ("Scales",
    above), and the standard output then holds as many
    reports, none with a certificate. Each run begins with a direct start, and behind it
    can also try the larger starts. (No run follows one that ends with exit status 3.)
- **Unitarity blocks next to positivity blocks.** Under the default, a matrix file that
  has blocks of both kinds takes the inner product of its change of variables over all
  rows, and the exact products compute it where the scales of the rows, with their
  weights, lie within 2^40 of each other. Beyond that, their result is discarded, the file is read a second
  time, and Gram-Schmidt computes the change of variables over all rows ("The change
  of variables", above), which can be much of the time of a large run. Under `--metric
  unitarity`, as in version 0.1.0, the inner product is over the bounding blocks only,
  and the change of variables always takes Gram-Schmidt. The native file of the same
  problem, which `tools/pmp_to_cone.py` writes (`docs/WRITING.md`), can keep the exact
  products beyond 2^40, up to the limit that its run measures ("Scales", above).
- **The multipliers of the output folder.** For a file that has a bilinear basis or a
  reduced scaling of its own, which change SDPB's X and Y in a way that scone does not
  follow, a run with `X` or `Y` in `--writeSolution` writes no file and ends with exit
  status 1; without `X` and `Y` the folder is written (`docs/SDPB.md`).

## What the certificate does not cover

- **Three things are covered by a standard estimate of their rounding, and not by a
  bound on every term:**

  1. the change of variables, when Gram-Schmidt computes it;
  2. the lower bounds sigma and mu, when they come from a factorisation in the
     arithmetic of the iteration;
  3. the unknowns that the equalities of a native file eliminate, when they are
     computed again for the y that is written.

  The limit of 1/2 on eta, where the theorem needs 1, is a margin. It is not a bound on
  these three. No file is known on which one of them makes a bound wrong.
  `docs/CERTIFICATE.md` explains each, and how the report shows which of them apply to
  a run.
- **It is as good as the rows are held.** With the exact products of the change of
  variables the solver holds its rows to 2^-261 (3e-79) of their size, and the
  certificate counts that, times the size of the solution, in its bounds. For a
  solution of very large size and a gap far below the default the two bounds can then
  miss the gap: the report says "--ortho gs holds them to the bits of --prec", and
  `--ortho auto` chooses Gram-Schmidt by itself for a `--gap` below 3e-67.
- **A multiplier that is small and that the certificate needs.** Maximise
  y1 - 1e-K y2 with |y1| <= 1 and y2 >= -1. The optimum 1 + 1e-K has a multiplier of
  size 1e-K on the last row, and no other constraint sees y2, so the certificate needs
  the rows to better than 1e-K. The file is certified at K = 60. At K = 100 the run
  ends with exit status 1 at the right b.y, and the report names `--ortho gs`, which
  certifies it.
- **A number that the solver knows to few digits.** An objective or a row can be what
  an elimination leaves of terms that are 1e200 times larger; it is then known to the
  rounding of those terms. The certificate counts this, and the run ends with exit
  status 1 and two true bounds that are far apart, or with a bound from below and no
  upper bound. The report names the `--prec` that holds more: a small file with a
  cancellation over 225 digits ends with bounds 4e-5 apart at the default precision,
  with the advice `--prec 832`, and is certified at that precision. Where the reader
  has eliminated the equalities in rounded numbers and the objective has very large
  coefficients, the bound from below that is printed can be a number such as -1.8e+72:
  true, and useless.
- **The y beyond the bound, and the physics that the file leaves out.** See
  `docs/CERTIFICATE.md`, "What the verdict does not say".
- **Cost before the solve for a large block that the reader rewrites.** Where a block
  is stored by fewer rows than it has entries, the certificate needs a lower bound on
  the size of those rows, found by an elimination at `--prec` bits whose cost grows
  like the cube of their number. For the blocks of bootstrap problems, of a few rows
  each, it does not show.

## Running the program

- **Objectives through a named pipe, with `--out` or `--outDir`.** With an output
  place the program reads the file of `--objectives` twice: once for the names of the
  output places, before the problem is read, and once for the objectives. A named pipe
  gives its text once, and the run then waits for ever at the second reading, before
  any report is written. Without `--out` and `--outDir`
  the file is read once, and a pipe works. Give the objectives in a regular file when
  the run writes its files.
- **A caller that reads neither stream until the end.** The report goes to the
  standard output, and NOTEs and messages to the standard error. A program that starts
  scone with both streams as pipes and reads neither of them until scone has ended can
  wait for ever once what scone prints is more than a pipe holds; after a second
  attempt there are two reports or more. Read the streams as they come, or send them
  to files.
- **Several threads that find the same fault.** When the rows of blocks are too close
  to dependent to be brought to unit size after the change of variables, each thread
  that finds such a block prints its line, `block ... which lost rank; raise --prec`,
  so the standard error can hold that line more than once; the program ends once, with
  exit status 1.

## Options to leave alone

- `--gap-rule distance`, `--schur dot` and `--rho` exist for tests and comparisons
  (`docs/OPTIONS.md`, "Options for tests and comparisons"). Under the first a run can end with exit status 0 on an
  estimate, with the words "by the ESTIMATE of --gap-rule distance" in its result line
  and "solved by the estimate of --gap-rule distance, not certified" in `out.txt`; it
  can call a point optimal that is not. Do not use it for results. With `--rho` the
  column `rho` of the iteration table is no bound.
- The environment variables of `docs/DEVELOPING.md` change what is computed; a report
  made with one of them says that a developer setting is in force.
- **`OMP_NUM_THREADS=1` and `--threads $(nproc)`.** On some clusters the module system
  sets `OMP_NUM_THREADS=1`, and GNU `nproc` obeys that variable, so a job script with
  `--threads $(nproc)` runs scone on one thread. The second line of the report says how
  many threads the run has (`threads 1`). Give the number of the job's processors, or
  unset the variable.

## What was tried

For this page the program was built and run with Apple clang on macOS (Apple silicon),
and, where the page names GCC, with GCC 15 on the same system.
`docs/INSTALL.md` says which compilers and systems
were tried and what is known not to work. `docs/SDPB.md` compares the output folders of
scone and of SDPB on three matrix files, number by number. How long the two take is
measured in the paper (arXiv:2612.18881), not here.
