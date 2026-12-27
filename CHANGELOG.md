# Changelog

## 1.0.0 (2026-12-27)

What this version changes against version 0.3.0:

- **The path begins at once.** Before 1.0 a run first centred: it went by Newton steps
  to a point well inside every constraint, and followed the path to the optimum from
  there. Now the path begins at a point that is made without a search and has a slack of
  at least one for every constraint, the *direct start* (`docs/HOW_IT_WORKS.md`, section
  3). That point need not satisfy the constraints; the path comes inside them on its
  way. Each of its steps takes up to three corrections: further solves with the
  factorisation that the step has already, which allow a longer step. And far from the
  path each multiplier takes a step of its own, so that a few constraints do not hold back
  all others. On `examples/03_two_particles_2d` the run takes 16 iterations, in the
  place of 4 of the centring and 15 of the path: on a file of that size hardly anything
  is gained. On problems with many partial waves, where the centring took a third of all
  iterations or more, their number falls to between a third and about a half.
- **What stands behind the direct start.** Where its path does not end with a
  certificate within the gap asked, nothing of it is used. A NOTE says so, and the run
  goes on as version 0.3.0 runs the file: the centring, then the path. So a file that
  0.3.0 solves is still solved, with one exception at the very limit of the digits
  (`docs/HOW_IT_WORKS.md`, section 3). With several `--objectives` the centring still
  comes first for each of them, and the paths after it take the corrections.
- **The option `--direct`.** `on` is the default. `off` repeats the runs of version
  0.3.0, step for step: the same numbers in the tables, in `out.txt` and in `y.txt`. The
  options `--no-center` and `--kappa` are about the centring, and change nothing in a
  run whose direct start arrives (`docs/OPTIONS.md`).
- **Going on from an earlier run: `--save-start DIR` and `--hot-start DIR`.** They are
  for a sequence of similar problems in the same variables: constraints that are added
  where the last solution violates unitarity, a refined grid, an objective close to the
  last one. A run with `--save-start` whose every objective is certified writes points
  of its path into a folder, and a run with `--hot-start` goes on from one of them, as
  late on the path as the new constraints allow. The constraints that stand in both
  files in the same digits and with the same blanks start with the multipliers that they
  had there; new ones may be violated at that point. Where no point of the folder is a
  start, or the path from it does not end with a certificate, a line of the report says
  so and the run goes on as without the option. The result is judged by the same
  certificate in every case: the folder can cost iterations, and never gives a wrong
  result. On `examples/03_two_particles_2d`, from the path of the same file without its
  constraints at s = 29.9, the run takes 11 iterations in the place of 16
  (`docs/OPTIONS.md`, "Starting from an earlier run").
- **Problems without a solution: exit status 3 with a proof.** The multipliers of a path
  can prove that no y satisfies the constraints: positive weights with which the
  constraints add up to a negative number, whatever y is (`docs/CERTIFICATE.md`, "Exit
  status 3"). A default run watches for this on its way, and ends as soon as the proof
  holds at `--prec` bits. Its report has the line `result: NO SOLUTION: no y satisfies
  the constraints of the file, proved at 768 bits (see below)`, the numbers of the
  proof, and the constraints with the largest multipliers: those that contradict each
  other. It works for a native file and for a matrix file. Three rows such as y1 >= 1,
  y2 >= 1, y1 + y2 <= 1 end in this way, and so do two discs that do not meet; under
  0.3.0 both ended with exit status 1 and `NOT converged`.
- **For scripts: a file that ended with exit status 1 can now end with 3.** After such a
  proof the files of `--out` and `--outDir` are written as after a run that did not
  converge, and `out.txt` has a reason that 0.3.0 did not have: `terminateReason = "no
  solution: no y satisfies the constraints, proved with multipliers";`. The four ways to
  exit status 3 that 0.3.0 had, in exact arithmetic, keep their message, which ends "the
  problem is infeasible"; they print no line `result:` and write no file. A file that
  met the last of them, the test of the centring, can now meet the proof first. Exit
  status 1 still does not say that a solution exists (`docs/LIMITS.md`).
- **Large problems: less work in an iteration.** Three things, all with the same
  certificate behind them (`docs/HOW_IT_WORKS.md`, sections 2 and 5). Where the unknowns
  fall into groups that no row links, as those of several amplitudes in a coupled system
  do, the change of variables and the products of an iteration are made group by group;
  a line of the report gives the groups. From 192 unknowns the costly matrix of an
  iteration is formed and factorised in machine numbers first, and rounds of conjugate
  gradients in double-double make its solves exact enough; `--schur auto`, the new
  default, does this, and `--schur tiles` is the way of 0.3.0. And the factorisation in
  double-double, which takes over where machine numbers are not enough, goes by blocks of
  columns. On a problem with 1412 unknowns in three groups and 23,328 rows an iteration
  takes a third of the processor time that it took before, or less.
- **Reading the numbers of a file.** They are converted by code of scone's own
  (`src/decimal.hpp`), by all threads at once; before, on some systems, one number was
  converted at a time. The final check of a matrix file, which reads the file again,
  works in the same way. The numbers read are the same to the last bit. In a matrix file,
  entries of a block that repeat one another are worked out once. `make check` has a
  fourth part, which compares this conversion with that of the library MPFR, and a fifth,
  for the new factorisations.
- **What costs more.** A run that ends without a certificate has made one more attempt,
  the direct start, before it says so. A second report that follows it, as in 0.3.0
  (without the weights of the rows, or as under `--metric unitarity`), begins with a
  direct start of its own. `--maxit` limits every attempt by itself.
- **Three faults repaired.** With `--objectives` on a matrix file in which two opposite
  blocks of size one state an equality, the files `x_<j>.txt` of these two blocks (and
  their part of `X` in SDPB's layout) were computed with the objective of the file,
  where that of the list belongs. And for an objective that is constant on the feasible
  set these files held multipliers that do not satisfy its equation; now they are zero,
  but for those of such a pair of blocks. Both are right also with `--direct off`. The
  bounds, y and all other files were not concerned. The third is about macOS, where a
  run could, very rarely, end at once with a bus error (signal 10) and without a line of
  its report. The OpenMP library of LLVM keeps a small file in `/tmp` for each process
  that uses it, named after the number of the process. A process that is killed at its
  very start can leave this file empty, and the library then ends every later process of
  the same number. scone now removes such a left-over before it calls the library.
- The formats of the input, the other options and their defaults, and the names and the
  layout of the output files are those of 0.3.0. The bounds and the y of a default run
  agree with those of 0.3.0 to the digits that the gap fixes; the digits beyond them are
  those of another path. At the same gap this y can lie further from the optimal one: on
  `examples/04_two_particles_2d_sdpb` at `--gap 1e-15` by 5e-8 of its largest component,
  where that of 0.3.0 is off by 2e-9. A smaller `--gap` brings it closer
  (`docs/SDPB.md`, "The solution y"). A run whose direct start arrives does not centre:
  its report has no table of a centring, and its `iterations.json` no record of the
  phase `centring`.

## 0.3.0 (2026-12-24)

What this version changes against version 0.2.0:

- **A better start for files whose rows differ much in size.** Before it follows the path
  to the optimum, scone centres: it goes from a first point, at which every constraint
  has a slack of one, to a point well inside all of them. A row whose numbers are all
  tiny, such as the unitarity condition of a high spin near threshold, has there a slack
  many orders of magnitude below one, and the centring spent its iterations on that
  distance; on large files it could end without arriving. Now each row has a weight of
  its own in the change of variables, a power of two near the inverse of its natural
  size, which scone reads from the numbers of the file (`docs/HOW_IT_WORKS.md`, section
  2, "A weight for each row"). On `examples/03_two_particles_2d` the centring takes 4
  iterations in the place of 17, and on `examples/04_two_particles_2d_sdpb` 3 in the
  place of 15; on files with many spins the gain is larger. The problem, the slacks, the
  multipliers and the certificate are those of the file, as before.
- **The option `--row-weights`.** `on` is the default. `off` repeats the runs of version
  0.2.0. A file in which no weight would be further than 2^12 from one has none, and
  its run is that of 0.2.0 in any case.
- **A second run behind the weights.** A run with weights that ends without a
  certificate within the gap asked, or stops in its change of variables, is followed by
  the same command line without them, and a NOTE stands between the two reports. The
  result is the last report, with its exit status and its files. So the standard output
  can now hold one report more than before, up to three on a native file and four on a
  matrix file; and on a file that has no certificate the run takes longer, often twice
  as long
  (`docs/LIMITS.md`, "Scales"; `docs/OUTPUT.md`).
- **Constraints written at very different scales are solved.** Files that 0.2.0 refused
  with the words "Write the constraints in comparable units", or on which it ended
  without a certificate, because one constraint was written at 1e154 times the scale of
  the others or beyond, are now certified in as many iterations as in comparable units.
- **sigma of the certificate.** In many runs with weights the number sigma of the report
  comes from a factorisation in the arithmetic of the iteration, as it did under
  `--metric unitarity`, and not from the orthonormal rows of the change of variables.
  The report says which. The second of the three allowances of `docs/CERTIFICATE.md`
  then applies to it.
- The format of the input, the other options and their defaults, the output files and
  the meanings of the exit statuses are those of 0.2.0.

## 0.2.0 (2026-12-12)

What this version changes against version 0.1.1:

- **The cone format, version 3: the constant first, everywhere.** Line 1 of a cone file
  is `scone-cone-problem 3`, and its objective line, line 3, now writes its constant
  first, `objective b_0 b_1 ... b_n` for the quantity b_0 + b_1 y1 + ... + b_n yn to
  maximise, as every record writes its constant first (`docs/FORMAT.md`). The records
  are written as in 0.1.1. The program reads version 3 alone: a file of version 1 or 2,
  whose objective line ends with its constant, is refused at its line 1, with exit
  status 1 and a message that says how to update it: write 3 on line 1 and move the last
  number of line 3 to its front, both together, or the file states another problem.
  `tools/check_cone.py` reads version 3 alone as well.
- **A list of objectives begins with a line that names its kind.** A file of
  `--objectives` for a cone file (`--cone`) begins with the line `scone-objectives 3`,
  and each objective after it is written as the objective line of the cone file, the
  constant first: `[label:] <constant> <v_1> ... <v_n>`. A file for a matrix file
  (`--pmp`) begins with the line `scone-matrix-objectives 1`; its objectives are written
  as in 0.1.1, one number for each variable of the matrix file. A list without its first
  line, or with the first line of the other kind of list, is refused at its line 1, with
  exit status 1 and a message that says what to change (`docs/OPTIONS.md`).
- **The last line of a certified run.** A run that ends with exit status 0 under the
  default rule now ends with the line `verdict: optimal, certified`, as in the example of
  the paper: one whose every objective is certified, and one whose equalities fix every
  variable at a point that satisfies every constraint. Every other end keeps its own
  words and its own exit status (`docs/OUTPUT.md`).
- **The writers write version 3.** `tools/scone_write.py`, `tools/SconeWrite.wl` and
  `tools/pmp_to_cone.py` write cone files of version 3, and their lists of objectives
  begin with their first line (`docs/WRITING.md`).
- **A new example, `examples/00_paper`:** the cone file that Appendix A of the paper
  prints, byte for byte, with the command that the paper gives for it, `scone --cone
  example.cone --out result`. It states unitarity, |1 + i (y1 + i y2)| <= 1, and the row
  1.5 - y2 >= 0, and maximises y2; the answer is 3/2. `examples/run_all.sh` runs it with
  that command and checks its last line, its two files and its two bounds. `tests/run.py`
  runs the two commands of the appendix as printed, the one above and the one for a
  matrix file, together with its example of the record `P`, and checks the defaults of
  its table of options.
- **`docs/BENCHMARKS.md`**, a new page: the measurements behind Table 1 of the paper,
  run by run. It gives the machine and the two programs, the settings of SDPB for each
  problem, every run of both solvers behind every time of the table, the input files with
  their checksums, and the commands that repeat one row of each family; the tables of the
  runs are in `docs/benchmarks/`.
- **The solver is unchanged:** a problem given in version 3 is solved as 0.1.1 solves
  the same problem, step for step, to the same files. The options, their defaults and
  the meanings of the exit statuses are those of 0.1.1.

## 0.1.1 (2026-12-10)

What this version changes against version 0.1.0:

- **A matrix file is read over all its rows.** `--metric` applies to matrix files
  (`--pmp`) as well, and its default, `all`, is the default for both kinds of file. On a
  matrix file whose reader takes some of its blocks for bounding (blocks that bound the
  unknowns, as unitarity discs do) and not all of them, the inner product of the change
  of variables is taken over all rows: the bounding blocks enter it in the frame in which
  they bound the unknowns, every other block with its own rows. The exact products modulo
  primes, which 0.1.0 could not use on such a file, then compute its change of variables
  where the scales of the file lie within 2^40 of each other. The line `preconditioning`
  of the report says so: `metric from all ... rows (--metric all: ...)` (`docs/OPTIONS.md`,
  `docs/OUTPUT.md`).
- **`--metric unitarity` is version 0.1.0.** It reads a matrix file as 0.1.0 read every
  one, over the rows of the bounding blocks alone. On every call of the tests of 0.1.0 that
  names a matrix file, 0.1.0 and this version with `--metric unitarity` gave the same
  output and the same files, but for the version that a report names and what is measured
  at run time. A native file, and a matrix file whose reader takes no block or every block for
  bounding, is read as in 0.1.0 under either value.
- **A second run behind the default.** Nothing tells in advance whether the inner product
  over all rows serves a given file as well as the one over the bounding blocks, and on
  one hand-made file of the tests it does not: 0.1.0 certifies that file, and the reading
  over all rows does not, at 768 bits and at 1024. So a run under the default on a matrix
  file with blocks of both kinds that does not end with a certificate is made a second
  time, from the start, as the same command line runs with `--metric unitarity`, and
  0.1.0's own second attempt follows it where 0.1.0 makes one. A NOTE that begins
  `NOTE: the run above read this file with its inner product over all rows (--metric all)`
  stands between the first report and the output of the second run, and everything below
  it is the output of the run under `--metric unitarity`: its reports, its exit status and
  its files. Under the rule of the certificate, and with input files that can be read
  again, such a run therefore ends either with the certificate of the default or exactly
  as 0.1.0 ends it; the file above ends certified, by the second run (`docs/SDPB.md`, "A
  second attempt on a matrix file", says where this does not hold).
- **What the second run costs.** A run that the default does not certify on such a file
  is solved twice, and three times, with three reports, where 0.1.0 makes its own second
  attempt: so is a matrix file of that kind that has no solution. The second run is made
  also after a certificate that is short of the gap, and with `--objectives` where some
  objectives were certified and others were not: its results then replace those of the
  first run. It is not made where the exit status 1 is that of the writer of SDPB's
  output folder, which cannot be given for the file (a sample scaling that is not
  positive, a bilinear basis with `X` or `Y` asked): the run ends there with exit status
  1 and nothing written, as 0.1.0 ends it, but with the report of the first run.
- **Files whose scales lie more than 2^40 apart.** On such a matrix file with blocks of
  both kinds the exact products are computed, their result is discarded, the file is
  read a second time, and Gram-Schmidt computes the change of variables over all rows;
  the exact products of such a file are not kept beyond 2^40, as those of a native file
  can be (`docs/HOW_IT_WORKS.md`, section 2). A run of this kind can take longer than in
  0.1.0, which ran Gram-Schmidt over the rows of the bounding blocks alone; it has also
  certified files that 0.1.0 does not certify.
- **The digits of y in SDPB's folder.** Where the exact products compute the change of
  variables, which on a matrix file with blocks of both kinds is now the default, the y
  that the program holds is a binary number of fewer bits than `--prec`, and it is
  written exactly as it is held. In most runs of the tests, where the iteration ends in
  double-double at the default `--prec` of 768 bits, it has about 180 bits (about 54
  decimal digits of precision), which take about 180 decimal digits to write out:
  `y.txt` and `z.txt` of the folder of `--outDir`, whose notation drops the zeros at the
  end of a number as SDPB's does, then hold about 180 digits where 0.1.0 wrote about 232
  for such a file, and so do the entries of `c_minus_By` where the numbers of the file
  are binary fractions. Where the iteration goes on to a wider entry of `--work`, the
  digits go on further (`docs/OUTPUT.md`, "The folder of `--outDir DIR`"). The `y.txt`
  of `--out` keeps its number of digits, the last of them zeros. This y agrees with the
  y of 0.1.0 to the digits that the gap fixes (`docs/SDPB.md`, "The solution y"): in
  the runs of the tests at a gap of 1e-15, relative to its largest component, to about
  15 digits on a file of 2 unknowns and to about 8, the square root of the gap, on a
  file of 13. The digits beyond them come from another change of variables.
- **`--gap-rule distance`**, a rule kept for comparisons, rests on an estimate on a
  matrix file with blocks of both kinds under the default: the program has no bound on
  the diameter of its feasible set in the variables of an inner product over all rows.
  `--metric unitarity` gives the diameter that 0.1.0 gave.
- **The comments of the source** were shortened. What they told of the history of the
  code is gone, and what a user needs from them is in `docs/`. No line of code changed:
  built with the same compiler and flags (GCC 11.4 on Linux), the program is the same,
  byte for byte.

## 0.1.0 (2026-12-05)

The first public version. What it contains:

- **The solver.** A primal-dual interior-point method for problems of the form
  "maximise b.y subject to c + A y in a product of small cones": discs (unitarity),
  linear rows, equalities, second-order cones, small real symmetric and complex
  Hermitian positive-semidefinite blocks, and coupled-channel unitarity.
- **Where the digits go.** One change of variables in high precision (768 bits by
  default), computed by exact integer products modulo primes or by Gram-Schmidt;
  iterations in double-double arithmetic; and a precision ladder for the last
  iterations (`docs/HOW_IT_WORKS.md`).
- **The verdict.** A run ends as solved, with exit status 0, only when the solution
  passes a check against the input file and a certificate of the upper bound, both at
  high precision. The report prints a bound from below and an upper bound, each rounded
  to the safe side. A problem whose constraints are proved to contradict each other
  ends as infeasible, with exit status 3 (`docs/CERTIFICATE.md`, `docs/OUTPUT.md`).
- **Files written at very different scales.** The change of variables by exact integer
  products is kept beyond scales 2^40 apart, up to a limit that each run measures on
  its own result (with a second, longer computation where the first does not reach),
  when no exact zero of the triangular factor was lost. A run that kept them and ends
  without a certificate is made a second time with the products kept within 2^40
  (`docs/HOW_IT_WORKS.md`, section 2; `docs/LIMITS.md`).
- **A solution far from the start.** Where a path from the generic start ends without
  a solved result after it has been inside the feasible set and advanced by steps of a
  few per cent for 25 iterations in a row, the generic start is made again with a
  starting slack of 1e6, 1e12, 1e18 (for problems whose solution lies far from the
  start: positivity conditions with several correlators sampled at given points,
  positivity bounds of high order). The first path is always followed to its end first,
  and a run in which no larger start is certified ends with what that path gives
  (`docs/HOW_IT_WORKS.md`, section 3).
- **Matrix files: a second attempt.** A run on a matrix file that ends without a
  certificate after its reader took blocks for bounding that leave directions of the
  unknowns unseen is made a second time by the program itself, with no block taken for
  bounding (`docs/SDPB.md`, "A second attempt on a matrix file").
- **Input.** The native format, version 2, and SDPB matrix files
  whose polynomials are constants (`docs/SDPB.md`).
- **Output.** A report (`docs/OUTPUT.md`); `out.txt` and `y.txt` in SDPB's layout
  (`--out`); and, for a matrix file, the output folder that SDPB writes, with
  `c_minus_By`, `iterations.json` and the files of `--writeSolution` (`--outDir`).
- **The command line.** `--help` and `--version`; several objectives over the same
  constraints in one run (`--objectives`); the check of a given solution without a
  solve (`--eval-y`); every value checked against its range before any work
  (`docs/OPTIONS.md`).
- **Tests.** `make check`: about a thousand small problems with known answers, and
  two self-tests that compare the two fast kernels of the iteration, bit for bit, with
  a reference (`docs/INSTALL.md`). `python3 tests/writers.py`: the cases of the two
  Python tools that write an input file (`docs/DEVELOPING.md`).
- **Examples.** Six problems with known answers, each solved at once (`examples/`).
- **Tools.** Two checkers of a solution that share no code with the solver,
  `tools/check_cone.py` and `tools/check_solution.py`. Three tools that write an input
  file in the native format: `tools/scone_write.py` from Python, `tools/SconeWrite.wl`
  from Mathematica, and `tools/pmp_to_cone.py` from an SDPB matrix file
  (`docs/WRITING.md`).
- **Known limits.** `docs/LIMITS.md`.
