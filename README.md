# scone

scone is a solver for S-matrix bootstrap problems. Such a problem has a few hundred
unknowns y, the coefficients of an ansatz for scattering amplitudes, and thousands of
small constraints, each affine in y: unitarity |S| <= 1 for every partial wave at every
sampled energy, linear inequalities and equalities, second-order cones (a bound
t >= |z| on the length of a vector), and small real symmetric or complex Hermitian
matrices that must be positive semidefinite. scone finds the largest value of a linear
function b.y under these constraints, in arbitrary precision, and ends every run with a
verdict on a solution that it has checked against the input file at high precision, or
with a proof that there is none. It reads its own format, in which a constraint is
written as it stands on paper, and also the matrix files that SDPB takes, for which it
writes the output folder that SDPB writes, so that a user of SDPB can try it by changing
one command.

The idea. These problems are usually solved with hundreds of digits. In the problems on
which scone was measured, those digits are needed to write the problem in the basis of
the ansatz, whose functions nearly cancel; they are not needed to solve it. scone makes
one change of variables in high precision, which removes the cancellations. After that
its iterations run in about 32 digits, and high precision returns only at the end, to
check the answer. How long this takes, next to SDPB, is measured in the paper
(arXiv:2612.18881). `docs/BENCHMARKS.md` is the report behind that comparison: the machine,
the versions of the two programs, the settings of SDPB, and every timing of the paper's
Table 1, which was measured with version 0.1.0 of scone.

## What it is not

scone does not take constraints that are polynomial in a continuous variable, as in the
conformal bootstrap; that is what SDPB was built for. For scone such a constraint has to
be sampled at chosen points by whoever writes the input, and what happens between the
points has to be checked afterwards. Nor is it a general semidefinite solver: it is
written for thousands of small blocks, not for a few large ones.

## Build

scone needs a C++17 compiler with OpenMP, the libraries GMP and MPFR, and `make`. The
tests need Python 3.

    macOS:          xcode-select --install; brew install libomp gmp mpfr
    Debian/Ubuntu:  sudo apt-get install g++ make libgmp-dev libmpfr-dev python3

    tar -xzf scone-1.0.0.tar.gz
    cd scone-1.0.0
    make            # about a minute; the program is build/scone
    make check      # the tests: a few minutes

Every command of this page is typed in that folder. `docs/INSTALL.md` has other systems
and clusters, the compiler flags that matter, and what to do when a test fails.
`build/scone --version` prints `scone 1.0.0`, and `build/scone --help` prints
the options. The paper calls the program `scone`: here that is `build/scone`.

## A first run

The example of the paper (its Appendix A) is the file `examples/00_paper/example.cone`:

    scone-cone-problem 3
    n 2
    objective 0 0 1
    U 1 0 0 1
    L 1.5 0 -1

The first three lines are the header. The first names the format and its version, 3;
the second gives the number of unknowns, n = 2; the third the objective, the quantity
b_0 + b.y to maximise, as its numbers b_0 b_1 ... b_n, the constant first: here it is
y2. Every further line is a constraint, one record for each. `U` is unitarity for the
amplitude T = y1 + i y2: |S| <= 1 for S = 1 + i T = (1 - y2) + i y1. `L` is the linear
inequality 1.5 - y2 >= 0. The paper runs this file with the command
`scone --cone example.cone --out result`, which from the top folder is

    cd examples/00_paper
    ../../build/scone --cone example.cone --out result

The report ends with these lines (shortened, with `...` where text is left out):

    result: optimal to the requested tolerance, certified at high precision: no point that satisfies the constraints has an objective above the upper bound (see below)
      bound: b.y                         = 1.49999999999...
      upper bound on the optimum         = 1.50000000000...
    ...
      wrote result/out.txt and y.txt

    time: ...
    verdict: optimal, certified

and the exit status is 0. The optimum is 1.5, the largest y2 that the record `L` allows,
and the two printed numbers bracket it: the solution y satisfies both constraints and
its objective is at least `bound: b.y`, and no point that satisfies them has an
objective above the upper bound. The folder `result` holds two files. `result/y.txt` is
the solution, a line `2 1` and then y1 and y2; `result/out.txt` holds the bracket in the
seven lines of SDPB's `out.txt`, where `primalObjective` is the upper bound and
`dualObjective` the bound b.y. The last line, `verdict: optimal, certified`, ends a run
that ends with exit status 0 and whose objectives are all certified.

## The report, line by line

A second example shows the whole report. From the top folder again:

    cd examples/01_toy
    ../../build/scone --cone problem.cone --out out --threads 2

`problem.cone` is a problem with four unknowns, written by hand, whose answer is 13/5.
Two threads are plenty for it; without `--threads` scone uses every processor. The
report, shortened, with `...` where text is left out:

    scone 1.0.0: problem.cone
      threads 2; --prec 768 bits: the precision of the data and of the final checks (and of Gram-Schmidt, if it computes the change of variables)
      native cone problem; metric from all constraint rows, in the units of the file
      1 equalities eliminated 1 of the 4 variables
      variables 3; blocks 4 (1x1: 2, 2x2: 2, larger: 0); constraint rows 6
      preconditioning: ... cancellation depth of the basis ~ 2^0 (1e0)
    [dd]  it      mu           c.x                   b.y          cert.gap ...
    [dd] direct start: target reached after 10 iterations; ...
    result: optimal to the requested tolerance, certified at high precision: no point that satisfies the constraints has an objective above the upper bound (see below)
      bound: b.y                         = 2.599999999995829642881657...
      upper bound on the optimum         = 2.600000000000433624119355...
      relative gap 8.854e-13 ...
      certificate at 768 bits: eta = 1.54e-17 (limit 0.5), lam = 2.04e-14, sigma = 1.00e+00, |e| = 3.14e-31, ...
      feasibility of y, re-evaluated from the input file at 768 bits: 0 of 4 constraints violated
      multipliers: 0 of 4 outside the cone
      wrote out/out.txt and y.txt

    time: ...
    verdict: optimal, certified

On another machine the times differ, and so does every number at the level of rounding:
the residual columns of the table, `eta`, `|e|`, and the last digits of the two bounds
(the digits of the bounds quoted here were the same with Apple clang and with GCC on
macOS). Two more lines, about the reading of the file, go to the standard error.

Line by line (`docs/OUTPUT.md` explains every line and every column):

- `scone 1.0.0: problem.cone`: the version of the program and the file, so
  that a report says which program wrote it.
- `threads 2; --prec 768 bits`: the threads of the run and the precision of the data and
  of the final checks, 768 bits or 231 decimal digits by default.
- `native cone problem; metric from all constraint rows, in the units of the file`: the
  input is in the native format, and the change of variables (the line
  `preconditioning`) is computed from all the rows of the file. They are taken as they
  are written, unless a line below this one says that each row has a weight of its own.
  This is the default (`docs/OPTIONS.md`, `--metric` and `--row-weights`); there is
  nothing to do about it.
- `1 equalities eliminated ...`, `variables 3; blocks 4`: the equality of the file
  removed one unknown. A block is one constraint as the solver holds it, a small matrix.
- `preconditioning ... cancellation depth of the basis`: the one-time change of
  variables, and how many digits the unknowns of the file cancel against each other:
  none here, tens of digits in the problems of the paper.
- `[dd]  it`: a table with one line for each iteration, in double-double arithmetic
  (`dd`: two machine numbers for one number of about 32 digits). The iterations follow a
  path to the optimum. The path begins at a point that is made without a search and that
  need not satisfy the constraints, and it comes inside them on its way. `--quiet` leaves
  the table out.
- `[dd] direct start`: how that path ended, and after how many iterations. Such a
  beginning is called the *direct start*. Where it gives no result that the run can
  report as solved, a NOTE says so, and the run goes on in a second way: it first looks
  for a point inside all constraints (the *centring*, which has a table of its own) and
  follows the path from there (`docs/HOW_IT_WORKS.md`, section 3).
- `result:` says in words how the run ended; the next section lists the possible lines.
- `bound: b.y` is a bound from below on the optimum: the objective at the solution y,
  which satisfies every constraint, less what the evaluation of the objective leaves
  open (here nothing that shows in these digits).
- `upper bound on the optimum`: no point that satisfies the constraints does better. The
  optimum, 2.6, lies between the two numbers. Both are printed rounded to the safe side,
  the first downwards and the second upwards: the digits that are printed are bounds.
- `relative gap` is (upper bound - bound) / max(1, |upper bound| + |bound|), as SDPB
  defines it. The run stops when it is below `--gap`, 1e-12 by default.
- `certificate` and `multipliers`: the numbers of the proof of the upper bound. The
  multipliers are the dual variables, one small matrix for each constraint, which must
  be positive semidefinite (`docs/CERTIFICATE.md`).
- `feasibility of y`: the file was read again and every constraint evaluated at y with
  768 bits.
- `wrote`: `out/y.txt` holds y in the unknowns of the file. `out/out.txt` holds the
  result in the seven lines of SDPB's `out.txt`: `dualObjective` is the bound and
  `primalObjective` the upper bound.
- `time:` says where the time of the run went.
- `verdict: optimal, certified`: the last line of a run that ends with exit status 0 and
  whose every objective is certified, as here. A run that ends in another way has no
  such line: its line `result:`, or a message, says how it ended.

`examples/run_all.sh` runs this and the other examples (`examples/README.md`) and
compares each result with its known answer.

## Verdicts

The exit status is 0 for "optimal, certified", 1 for any other failure, 2 for a bad
command line, 3 for a problem shown to have no solution, and 5 for an output file that
cannot be written. A run that ends with exit status 0 and whose every objective is
certified ends with the line `verdict: optimal, certified`; every other ending keeps its
own words, in the line `result:` of the report or in a message:

| the line `result:` begins | exit status | meaning |
|---|---|---|
| `optimal to the requested tolerance, certified at high precision` | 0 | y satisfies every constraint of the file and the upper bound is proved: the problem is solved. A run whose every objective ends so, and that ends with exit status 0, has the last line `verdict: optimal, certified` |
| `NOT solved to the requested tolerance: the certificate holds` | 1 | y satisfies every constraint and the upper bound that is printed is proved. The two bounds are only further apart than `--gap` asks |
| `NOT solved: no certificate` | 1 | y satisfies every constraint, so `bound: b.y` is a valid bound from below. No upper bound is proved |
| `NOT converged to the requested tolerance`, or `the iteration converged but the high-precision checks FAILED` | 1 | the y that is printed is not shown to satisfy the constraints, or a multiplier lies outside its cone: no upper bound, and a bound from below only if the line `feasibility of y` counts 0 constraints violated |
| `the iteration converged, but ... NOT verified ... (raise --prec)` | 1 | the precision of the final check does not decide every constraint |
| `NO SOLUTION: no y satisfies the constraints of the file` | 3 | no y satisfies the constraints, and that is proved: the multipliers of the run are positive weights with which the constraints add up to a contradiction (`docs/CERTIFICATE.md`, "Exit status 3: no y satisfies the constraints") |
| none; a message that ends "the problem is infeasible" | 3 | the same, shown in another way: by the numbers of the file, in exact arithmetic, when scone reads them or during a centring. Nothing is written as a result |
| none; a message | 1, 2, 5 | a file that cannot be read; a bad command line; an output folder that cannot be written, which is found before any work |
| any of the lines above, and then a message | 5, 1 | the result is there and a file of it cannot be written (5), or the output folder of `--outDir` is not given for this matrix file (1): the `out.txt` of that result has no text (`docs/OUTPUT.md`, "How a run can end") |

`docs/CERTIFICATE.md` says what "certified" proves and what it does not,
`docs/OUTPUT.md` has the remaining `result:` lines of special cases, and
`docs/OPTIONS.md` lists every exit status.

When a run is not solved, in this order:

1. `NO SOLUTION`: some constraints contradict each other, and the proof ends with those
   that have the largest multipliers. For the unit disc in line 4 of a file and the row
   y1 + y2 >= 3 in line 5 it ends `The largest multipliers are those of line 5 (68.0 %),
   line 4 (32.0 %).` Look for the mistake there: a sign, a constant, a missing factor.
2. Read the line `feasibility of y`. If it counts constraints as violated, the run has
   no result: the problem may have no solution, or the iteration stopped too early (the
   report says where it stopped). The paragraph "why no certificate" names the two
   readings and does not decide between them. If the report adds that the multipliers
   pass the certificate, nothing follows from that: the certificate bounds the optimum
   only from a y that satisfies the constraints, and here there is none.
3. `the certificate holds`: the two bounds are proved. The paragraph "why no certificate
   within the gap asked" says what ended the run and names the option that takes it
   further: a larger `--maxit`, or the `--work` and `--prec` to pass.
4. `no certificate`: read the paragraph "why no certificate". Where the numbers of the
   run show a remedy it names one: a higher `--prec`, `--ortho gs`, or a longer `--work`.
5. A `bound: b.y` of enormous size, as a rule with the sentence "the objective may have
   no bound": the objective is unbounded, and a constraint is missing from the file.
6. If that paragraph says that the certificate cannot hold at any precision, no option
   helps: the bound from below is all that such a problem gives ("Limits" below).

## Input format

**The native format** (`--cone FILE`) is a text file: three header lines, then one
record for each constraint, with numbers as decimal strings of any length. The header
is the line `scone-cone-problem 3`, which names the format and its version; the line
`n` with the number of unknowns; and the line `objective` with the numbers b_0 b_1 ...
b_n of the quantity b_0 + b.y to maximise. Wherever a quantity has a constant, it comes
first: c + p.y is written `c p_1 ... p_n`, in the objective as in every record. A file
whose line 1 names another version is refused at that line. The records
are `U` (unitarity, |1 + i g.y| <= 1), `D` (a disc with a centre and a radius), `L` and
`E` (linear inequality and equality), `Q` (second-order cone), `P` and `H` (real
symmetric and complex Hermitian matrices that must be positive semidefinite) and `C`
(unitarity of coupled channels). An equality is written as one `E` record, not as two
opposite inequalities: the reader then eliminates a variable with it, exactly.
`docs/FORMAT.md` is the reference, with an example of each record. Three tools write
such a file: `tools/scone_write.py` from Python, `tools/SconeWrite.wl` from Mathematica,
and `tools/pmp_to_cone.py` from an SDPB matrix file (`docs/WRITING.md`).

Write the numbers with all the digits you have. scone solves the problem that the
digits of the file state, and says nothing when they are too few: the 16 digits that a
script in machine numbers prints are not enough for a basis that cancels, where the
answer keeps about as many digits as the input has beyond the cancellation depth that
the report prints (`docs/FORMAT.md`, "Numbers written with few digits").

**SDPB matrix files** (`--pmp FILE`) are the JSON files that SDPB's `pmp2sdp` reads,
with every polynomial a constant. They are read so that an existing input can be tried
unchanged. For a new problem the native format is shorter and says more: it has
equalities, and a disc is a disc and not a matrix. It is also the format to time. A
matrix file whose discs stand next to other blocks, as those of a bootstrap problem do,
is read with the inner product of the change of variables over all its rows (`--metric
all`, the default), and takes the faster of the two ways in which scone computes that
change where the scales of its rows, with their weights, lie within 2^40 of each other; the native file of
the same problem takes it in more cases (`docs/SDPB.md`, "What differs from SDPB").
`--metric unitarity` reads such a file as version 0.1.0 did, over the rows of its discs
alone, and with the slower way.

## Using scone in place of SDPB

A script that runs `pmp2sdp` and `sdpb` on a matrix file whose polynomials are constants
and then reads SDPB's output folder can run scone on the same file and read the folder
of `--outDir` with the same code. The two commands

    pmp2sdp --precision=448 --input=pmp.json --output=sdp
    sdpb -s sdp --precision=448 --dualityGapThreshold=1e-15 --outDir out --writeSolution y,z

become, as in the paper (Appendix A),

    build/scone --pmp pmp.json --gap 1e-15 --outDir out --writeSolution y,z

`--outDir` and `--writeSolution` are SDPB's options, and both are also read in SDPB's
form, `--outDir=out`. The folder has SDPB's file names, layout, variables, signs and
notation of numbers. With `--writeSolution y,z` it holds five files: `out.txt`,
`y.txt`, `z.txt`, `iterations.json` and `c_minus_By/c_minus_By.json`, every block of
the matrix file at the solution. `examples/02_toy_sdpb` is a matrix file to try this
on:

    build/scone --pmp examples/02_toy_sdpb/problem.json --gap 1e-15 --outDir out --writeSolution y,z

What a script has to know, because it is not as with SDPB:

- **The gap has to be passed.** `--gap` is SDPB's `dualityGapThreshold`; scone's default
  is 1e-12. Apart from the two options above, the value of an option is the next word:
  `--gap 1e-15`, not `--gap=1e-15`. SDPB's `--precision` and its error thresholds have
  no counterpart: scone chooses the digits of its iterations itself.
- **The exit status is 0 only for a problem that is solved and certified.** SDPB ends
  with 0 whenever it has written its folder. A script that takes every other status for
  a crash must let status 1 and status 3 pass when `out.txt` has text.
- **`out.txt` says what the run has established.** SDPB's words `terminateReason =
  "found primal-dual optimal solution"` are written only for a result that is
  certified; every other ending of a run with the default options has words of its
  own, which begin `not converged`, or `no solution` where that is proved.
  `dualObjective` is the bound from below, `primalObjective` the proved upper bound.
  Where no upper bound is proved, `primalObjective` and `dualityGap` are `inf`: a script
  that reads a number there must expect `inf`.
- **An empty `out.txt` is that of a run that did not finish.** As SDPB does, scone makes
  the folder and empties its `out.txt` when the run starts, and writes `out.txt` last. A
  file that is refused or found infeasible while it is read leaves the empty `out.txt`,
  and so does a run that could not write one of its files (exit status 5). After a run,
  the report names the folder in a line `wrote DIR: the output folder in SDPB's layout`.
- **Delete the output folder before each run, or test the exit status.** A command line
  that is refused (exit status 2) touches nothing, and a run that cannot open `out.txt`
  for writing (exit status 5) leaves it as it was: after either, the `out.txt` of an
  earlier run is still in the folder with its text.
- **The output of a run can hold two reports or more.** A run that does not end with a
  certificate within the gap asked is made again, from the start, where the numbers of the file made scone
  choose something that may be to blame: without the weights that the rows had in the
  change of variables (`--row-weights off`), and, on a matrix file whose discs stand next
  to other blocks, as with `--metric unitarity`. A NOTE stands between the reports. (A run
  that ends with exit status 3 is not made again.)
  The result is the last report: the exit status is that of the run that printed it, and
  an `out.txt` with text is that run's (`docs/SDPB.md`, "A second attempt on a matrix
  file").
- **Exit status 3 says that a file has no solution, and exit status 1 leaves that open.**
  With 3 it is proved that no y satisfies the constraints. Where the file shows the
  contradiction as it is read, `out.txt` stays empty. Where the proof is found on the way
  to the optimum, `out.txt` says `no solution: no y satisfies the constraints, proved
  with multipliers`; in version 0.3.0 such a matrix file ended with 1. A file without a
  solution for which no proof is found still ends with 1, as a run that did not converge
  does, and its `out.txt` says `not converged: y is not shown to satisfy the
  constraints`. In the last two cases `dualObjective` is no bound.
- **The multipliers cost files.** The default of `--writeSolution` is SDPB's, `x,y`.
  Each of `x`, `X` and `Y` is one file for every block of the matrix file, thousands of
  files for a bootstrap problem; on a network file system, writing them can take longer
  than the solve. A script that does not read the multipliers passes
  `--writeSolution y,z`.
- **An equality written as two opposite rows is read as the equality it states**, when
  the normalization of the file is a unit vector (1, 0, ..., 0); the report says so.
- **SDPB's other options are not scone's.** `--precision`, `--dualityGapThreshold`,
  `-s` and the rest are answered with one line and exit status 2. For thirteen of
  SDPB's names the line says what stands for the option here: `--dualityGapThreshold`
  is `--gap`, and `--precision` has no counterpart. The others get the plain line
  `unknown option '--maxRuntime' (scone --help lists the options)`. `docs/OPTIONS.md`,
  "How options are written", names the thirteen.
- **`--outDir` is for a matrix file.** With a native file (`--cone`) it writes nothing,
  and one line on the standard error says so; there `--out DIR` writes `out.txt` and
  `y.txt`. An `out.txt` with text that an earlier run left in the folder is emptied all
  the same, so that it is not read as the result of this run.

`docs/SDPB.md` has the table of options, every file of the folder, and the details of
what differs.

## A sequence of similar problems

A bootstrap study often solves many problems in a row in the same unknowns: unitarity is
imposed at some energies, the solution violates it at others, these constraints are
added, and the new problem is solved. A later run can go on from an earlier one. With
`--save-start DIR` a run that ends certified leaves points of its path in the folder
DIR, and with `--hot-start DIR` a run begins at one of them: a *hot start*
(`docs/OPTIONS.md`, "Starting from an earlier run").

An example to repeat, from the top folder. The second line takes the three unitarity
conditions at one energy, s = 29.9, out of the file, the third solves what is left, and
the fourth solves the whole file:

    cd examples/03_two_particles_2d
    sed '73,76d;153,154d' problem.cone > part.cone
    ../../build/scone --cone part.cone --save-start start
    ../../build/scone --cone problem.cone --hot-start start

Without the three conditions the optimum is 4.8678529318, at a y that violates two of
them; with them it is 4.8391906773. The last run takes 11 iterations, and 16 without
`--hot-start`.

In a loop both options name one folder, and every step has the same form (from the top
folder again):

    build/scone --cone step_07.cone --out step_07 --hot-start start --save-start start

The first step finds nothing in the folder, says so in one line and starts from scratch.
Each later step begins from the path of the one before it, and leaves its own path for
the next. Three things to know:

- The unknowns must be the same. A constraint is recognised by its text, so those that
  two files share must be written in the same digits and with the same blanks. New
  constraints may be violated at the point where the run begins, and constraints may be
  missing.
- The result is certified as in every run. A folder that does not fit can cost
  iterations, and never gives a wrong result: a line that begins `--hot-start:` says
  that it is not used, or that the path from it did not arrive, and the run goes on from
  scratch.
- A hot start pays where the solution moves little. Where it moves far, it can take more
  iterations than a run from scratch (`docs/LIMITS.md`, "The hot start").

## Questions of the first hour

- *Which precision?* The default, `--prec 768` (bits). Raise it only when a message
  says so. The digits of the iterations are chosen by the program (`docs/OPTIONS.md`,
  `--work`).
- *How many threads?* By default every processor that the job may use, or the value of
  `OMP_NUM_THREADS`. The reading of the file, the change of variables, and the matrix
  product and the factorisation of each iteration use them; a small problem gains nothing.
- *How much memory?* The constraint rows are held at `--prec` bits: about 130 bytes
  times (rows) times (unknowns) at 768 bits, which is 0.5 GB for 10,000 rows and 400
  unknowns. On the problems of the paper, the peak of a run with every core of the node
  was 2.5 to 8.2 times that with version 0.1.0; under the default of this version a
  matrix file with blocks of both kinds took up to about 1.45 times the peak of 0.1.0 on
  the same file (`docs/LIMITS.md`, "Sizes and memory"). A
  problem with 6,000 rows and 150 unknowns, 0.12 GB of rows, peaked at 0.3 GB with 4
  threads. Part of the peak belongs to the iterations: the fast routine of `--qr`
  (`docs/OPTIONS.md`) works on a matrix of its own, so one more copy of the rows, in
  double-double numbers of 16 bytes each, is held for the time of a call.
- *Several objectives over the same constraints?* `--objectives FILE` solves them in one
  run and writes each result to `DIR/<label>/`. For a native file, line 1 of FILE is
  `scone-objectives 3`, and then each line holds one objective, `[label:] b_0 b_1
  ... b_n` (the label is optional), the constant first, as on the line `objective` of the file; for a matrix file,
  line 1 is `scone-matrix-objectives 1`, and an objective has one number for each
  variable of the file (`docs/OPTIONS.md`). The `out.txt` of each label says how that
  objective ended; the exit status is 0 only if every objective is solved.
- *An independent check of a solution?* `tools/check_cone.py`, which shares no code with
  the solver; it needs the Python package python-flint (`docs/INSTALL.md`). And
  `build/scone --eval-y y.txt` checks a given y against the file without solving; its
  exit status is 0 only if the y satisfies every constraint.
- *The multipliers?* For a matrix file, `--outDir DIR --writeSolution x,y` writes them
  in SDPB's layout (`docs/SDPB.md`).
- *A script around scone?* Test the exit status: after a solve, 0 means solved and
  certified, and nothing else does; 3 means that there is no solution, and 1 does not say
  whether there is one (`docs/OPTIONS.md`, "Exit status").
- *Which program wrote this report?* Its first line names the version.

## Limits

scone takes no constraint that is polynomial in a continuous variable. Three kinds of
problem end with exit status 1 even where their y is right, because they have no
certificate, or none that the precision resolves: a direction of the feasible set along
which the objective does not change, an optimum that is not attained, and an optimum on
a face that is very long. The report then gives the bound from below; for the first two
kinds no option changes that. An objective
without bound ends with exit status 1 at a y far out, and as a rule the report says that
the objective may have no bound. A problem without a solution ends with exit status 3
where scone finds a proof of that. It can miss one where some unknown could grow without
end and violate nothing, and where the contradiction is smaller than the digits of the
iterations: the run then ends "NOT converged", at a y that violates constraints.

The answer is that of the numbers in the file. A file whose numbers were rounded to
machine numbers, 16 or 17 digits, in a basis that cancels 13 of them, is certified, with
exit status 0 and without a remark, at a value that is right to 3 digits for the problem
that was meant (`docs/FORMAT.md`, "Numbers written with few digits", has this example).

What "certified" covers: the certificate is numerical, with stated allowances; it is
not a formal proof. Between the numbers of the file and the two printed bounds every
rounding has a bound of its own, and these bounds are added on the side that weakens
the result. Three things are the exception: they are covered by a standard estimate of
their rounding, and not by a bound on every term. `docs/CERTIFICATE.md`, "Which errors
are counted", names them and says how a report shows which of them apply to a run. No
file is known on which one of them makes a bound wrong.

The iterations are not part of the certificate, and nothing that happens in them can
change a bound. One step of them deserves a word. Near the optimum an iteration needs a
triangular factor of the constraint rows, and there are two ways to compute it: a slow
loop (Gram-Schmidt), and a fast routine, which is the default (`--qr fast`; `--qr gs`
takes the loop always). The solver checks every factor that the fast routine returns.
That check does not refuse every factor that is worse than the loop's: a factor that is
a few times less accurate passes it. Such a factor can cost iterations and nothing
else, because the certificate computes the factors that it needs by the loop.

`docs/LIMITS.md` has the list of limits, each with an example.

## More

`docs/OPTIONS.md` describes every option and every exit status, `docs/HOW_IT_WORKS.md`
the method and `docs/OUTPUT.md` the report. `MANIFEST` has the SHA-256 of every file,
`VERSION` the version and `CHANGELOG.md` what this version contains.

## How to cite, and licence

If you use scone, please cite the paper: A. Guerrieri, "scone: a cone solver for the S-matrix bootstrap",
arXiv:2612.18881 (`CITATION.cff` holds the same reference). The licence is MIT; see
`LICENSE`. Copyright (c) 2026 Andrea Guerrieri.
