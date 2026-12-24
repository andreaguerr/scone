# Command-line options

    build/scone --cone FILE [options]     a problem in the native format (docs/FORMAT.md)
    build/scone --pmp FILE [options]      an SDPB matrix file with constant polynomials (docs/SDPB.md)

This page describes every option that `build/scone --help` lists, each with its
meaning, its default and an example, and then every exit status. The examples are typed
in the top folder of scone, after `make`; they use the small problems of `examples/`,
which are solved at once. Where an example states a number that depends on the last
digits of the iteration, it is given to one digit: such numbers differ from one machine
to the next.

The defaults solve the problems that scone was written for. The options that a user is
most likely to need are `--out` (or `--outDir`), `--gap` and `--threads`, and, when a
report asks for it, `--prec`, `--work` or `--ortho`.

## How options are written

The value of an option is the next word of the command line: `--gap 1e-15`, not
`--gap=1e-15`. The form with `=` is refused with one line, "unknown option
'--gap=1e-15': the value of an option is the next word, as in --gap 1e-15", and exit
status 2. The two options of the output folder that scone shares with SDPB are the
exception: `--outDir=DIR` and `--writeSolution=LIST` are read as SDPB reads them.

Every number is read in full and must lie in the range given below. A word, a number
followed by other text, or a value outside its range ends the run at once, before any
file is opened, with exit status 2 and one line that names the option and the value:

    build/scone --cone examples/01_toy/problem.cone --gap abc
    bad value 'abc' of --gap: the relative duality gap to reach is a number above 0 and below 1, such as 1e-12

The word of an option with a choice, such as `--qr fast` or `--qr gs`, is looked at
only when the command line names a problem file: `build/scone --cone FILE --qr
nonsense` ends with "bad value 'nonsense' of --qr (fast | gs)", and `build/scone --qr
nonsense` alone prints the list of options, also with exit status 2.

An option that scone does not know is answered with one line on the standard error,
also with exit status 2:

    build/scone --cone examples/01_toy/problem.cone --foo
    unknown option '--foo' (scone --help lists the options)

The names of SDPB's options that scone does not have are unknown options too. For
thirteen of them the line names what
stands for the option here: "unknown option '--dualityGapThreshold': SDPB's
--dualityGapThreshold is --gap X here (scone --help lists the options)". The thirteen
are `--precision`, `--dualityGapThreshold`, `--maxIterations`, `-s`, `--sdpDir`,
`--primalErrorThreshold`, `--dualErrorThreshold`, `--checkpointDir`, `-c`,
`--checkpointInterval`, `--noFinalCheckpoint`, `--procsPerNode` and `--verbosity`.
`--maxIterations` is nearest to `--maxit`; the line of each of the eleven others says
that the option has no counterpart and, where one of scone's options does part of its
work, names it: `--pmp` for `-s`, `--threads` for `--procsPerNode` (`docs/SDPB.md`, "The
command lines side by side"). Every
other option of SDPB that scone does not have, `--maxRuntime` or
`--initialCheckpointDir` for instance, gets the
plain line of an unknown option. In SDPB's form with `=` the line also says how a value
is written: "unknown option '--maxRuntime=10': there is no option --maxRuntime (scone
--help lists the options), and the value of an option is the next word, not what
follows '='". An option without its value is answered with one line, "the option
--threads needs a value", followed by an empty line and the list of options. When an
option is given twice, the last one counts.

## Asking the program about itself

**`--help`** (also `-h`)
Print the list of options on the standard output and end with exit status 0. Nothing
is read or solved, and the words that follow `--help` on the command line are not
looked at. `build/scone` without any argument prints the same list on the standard
error and ends with exit status 2.

    build/scone --help

**`--version`**
Print the name and the version of the program and end with exit status 0:

    build/scone --version
    scone 0.3.0

The first line of every report names the version too (`scone 0.3.0:
problem.cone`), so that a report says which program wrote it. The version is the one
line of the file `VERSION`, which the Makefile hands to the compiler.

## The problem

**`--cone FILE`**
The problem, in the native format (`docs/FORMAT.md`). One of `--cone` and `--pmp` is
required. Give one of them, not both: a command line with both is refused with one
line, "--cone and --pmp are both given ...", and exit status 2. No default.

    build/scone --cone examples/01_toy/problem.cone

**`--pmp FILE`**
The problem as an SDPB matrix file: the JSON file that SDPB's `pmp2sdp` reads, with
every polynomial a constant (`docs/SDPB.md`). No default.

    build/scone --pmp examples/02_toy_sdpb/problem.json

**`--objectives FILE`**
Solve for several objectives over the same constraints. Line 1 of FILE is
"scone-objectives 3" with `--cone`, "scone-matrix-objectives 1" with `--pmp`; then one
objective per line: an optional `label:`, followed by the numbers of an objective as
the input file has them, separated by blanks or tabs. With `--cone` these are the
constant, then the n coefficients, as on the line `objective` of the file; with
`--pmp` one number for each variable of the file, in the order of the file, the one
that the normalization fixes included. The first line stands alone on line 1, with
nothing before it, not even a comment or an empty line; a FILE without it, or with the
first line of the other kind of input, is refused at its line 1, with exit status 1.
After it, empty lines, lines of blanks and tabs, and lines whose
first character after the blanks and tabs is `#` are skipped. A line may end with a
carriage return; a control character anywhere else in FILE, other than a tab, is
refused, with exit status 1. The input file is read, and the change of variables made,
once. The objective of the input file itself is then not solved. The results of each
objective go to `DIR/<label>/`, for the DIR of `--out` and of `--outDir`. An objective
without a label, or with an empty one, is called `obj0`, `obj1`, ... by its place among
the objectives of FILE, counting from 0. No two labels may be the same, also not up to
the case of their letters (one folder on a file system that ignores case, as macOS does
by default): such a file ends the run with exit status 2. The exit status is 0 only if
every objective ends as solved; the `out.txt` of each label says how that objective
ended, whatever the exit status of the run (`docs/OUTPUT.md`, "How a run can end").
No default. Example: with the four lines

    scone-objectives 3
    largest_y4:  0 0 0 0 1
    smallest_y4: 0 0 0 0 -1
    largest_y2:  0 0 1 0 0

in a file `objectives.txt`,

    build/scone --cone examples/01_toy/problem.cone --objectives objectives.txt --out results

writes `results/largest_y4/out.txt`, `results/smallest_y4/out.txt` and
`results/largest_y2/out.txt`, each with its `y.txt`. The three bounds are 2.6, 1.2
(the largest value of -y4) and 0.4. All three objectives are certified, so the report
ends with the line `verdict: optimal, certified`, and the exit status is 0.

**`--eval-y FILE`**
Do not solve. Check the y of FILE against the problem, every constraint at `--prec`
bits, and print the objective there. FILE has the layout of `y.txt`: a line `<n> 1`,
then the n numbers, separated by blanks, tabs or line ends. The exit status is 0 if this
y satisfies every constraint of the file, and 1 if a constraint is violated, an equality
is missed, or `--prec` bits do not decide one; the last line of the report says which:
"--eval-y: this y satisfies every constraint of the file (exit status 0)" or "--eval-y:
this y is NOT shown to satisfy every constraint of the file: see the check above (exit
status 1)". Where the reader found constraints on the boundary of their cone for every
y, such as an inequality that repeats an equality or one of two opposite
inequalities, the report prints the check a second time with these judged as
equalities, as the final check of a solve judges them, and that second check
decides, so that the `y.txt` of a run that ended as solved passes. The last line
then reads "--eval-y: this y satisfies every constraint of the file, with those
that the reader read as equalities judged as equalities (exit status 0)" when the
y passes. A problem file that the reader does not take ends with the status of the
reader, 1 or 3. With `--outDir DIR`, for a matrix file, `y.txt`, `z.txt` and
`c_minus_By` of the given y are written into DIR, and no `out.txt`; the folder of
`--out` is left alone. No default.

    build/scone --cone examples/01_toy/problem.cone --out out
    build/scone --cone examples/01_toy/problem.cone --eval-y out/y.txt

## The output

The report is printed on the standard output whether or not one of these options is
given (`docs/OUTPUT.md`).

**`--out DIR`**
Write `DIR/out.txt` and `DIR/y.txt`, in the layout of SDPB's files of these names
(`docs/OUTPUT.md`). DIR is made, if the folder above it exists, and tested for writing
as soon as the command line has been read, before any work: a folder that cannot be
written ends the run at once, with one line such as "cannot write DIR/out.txt:
Permission denied" and exit status 5. An `out.txt` that an earlier run left in DIR is
emptied at that moment, and the two files are written when a result is there, `y.txt`
first and `out.txt` last: an `out.txt` with text is that of this run. A file that
cannot be written then ends the run with exit status 5, after the report, and leaves
no `out.txt` with text. (Some runs leave the `out.txt` of an earlier run as it was,
among them one whose command line is refused, exit status 2, and one that cannot open
`out.txt` for writing, exit status 5. A script tests the exit status, or deletes DIR
first.)
Default: no file is written.

    build/scone --cone examples/01_toy/problem.cone --out out

**`--outDir DIR`** (also `-o DIR`, and in SDPB's form with `=`)
For `--pmp`: write into DIR the output folder that SDPB writes for the file, with SDPB's
file names, layout and notation of numbers: `out.txt`, `iterations.json`,
`c_minus_By/c_minus_By.json` (every block of the file at the solution) and the files of
`--writeSolution`. It is SDPB's option of the same name. DIR is made, with the folders
above it, and tested for writing before any work, as that of `--out` is (exit status
5). As with SDPB, its `out.txt` is emptied when the run starts and written last: an
empty `out.txt` is that of a run that did not finish. With `--objectives` there is one
such folder for each objective, `DIR/<label>/`. When the folder is complete, the report
has the line "wrote DIR: the output folder in SDPB's layout (out.txt, iterations.json,
c_minus_By/c_minus_By.json and the files of --writeSolution x,y)". DIR must be another
folder than that of `--out`: the two write an `out.txt` and a `y.txt` in two notations
of numbers. Given together, both places are prepared before the run ends for either,
the folder of `--outDir` is written first, and a file of either place that cannot be
written leaves no `out.txt` with text in either (`docs/OUTPUT.md`, "What happens to the
files of an earlier run"). With
`--cone` the option is accepted and writes nothing, not even the folder; one line on
the standard error says so and names `--out`, the option to give for a native file. (An
`out.txt` with text that is already in DIR is emptied when the run starts.)
`docs/OUTPUT.md` and `docs/SDPB.md` describe every file.
Default: no folder is written.

    build/scone --pmp examples/02_toy_sdpb/problem.json --gap 1e-15 --outDir sdpb_out --writeSolution y,z

writes `sdpb_out/out.txt`, `sdpb_out/iterations.json`,
`sdpb_out/c_minus_By/c_minus_By.json`, `sdpb_out/y.txt` and `sdpb_out/z.txt`.

**`--writeSolution LIST`** (also in SDPB's form with `=`)
Which of `x`, `y`, `z`, `X`, `Y` are written into the folder of `--outDir`, separated
by commas; an empty LIST (`--writeSolution ""`) for none. It is SDPB's option, and it
needs `--outDir`. `y` is `y.txt`, the variables of the file without the one that the
normalization fixes; `z` is `z.txt`, all the variables of the file; `x` is one file
`x_<j>.txt` for every block j of the matrix file, its multiplier; `X` and `Y` are the
files `X_matrix_<2j>.txt` and `Y_matrix_<2j>.txt`, again one for every block. Default:
`x,y`, as in SDPB. `y` and `z` are two small files. A matrix file of a bootstrap problem
has thousands of blocks, and `x`, `X` and `Y` are then thousands of files each: a script
that does not read the multipliers passes `--writeSolution y,z` (README, "Using scone in
place of SDPB").

    build/scone --pmp examples/02_toy_sdpb/problem.json --outDir sdpb_out --writeSolution x,y,z,X,Y

The file of this example has 6 blocks: the folder then holds `x_0.txt` to `x_5.txt` and
`X_matrix_0.txt`, `X_matrix_2.txt`, ... `X_matrix_10.txt`, with the same for `Y`.

**`--quiet`**
Do not print the two tables of the iterations, nor the lines on the standard error about
the reading of the file and the change of variables (its progress, why Gram-Schmidt
computes it, a second reading of the file). Default: they are printed.

    build/scone --cone examples/01_toy/problem.cone --quiet

**`--verbose`**
Also print, on the standard error, the times and the sizes of the parts of the change of
variables, where the exact products compute it. Default: they are not printed.

    build/scone --cone examples/01_toy/problem.cone --verbose

## How accurate

**`--gap X`**
The relative gap to reach, above 0 and below 1. The gap is
(upper bound - bound) / max(1, |upper bound| + |bound|) on the two bounds that the
report prints, which is SDPB's `dualityGapThreshold`. Default: `1e-12`.

    build/scone --cone examples/01_toy/problem.cone --gap 1e-30

ends as solved with a relative gap of about 1e-31: its two bounds enclose the answer,
13/5, and each differs from it by less than 1e-30.

**`--prec BITS`**
The precision, in bits, of the data, of the final checks and of the certificate, and of
the change of variables when Gram-Schmidt computes it. A whole number between 101 and
16777216. Default: `768`, which is 231 decimal digits. Raise it when a message says so;
a problem needs `--prec` well above the cancellation depth that its report prints. No
entry of `--work` can have more bits than `--prec`: without `--work`, a `--prec` below
192 shortens the default ladder by itself (see `--work`), and the report says so.

    build/scone --cone examples/01_toy/problem.cone --prec 1024

## The iteration

**`--work LIST`**
The precision ladder: the arithmetic of the iterations, as a list separated by commas.
The entries are `double` (machine numbers), `dd` (double-double: two machine numbers
for one number of about 32 digits), `mpBITS` (MPFR, the library for numbers of any
precision, with BITS bits, between 64 and `--prec`), and the mixed entries `dd/double`,
`mpBITS/dd` and `mpBITS/double`, where `X/Y` means: carry the iterate in X and
factorise in Y, with iterative refinement. An entry takes over when the one before it
runs out of digits. Default: `dd,mp192/dd`; with `--prec` below 192, `dd,mp<prec>/dd`
(with `--prec 128`: `dd,mp128/dd`); with `--prec` below 107, `dd` alone.

To the default ladder scone adds entries by itself, `mp256` or more and never above
`--prec`, when the last entry comes to the end of its digits at a point where the
certificate holds and its upper bound is still short of `--gap`. The report says so and
names the `--work` that would have asked for them: "One more entry is added to the
ladder, mp384 (multiprecision throughout; --work dd,mp192/dd,mp384 names the ladder)".
This is how a `--gap` far below the default is reached. A ladder that is given with
`--work` is left as it is; if it stops short, the report as a rule names the ladder to
pass (`docs/LIMITS.md`, "The precision ladder and the fast QR route", has the
exception).

    build/scone --cone examples/03_two_particles_2d/problem.cone --gap 1e-25 --work dd

ends with exit status 1 and "NOT solved to the requested tolerance: the certificate
holds": double-double alone brings the two bounds of this problem to within 3e-22 of
each other, relative to their size, and the report names `--work dd,mp256`.

**`--maxit N`**
The limit on the iterations of one run of one entry of `--work`. 1 to 1000000. Default:
`200`. It is not a limit on the whole run: every entry has it, and an entry that goes on
after the certificate has refused a point counts from zero again. When the last entry
ends at this limit the report says so ("The last entry of --work ended at its iteration
limit: a larger --maxit lets it go on").

    build/scone --cone examples/01_toy/problem.cone --maxit 500

**`--no-center`**
Start from a generic point outside the feasible set instead of first centring
(`docs/HOW_IT_WORKS.md`, section 3). Default: the run centres first. The test that can
show a problem to be infeasible during the centring is then not made.

    build/scone --cone examples/01_toy/problem.cone --no-center

**`--kappa X`**
Where the central path is entered: at mu = X sqrt(b^T H^-1 b), with H the Hessian of the
barrier at the starting point. Above 0, at most 1e6. Default: `3`.

    build/scone --cone examples/01_toy/problem.cone --kappa 10

**`--qr WHICH`**
How one triangular factor of an iteration is computed. Near the optimum the costly
matrix of an iteration (the Schur complement, `docs/HOW_IT_WORKS.md`, section 5) can
become too ill-conditioned to be factorised directly in double-double; the factor is
then taken from a QR factorisation of the scaled constraint rows. `fast`, the default:
a routine that starts from a factorisation in machine numbers. The solver checks every
factor that this routine returns, and computes the factor by a Gram-Schmidt loop where
the routine gives none or the check refuses it. `gs`: the Gram-Schmidt loop always,
which is slower in that step. The routine is asked only where the factorisation is in
double-double, from 64 unknowns and 4 rows for each unknown on; on a smaller problem
the loop computes the factor with either value. Neither value can make a result wrong:
the final checks and the certificate do not use the routine, and an upper bound is
printed only when it is proved. The two runs can differ in the last digits of y and in
the number of their iterations; at the very end of the digits of a ladder, one can end
as solved where the other ends with its two bounds proved and short of the gap. A run
with `--qr gs` says so in the head of its report.

    build/scone --cone examples/01_toy/problem.cone --qr gs

## How the change of variables is computed

**`--ortho WHICH`**
How the one-time change of variables is computed (`docs/HOW_IT_WORKS.md`, section 2).
`fast`: by exact integer products modulo primes; it applies only when the inner product
is over all rows (`--metric all`), and the run stops if it cannot be used or cannot
certify its result. `gs`: by modified Gram-Schmidt at `--prec` bits, the slower way.
`auto`, the default: `fast` where it applies, `--gap` is not below 3e-67 and the
constraints, with the weights of their rows (`--row-weights`), have scales within 2^40 of each other, or within the
larger limit that the run measures on its result (`docs/HOW_IT_WORKS.md`, section 2);
`gs` otherwise, and whenever `fast` cannot certify its result. `auto` keeps the
exact products beyond 2^40 only up to the limit that the run measures, and a run that
kept them and ends without a certificate is made a second time with `gs` where the scales
lie beyond 2^40; `fast` keeps them at any scale and says so in a NOTE. On a matrix file with
blocks of both kinds under `--metric all` they are kept within 2^40 only. The line
`preconditioning` of the report says which way was used, and the line below it says why
when it was Gram-Schmidt, or how far beyond 2^40 the exact products were kept.

    build/scone --cone examples/01_toy/problem.cone --ortho gs

**`--metric WHICH`**
The constraint rows that define the inner product of the change of variables, for both
kinds of file (`docs/HOW_IT_WORKS.md`, section 2). `all`, the default: every constraint
row. For a matrix file (`--pmp`) the blocks that its reader takes for bounding (blocks
that bound the unknowns, as a unitarity disc does) enter in the frame in which they
bound the unknowns, and every other block with its own rows. `unitarity`: only the rows
of the constraints that bound the size of an amplitude, the records `U`, `D`, `C` of a
native file and the blocks of a matrix file that its reader takes for bounding. That is
how version 0.1.0 read every matrix file, and with `--metric unitarity` this version
reads a matrix file as 0.1.0 did, bit for bit. Where `unitarity` leaves rows out, the
change of variables is computed by Gram-Schmidt. A matrix file in which the reader
takes no block for bounding, or every block, is read in the same way with either value,
but for the weights of the rows (`--row-weights`, below), which only `all` has.
Under the default, a run on a matrix file with blocks of both kinds that does not end
with a certificate is made again as the same command line runs with `--metric
unitarity` (`docs/SDPB.md`, "A second attempt on a matrix file").

    build/scone --cone examples/01_toy/problem.cone --metric unitarity
    build/scone --pmp examples/02_toy_sdpb/problem.json --metric unitarity

**`--row-weights WHICH`**
Whether each constraint row has a weight of its own in that inner product, for both kinds
of file (`docs/HOW_IT_WORKS.md`, section 2, "A weight for each row"). `on`, the default:
under `--metric all` each row enters it divided by a power of two near its natural size,
which scone reads from the numbers of the file, so that rows whose numbers are all tiny,
or all huge, do not slow the centring down. The problem and its certificate are the same.
Where every weight would lie within 2^12 of one, none is used. A run with weights that
ends without a certificate within the gap asked, or stops in its change of variables, is
made again as with `off`, and a NOTE stands between the two reports. `off`: every row as it is written, or,
for a block of a matrix file that is taken for bounding, in the frame in which it bounds
the unknowns, as in the versions before 0.3.0. With `off` this version repeats the runs
of version 0.2.0. `on` has no effect under `--metric unitarity` and `--gap-rule
distance`, with `--eval-y` and `--dump-rows`, and where a run without weights could not
follow (`--objectives` through a pipe); if the option is named there, a NOTE at the head
of the report says why.

    build/scone --cone examples/03_two_particles_2d/problem.cone --row-weights off

## Running

**`--threads N`**
The number of OpenMP threads, 1 to 4096. Default: the value of the environment variable
`OMP_NUM_THREADS` if it is set, otherwise every processor that the job may use. A
number above the processors of the machine is accepted and does not help. The change of
variables and the matrix product of each iteration are what the threads share; a small
problem gains nothing from them.

    build/scone --cone examples/01_toy/problem.cone --threads 2

## Options for tests and comparisons

Nothing in this section is needed to use scone. These five options exist so that parts
of the program can be compared with each other; `docs/DEVELOPING.md` says how the tests
use them.

**`--gap-rule WHICH`**
What decides that a run ends as solved. `metric`, the default: the certificate at
`--prec` bits (`docs/CERTIFICATE.md`). `certificate` is a second name of `metric`.
`distance`: a stopping test without a certificate. It multiplies what the multipliers
miss of their equation by a distance to the optimum, and that distance is an estimate
unless the inner product of the change of variables is over bounding blocks alone that
see every direction (for a native file, only under `--metric unitarity`); on a matrix file with blocks
of both kinds under `--metric all` it is always an estimate (with `--metric unitarity`
it is what it was in version 0.1.0). It can call a point optimal that is not: its result
line says "optimal to the requested tolerance by the ESTIMATE of --gap-rule distance",
its exit status is 0, and its `out.txt` does not have SDPB's words `found primal-dual
optimal solution`. It exists so that the two rules can be compared; do not use it for
results.

    build/scone --cone examples/01_toy/problem.cone --gap-rule distance

**`--feas X`**
Only with `--gap-rule distance`: the residual of the multiplier equation to reach
there, max |A^T x + b| / |b|, above 0 and below 1. Default: `1e-15`. Under the default
rule it is read and checked and has no effect.

    build/scone --cone examples/01_toy/problem.cone --gap-rule distance --feas 1e-20

**`--schur WHICH`**
How the Schur complement, the one costly matrix of an iteration, is formed where the
factorisation is in double-double. `tiles`, the default: a blocked product. `dot`: one
dot product for each entry, the slower way, kept for tests.

    build/scone --cone examples/01_toy/problem.cone --schur dot

**`--rho X`**
A proximal weight on the path: a term that holds each iterate near the one before it.
0 to 1e6. Default: `0`, the exact central path. It is an experiment: leave it at 0.
The option shares its name, and nothing else, with the column `rho` of the second
table of the report (`docs/OUTPUT.md`), which measures what the multipliers miss of
their equation.

    build/scone --cone examples/01_toy/problem.cone --rho 0

**`--dump-rows FILE`**
Write the constraint rows as they are read, before the change of variables, to FILE in
MPFR's binary format, and stop with exit status 0. Nothing is solved. FILE begins with
one line of text, `scone-rows 1 <m> <n> <m_metric> <prec>`: m and n are the constraint
rows and the variables that the report counts, m_metric the number of rows, the first
ones, over which the inner product of the change of variables is taken (0: all rows),
and prec the bits of `--prec`. The m x n numbers follow, column by column (the m
entries of the first variable, then those of the next), each as MPFR's
`mpfr_fpif_export` writes it. No default.

    build/scone --cone examples/01_toy/problem.cone --dump-rows rows.bin

prints "wrote 6 x 3 rows to rows.bin".

## Exit status

The exit status is 0 for "optimal, certified", 1 for any other failure, 2 for a bad
command line, 3 for a file shown to be infeasible, and 5 for an output file that cannot
be written. A script around scone tests the exit status: after a solve, 0 means solved and
certified, and nothing else does. Each status is listed with a line that the program prints when it ends with
it; the lines of a report that begin with `result:` are all in `docs/OUTPUT.md`.

| status | meaning | what the program prints |
|---|---|---|
| 0 | the problem is solved: y satisfies every constraint of the file and the upper bound is proved within `--gap` | `result: optimal to the requested tolerance, certified at high precision`, and, as the last line of the run when every objective is certified, `verdict: optimal, certified` |
| 0 | the equalities of a native file fix every variable, and that point satisfies every constraint | `result: the equalities fix every variable, and that point satisfies every constraint: it is the optimum`, and, as the last line of the run, `verdict: optimal, certified` |
| 0 | `--eval-y`: the y satisfies every constraint | `--eval-y: this y satisfies every constraint of the file (exit status 0)` |
| 0 | `--help`, `--version`, `--dump-rows`: nothing was solved | the list of options; `scone 0.3.0`; `wrote 6 x 3 rows to rows.bin` |
| 0 | only with `--gap-rule distance`: solved by the estimate of that rule, not certified | `result: optimal to the requested tolerance by the ESTIMATE of --gap-rule distance`, and no line `verdict:` |
| 1 | not solved: the two bounds are proved and further apart than `--gap` | `result: NOT solved to the requested tolerance: the certificate holds, and its upper bound is not within the gap asked` |
| 1 | not solved: y satisfies every constraint, and no upper bound is proved | `result: NOT solved: no certificate.` |
| 1 | not solved: y is not shown to satisfy the constraints | `result: NOT converged to the requested tolerance`, or a line `result: the iteration converged, but ...` |
| 1 | `--eval-y`: a constraint is violated or not decided | `--eval-y: this y is NOT shown to satisfy every constraint of the file: see the check above (exit status 1)` |
| 1 | a file that cannot be read or is refused, among them a native file whose line 1 does not name version 3 of the format, `scone-cone-problem 3`, and a FILE of `--objectives` without its first line | `nofile.cone: No such file or directory`; `problem.cone, line 4: '1/3' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)` |
| 1 | a matrix file with a block whose sample scaling is not positive: the report has its result line, and the run ends after it (`docs/LIMITS.md`, "Matrix files") | a message that ends `is not a result for the file as SDPB reads it`, or with `--outDir`, `No file is written to the folder of --outDir (an out.txt there stays empty).` |
| 2 | a bad command line: an unknown option, a value that is missing or outside its range, two options that contradict each other (`--out` and `--outDir` with one folder, `--writeSolution` without `--outDir`), two objectives with one label | `unknown option '--foo'`; `bad value 'abc' of --gap: ...`; `the option --threads needs a value` |
| 3 | the problem is infeasible: no y satisfies the constraints. This is shown either when the file is read or during the centring | a message that ends `the problem is infeasible` |
| 5 | a folder or a file of the output cannot be written. A folder that cannot be written is found before any work; a file of the result that cannot be written ends the run after its report | `cannot write DIR/out.txt: Permission denied`; `cannot write a new file in DIR: Permission denied`; `DIR/y.txt: Is a directory` |

Three remarks. With `--objectives` the status is 0 only if every objective ends with a
line of status 0. Status 3 is given only where scone proves that the constraints
contradict each other; other problems without a solution end with status 1, at a y that
violates constraints (`docs/LIMITS.md`). A status above 128 does not come from scone but
from the system, which stopped the program: 132 is an illegal instruction, the sign of a
program that was built for another processor (`docs/INSTALL.md`, "When a check fails");
137 is a program that was killed, on a cluster usually because it asked for more
memory than the job has; and 143 is a program that was asked to stop (the signal
SIGTERM), as a queue does at the time limit of a job. A run that is stopped before it
has written an `out.txt` leaves no result and nothing to continue from; in a run that
can write all its files, an `out.txt` that it has written is whole, as are the files
written before it (`docs/OUTPUT.md`, "How a run can end").
