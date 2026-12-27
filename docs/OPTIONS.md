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
report asks for it, `--prec`, `--work` or `--ortho`. A loop that solves one similar
problem after another has two options of its own, `--save-start` and `--hot-start`
("Starting from an earlier run", below).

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
work, names it: `--pmp` for `-s`, `--threads` for `--procsPerNode`, `--save-start` and
`--hot-start` for `--checkpointDir` (`docs/SDPB.md`, "The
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
    scone 1.0.0

The first line of every report names the version too (`scone 1.0.0:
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
ended, whatever the exit status of the run (`docs/OUTPUT.md`, "How a run can end"). A
run that finds that the constraints have no solution ends there, with exit status 3, and
the `out.txt` of the objectives that it did not come to is empty or not there.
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

With several objectives each path to an optimum begins at a point inside every
constraint, and not as `--direct` (below) says for one objective. The run looks for such
a point once, for the first objective (the *centring*); from there it takes a few steps
to the point of the next objective. In the example the centring takes 4 iterations
for the first objective and 1 for each of the two others. For an objective whose path
from there gives no result that can be reported as solved, the direct start of
`--direct on` follows, and then the run of `--direct off`; the objectives after it do
without the attempts that have failed.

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
Do not print the tables of the iterations, nor the lines on the standard error about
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

ends as solved with a relative gap of about 2e-32: its two bounds enclose the answer,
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
holds", and both of its reports name `--work dd,mp256`. Double-double alone brings the two
bounds of this problem to within 2e-23 of each other, relative to their size, in the first
report, and to within 3e-22 in the second, which is the run without the weights of the
rows (`docs/LIMITS.md`, "Scales").

**`--maxit N`**
The limit on the iterations of one run of one entry of `--work`. 1 to 1000000. Default:
`200`. It is not a limit on the whole run: every entry has it, and an entry that goes on
after the certificate has refused a point counts from zero again. So does one that goes on
after a proof that there is no solution has been tried and does not hold, which a direct
start does up to five times for an objective. A direct start that
fails (`--direct`, below) and the run that follows it have the limit each. The centring
of that run has a limit of its own, 200 iterations, which this option does not change.
When the last entry ends at this limit the report says so ("The last entry of --work
ended at its iteration limit: a larger --maxit lets it go on").

    build/scone --cone examples/01_toy/problem.cone --maxit 500

**`--direct WHICH`**
How the path to the optimum begins (`docs/HOW_IT_WORKS.md`, section 3). Take
`examples/03_two_particles_2d`. By default its path begins at once, and the optimum is
reached after 16 iterations. With `--direct off` the run first moves to a point inside
every constraint, in 4 iterations, and the path from there takes 15.

`on`, the default: the *direct start*. The path begins at a generic point, which is made
without a search. Such a point need not satisfy the constraints, so the slack of every
constraint (its value at y, positive where it holds) is raised there to at least one,
the *starting slack*; the path comes inside the constraints on its way. Each step of
this path takes up to three *corrections*: further solves with the factorisation that
the step has already, which allow a longer step. The matrix of a step and its
factorisation are the expensive part of an iteration, a further solve is not.

`off`: the run first *centres*, that is, it moves by Newton steps to a point of the
central path inside every constraint, and follows the path from there, without the
corrections. This is the run of version 0.3.0, step for step: the numbers of the report
and the files are the same.

Where the direct start does not end with a certificate within the gap asked, nothing of
it is used. The report says so in a NOTE, and the run goes on as with `off`. So a
problem that version 0.3.0 solves is solved under either value, and a problem that ends
without a certificate has cost one more attempt. (There is one exception, at the very
limit of the digits that a given `--work` has, where the unknowns fall into groups:
`docs/HOW_IT_WORKS.md`, section 3.) The certificate is the same for both: a start can
change the iterations and the digits beyond the gap, and cannot make a result wrong.

In three cases a run does not begin with the direct start, although the option is `on`:
with several objectives it centres first (`--objectives`, above); with
`--gap-rule distance` it is always the run of `off`; and with `--hot-start` it first
goes on from the earlier run. The run of `off` does without the test of the multipliers
that can prove that a problem has no solution ("Exit status", below).

    build/scone --cone examples/03_two_particles_2d/problem.cone --direct off

**`--no-center`**
In the run of `--direct off`: begin the path at the generic point of the direct start,
which need not satisfy the constraints, instead of first centring
(`docs/HOW_IT_WORKS.md`, section 3). Default: that run centres first. The test that can
show a problem to be infeasible during the centring is then not made. Without
`--direct off` the option acts only behind a direct start that has failed, and with
`--objectives`, where every objective then begins with a direct start of its own.
`--hot-start` is not used under `--no-center`, and the report says so.

    build/scone --cone examples/01_toy/problem.cone --direct off --no-center

**`--kappa X`**
Where the central path is entered after a centring: at mu = X sqrt(b^T H^-1 b), with H
the Hessian of the barrier at the starting point. Above 0, at most 1e6. Default: `3`. It
acts where a run centres: with `--direct off`, with several objectives, and behind a
direct start that has failed.

    build/scone --cone examples/01_toy/problem.cone --direct off --kappa 10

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

## Starting from an earlier run

These two options are for a sequence of similar problems in the same variables: a loop
that adds constraints where the last solution violates unitarity and solves again, a
finer grid, the same constraints with an objective close to the last one
(`docs/LIMITS.md`, "The hot start", says how close). A run with `--save-start` keeps
points of its path (the report calls them iterates) in a folder, the *start folder*. A
run with `--hot-start` goes on from one of them instead of from the beginning, a *hot
start*. An example, with a file from which one energy has been taken away (three
constraints, on six lines):

    sed '73,76d;153,154d' examples/03_two_particles_2d/problem.cone > part.cone
    build/scone --cone part.cone --save-start start
    build/scone --cone examples/03_two_particles_2d/problem.cone --hot-start start

The first run takes 14 iterations. The last one goes on from a point of its path at
which two of the three new constraints are violated, and takes 11 iterations; without
`--hot-start` it takes 16.

In a loop both options name one folder. Each run then begins from the run before it and
leaves its own path for the next one:

    for k in 1 2 3 4 5 6; do
      build/scone --cone step_$k.cone --out out_$k --hot-start start --save-start start || break
      ./next_step step_$k.cone out_$k/y.txt > step_$((k + 1)).cone
    done

Here `next_step` stands for a program of your own: it finds the constraints that the
solution `out_$k/y.txt` violates, and writes the file of the next step, with these
constraints next to those of the last file. Delete the folder `start` of the example
above first: what another study has left there is used where it fits. The first run then
finds nothing in the folder; it says so in one line and starts from scratch. In a loop
over matrix files `--outDir` takes the place of `--out`.

The result of a hot start is judged by the same certificate as every other: the folder
can cost iterations, never a wrong result. How many it saves depends on how far the
solution moves. Where new constraints move it little, a few iterations are left. Where
they move it far, the point to go on from lies early on the path, or several points are
tried and left, and the run can take more iterations than one from scratch
(`docs/LIMITS.md`, "The hot start").

**`--save-start DIR`**
At the end of a run, write into DIR what `--hot-start` needs, for a run whose every
objective is certified. A run that ends in another way leaves DIR as it was. Two files
are written (the second alone where the path has no point to keep, which a line of the
report then says):

- `path_points.bin`: points of the path of the first objective that depends on y, each
  with the multipliers of all constraints. In the first entry of `--work` a point is
  kept whenever `mu`, the column of the table that goes to zero at the optimum, has
  halved since the last one (`docs/HOW_IT_WORKS.md`, section 3, has the rule): in the
  example above 14 points in 14 iterations. It is a binary file. At 768 bits a point
  takes about 240 bytes for each variable and 16 for each entry in the lower triangle of
  each block: 0.2 MB in all in the example, some tens of MB for large problems.
- `centred_y.txt`: a point that satisfies every constraint of the file, tested at `--prec`
  bits, in the layout of `y.txt`. It is a point of the path, from before the solution.
  Where no point of the path that was kept satisfies them all, as in a feasible set
  thinner than the path can resolve, it is the solution itself. The line of the report
  says which of the two it is. The file is there for scripts of your own; `--hot-start`
  does not need it.

DIR is made, with the folders above it, and tested for writing before anything is read,
as that of `--out` is: exit status 5 and one line such as "--save-start: cannot make DIR:
Permission denied". A file that cannot be written at the end does not change the exit
status; the report then has a line that ends "could not be written". Nothing else in the
run changes. Default: nothing is written.

    build/scone --cone part.cone --out out --save-start start

**`--hot-start DIR`**
Follow the path of the first objective that depends on y from a point that a run with
`--save-start DIR` has left, as late on the path as the new constraints allow, and not
from the beginning.

*Which constraints are known.* The constraints of the two files are compared by their
text. A record of a native file, or a block of a matrix file, that stands in both files
letter for letter is known; every other one is new. The order does not matter. The
digits and the blanks do: `L 0.4 0 -1 0 0` and `L 0.40 0 -1 0 0` are two different
constraints here. So let one program write all files of a sequence, in the same way each
time. A known constraint starts with the slack and the multiplier that it had. A new one
may be violated at the point that is taken: it gets a slack of its own. Constraints may
also have been taken away.

*Which point is taken.* The last one at which the new constraints are satisfied, or at
least still move from one point to the next. An earlier point is tried, up to five
points in all, if the multipliers of that one are far from their equation in the new
problem (`rho`, a column of the table, above 25), as where constraints were taken away
or the objective has changed, or if the first steps from there hardly move.

*When it is given up.* The path may take about as many iterations as the earlier run had
left at that point, a quarter more and 15, and two more for every factor of ten by which
`--gap` is smaller than it was there. If it has not ended with a certificate by then, if
it needs an entry of `--work` that the earlier run did not need (as at a much smaller
`--gap`), or if no point is a start, a line says so, and the run goes on from scratch:
its result is that of the command line without `--hot-start`.

*When the folder is not used.* A line gives the reason: there is no such file, it is
damaged, it holds a path in another number of variables, or no constraint of this file
was in the file of that run. The last is the case of a scan over a parameter in which
the numbers of every constraint change: there a hot start is of no use. (A folder that
holds `centred_y.txt` and no `path_points.bin` is used in another way: the run centres
from the point of that file, and a line says so.)

With `--objectives` the first objective that depends on y starts from the folder. The
run then has no centred point yet: the next objective makes the full centring, and those
after it begin as they do without the option. The hot start comes first also with
`--direct off` and with `--gap-rule distance`, and the certificate judges its result
under either rule. The lines of the report about both options are in `docs/OUTPUT.md`,
"The lines of `--save-start` and `--hot-start`". Default: the run starts from scratch.

    build/scone --cone examples/03_two_particles_2d/problem.cone --out out --hot-start start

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
kept them and ends with exit status 1 is made a second time with `gs` where the scales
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
unitarity` (`docs/SDPB.md`, "A second attempt on a matrix file"). A run that ends with
the proof that there is no solution, exit status 3, is not made again.

    build/scone --cone examples/01_toy/problem.cone --metric unitarity
    build/scone --pmp examples/02_toy_sdpb/problem.json --metric unitarity

**`--row-weights WHICH`**
Whether each constraint row has a weight of its own in that inner product, for both
kinds of file (`docs/HOW_IT_WORKS.md`, section 2, "A weight for each row"). `on`, the
default: under `--metric all` each row enters it divided by a power of two near its
natural size, which scone reads from the numbers of the file, so that rows whose numbers
are all tiny, or all huge, do not slow the iteration down. The problem and its
certificate are the same. Where every weight would lie within 2^12 of one, none is used.
A run with weights that ends without a certificate within the gap asked (exit status 1),
or stops in its change of variables, is made again as with `off`, and a NOTE stands
between the two reports; each of the two runs begins with a direct start of its own
(`--direct`). `off`: every row as it is written, or, for a block of a matrix file that
is taken for bounding, in the frame in which it bounds the unknowns, as in the versions
before 0.3.0. With `off`, and `--direct off` next to it, this version repeats the runs
of version 0.2.0. `on` has no effect under `--metric unitarity` and `--gap-rule
distance`, with `--eval-y` and `--dump-rows`, and where a run without weights could not
follow (`--objectives` through a pipe); if the option is named there, a NOTE at the head
of the report says why.

    build/scone --cone examples/03_two_particles_2d/problem.cone --row-weights off

takes 22 iterations, where the default takes 16.

## Running

**`--threads N`**
The number of OpenMP threads, 1 to 4096. Default: the value of the environment variable
`OMP_NUM_THREADS` if it is set, otherwise every processor that the job may use. A
number above the processors of the machine is accepted and does not help. What the threads
share is the reading of the file, the change of variables, and the matrix product and the
factorisation of each iteration; a small problem gains nothing from them.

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
results. Under `distance` the run is that of `--direct off`. The estimate exists only on a
path that begins at a centred point. On any other path, such as that of a generic start
behind a centring that failed and that of a hot start (`--hot-start`), the certificate
decides under this rule too.

    build/scone --cone examples/01_toy/problem.cone --gap-rule distance

**`--feas X`**
Only with `--gap-rule distance`: the residual of the multiplier equation to reach
there, max |A^T x + b| / |b|, above 0 and below 1. Default: `1e-15`. Under the default
rule it is read and checked and has no effect.

    build/scone --cone examples/01_toy/problem.cone --gap-rule distance --feas 1e-20

**`--schur WHICH`**
How the Schur complement, the one costly matrix of an iteration, is formed where the
factorisation is in double-double. `auto`, the default: from 192 unknowns in machine
numbers, as long as that is enough (`docs/HOW_IT_WORKS.md`, section 5), and by the blocked
product in double-double after that. This is for the paths that take corrections: those of
a direct start and of a hot start, and those of a list of `--objectives` with their
centrings. The run of `--direct off` always has the blocked product in double-double.
`tiles`: that product in every run, the way of version 0.3.0. `dot`: one dot product for
each entry, the slower way, kept for tests.

    build/scone --cone examples/01_toy/problem.cone --schur dot

**`--rho X`**
A proximal weight on the path: a term that holds each iterate near the one before it.
0 to 1e6. Default: `0`, the exact central path. It is an experiment: leave it at 0.
The option shares its name, and nothing else, with the column `rho` in the table of the
path in the report (`docs/OUTPUT.md`), which measures what the multipliers miss of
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
command line, 3 for a problem shown to have no solution, and 5 for an output file that
cannot be written. A script around scone tests the exit status: after a solve, 0 means
solved and certified, and nothing else does. Each status is listed with a line that the program prints when it ends with
it; the lines of a report that begin with `result:` are all in `docs/OUTPUT.md`.

| status | meaning | what the program prints |
|---|---|---|
| 0 | the problem is solved: y satisfies every constraint of the file and the upper bound is proved within `--gap` | `result: optimal to the requested tolerance, certified at high precision`, and, as the last line of the run when every objective is certified, `verdict: optimal, certified` |
| 0 | the equalities of a native file fix every variable, and that point satisfies every constraint | `result: the equalities fix every variable, and that point satisfies every constraint: it is the optimum`, and, as the last line of the run, `verdict: optimal, certified` |
| 0 | `--eval-y`: the y satisfies every constraint | `--eval-y: this y satisfies every constraint of the file (exit status 0)` |
| 0 | `--help`, `--version`, `--dump-rows`: nothing was solved | the list of options; `scone 1.0.0`; `wrote 6 x 3 rows to rows.bin` |
| 0 | only with `--gap-rule distance`: solved by the estimate of that rule, not certified | `result: optimal to the requested tolerance by the ESTIMATE of --gap-rule distance`, and no line `verdict:` |
| 1 | not solved: the two bounds are proved and further apart than `--gap` | `result: NOT solved to the requested tolerance: the certificate holds, and its upper bound is not within the gap asked` |
| 1 | not solved: y satisfies every constraint, and no upper bound is proved | `result: NOT solved: no certificate.` |
| 1 | not solved: y is not shown to satisfy the constraints | `result: NOT converged to the requested tolerance`, or a line `result: the iteration converged, but ...` |
| 1 | `--eval-y`: a constraint is violated or not decided | `--eval-y: this y is NOT shown to satisfy every constraint of the file: see the check above (exit status 1)` |
| 1 | a file that cannot be read or is refused, among them a native file whose line 1 does not name version 3 of the format, `scone-cone-problem 3`, and a FILE of `--objectives` without its first line | `nofile.cone: No such file or directory`; `problem.cone, line 4: '1/3' is not a number (a number is written in decimal, as in -1.5 or 2.5e-7)` |
| 1 | a matrix file with a block whose sample scaling is not positive: the report has its result line, and the run ends after it (`docs/LIMITS.md`, "Matrix files") | a message that ends `is not a result for the file as SDPB reads it`, or with `--outDir`, `No file is written to the folder of --outDir (an out.txt there stays empty).` |
| 2 | a bad command line: an unknown option, a value that is missing or outside its range, two options that contradict each other (`--out` and `--outDir` with one folder, `--writeSolution` without `--outDir`), two objectives with one label | `unknown option '--foo'`; `bad value 'abc' of --gap: ...`; `the option --threads needs a value` |
| 3 | the problem has no solution: multipliers prove, at `--prec` bits, that no y satisfies the constraints (`docs/CERTIFICATE.md`). The run ends at the point of the path at which they do. The report has the numbers of the proof (`docs/OUTPUT.md`, "The report of a problem without a solution"), and the files are written | `result: NO SOLUTION: no y satisfies the constraints of the file, proved at 768 bits (see below)`, no line `verdict:`, and on the standard error `problem.cone: no y satisfies the constraints (proved with multipliers; the report has the numbers)` |
| 3 | the problem is infeasible: no y satisfies the constraints, as the numbers of the file show in exact arithmetic. This is found either when the file is read or during a centring (`--direct off`, several objectives, or behind a direct start that has failed). There is no result then, and no file is written for it | a message that ends `the problem is infeasible`, and no line `result:` |
| 5 | a folder or a file of the output cannot be written. A folder that cannot be written, that of `--save-start` included, is found before any work; a file of the result that cannot be written ends the run after its report | `cannot write DIR/out.txt: Permission denied`; `cannot write a new file in DIR: Permission denied`; `--save-start: cannot make DIR: Permission denied`; `DIR/y.txt: Is a directory` |

Three remarks. With `--objectives` the status is 0 only if every objective ends with a
line of status 0. Status 3 is given only where scone proves that no y satisfies the
constraints. The multipliers are looked at on the path of a direct start and of a hot
start, not in the run of `--direct off`, and not at all under `--gap-rule distance`. The
proof does not succeed for every problem without a solution: some end with status 1, at
a y that violates constraints, and status 1 does not say that there is a solution
(`docs/LIMITS.md`). A file that ended with status 1 in version 0.3.0 can end with 3 in
this one. A status above 128 does not come from scone but from the system, which stopped
the program: 132 is an illegal instruction, the sign of a program that was built for
another processor (`docs/INSTALL.md`, "When a check fails"); 137 is a program that was
killed, on a cluster usually because it asked for more memory than the job has; and 143
is a program that was asked to stop (the signal SIGTERM), as a queue does at the time
limit of a job. A run that is stopped before it has written an `out.txt` leaves no
result and nothing to continue from (`--save-start` too writes at the end of a run); in
a run that can write all its files, an `out.txt` that it has written is whole, as are
the files written before it (`docs/OUTPUT.md`, "How a run can end").
