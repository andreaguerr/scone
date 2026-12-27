# Using scone in place of SDPB

A pipeline that calls `pmp2sdp` and `sdpb` on a matrix file and then reads SDPB's output
folder can call scone on the same file and read the same folder, provided every
polynomial of the file is a constant. This page says what to change in such a pipeline,
what is identical, what differs, and what is absent. Its statements about agreement
with SDPB come from a comparison of the two programs on three files, which the section
"The comparison that this page rests on" describes with its numbers.

Three terms. A **matrix file** is the JSON file that `pmp2sdp` reads (SDPB calls it a
polynomial matrix program, PMP). Its variables are z_0, ..., z_N; **y** is z without the
variable that the normalization fixes, as in SDPB's `y.txt`. A **block** is one positive
semidefinite constraint of the file; blocks are numbered from 0 in the order of the file.

## The short version

    pmp2sdp --precision=448 --input=pmp.json --output=sdp
    sdpb -s sdp --precision=448 --dualityGapThreshold=1e-15 --outDir out --writeSolution y,z

become, as in the paper (Appendix A),

    build/scone --pmp pmp.json --gap 1e-15 --outDir out --writeSolution y,z

and the script that reads `out/out.txt`, `out/y.txt`, `out/z.txt` and
`out/c_minus_By/c_minus_By.json` reads them as before. Three things to change in the
script around it:

1. Pass `--gap`. It is SDPB's `dualityGapThreshold`; scone's default is 1e-12, SDPB's is
   1e-30.
2. Let exit status 1 and 3 pass. scone ends with 0 only for a certified optimum, and with
   3 where it has proved that there is no solution; SDPB ends with 0 whenever it has
   written its folder.
3. Expect the word `inf` in `primalObjective` and `dualityGap` of a run that is not
   certified, and an empty `out.txt` after a run that had no result.

## Which input is read

`--pmp FILE` reads one JSON file with the keys `objective`, `normalization` and
`PositiveMatrixWithPrefactorArray`. `docs/FORMAT.md`, "SDPB matrix files", has the
details: what is accepted, what is refused and with what message. In short:

- **Every polynomial must be a constant.** A file with a polynomial of degree one or
  more is refused. Constraints that are polynomial in a continuous variable, the form
  for which SDPB was built, must be sampled by whoever writes the file.
- The variable that the normalization removes is the one that `pmp2sdp` removes, so
  `y.txt` holds the same variables in the same order with the same signs.
- A normalization other than a unit vector such as (1, 0, ..., 0) is accepted.
- One JSON file is read. The other inputs of `pmp2sdp` (a list of files, the
  Mathematica and XML forms) and the folder that `pmp2sdp` writes are not read.

`examples/02_toy_sdpb` and `examples/04_two_particles_2d_sdpb` are two such files, each
with the `out.txt` and the `y.txt` that SDPB wrote for it, to compare.

## The command lines side by side

There is no conversion step and no intermediate folder. The value of an option of scone
is the next word, `--gap 1e-15`; the form `--gap=1e-15` is refused with one line and
exit status 2. The two options of the output folder that scone shares with SDPB are
the exception: `--outDir=DIR` and `--writeSolution=LIST` are read in both forms. The
names of SDPB's other options that scone does not have are not known to it:
`--dualityGapThreshold`, `--precision`, `-s` and the rest are unknown options, with
exit status 2 and nothing written.
For thirteen of SDPB's names the one line that answers the option says what stands for
it here (`docs/OPTIONS.md`, "How options are written", lists them). The other names,
among them the initial matrix scales, `--maxComplementarity` and
`--initialCheckpointDir`, get the plain line of an unknown option.

| SDPB | scone | remark |
|---|---|---|
| `pmp2sdp --input=FILE` | `--pmp FILE` | scone reads the matrix file itself |
| `-s`, `--sdpDir` | | no intermediate folder |
| `--precision` | | no counterpart is needed. In SDPB it is the precision of all the arithmetic; scone chooses the digits of its iterations itself: about 32 (double-double) first, then 192 bits and more only where a problem needs them (`--work`). `--prec` (768 bits by default) is the precision of the data, of the change of variables when Gram-Schmidt computes it, and of the final check, and sets the number of digits that are written, about 232 at 768 bits. Raise it only when a report asks for it |
| `--dualityGapThreshold` | `--gap` | the same definition; pass it (default 1e-12, SDPB's is 1e-30) |
| `--primalErrorThreshold`, `--dualErrorThreshold` | | scone does not stop on residuals: see "Verdicts" below |
| `--maxIterations` (default 500) | `--maxit` (default 200) | not the same: scone's limit holds for each run of each entry of the precision ladder `--work`, and a run can make several times that many iterations in all |
| `--initialMatrixScalePrimal`, `--initialMatrixScaleDual`, `--maxComplementarity`, the centring and step parameters | | nothing corresponds |
| `--checkpointDir`, `--checkpointInterval`, `--noFinalCheckpoint` | | scone writes no checkpoint of a run that is stopped |
| `--initialCheckpointDir` | `--hot-start` | not the same folder: scone goes on from what an earlier run has written with `--save-start`. See "A start from an earlier run" below |
| `mpirun -n N` | `--threads N` | scone is one process with OpenMP threads, on one node |
| `--outDir`, `-o` | `--outDir`, `-o` | the same folder: see below |
| `--writeSolution` | `--writeSolution` | the same lists; the same default, `x,y` |

## What is identical

Compared file by file with the folders that SDPB wrote for the same three matrix files
(SDPB 3.1.0 and 3.0.0-90; on the file that both versions were given, their folders are
the same):

| | |
|---|---|
| the names of the files | `out.txt`, `y.txt`, `z.txt`, `x_<j>.txt`, `X_matrix_<2j>.txt`, `Y_matrix_<2j>.txt`, `iterations.json`, `c_minus_By/c_minus_By.json`: the same names, and the same files: 16,718 in both folders on a file with 5,571 blocks and the list `x,y,z,X,Y` (SDPB has two more, from its timing run) |
| which files a list of `--writeSolution` gives | the same, also for the default `x,y` and for the empty list |
| `out.txt` | the same seven keys in the same order, each line `key = value;` |
| `y.txt`, `z.txt` | the same first line (`40 1` and `41 1` for example 4), the same variables in the same order with the same signs |
| `c_minus_By.json` | the same structure: one key, one list of strings for each block in the order of the file, the upper triangle column by column; the same lengths for every block |
| `x_<j>.txt`, the matrices | the same first lines, lengths and order of entries; `x` is the upper triangle with the entries off the diagonal doubled, in both |
| the notation of numbers | plain decimal, `0.5999...`, and an exponent only for small numbers, `8.08...e-05`, in the same places in both folders; never `5.99e-01`, which a reader in the Wolfram Language would take for an expression |
| the number of digits | set by the precision in both: at 768 bits about 232, but for a number that ends earlier, which both write without the zeros at its end. Where scone's y ends earlier than SDPB's, "The digits of y and z" below says why |
| the folder at the start of a run | both make the folder and an empty `out.txt` when they start, and write the text of `out.txt` last |
| the files of an earlier run | both leave them: a second run with a shorter list leaves the `x`, `X`, `Y` and `z` files of the first run in the folder |

`docs/OUTPUT.md`, "The folder of `--outDir DIR`", describes every file.

## What differs from SDPB

**Verdicts.** SDPB stops when its duality gap and its two residuals are below their
thresholds, and reports what it found. scone ends a run as solved only when the y that
is written satisfies every block of the file, evaluated again at `--prec` bits, and an
upper bound on the optimum is proved at that precision (`docs/CERTIFICATE.md`).
`terminateReason` is SDPB's string `"found primal-dual optimal solution"` exactly in
that case. In every other case it is one of eight sentences of scone's own, such as
`"not converged: no certificate, no upper bound is established"`; none of them is one of
SDPB's strings and none contains SDPB's words for an optimum. A script that tests for
the first string needs no change. A script that tests for SDPB's other strings
(`"maxIterations exceeded"`, `"maxComplementarity exceeded"`) never finds them.
`docs/OUTPUT.md`, "How a run can end", has every sentence.

**Exit status.** scone ends with 0 only when the result is certified, with 1 for any
other end of a solve and for a file that is refused, 2 for a bad command line, 3 for a
problem that is shown to have no solution, and 5 for an output that cannot be written.
SDPB ends with 0 whenever it has written its folder, also without an optimum: with
`--maxIterations=3` on example 2 it writes `terminateReason = "maxIterations exceeded";`
and ends with 0. A script that takes any status other than 0 for a crash must let status
1 and 3 pass and read `out.txt`.

**A second attempt on a matrix file.** scone builds its one-time change of variables on
an inner product of the constraint rows. Three things about that inner product are
choices that the numbers of a file can prove wrong, and behind each stands a run that
the program makes by itself when a run ends without a certificate. The first is the same
for both kinds of file: under the default each row has a weight of its own in the inner
product (`--row-weights`; `docs/HOW_IT_WORKS.md`, section 2, "A weight for each row"),
and a run with such weights is followed by the same command line without them, below a
NOTE that begins `NOTE: in the run above each row of the constraints entered the inner
product`. The other two are about bounding blocks, and what follows is about them; it
holds for the run without weights, or for the first run where no row has a weight.

Each of these runs is a whole run. It makes a *direct start*: its path begins at once, at
a point that need not satisfy the constraints. Where that gives no result it goes on as
with `--direct off`, which first looks for a point inside them (`docs/HOW_IT_WORKS.md`,
section 3); only then is the next run made. There can be four, in this order: with the
weights of the rows; without them; as under `--metric unitarity`; with no block taken for
bounding. A run that ends with exit status 0 or 3 is the last one: it has a certificate,
or a proof that there is no solution.

The reader of a matrix file takes some of its
blocks for bounding blocks: blocks that bound the unknowns, as unitarity discs do.
Whether a block is one is decided when the file is read, by a test on the numbers of the
block, and a block can pass that test without bounding anything. A 2 x 2 block of a
conformal problem whose normalization is a quadratic form of that block is such a block:
in SDPB's mixed-correlator example it has 2 rows, which see 2 of the 274 directions
(independent combinations) of the unknowns.

How the bounding blocks enter the inner product is what `--metric` says
(`docs/OPTIONS.md`). It matters for a file with blocks of both kinds, in which the
reader takes some blocks for bounding and not all; a file in which it takes none, or
every one, is read in the same way under both values. Under the default, `--metric all`,
the inner product is over all rows: the bounding blocks enter it in the frame in which
they bound the unknowns, and every other block with its own rows. The report says so, as
in `metric from all 129 rows (--metric all: the 78 rows of 39 bounding blocks, in the
frame in which they bound the unknowns, and the 51 rows of the 8 other blocks)`. Under
`--metric unitarity`, which is how version 0.1.0 read every matrix file, the inner
product is over the rows of the bounding blocks alone, `metric from 39 bounding blocks
(78 rows)`, and a run that relies on a block like the one above stops in the change of
variables with the advice to raise `--prec`. Each reading has a second run of its own,
which the program makes by itself on the same command line when a run on such a file
ends without a certificate, under the conditions that the next two paragraphs give.
The first of them is also the condition of the run without weights.

*Under the default.* Nothing tells in advance whether the inner product over all rows
serves a given file as well as the one over the bounding blocks. On one hand-made file
of the tests (an entry that the file holds to 2^-545 of another) it does not: the reading
over all rows ends without a certificate, at 768 bits and at 1024, where the reading over
the bounding blocks certifies the file. So, if a run on a file with blocks of both kinds
ends with exit status 1 after its change of variables, which is how a run without a
certificate within the gap asked ends, or stops inside its change of variables, scone
starts itself again on the same command line and reads the file as under `--metric
unitarity`. One NOTE stands between the first report and the output of that run, as in
this run on a small file of the tests:

    NOTE: the run above read this file with its inner product over all rows (--metric
    all): its reader took 1 block of the file for a bounding block (one that bounds the
    unknowns, as a unitarity disc does), next to 3 blocks that it did not take for
    bounding, and the 2 rows of that block, which see no more than 2 of the 4 directions
    (independent combinations of the unknowns), entered the inner product of the change
    of variables, which is over all 5 rows, in the frame in which such a block bounds
    the unknowns. The run above relied on that reading and ended without a certificate
    within the gap asked, possibly because of it: what it advises (to raise --prec, for
    one) need not apply. A second attempt follows: the same command line from the start,
    with the file read as under --metric unitarity, where the inner product of the change
    of variables is over the rows of the bounding blocks alone. Everything below this
    NOTE, to the end of the output of this run, is the output that the same command line
    with --metric unitarity gives, its own second attempt included where it makes one.

Everything below that NOTE is the output of the same command line under `--metric
unitarity`, with the second attempt of that reading (below) where it makes one: its
reports, its exit status and its files. The report below the NOTE has no line of its own
that says what it is. Where the first run stopped in its change of variables, the NOTE
says "stopped in its change of variables" in the place of "ended without a certificate
within the gap asked"; with several objectives it says for how many of them, as in
"ended without a certificate within the gap asked for 1 of its 2 objectives". The run is
made again also after a certificate that is short of the gap, and where some objectives
were certified and others were not: what the run under `--metric unitarity` gives then
replaces what the first run gave.

Where three things hold, a run under the default therefore ends either with the
certificate of its first run (or its proof that there is no solution) or exactly as the
same command line with `--metric unitarity` ends: the rule of the certificate (under
`--gap-rule distance` nothing of
this is done); input files that can be read a second time as they were (not a pipe, nor
the standard input where the system does not open the file behind it anew, as macOS does
not, nor a file that was replaced or written again during the run: then nothing is said,
and the run ends as its first run ended); and an executable that can be started again
(if it was moved, replaced or touched during the run, or may not be executed, one line
on the standard error, "NOTE: a second attempt on this file, with the file read as under
--metric unitarity, could not be started: ...", says so, and the run ends as its first
run ended). The run is not made again either after a verdict of `--eval-y`, which is
made on the file itself, or where the exit status 1 is that of the writer of the output
folder in SDPB's layout, which cannot be given for the file (a sample scaling that is
not positive; a bilinear basis with `X` or `Y` asked): the run under `--metric
unitarity` ends there in the same way, with exit status 1 and nothing written, and the
report is that of the first run. Nor is the run made again where the process does not
come to the program's own end: where a signal ends it, or the system for a limit of time
or of memory, or an abort.

*Under `--metric unitarity`, and in the run that follows a run of the default.* As in
version 0.1.0: if a run ends with exit status 1, has established an upper bound for no
objective, and its bounding blocks leave directions of the unknowns unseen, scone starts
itself again on the same command line and reads the file with no block taken for
bounding: the change of variables is then built on all rows, as it is for a matrix file
without bounding blocks. Between the two reports stands one NOTE, as in the same run on
the same small file:

    NOTE: the reader took 1 block of this file for a bounding block (one that bounds the
    unknowns, as a unitarity disc does); it has 2 rows, which leave at least 2 of the 4
    directions (independent combinations of the unknowns) unseen: 2 rows see 2
    directions at most. The run above relied on that reading and ended without a
    certificate, possibly because of it: what it advises (to raise --prec, for one) need
    not apply. A second attempt follows: the same command line from the start, with no
    block taken for bounding and the inner product of the change of variables over all
    rows. Everything below this NOTE, to the end of the output of this run, is the
    report of that second attempt.

and the report of that attempt says in its third line that it is the second attempt.
Where the run stopped in its change of variables, the NOTE says "stopped in its change of
variables" in the place of "ended without a certificate". With `--objectives` this
attempt is made only if no objective ended with an upper bound. Where some did and
others did not, the run ends as it is, and a NOTE after the report says that the
objectives without an upper bound can be given in a run of their own. It is not made
either under `--gap-rule distance`, after a verdict of `--eval-y`, or where an input file
cannot be read again as it was (as above: nothing is said); and where the program cannot
start itself again, one line on the standard error says so, with the words "a second
attempt on this file, with no block taken for bounding, could not be started".

On that small file a run with the default options thus prints three reports (its rows
need no weights), the run over all rows, the run under `--metric unitarity` and its
second attempt, with the two NOTEs between them, and ends with exit status 1, as 0.1.0
ends it.

What this means for a script:

- The exit status is that of the last run.
- The standard output holds two reports, or up to four. The result is the last one. A script
  that searches the output for the first line `bound: b.y` reads the bound of the first
  run, next to the exit status of the last: take the lines after the last line that
  begins `scone ` and the version.
- The files of `--out` and `--outDir`: each later run prepares the two places as every
  run does, which empties the `out.txt` that the run before it wrote, and writes its own
  files when it has a result. An `out.txt` with text is therefore that of the last run
  that wrote one. An empty `out.txt` means that the last run ended before it wrote; the
  other files of the folder can then be those of an earlier run, and are not to be used.
- Each report can hold NOTEs about the generic start made again with a larger starting
  slack (`docs/HOW_IT_WORKS.md`, "A solution far from the start"). They belong to the
  report in which they stand: each run looks for a larger start by itself.
- The run takes the time of all of its runs. Each of them makes a direct start, and
  where that fails the run of `--direct off`, which can make its path from the generic
  start twice, with three larger starts between. A time limit that the first run alone
  would have met can be reached during a later one; the run is then ended as any run is.
  Under the default a file with blocks of both kinds that is not certified is solved
  twice, or three times where `--metric unitarity` makes its own second attempt, and
  once more where its rows had weights in the first run. A file that has no solution is
  never certified: it goes through all of these runs, unless one of them proves that
  there is none.
- The process is the same one from the first line to the last: its number, its streams
  and its limits do not change, and a signal sent to it reaches whichever run is at
  work. On Linux every later run runs on the processors of the first, also where the
  threads are bound to processors (`OMP_PROC_BIND`, `OMP_PLACES`, `GOMP_CPU_AFFINITY`);
  if they cannot be put back, one line says so and the run is started all the same.
- For a file whose false bounding block stands next to true ones, which the second
  attempt of `--metric unitarity` does not reach, the reading over all rows of the
  default can serve: the file of the tests of that kind is certified by it at once.
  Otherwise convert the file to the native format with `tools/pmp_to_cone.py`; the
  native file is solved with the inner product over all rows, each record with its own
  rows. The developer setting `SCONE_NO_BOUNDING=1` reads the matrix file with no block
  taken for bounding, in one attempt (`docs/DEVELOPING.md`).

**The numbers of `out.txt`.** They are bounds, not values as evaluated.

- `dualObjective` is a bound from below on the optimum: the objective of the file at
  the y of `y.txt`, less a small allowance, with its last digit rounded downwards. In
  SDPB it is the objective at y as evaluated. The two notions differ in the 230th digit
  for an ordinary file.
- `primalObjective` is scone's proved upper bound on the optimum, last digit rounded
  upwards. In SDPB it is the objective of the primal vector as evaluated. For a
  certified run the two differ by less than the gap. Where scone has no upper bound to
  give, the line is `primalObjective = inf;`, and so is `dualityGap`.
- `dualityGap` is SDPB's formula on these two numbers.
- `primalError` and `dualError` are residuals of scone's own, in its own variables.
  They cannot be held against SDPB's thresholds.

**The solution y.** The two solvers agree on the bound to the gap. They agree less well
on y, and scone's y is the less sharp of the two. The objective fixes y to the gap along
one direction only; along the others y follows the boundary that it touches, to the
square root of the gap at worst. SDPB iterates at its full precision and brings its
residuals far below the gap, which draws its y closer to the optimum; scone stops when
the bound is proved. Measured with version 0.1.0 on example 4 against the optimum (SDPB
at a gap of 1e-30), relative to the largest component of y: SDPB at a gap of 1e-15 is
within 4e-14, scone at the same gap within 6e-9, scone at 1e-20 within 3e-12 and at
1e-25 within 2e-17. With this version and its default options the last three are 5e-8,
6e-11 and 2e-13. So: if a script uses the digits of y, or of the blocks at the solution,
lower `--gap` until they are there. The same holds for the entries of `c_minus_By`.

**The digits of y and z.** Where the exact products computed the change of variables,
the y that scone writes is a binary number of fewer bits than `--prec`, written as it is
held, and it can end before the last digit that the precision allows: after about 180
digits in most runs of the tests, in which the iteration ends in double-double at 768
bits, and further, up to all of them, where the iteration goes on to a wider entry of
`--work` (`docs/OUTPUT.md`, "The folder of `--outDir DIR`"). z ends with it, and so do
the entries of `c_minus_By` where the numbers of the file are binary fractions. SDPB
writes about 232 digits of each at 768 bits. Under the default, `--metric all`, this
includes a matrix file with blocks of both kinds whose rows, with their weights, lie
within 2^40 of each other, for which version 0.1.0
computed the change of variables by Gram-Schmidt and wrote 232 digits, as SDPB does. A
script that compares the two folders as text, or counts digits, sees the difference;
the digits beyond those that the gap fixes are not part of the result in either folder
("The solution y", above).

**The multipliers x and X.** They are the multipliers of the iterate that is reported,
brought to the blocks of the file. They are complementary to the blocks to the gap. Do
not expect SDPB's digits in them. In blocks that do not bind, a multiplier is of the
size of the complementarity divided by the slack of the block, so it depends on where a
solver stops: on example 4 at a gap of 1e-15, the multipliers of SDPB and of scone 0.1.0
each differ from the converged ones by about 1e-3 of the largest multiplier, and from
each other by 6e-4; those of this version differ from the converged ones by 4e-3. At the
default gap of 1e-12 they can be off by more than the largest multiplier: on this file
the two largest ones then belong to blocks whose converged multiplier is zero, and whose
slack at the optimum is about 2e-14 of their size. Use x and X for what they are good
for, telling which blocks bind to within the gap.

**An equality written as two opposite rows.** SDPB has no equality constraint, and the
usual way to state v.z = 0 is two 1 x 1 blocks, v.z >= 0 and -v.z >= 0. Between the two
the feasible set has no interior, and an interior-point method needs one. scone looks
for such pairs when it reads the file, compares them exactly, on the decimal numbers of
the file, and reads each pair as the equality it states; the report says which blocks
they are. The equality is then eliminated, y and z are still written in the variables
of the file, and the final check judges the two blocks as an equality: zero to
2^-(prec/2) of the size of their terms. `examples/02_toy_sdpb` has such a pair, its
blocks 4 and 5. What the folder holds for the two blocks is not what SDPB writes:

| for the two blocks of the pair, example 2 | SDPB | scone |
|---|---|---|
| their entries in `c_minus_By.json` | 1.7e-111 and -1.7e-111: one of the two blocks is violated, by the rounding of the iteration | `0` and `0` |
| `x_4.txt`, `x_5.txt` | two multipliers of size 2e38, whose difference, 1, is the multiplier of the equality | `1` and `0`: the multiplier of the equality on the first block if it is positive, on the second otherwise |

A script that looks for binding blocks finds both blocks binding in scone's folder. A
script that tests every block for a negative value finds one in SDPB's folder and none
in scone's. With its error thresholds lowered to 1e-150, SDPB does not solve this file
at all: it stops with `Error when computing Cholesky decomposition of block_1: A was not
numerically HPD`, exit status 1 and an empty `out.txt`. scone certifies it, at a gap of
1e-12 and of 1e-15.

This reading is done when the normalization is a unit vector such as (1, 0, ..., 0).
With another normalization the pair is found and left as it stands, and the report says
so. Two rows that are opposite only to the digits that were printed are not a pair at
all. In both cases the run usually ends with exit status 1 and
`terminateReason = "not converged: y is not shown to satisfy the constraints";`, where
SDPB with its default thresholds reports an optimum. (On a small file of this kind, the
unit disc with z_1 = z_2 under the normalization (1, 0.5, 0), scone's `dualObjective`
was within 1e-15 of SDPB's all the same; the final check counts the two rows as
violated by the rounding of the iteration.) Then state the problem in the native
format, whose `E` records are equalities (`docs/FORMAT.md`), or eliminate the variable
before writing the file.

**Other constraints without interior.** A block with a row and a column of zeros, or a
block of constants that is singular, also leaves no point at which every block is
positive definite. What scone does with them, and what it does not, is in
`docs/FORMAT.md`, "SDPB matrix files", and `docs/LIMITS.md`. The native format handles
more of these cases than the reader of matrix files.

**A problem without a solution.** On an infeasible file SDPB runs until a limit and
writes its folder: for two blocks that contradict each other, `terminateReason =
"maxComplementarity exceeded";`, a `y.txt`, and exit status 0. scone ends with exit
status 3 where it finds a proof that no y satisfies the blocks. There are two kinds of
proof, and they leave different folders.

- *Found on the way to the optimum, with multipliers.* An example is the unit disc next to
  the 1 x 1 block z_1 - 2 >= 0. The report has the line `result: NO SOLUTION: ...`, and it
  ends with the blocks that have the largest multipliers: these contradict each other.
  The folder is written in full. In `out.txt`, `terminateReason` is `"no solution: no y
  satisfies the constraints, proved with multipliers"`, and `primalObjective` and
  `dualityGap` are `inf`. y is the last point of the iteration and satisfies nothing in
  particular; `dualObjective`, the objective there, is no bound. The files of `x`, if they
  are asked for, hold the multipliers of the proof.
- *Found when the file is read.* Examples are a block of constants that is not positive
  semidefinite, and two opposite 1 x 1 blocks with a constant of the wrong sign between
  them. One message says so, `out.txt` stays empty, and there is no `y.txt`.

A file without a solution for which neither is found ends with exit status 1 and `"not
converged: y is not shown to satisfy the constraints"`. `docs/LIMITS.md`, "Problems
without a solution, objectives without bound", says when that happens. In version 0.3.0
the files of the first kind ended with 1 as well.

**A run that is stopped.** SDPB, sent SIGTERM, writes a checkpoint and its folder, with
`terminateReason = "SIGTERM signal received";`. scone, sent SIGTERM, ends at once with
exit status 143 and leaves its files as they are at that moment: in a run that can write
all its files, the `out.txt`, which it empties when it starts, is empty from then until
the folder is written, and whole, as the folder is, after that; the other files of an
earlier run stay as they were until the run writes its own. A job that is cut by the
time limit of a queue therefore leaves nothing to resume from (`--save-start` too writes
at the end of a run): give the job the time of the whole solve.

**A start from an earlier run.** SDPB can begin from a checkpoint of an earlier run
(`--initialCheckpointDir`), which helps where many similar files are solved one after the
other. scone has two options for that, and in a loop every step names both:

    build/scone --pmp step_07.json --outDir step_07 --hot-start start --save-start start

`--save-start DIR` writes points of the path of the run into DIR, early ones as well as
late ones, and `--hot-start DIR` goes on from one of them. DIR is not a checkpoint. It
is written at the end of a run, and only by one that is certified, so a run that was
stopped cannot be continued from it. The variables of the two files must be the same.
The blocks need not be. A block is recognised by its text in the file, the blanks and
the line ends between its numbers included, so let one program write all files of a
loop. A new block may be violated at the point where the run begins, and blocks may be
missing. The result is certified as in every run. Where the folder is of no use, or
missing as in the first step of a loop, a line of the report says so and the run starts
from scratch. `docs/OPTIONS.md`, "Starting from an earlier run", has the details, and
`docs/LIMITS.md`, "The hot start", what it does not do.

**`iterations.json`.** It has SDPB's keys where scone's iteration has the quantity
(`iteration`, `total_time`, `iter_time`, `mu`, `P-obj`, `D-obj`, `gap`, `p-err`,
`D-err`, `P-step`, `D-step`), with mu and the errors in the solver's units, and two keys
of its own, `phase` and `stage`. SDPB's keys `P-err`, `R-err`, `beta`, `Q_cond_number`,
`max_block_cond_number` and `block_name` are not written. The number of records is not
SDPB's either: the two programs do not make the same iterations, and a script must not
count on a given number of them.

**Matrices with a bilinear basis.** A block with a bilinear basis or a reduced scaling
of its own (`bilinearBasis`, `reducedPrefactor`, `reducedSampleScalings`) changes SDPB's
X and Y in a way that scone does not follow: with `X` or `Y` in the list such a file
ends with exit status 1 and an empty `out.txt`. Without `X` and `Y` the folder is
written.

**A sample scaling that is not positive.** SDPB imposes each block times its sample
scaling; scone imposes the block as the file has it, which is the same constraint only
for a positive factor. A solve of a file with a block whose sample scaling is not
positive ends with exit status 1 after its report, with or without `--outDir`, and no
`out.txt` of it has text (`docs/LIMITS.md`, "Matrix files"). A file that is refused while
it is read, because a block without variables is not positive or two opposite blocks
contradict each other, ends with exit status 3 before that test: "infeasible" is then
said of the blocks as the file has them.

**Threads.** With the same build, the files of the folder do not depend on the number
of threads, except the times in `iterations.json` and the last digits of
`primalObjective` and `dualityGap` in `out.txt`. (With 4 threads or more these last digits
can also change between two runs of one command.) Between two machines or two compilers
y can differ beyond the digits that the iteration holds (in the 23rd digit of the bound
on example 4, between Apple clang and GCC), far below the gap.

**Speed.** How scone compares with SDPB in time is measured on the problems of the paper
(arXiv:2612.18881); nothing on this page is a measurement of time. One thing to know before
timing it yourself: scone has two ways to compute its change of variables
(`docs/HOW_IT_WORKS.md`, section 2). Under the default a matrix file that has discs next
to other blocks, as bootstrap files do, takes the faster one where the scales of its
rows, with their weights, lie within 2^40 of each other. Beyond that the result of the faster way is
discarded, the file is read a second time, and the slower way computes the change of
variables over all rows. The native file of the same problem can keep the faster way
beyond 2^40, up to a limit that its run measures, and it is the format to time. With
`--metric unitarity` such a matrix file takes the slower way, as in version 0.1.0. A
second thing: each of `x`, `X` and `Y` is one file for every block, and on a network
file system writing them can take longer than the solve; pass `--writeSolution y,z` if
the script does not read the multipliers.

## What is absent

- **Checkpoints.** A run that is stopped leaves none, and cannot be resumed; there is no
  `c_minus_By.<iteration>.json`. What a certified run can leave for a later one is another
  thing ("A start from an earlier run", above).
- **The files of SDPB's timing run.** With several MPI processes SDPB leaves
  `c_minus_By.0/c_minus_By.json` and `iterations.0.json` in its folder. scone does not
  write them.
- **The intermediate folder** of `pmp2sdp`, and with it the block timings that SDPB
  keeps there.
- **Polynomial constraints**: files of degree one or more are refused.
- **MPI.** scone runs on one node.
- **SDPB's stopping rules** other than the gap: no thresholds on residuals, no
  `--findPrimalFeasible` or `--findDualFeasible`, no detection of a feasible jump. To ask
  only whether some y satisfies all blocks, give an objective of zeros: the run then ends
  with exit status 0 at the first y that does, with 3 where it is proved that there is
  none, and with 1 where neither is found.
- **A folder after a run without a result**: see "A run that is stopped" and "A problem
  without a solution" above.

## The comparison that this page rests on

Both programs were run on three matrix files with every solution file written
(`--writeSolution x,y,z,X,Y`), and the two folders were compared file by file, every
number read with 400 digits. SDPB was version 3.1.0 for the two examples and 3.0.0-90
for the third file, run with the precision and the gap of the table and its default
error thresholds of 1e-30; scone was version 0.1.0, with `--gap` as in the table and
default options otherwise. Its run on a matrix file is the one that this version makes
with `--direct off --metric unitarity`, bit for bit. Under the defaults of this version
the change of variables of these files is computed from all their rows ("A second
attempt on a matrix file", above), and the path begins with a direct start: the bound is
held to the gap in the same way, and the digits of y beyond those that the gap fixes are
others ("The solution y", above). The comparison below was not made again with these
defaults.

| | example 2: `examples/02_toy_sdpb` | example 4: `examples/04_two_particles_2d_sdpb` | a single-scalar bootstrap problem from the benchmarks of the paper |
|---|---|---|---|
| variables z; blocks | 5; 6 (four of size 1, two of size 2) | 41; 48 (32 of size 2, 16 of size 4) | 132; 5,571 (2,398 of size 1, 3,173 of size 2) |
| SDPB's precision; the gap asked of both | 768 bits; 1e-15 | 768 bits; 1e-15 | 640 bits; 1e-12 |
| files in each folder | 23 and 23 | 151 and 149: SDPB also has the two files of its timing run | 16,720 and 16,718: the same two |
| `terminateReason` | the same | the same | the same |
| `dualObjective`, scone minus SDPB, relative to the objective | 2e-16 | 7e-18 | 1e-15 |
| the two intervals [dualObjective, primalObjective] | scone's lies inside SDPB's | scone's lies inside SDPB's | scone's lies inside SDPB's |
| `y.txt`, `z.txt`: largest difference, relative to the largest component | 2e-16 | 6e-9 | 1e-6 |
| `c_minus_By.json`: largest difference of an entry, relative to the largest entry of the file | 4e-16 | 5e-9 | 2e-9 |
| blocks that bind (smallest eigenvalue at most 1e-3 of the largest entry of the block) | the same but for the pair (above) | the same 34 of 48 | the same 2,667 of 5,571 |
| `x_<j>.txt`: largest difference, relative to the largest multiplier | not comparable: the pair | 6e-4 | 2e-6 |
| SDPB's `y.txt` given to `build/scone --eval-y --outDir`: scone's `c_minus_By.json` against SDPB's own | | the same to 5e-232 of the largest entry | the same to 6e-162, the digits that 640 bits hold |

The row of the two intervals says what was seen on these three files; it is not a
property of the two solvers. On `tests/data/sdpb_ref/medium.json` at a gap of 1e-15
(SDPB at 448 bits, the folder `m_loop` of `tests/data/sdpb_ref/sdpb_small.tar.xz`)
the two intervals overlap by default, neither inside the other, and with `--direct off`
SDPB's lies inside scone's. All three hold the optimum of SDPB's run at a gap of 1e-30.

Each solver was also compared with the optimum, taken from SDPB at a much smaller gap
(1e-30 for example 4, 1e-25 for the third file):

| against the optimum, relative | example 4, SDPB at 1e-15 | example 4, scone at 1e-15 | third file, SDPB at 1e-12 | third file, scone at 1e-12 | third file, scone at 1e-15 |
|---|---|---|---|---|---|
| `dualObjective` below the optimum by | 2e-16 | 2e-16 | 3e-14 | 2e-14 | 1e-16 |
| `primalObjective` above the optimum by | 9e-16 | 7e-16 | 2e-12 | 4e-13 | 3e-16 |
| y, relative to its largest component | 4e-14 | 6e-9 | 6e-8 | 1e-6 | 8e-9 |
| entries of `c_minus_By`, relative to the largest | 3e-14 | 5e-9 | 1e-10 | 2e-9 | 4e-11 |
| x, relative to the largest multiplier | 2e-3 | 1e-3 | 7e-7 | 2e-6 | 2e-7 |

What a user can rely on, from these numbers and from what the program proves:

- **The bound, to the gap, and more than that: with a certificate.** `dualObjective`
  and `primalObjective` of a certified run enclose the optimum of the file, digit by
  digit; `docs/CERTIFICATE.md` says what the certificate covers and the three things
  that it covers by a standard estimate of their rounding. Against SDPB the bound agreed
  to 1e-15 or better of its size at these gaps.
- **The layout**, as in "What is identical": a reader of SDPB's folder reads scone's.
- **Which blocks bind**: the same sets as SDPB in the two files without a pair. On the
  third file two of the 5,571 blocks sit at the threshold and change sides between a
  gap of 1e-12 and 1e-25, for both solvers alike.
- **The blocks at a given y, to every digit**: `c_minus_By` is the file evaluated at the
  y that is written, at `--prec` bits. With SDPB's y it reproduces SDPB's own numbers.

What not to rely on:

- **The digits of y beyond about half of those of the gap.** At a gap of 1e-15 scone's y
  was right to 6e-9 and 8e-9 of its largest component; SDPB's was sharper at the same
  gap. Lower `--gap` if y matters: at 1e-25 it was right to 2e-17 on example 4 ("The
  solution y", above, has the numbers of this version).
- **The digits of x and X**, in either solver, at an ordinary gap.
- **`primalError`, `dualError` and `iterations.json`** as SDPB's quantities.
- **A number in every `out.txt`**: `inf` and an empty file occur.

## A check list for a script

- It builds the command: replace the two commands by one, pass `--gap`, drop
  `--precision` and the checkpoint options, replace `mpirun -n N` by `--threads N`.
  Without `--threads` scone takes the number of `OMP_NUM_THREADS`, and without that
  every processor that the job may use.
- It tests the exit status: 0 certified; 1 not solved, read `out.txt`; 3 proved to have
  no solution, and `out.txt` is empty where the file shows that when it is read (a file
  without a solution can also end with 1, as a run that did not converge does: exit
  status 1 does not say whether a file has a solution); 2 is an error of the call; 5 is
  a folder or a file that could not be written, at the start of the run or when the
  result was there, and the `out.txt` of that result has no text.
- After exit status 1 it takes `dualObjective` for a bound only if `terminateReason` is
  not `"not converged: y is not shown to satisfy the constraints"`. After exit status 3
  there is no bound.
- It excludes the points of a scan at which there is no solution: exit status 3 says so,
  and 1 leaves it open. In version 0.3.0 a matrix file without a solution ended with 1
  unless the file showed the contradiction when it was read.
- It tests `terminateReason`: only `"found primal-dual optimal solution"` means
  success, as before.
- It reads `out.txt`: an empty file means no result; `primalObjective` and `dualityGap`
  can be `inf`.
- It reads `c_minus_By` to find binding blocks: no change, but the two blocks of an
  equality pair are exact zeros.
- It starts from the checkpoint of an earlier run on a similar file: give every step
  `--hot-start DIR --save-start DIR`, with one folder DIR ("A start from an earlier run",
  above). A run that was stopped cannot be continued.
- It deletes the output folder before each run: keep doing so. A script that neither
  deletes the folder nor tests the exit status can read the `out.txt` of an earlier
  run as the result of this one: after exit status 2 nothing is touched, and after
  exit status 5 an `out.txt` that could not be opened for writing keeps its text
  (`docs/OUTPUT.md`, "What happens to the files of an earlier run").
- It reads the report from the standard output: after a second run there are two to
  four reports, and the result is the last one ("A second attempt on a matrix file",
  above).
- It sets a time limit: a run that ends without a certificate can take the time of two
  to four runs, and each of them can try several starts.
- After exit status 1 with an empty `out.txt` it does not read the other files of
  `--out` and `--outDir`: they can be those of an earlier run.

## From a matrix file to the native format

`tools/pmp_to_cone.py` writes the native file of a matrix file (`docs/WRITING.md`, "From
an SDPB matrix file"). The native file of a problem is best written by the program
that writes its matrix file, from the same numbers. Block by block:

| block of the matrix file | record |
|---|---|
| a 2 x 2 block [[2 - Im T, Re T], [Re T, Im T]] | `U`, with g.y = T |
| a 2 x 2 block [[r + Re S, Im S], [Im S, r - Re S]] | `D`, with s_0 + s.y = S |
| a 1 x 1 block | `L` |
| two opposite 1 x 1 blocks | `E` |
| a 2k x 2k block [[1 + Re S, Im S], [Im S, 1 - Re S]], S a complex symmetric k x k matrix | `C k` |
| a 2k x 2k block [[A, -B], [B, A]], A symmetric and B antisymmetric | `H k`, the Hermitian matrix A + i B |
| any other d x d block | `P d`, with the entries of its lower triangle |

With the normalization (1, 0, ..., 0), the variable z_0 is 1: its coefficients are the
constants of the records, and z_1, ..., z_N are the unknowns y in their order.
`examples/01_toy` and `examples/02_toy_sdpb` state one problem in the two formats, to
compare line by line. The native format writes `out.txt` and `y.txt` through `--out`
(`docs/OUTPUT.md`); the folder of `--outDir` is written for matrix files only.

Two problems of the paper with 277 unknowns, 21,590 rows as matrix files and 22,925 as
native files, were run three times in each format with 64 threads, with version 0.1.0.
As native files they peaked at 4.5 and 5.2 GB, as matrix files at 6.3 GB each; the
matrix files also took the slower way to the change of variables ("Speed", above), as
they do with `--row-weights off`: their scales lie more than 2^40 apart.
