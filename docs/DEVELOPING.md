# For whoever changes the program

Nothing on this page is needed to use scone. It says where the source is, how the
version gets into the program, which options and environment variables exist for tests
and for comparisons, and how the tests are run.

## The source

scone is one program. `make` compiles `src/main.cpp`, which includes the headers of
`src/`, with one compiler command (`docs/INSTALL.md` has the flags and why they
matter). The headers, by what they hold:

| file | what it holds |
|---|---|
| `src/main.cpp` | the command line, the driver of the precision ladder, the certificate, the final checks, the report |
| `src/cone.hpp`, `src/pmp.hpp` | the readers of the native format and of SDPB matrix files. `src/pmp.hpp` also holds the change of variables: the choice between its two ways, and Gram-Schmidt |
| `src/ortho_modular.hpp`, `src/modmat.hpp` | the change of variables by exact integer products modulo primes |
| `src/ipm.hpp` | the interior-point iteration |
| `src/path_file.hpp` | the file `path_points.bin` of `--save-start`, which `--hot-start` reads |
| `src/groups.hpp` | the groups of unknowns that no row links |
| `src/syrk_tiles.hpp` | the blocked product that forms the Schur complement, the one costly matrix of an iteration, in double-double |
| `src/chol_tiles.hpp` | its Cholesky factor by blocks of columns, on the kernels of the product, and the solves with a factor in double-double |
| `src/doubles.hpp` | the same product and factor in machine numbers (`--schur auto`) |
| `src/qr_precond.hpp`, `src/qr_check.hpp` | the fast routine for the triangular factor of the QR route (`--qr fast`), and the check that the solver puts behind it |
| `src/sdpb_out.hpp` | the output folder in SDPB's layout (`--outDir`) |
| `src/dd.hpp`, `src/mp.hpp`, `src/real.hpp`, `src/smallmat.hpp` | double-double numbers, MPFR numbers, the arithmetic that an entry of `--work` runs in, and the small matrices of the blocks |
| `src/decimal.hpp` | the conversion of the decimal numbers of a file. It gives the same bits as the function `mpfr_strtofr` of MPFR, and leaves to that function the numbers that it does not decide |

The version of the program is written in one place, the first line of the file
`VERSION`. The Makefile hands it to the compiler, and `build/scone --version` and the
first line of every report print it. A program that is compiled without the Makefile
calls itself `scone unreleased`.

## Options for tests and comparisons

`build/scone --help` lists five options that exist for tests and for comparisons.
`docs/OPTIONS.md`, section "Options for tests and comparisons", has each with its
values, its default and an example. In short:

- `--gap-rule distance` replaces the certificate by a stopping test without one: what
  the multipliers miss of their equation times a distance to the optimum, which is an
  estimate unless the constraints themselves bound the feasible set (and always on a
  matrix file with blocks of both kinds under `--metric all`). Such a run can end with
  exit status 0 at a point that is not optimal; its result line says "by the ESTIMATE of
  --gap-rule distance", and its `out.txt` does not have SDPB's words for an optimum. It
  exists so that the two rules can be compared. Under it no direct start, no larger
  start, no second attempt and no run under `--metric unitarity` behind a run of the
  default is made, and the rows have no weights
  (`docs/HOW_IT_WORKS.md`, sections 2 and 3; `docs/SDPB.md`, "A second attempt on a
  matrix file"), so that none of them can be what leads to an exit status 0 on an
  estimate. Nor is there a proof with multipliers that a problem has no solution. The
  default is `--gap-rule metric`, the certificate, of which `certificate` is a second
  name.
- `--feas X` is the tolerance of that rule on the residual of the multiplier equation;
  under the default rule it has no effect.
- `--schur tiles` forms the Schur complement always by the blocked product in
  double-double, where the default, `--schur auto`, takes machine numbers first from 192
  unknowns; `--schur dot` forms it by one dot product for each entry.
- `--rho X` puts a proximal weight on the path; it is an experiment, and 0, the
  default, is the exact central path.
- `--dump-rows FILE` writes the constraint rows as they are read and stops.

`--qr gs` and `--ortho gs`, which a user may need, also serve comparisons: each takes
the slower of the two ways in which one step is computed (`docs/OPTIONS.md`). So does
`--direct off`, which gives the run of version 0.3.0, step for step.

## Environment variables

The program reads the variables below. They are settings of its developers, for tests,
and all but two are read without checks. A run in which one of those that change the
computation is set says so in its report: "NOTE: developer
settings are in force (environment: SCONE_STALL=10): this run is not the solver as the
README describes it", "NOTE: the change of variables was computed with developer
settings (environment: ORTHO_ZETA=5)", or, at the head of the report, for the four that
switch off or provoke a second attempt, "NOTE: the developer setting SCONE_ONE_ATTEMPT
is in force (environment: SCONE_ONE_ATTEMPT=1): nothing is tried a second time in this
run. ...".

| variable | what it does |
|---|---|
| `SCONE_EXACT_WORK` | native files, and the pairs of opposite 1 x 1 blocks of a matrix file: how much exact arithmetic the elimination of the equalities may spend, in the reader's units of work (default 1e10; 0: never in fractions). Each step of the elimination counts (equalities that it changes) x (entries of its pivot row) x (bits of the longest fraction among them): 7 dense equalities in 131 unknowns with numbers of 135 digits take 2e7 units, 20 in 800 unknowns 3e9, 40 in 400 unknowns 1.1e10. Beyond the allowance the equalities are eliminated in rounded numbers, each carried with a bound on its error, and the report says so; a matrix file leaves its pairs as they stand |
| `SCONE_DEBUG=1` | more lines on the standard error, each starting with `[debug]`: the scales of the file, the times of the parts of the preconditioning, the steps of the certificate, the numbers of every attempt to prove that there is no solution, the peak memory at each part of a run, and one line for every factorisation through QR |
| `SCONE_ORTHO_HASH=1` | one line on the standard error with a hash of the triangular matrix and of the new rows of the change of variables; the same on every machine for the same file |
| `SCONE_CHECK_FRACTIONS=1` | native files: the reader tested on itself, its exact numbers against its rounded ones, with one line on the standard error |
| `SCONE_DUMP=FILE` | in a run that centres (with `--direct off`, with several objectives, or behind a direct start that gave no result): after the centring, write the slack and the multiplier of every block to FILE and stop, with exit status 0. A run whose direct start arrives writes nothing and goes to its end |
| `SCONE_RANKBITS` | matrix files: the number of bits below which an entry of a block counts as dependent on the others (default: the smaller of 256 and three quarters of `--prec`) |
| `SCONE_INIT_S` | the starting slack of the direct start and of the generic start in the run of `--direct off`, 1 without it. With this variable in the environment, whatever its value, that run makes one generic start with that starting slack: nothing is recorded on its path and no larger start is made (`docs/HOW_IT_WORKS.md`, section 3). A second attempt inherits the variable: it means one such start in each attempt |
| `SCONE_CORRECTIONS=N` | how many corrections a step of the path takes at most (`docs/HOW_IT_WORKS.md`, section 3), on the paths that take them: those of a direct start, of a hot start, and of a list of several objectives. 3 without it; 0: none. The run of `--direct off` takes none, whatever the value. With 0 no constraint takes a step of its own either |
| `SCONE_HOT_FLOOR` | only where the folder of `--hot-start` holds `centred_y.txt` and no `path_points.bin`: a centring then starts from the point of that file, and a slack whose smallest eigenvalue is below this number is raised there first (1e-30 without it) |
| `SCONE_SINGLE=1`, `SCONE_STALL` | one step length for y and the multipliers, and the number of iterations without progress after which an entry of `--work` gives up (40): they change the path of the iteration |
| `SCONE_ONE_ATTEMPT` | with any value that is not empty: nothing is tried a second time. A matrix file whose run ends without a certificate is not solved a second time, neither with no block taken for bounding nor, under the default `--metric all`, as under `--metric unitarity`; no run without weights of the rows follows one with them (the first run has its weights all the same: add `--row-weights off` for a run without); a generic start whose path does not arrive is not made again with larger starting slacks, and no limit beyond 2^40 is measured for the exact products of the change of variables; `SCONE_NO_BOUNDING`, `SCONE_ORTHO_LIMIT40` and `SCONE_METRIC_NET` are not read. The report says so in its third line. The run of `--direct off` behind a direct start that gave no result is part of the same run and follows all the same: add `--direct off` for a run without the direct start |
| `SCONE_ROW_WEIGHTS` | set by the program itself, never by a user: when a run in which the rows have weights ends with exit status 1, or stops in its change of variables, the program starts the same command line again with this variable, and that run has none (`docs/HOW_IT_WORKS.md`, section 2, "A weight for each row"). Its value is the number of the process, a colon, and `e` (the run ended without a certificate within the gap asked), `c` (it stopped in its change of variables) or `m` (it was refused memory there). The run that finds a value of this form with the number of its own process prints the NOTE between the two reports. Any other value is ignored. A user who wants a run without weights names `--row-weights off` |
| `SCONE_NO_BOUNDING` | matrix files: no block is taken for bounding, so that the inner product of the change of variables is over all rows, every block with its own rows; the run is one attempt, and its report says so in its third line. It is a setting for a file whose false bounding block stands next to true ones, which the second attempt under `--metric unitarity` does not reach (`docs/LIMITS.md`, "Matrix files"). A file with unitarity blocks and positivity blocks needs it no longer for the exact products: under the default, `--metric all`, its inner product is over all rows already, its bounding blocks in the frame in which they bound the unknowns. The program sets this variable itself when it starts the second attempt of `--metric unitarity` on a matrix file, to a value that begins with the number of its own process (`docs/SDPB.md`); a value of that form is not for a user to write |
| `SCONE_METRIC_NET` | set by the program itself, never by a user: when a run under the default on a matrix file with blocks of both kinds ends with exit status 1 after its change of variables, as a run without a certificate within the gap asked ends, or stops in its change of variables, the program starts the same command line again with this variable, read as under `--metric unitarity` (`docs/SDPB.md`, "A second attempt on a matrix file", which also says where it does not). Its value is a record of nine fields separated by colons: the number of the process, `c` (the run stopped in its change of variables) or `e` (it ended otherwise), the blocks that the reader took for bounding, their rows, all rows, the unknowns, the blocks that it did not take for bounding, the objectives of the run, and those of them that ended without a certificate within the gap asked. The run that finds a record of this form with the number of its own process prints the NOTE of that run and reads the file as under `--metric unitarity`; a value of that form is not for a user to write. Any other value is ignored and is handed on to no run that the program starts. Under `SCONE_ONE_ATTEMPT`, `SCONE_NO_BOUNDING` and `SCONE_ORTHO_LIMIT40` it is not read |
| `SCONE_ORTHO_LIMIT40` | the exact products of the change of variables are kept only within 2^40, and no second attempt of any kind is made; the report says so in its third line. The program sets this variable itself when it starts its second attempt after exact products that were kept beyond 2^40, to a value that begins with the number of its own process; a value of that form is not for a user to write. To compute the change of variables as that second attempt does and keep the second attempt on a matrix file, use `--ortho gs` |
| `SCONE_KEEP_FAULT` | for the tests of the exact products kept beyond 2^40, read only in a run that can keep them. `1`: an attempt that kept them ends with exit status 1 where it would end with 0, so that the second attempt runs on a file that is solved. `count`, `measure`, `count2`, `measure2`: the check of the zeros, or the measure, of the first or of the second computation ends as it does without memory. `giveup2`: the second computation counts as one that could not certify its result. `exit2`: the run ends with exit status 1 right after the second computation. This variable is checked: any other word ends the run with exit status 2 |
| `SCONE_GAP_RHO`, `SCONE_GAP_FACTOR` | which points an entry of `--work` offers to the certificate, and how the certificate factorises. They never change what is certified: the limit on eta is a constant of the source |
| `SCONE_QR_FAULT` | for the tests of the QR route: a fault that is put into every call of the fast routine. `false`: the routine counts as having given no factor; `row`, `gross`, `blind`: its factor is made wrong, slightly, by a factor 2 in one row, or along a direction that is hard to see, before the solver's check looks at it. This variable is checked: any other word ends the run with exit status 2 |
| `ORTHO_ZETA`, `ORTHO_FY`, `ORTHO_SROWS`, `ORTHO_MB`, `ORTHO_R0`, `ORTHO_B1` | sizes inside the change of variables by exact products; the first three change its result into another one that is as valid |
| `ORTHO_VERBOSE=1`, `ORTHO_FALLBACK=1`, `ORTHO_FAIL_LATE=1` | print the steps of the exact products; make them give up at once, or at the last moment (tests of the fallback to Gram-Schmidt) |

## The tests

`make check` runs five things, one after the other, and fails if any of them fails
(`docs/INSTALL.md`, "Check", says what each prints at its end):

1. `python3 tests/run.py`, small problems with known answers;
2. `tests/syrk_selftest.sh`, the blocked product of `src/syrk_tiles.hpp` on its own;
3. `tests/qr_selftest.sh`, the fast routine of the QR route and the solver's check of
   it, on their own;
4. `tests/decimal_selftest.sh`, the conversion of decimal numbers of `src/decimal.hpp`
   on its own;
5. `tests/factor_selftest.sh`, the Cholesky factors of `src/chol_tiles.hpp` and
   `src/doubles.hpp` on their own.

`make` writes the compiler and the processor flag of the build into `build/built_with`,
and `make check` hands them to the four self-tests: a plain `make check` after
`make ARCH=...` or `make CXX=...` tests that build.

**`tests/run.py [path/to/scone]`** writes every case to `build/tests/` and prints one
line for each, `ok` or `FAIL`, and at the end `N of N passed`. The environment variable
`SCONE_TEST_ARGS` holds options that are added to every command line of the solver,
before the options of the case itself:

    SCONE_TEST_ARGS="--ortho gs" python3 tests/run.py      # the whole suite on Gram-Schmidt
    SCONE_TEST_ARGS="--schur dot" python3 tests/run.py     # one dot product for each entry
    SCONE_TEST_ARGS="--schur tiles" python3 tests/run.py   # no factor in machine numbers

The suite is meant to pass without it, with each of these values, and with the first and
the second together.
It is not meant to pass with every option: with `--ortho fast` some cases expect a
message that only Gram-Schmidt gives, and with `--qr gs` the case that tests the default
of `--qr` cannot pass.

The cases come in groups. All but the first have a name, which stands in front of the
names of their cases. The groups on the centring and on what follows it name
`--direct off` themselves. The last six are about how a path begins and how it can end,
and about what is faster in a large problem:

- `centred point`: the point that `--save-start` writes into `centred_y.txt`, and the
  centring that starts from it where a folder holds that file alone;
- `hot start`: `--save-start` and `--hot-start`. `tests/run.py` reads and writes the
  file of the path with code of its own. A file that is cut, damaged or made up must not
  be used, and wherever a hot start is given up, the files of the run must be those of
  the run without it;
- `direct`: the direct start, and the run of `--direct off` behind one that gives no
  result, line for line and file for file;
- `no solution`: exit status 3 with multipliers. Two proofs are checked in exact
  fractions, from the problem file and the files that the run writes. Problems whose
  constraints leave hardly any room, down to 1e-60, must never end with that status;
- `groups of unknowns`: problems whose unknowns fall into groups, against the same
  problems solved without looking for them;
- `factor in machine numbers`: `--schur auto` against `--schur tiles` on problems with
  200 unknowns, and the cases in which the factor in double-double has to take over.

Some groups of cases run only when what they need is there, and a
line in parentheses after `N of N passed` says so when they did not run:

- the cases that put `tools/check_cone.py` next to the solver need a Python with the
  package python-flint. The environment variable `SCONE_CHECK_PYTHON` names it
  (`docs/INSTALL.md`, "The optional checker of solutions");
- some cases of the output folder in SDPB's layout compare with folders that SDPB wrote
  for larger matrix files. Those folders are an archive of the development tree that is
  not part of this package, and the cases are passed over. The cases on the small
  matrix files of `tests/data/sdpb_ref/`, whose SDPB folders are in
  `sdpb_small.tar.xz` and `sdpb_boundary.tar.xz`, always run;
- the cases of the larger starts (`docs/HOW_IT_WORKS.md`, section 3) on a problem whose
  solution lies far from the generic start need its file of 4.5 MB,
  `tests/data/larger_starts/far_solution.cone`, which is not part of this package
  (`tests/data/larger_starts/README.txt` says what it is). The environment variable
  `SCONE_TEST_FAR_SOLUTION` names it;
- a few cases need larger files of the development tree: a problem with a pair of
  opposite inequalities (`SCONE_TEST_PAIR_PROBLEM`) and the mixed-correlator matrix
  file on a grid of 9 points (`SCONE_TEST_MIXED9`). The head of `tests/run.py` lists
  these variables;
- the four cases of `left-over registration` are about macOS: what a process that was
  killed at its start has left in `/tmp` for the OpenMP library of LLVM must not end a
  later run.

**`tests/syrk_selftest.sh`** builds `tests/syrk_selftest.cpp` with the compiler and the
processor flag that it is given in the environment variables `CXX` and `ARCH`, compares
every entry of the blocked product with exact sums, and compares one hash for each test
matrix with `tests/syrk_selftest.expected`. A change of the arithmetic of
`src/syrk_tiles.hpp` changes the hashes: `tests/syrk_selftest.sh --update` writes the
file again from a full run that passes.

**`tests/qr_selftest.sh`** does the same for the QR route: it builds
`tests/qr_selftest.cpp`, compares every entry of the factor that the fast routine
returns with a factor computed at 640 bits, tries the solver's check on factors that
were made wrong on purpose, and compares one hash for each test matrix with
`tests/qr_selftest.expected`. `tests/qr_selftest.sh --update` writes that file again
after a change of `src/qr_precond.hpp` or of the rule of `src/qr_check.hpp`. Both
self-tests take `--quick` for a shorter run, which compares the hashes of the cases
that it runs; `--update` needs a full run.

Both write the program that they build, and the hashes of the run, into `build/tests/`.
Without `--update`, each ends with exit status 0 only when every case passes and every
hash is the expected one. Besides `CXX` and `ARCH` they read `EXTRA`, more flags for the
compiler (in `tests/syrk_selftest.sh`, `-DSYRK_VL=4` or `-DSYRK_VL=8` must not change a
hash, while `-DSYRK_BIAS=0`, `-DSYRK_NB=...` or `-DSYRK_TAME_MIN=...` change the
arithmetic, and the hashes with it), and `OMP_NUM_THREADS`, the threads that really
run: the blocked product is checked on its tilings for up to 80 threads whatever that
number, and the QR routine is run on all the threads and on 1, 2, 3 and 4 of them.
`tests/syrk_selftest.sh` also reads `PARMIN`, the `SYRK_PAR_MIN` of its build: 0 by
default, so that tiny products run on several threads too; 1000000, the solver's value,
runs them on one.

**`tests/decimal_selftest.sh [COUNT [SEED]]`** builds `tests/decimal_selftest.cpp`, with
`CXX`, `ARCH` and `EXTRA` as above, and compares `src/decimal.hpp` with the function
`mpfr_strtofr` of MPFR: the value bit for bit, its sign, and whether it was rounded. The
texts are some written by hand, 20,000 numbers such as a matrix file holds, and COUNT
random ones (200,000 without it): numbers that lie half way between two numbers of the
precision asked and their neighbours in the last digit, long ones, damaged ones. The
conversion may leave a text to `mpfr_strtofr`, but none of the 20,000. It has no
`--quick` and no `--update`: nothing is compared with a stored file. Its last line is
`SELFTEST PASS` or `SELFTEST FAIL`.

**`tests/factor_selftest.sh`** builds `tests/factor_selftest.cpp`, with `CXX`, `ARCH` and
`EXTRA` as above. The product and the factor in machine numbers must have the bits of
plain loops that do the same operations in the same order, on 1, 2, 3 and 5 threads, and
one hash for each of them must be that of `tests/factor_selftest.expected`, so that they
are the same on every processor. The factors and the solves in double-double are compared
with sums at 320 bits; their last digits may depend on the compiler. `--update` writes
the hashes again after a change of the arithmetic of `src/doubles.hpp`. Its last lines
are `N of N passed` and the line about the hashes.

**`tests/writers.py [path/to/scone]`** is not part of `make check`: `python3
tests/writers.py` runs it, after `make`. It holds the cases of the two Python tools that
write an input file, with the solver behind them. It writes every case to
`build/tests_writers/` and prints one line for each, `ok` or `FAIL`, and at the end
`N of N cases passed`. It runs the cases that `tools/scone_write.py` has for itself
(`python3 tools/scone_write.py`), writes three of the examples again through that tool
and solves what it wrote, converts the small matrix files of the package with
`tools/pmp_to_cone.py` and solves each from both inputs, and runs what `docs/WRITING.md`
states about the two tools. Its cases on `tools/check_cone.py` need a Python with
python-flint, which `SCONE_CHECK_PYTHON` names, as above, and two cases need the Python
package mpmath: a line in parentheses says so when they did not run.
`tests/SconeWrite_test.wl` holds the cases of `tools/SconeWrite.wl`; it needs
Mathematica, and its first lines say how it is started.

**`tests/cross_sdpb.py`** is not part of `make check`, because it needs SDPB. For each
seed it writes one random problem with every kind of record twice, as a native file and
as an SDPB matrix file, solves the first with scone and the second with SDPB, and
compares the two optima:

    python3 tests/cross_sdpb.py --seeds 1,2,3 --sdpb-dir DIR

DIR is the folder that holds SDPB's two programs, `pmp2sdp` and `sdpb`; without
`--sdpb-dir` they are looked for in the folder that the environment variable
`SCONE_SDPB_DIR` names, and then on the search path. Where they are not found, the
script says so in one line and ends with exit status 0.

Equal hashes mean that a build computes, bit for bit, what the build that wrote the
`.expected` files computed. They are the same with Apple clang on ARM and with GCC on
x86, because every fused multiply-add of these routines is written out in the source
and the compiler is told not to add any of its own (`docs/INSTALL.md`, "Build").

## The examples

`examples/run_all.sh [path/to/scone]` runs the examples and compares each result with
its known answer. Each example folder carries the report and the `out.txt` of one run
(`expected_output.txt`, `expected_out.txt`), with every time replaced by the letter T.
When a change of the program changes what it prints, these files and the lines that
`README.md` and `docs/OUTPUT.md` quote from a report have to be written again.
