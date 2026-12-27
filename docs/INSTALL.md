# Installing scone

scone is one C++ program, built from the files of `src/` by one compiler command. There
is nothing to configure and nothing is installed outside this folder: the program is
`build/scone`.

## What is needed

| what | why |
|---|---|
| a C++17 compiler with OpenMP | this version was built and tested on macOS (Apple silicon) with Apple clang 21 and with GCC 15; version 0.2.0 also on Linux (x86-64), with GCC 11 and a newer one; GCC 5.5 is too old |
| GMP and MPFR, with their headers | the arithmetic at several hundred bits; tested with GMP 6.2 and 6.3, MPFR 4.1 and 4.2 |
| `make` | to run the one compiler command |
| Python 3.7 or later (only for `make check`) | the test suite is a Python script; it uses the standard library only |
| a 64-bit ARM or x86 processor | the program is written for a processor with a fused multiply-add, the instruction that computes a*b + c with one rounding. Every 64-bit ARM processor has it, and so has every x86 processor from about 2013 on (see "Build") |

### macOS, with Homebrew

    xcode-select --install          # Apple's compiler and make, if they are not there yet
    brew install libomp gmp mpfr

`libomp` is the OpenMP library that Apple's compiler does not bring. The Makefile looks
for Homebrew in `/opt/homebrew`, where it is on a Mac with Apple silicon. On a Mac with
an Intel processor Homebrew is in `/usr/local`; say so in the environment, once, before
`make` and `make check`:

    export BREW="$(brew --prefix)"

### Debian and Ubuntu

    sudo apt-get install g++ make libgmp-dev libmpfr-dev python3

OpenMP comes with `g++`. The optional checker of the last section also needs the package
`python3-venv`. On Fedora and its relatives the packages are named `gcc-c++`, `make`,
`gmp-devel`, `mpfr-devel` and `python3`; these names were not tried.

### A cluster

Type `make` first (next section). If it ends without an error, nothing has to be loaded:
the nodes of many clusters have a recent GCC, GMP and MPFR. Otherwise the first error
says what is missing.

| the first error of `make` | what to do |
|---|---|
| `g++: No such file or directory` (or `command not found`) | load the site's module of a GCC; version 11 is tested |
| `error: 'prec' declared as an 'inline' field` in `src/mp.hpp`, and dozens of errors after it | the compiler is too old for C++17 (`g++ --version`): load a newer one |
| `gmp.h: No such file or directory`, or the same for `mpfr.h` | load the site's modules of GMP and MPFR, if it has them |

Environment modules are the way in which most clusters offer compilers and libraries:
`module load NAME` puts one of them on the search paths of the shell. The names of
modules differ from site to site, and a site may have none for GMP and MPFR. For
example:

    module avail gcc gmp mpfr       # what the site calls them, if it has them
    module load gcc

Modules normally set the search paths of the compiler (`CPATH`, `LIBRARY_PATH`) and of
the program (`LD_LIBRARY_PATH`). If GMP and MPFR are in a folder `PREFIX` that the
compiler does not search, add it to these three yourself, before `make` and
`make check` (on many sites the libraries are in `$PREFIX/lib64`):

    export CPATH=$PREFIX/include${CPATH:+:$CPATH}
    export LIBRARY_PATH=$PREFIX/lib${LIBRARY_PATH:+:$LIBRARY_PATH}
    export LD_LIBRARY_PATH=$PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}

The modules that were loaded for `make` must be loaded again in every shell, and in
every job script, that runs `build/scone`.

A cluster often has several kinds of processor, and a login node that differs from the
compute nodes. The Makefile compiles for the processor on which `make` is run, and such
a program stops with `Illegal instruction` on a processor that lacks an instruction of
the first. Build on the kind of node that will run the program, or build once for all
of them:

    make clean; make ARCH=-march=x86-64-v3

`x86-64-v3` is the name, in GCC 11 and later, of the x86 processors from about 2013 on:
those with a fused multiply-add. Build and run the tests in a job or an interactive
session on a compute node, not on the login node: `make check` uses several processors
for a few minutes.

## Build

    tar -xzf scone-1.0.0.tar.gz
    cd scone-1.0.0
    make

Every command of this page is typed in that folder. `make` runs one compiler command,
which takes about a minute, and writes `build/scone`. Then

    build/scone --version

prints `scone 1.0.0`, and `build/scone --help` prints the options.

The compiler command that `make` prints is, on Linux,

    g++ -std=c++17 -O3 -march=native -Wall -Wno-unknown-pragmas -fopenmp -ffp-contract=off -DSCONE_VERSION='"1.0.0"' -o build/scone src/main.cpp -lmpfr -lgmp

and on macOS the same with `clang++`, `-mcpu=native`, `-Xclang -fopenmp`, the folders of
Homebrew and `-lomp`, and without `-ffp-contract=off`. The flags that matter, and why:

- `-O3` and the flag for the processor, `-march=native` (on ARM: `-mcpu=native`).
  `native` means "the processor of this machine", so a program built on one machine may
  not start on a processor without the same instructions. To build for a family of
  processors instead, set `ARCH`, for example `make ARCH=-march=x86-64-v3`.
- The fused multiply-add. The double-double arithmetic (two machine numbers for one
  number of about 32 digits) gets the rounding error of a product from one such
  operation. With `-march=native` or `-march=x86-64-v3` on a processor that has the
  instruction, the compiler uses it. A build without the instruction
  (`make ARCH=-march=x86-64`, for any 64-bit x86 processor) works as well: the operation
  is then a call of a library routine, the program passes the same tests and computes
  the same bits, and it is slower. That build was tried on a processor that has the
  instruction; a processor without it was not tried.
- `-ffp-contract=off`, with GCC. The double-double arithmetic is written for sums and
  products exactly as they stand in the source. GCC by default merges a product and a
  sum from two different statements into one fused instruction, which changes the last
  bits; this flag forbids it. The Makefile sets it. Apple's compiler merges only
  inside one expression, which the source allows for, and needs no flag.
- Never `-ffast-math` or `-Ofast`, which let the compiler reorder sums: the double-double
  arithmetic would then lose the digits it exists for. The source refuses to compile
  with them.
- `-fopenmp` (GCC) or `-Xclang -fopenmp` with `libomp` (Apple clang), for the threads.

The fast QR route (`--qr fast`, the default; `docs/OPTIONS.md`) asks nothing more of the
processor or of the compiler. It is written in plain C++ with the same fused
multiply-add, without instructions of one processor family. At every call it tests
whether the compiler left its sums and products as they are written and whether the
fused multiply-add rounds correctly; in a build where that is not so it returns no
factor, and the solver computes every factor by the Gram-Schmidt loop, as with
`--qr gs`.

On Linux another compiler is chosen with `make CXX=g++-12`. `CXX` must be an argument of
`make`: a variable `CXX` of the environment is not read. On Linux only GCC is tested. On
macOS the Makefile is written for Apple's compiler.

## Check

    make check

runs five tests, one after the other, and fails if any of them fails. Together they
take a few minutes. They test the program that `make` built: `make` records its
compiler and its processor flag in `build/built_with`, and `make check` builds its four
self-tests with them, so that after `make ARCH=-march=x86-64-v3` or `make CXX=g++-12` a
plain `make check` is right.

1. `python3 tests/run.py`: more than a thousand small problems with known answers. Each
   line of its output starts with `ok` or `FAIL`, and it ends, with the number of this
   version in the place of N,

       N of N passed

   A line in parentheses that says that some cases were not run is not a failure: those
   cases need something that is optional, such as the checker of the last section, or
   files of the development tree that are not part of this package (larger input
   files, and output folders that SDPB wrote for them). The files of every case are in
   `build/tests/`.
2. `tests/syrk_selftest.sh`: the one costly matrix product of the solver, on its own,
   every entry compared with exact sums, and one hash per test matrix compared with
   `tests/syrk_selftest.expected`. It ends with

       SELFTEST PASS
       hashes: all N equal to tests/syrk_selftest.expected: this build computes the same bits

3. `tests/qr_selftest.sh`: the fast routine of the QR route and the check that the
   solver puts behind it, on their own: every entry of the factor compared with a
   factor computed at 640 bits, and one hash per test matrix compared with
   `tests/qr_selftest.expected`. It ends with

       SELFTEST PASS
       hashes: all N equal to tests/qr_selftest.expected: this build computes the same bits

   The lines before these, in the second and the third test, name the test matrices in
   the words of the routine that is tested; only the last two matter. In the third test
   "no factor from the routine" is not a failure: on those matrices the routine is meant
   to decline.
4. `tests/decimal_selftest.sh`: the code that turns the decimal numbers of a file into
   binary ones, on its own, on about 220,000 texts: what it makes of a text is compared
   with what the library MPFR makes of it, bit for bit. It ends with a line that counts
   the texts and then

       SELFTEST PASS

5. `tests/factor_selftest.sh`: the factorisations of larger problems, on their own,
   against sums with many more digits and against plain loops, with one hash per test
   matrix compared with `tests/factor_selftest.expected`. It ends with

       N of N passed
       hashes: all N equal to tests/factor_selftest.expected: this build computes the same bits

The cases of `tests/run.py` use few threads, whatever the machine; the second and the
third test also run on every processor for a part of their time.

The output of `make check` can go to a file or through a pipe, as in a job script:

    make check > check.log 2>&1

Each line of the tests reaches the file when it is printed, so the file shows how far
the tests are while they run.

Then try the examples:

    examples/run_all.sh

## When a check fails

- **`make: g++: No such file or directory`**: there is no compiler; see "What is needed".
- **The compiler does not find `gmp.h`, `mpfr.h` or `omp.h`**: the packages of the first
  section are not installed, or are in a folder that the compiler does not search (on
  macOS: set `BREW`; elsewhere: `CPATH` and `LIBRARY_PATH`, as above). With clang on
  Linux, `omp.h` belongs to a package of its own, and that compiler is not tested: use
  GCC.
- **Dozens of errors, the first `'prec' declared as an 'inline' field` in
  `src/mp.hpp`**: the compiler is older than C++17. GCC 5.5 fails in this way.
- **`error: bad value (x86-64-v3) for -march= switch`**: the compiler is older than
  GCC 11 and does not know this name. Such a compiler is too old for scone in any case.
- **`Illegal instruction`**, exit status 132, or lines `FAIL ... exit -4` of
  `tests/run.py`: the program was built for another processor. Build it again on this
  machine (`make clean; make`), or once for a family of processors
  (`make clean; make ARCH=-march=x86-64-v3`).
- **`error while loading shared libraries: libmpfr.so`** (or `libgmp.so`) when
  `build/scone` starts: the program was built with modules that this shell has not
  loaded. Load them, or set `LD_LIBRARY_PATH` as above.
- **`python3: command not found`**: install Python 3.
- **A traceback of Python that ends `TypeError: __init__() got an unexpected keyword
  argument 'capture_output'`**: the Python is older than 3.7.
- **`tests/syrk_selftest.sh: Permission denied`**, or the same for
  `tests/qr_selftest.sh` or `tests/decimal_selftest.sh`: the file lost its permission to
  be run when the folder was unpacked or copied. `chmod +x tests/*_selftest.sh
  examples/run_all.sh` restores it.
- **`hashes: ... DIFFER ...: this build does NOT compute the same bits`**: the compiler
  did not keep the floating-point operations as they are written. Look at the compiler
  command that `make` printed: with GCC it must contain `-ffp-contract=off`, and it must
  not contain `-ffast-math` or `-Ofast`. The solver may still give right answers with such
  a build, because every answer is checked at high precision at the end, but it is not
  the program that was tested.
- **A line `FAIL` of `tests/run.py`**: the line names the case and says what was expected
  and what came out; the input of the case, and what the solver printed, are in
  `build/tests/`. Build again from a clean folder (`make clean; make`) to rule out a
  stale program. If the case still fails, the failure is worth reporting, together with
  the line, the first line of a report (it names the version), the compiler and its
  version (`g++ --version`), the processor and the operating system.

## Verifying a download

If you were given the SHA-256 of the archive, compare it before unpacking:

    shasum -a 256 scone-1.0.0.tar.gz       # macOS
    sha256sum scone-1.0.0.tar.gz           # Linux

Inside the folder, `MANIFEST` lists every file with its SHA-256. It shows that the
folder is complete and unchanged since it was assembled:

    shasum -a 256 -c MANIFEST       # macOS
    sha256sum -c MANIFEST           # Linux

## The optional checker of solutions

`tools/check_cone.py` checks a solution against a problem file in the native format. It
shares no code with the solver: it reads the file itself and evaluates every constraint
in its original form in ball arithmetic (every number is carried with a bound on its
rounding error), at 1000 bits or more. It needs the Python package python-flint; a
virtual environment keeps it out of the system. From the top folder, after
`examples/run_all.sh` has written the solutions of the examples:

    python3 -m venv flint-env
    flint-env/bin/pip install python-flint
    flint-env/bin/python tools/check_cone.py examples/01_toy/problem.cone examples/01_toy/out/y.txt

The last command prints, among other lines, `constraints violated      = 0 of 4` and
`equalities not satisfied  = 0 of 1`. With the problem file alone,
`flint-env/bin/python tools/check_cone.py examples/01_toy/problem.cone`, the checker
reads the file by the rules of the format and evaluates nothing: one line, which ends
`No y file was given: nothing was evaluated.`, and exit status 0 for a file that obeys
them (`docs/FORMAT.md`, "Checking a file before a long run"). If the first command fails with `ensurepip is not
available`, the system's Python lacks its package for virtual environments
(`python3-venv` on Debian and Ubuntu). On a cluster, where that package cannot be
installed, load a Python of the site's modules (`module load python`) and make the
environment with it. With a Python that has no python-flint the checker ends with
`ModuleNotFoundError: No module named 'flint'` and exit status 1. That 1 says that the
checker did not run; it is not the verdict "one is violated" of the list below.

Exit status of `check_cone.py`: 0 every constraint holds; 1 one is violated; 3 none is
violated and one is not decided at this precision; 2 the file cannot be read; 4 the
checker itself failed. When the report of the solver ends a list of lines with
"(for check_cone.py: --boundary)", pass that list: `--boundary 5,9-12`. These are
constraints that hold with equality for every solution, such as an inequality that
repeats an equality, and that a solution written with finitely many digits can only
satisfy to rounding.

`tools/check_solution.py` is the same kind of tool for an SDPB matrix file whose
normalization is a unit vector:

    flint-env/bin/python tools/check_solution.py examples/02_toy_sdpb/problem.json examples/02_toy_sdpb/out/y.txt

It evaluates every block of the file at y and prints the smallest eigenvalue over all
blocks and the number of blocks that are not positive semidefinite, 0 of 4 for this
example. Where the file states an equality by two opposite 1 x 1
blocks, as this example does, it tests the pair as the equality that it states, and
says so. Its exit statuses are those of `check_cone.py`.

With the checker installed, the test suite runs its cases on it too:

    SCONE_CHECK_PYTHON=$PWD/flint-env/bin/python make check
