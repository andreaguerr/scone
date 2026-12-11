# Example 6: write your own problem

The scripts of `docs/WRITING.md`: a problem written from Python, from Mathematica, and
from an SDPB matrix file, each with the file that comes out.

**The smallest complete problem.** One partial wave with the amplitude T = y1 + i y2:
unitarity, |1 + i T| <= 1 (record `U`), and the linear row Im T <= 2/5 (record `L`).
Maximise Re T. The answer is exactly 4/5: with y2 = 2/5, unitarity leaves
y1^2 <= 1 - (3/5)^2.

    cd examples/06_write_your_own
    python3 write_problem.py              # or: math -script write_problem.wl
    ../../build/scone --cone problem.cone --out out --threads 2

Both scripts write `problem.cone`, the same seven lines byte for byte; its line 3,
`objective 0 1 0`, is the constant 0 and then the coefficients of y1 and y2. Expected:
the result "optimal to the requested tolerance, certified at high precision", a bound
just below 0.8 and an upper bound just above it, and the last line
`verdict: optimal, certified`. `expected_output.txt` and `expected_out.txt` are the
report and the file `out/out.txt` of one run, with every time replaced by the letter T.

**One record of each kind.** `each_record.py` and `each_record.wl` write
`each_record.cone`: ten unknowns and one record of each of the eight kinds of
`docs/FORMAT.md`, with a comment before each. The first four records are those of
example 1 without its row y3 >= 0, and their answer is that of example 1, y4 = 13/5; each
of the other four records bounds one more unknown, y5 <= 1/2, y7 <= 1, y8 <= 1 and
y10 <= 1/2; the objective is y4 + y5 + y7 + y8 + y10. The answer is exactly 28/5 = 5.6.

    python3 each_record.py                # or: math -script each_record.wl
    ../../build/scone --cone each_record.cone --threads 2

**From a matrix file.** `from_02_toy_sdpb.cone` is what the converter writes for the
matrix file of example 2:

    python3 ../../tools/pmp_to_cone.py ../02_toy_sdpb/problem.json from_02_toy_sdpb.cone --check
    ../../build/scone --cone from_02_toy_sdpb.cone --threads 2

It holds the five records of example 1, number for number, each under a comment that
names its block; the two opposite 1 x 1 blocks of the matrix file are one `E` record.
The answer is 13/5, as in examples 1 and 2. `--check` evaluates both files at random
points, with fractions, and prints one line: "no difference".

The Python scripts need Python 3 and nothing else. The two `.wl` scripts need
Mathematica and are started in this folder, because they name `../../tools/SconeWrite.wl`
and the file that they write by paths relative to it.

**If the writer refuses the problem.** An error of use is, for example, a row that is
not affine in the unknowns, or the number 1/3 without the option `"Digits"`. The Python
scripts then stop with a message and exit status 1. In Mathematica `SconeWrite` prints
the message, returns `$Failed` and writes nothing, and the script goes on; a
`problem.cone` of an earlier run stays in the folder. The last line of each `.wl` script
therefore tests what `SconeWrite` returned and ends the kernel with exit status 1 unless
it is the name of the file. A job that writes the problem and then runs scone must test
that status, or it solves the old file.
