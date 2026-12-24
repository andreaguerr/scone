# Example 0: the example of the paper

`example.cone` is the complete cone file that Appendix A of the paper (arXiv:2612.18881)
prints, byte for byte: five lines, two unknowns.

    scone-cone-problem 3
    n 2
    objective 0 0 1
    U 1 0 0 1
    L 1.5 0 -1

The first three lines are the header. The first names the format and its version, 3.
The second gives the number of unknowns, n = 2: the paper calls them alpha_1 and
alpha_2, and they are the two components of the vector y that the report and `y.txt`
give. The third is the objective, the quantity to maximise, b_0 + b_1 alpha_1 +
b_2 alpha_2, written as its numbers b_0 b_1 b_2, the constant b_0 first: here it is
alpha_2. Each further line is one constraint, a record, and its first letter names its
kind:

- `U 1 0 0 1`: unitarity. The record holds the complex row f = (1, i), as pairs "real
  part, imaginary part", and states |1 + i f.alpha| <= 1, where f.alpha = alpha_1 + i
  alpha_2 is the amplitude. So |1 + i (alpha_1 + i alpha_2)| <= 1, that is
  (1 - alpha_2)^2 + alpha_1^2 <= 1: the disc of radius 1 around the point (0, 1).
- `L 1.5 0 -1`: a linear inequality, constant first: 1.5 - alpha_2 >= 0.

The answer is exactly 3/2 = 1.5. On the disc alone alpha_2 could reach 2, at
alpha_1 = 0; the row stops it at 1.5, and every point (alpha_1, 1.5) with
alpha_1^2 <= 3/4 lies on the disc, so the optimum 1.5 is reached on a whole segment.
`docs/FORMAT.md` describes every kind of record.

The command of the paper, typed from the top folder of the package:

    cd examples/00_paper
    ../../build/scone --cone example.cone --out result

The run prints its report (`docs/OUTPUT.md` explains it line by line) and ends with the
line

    verdict: optimal, certified

and exit status 0: the solution satisfies every constraint of the file, and the upper
bound on the optimum is proved. Above it, the line `result:` says the same in words, and
the lines `bound: b.y` and `upper bound on the optimum` give a number just below 1.5 and
one just above it. Their relative gap, (upper bound - bound) / max(1, |upper bound| +
|bound|), is below 1e-12, the default of `--gap`.

The run makes the folder `result` and writes two files into it:

- `result/out.txt`: the seven lines of SDPB's `out.txt`. `terminateReason` is `"found
  primal-dual optimal solution"`; `primalObjective` is the upper bound and
  `dualObjective` the bound from below, the number of `bound: b.y`, so that the two
  enclose the optimum 1.5; then come their relative gap (`dualityGap`), two residuals and
  the time of the solve.
- `result/y.txt`: the solution. Its first line is `2 1`, two numbers in one column; then
  come alpha_1 and alpha_2, one on a line: a point that satisfies both constraints, with
  alpha_2 just below 1.5.

`expected_output.txt` is the report of one run and `expected_out.txt` its file
`result/out.txt`, both with every time replaced by the letter T. The command names no
`--threads`, so the run uses the number of threads that the environment variable
`OMP_NUM_THREADS` gives, or else every processor of the machine, and the second line of
the report says how many. On another machine that number differs, and so do the numbers
at the level of rounding: the residual columns of the two tables, `eta`, `|e|`, the last
number of the line `relative gap`, and the digits of the two bounds beyond the gap.
