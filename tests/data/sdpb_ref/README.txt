Output folders written by SDPB, for the cases of tests/run.py on scone's output folder in SDPB's layout
(--outDir, --writeSolution; src/sdpb_out.hpp; the group "sdpb folder" at the end of tests/run.py).

SDPB 3.0.0-90-g72ad4d8b (a container image of the development branch, between the releases 3.0.0 and 3.1.0;
c_minus_By came with pull request 256).  Every folder is the output of
    pmp2sdp --precision=P --input=FILE --output=sdp --outputFormat=json|bin
    [mpirun -n N] sdpb --precision P -s sdp -o out -c ck <options>
with nothing deleted afterwards.  run.txt in each folder gives the file, its SHA-256, the precision, the number
of MPI processes, the options, the two commands and their exit statuses (paths relative to the folder in which
the runs were made).

What this copy leaves out of SDPB's folders.  The folders are as SDPB wrote them, except for the times: the
value of "Solver runtime" in out.txt is replaced by the letter T, and the values of total_time and iter_time
in iterations.json by 0.000.  run.txt is without its lines on the machine, the date and the duration of the
run.  No test reads any of these.  The lists SHA256SUMS.out inside the archives describe the files as they
are here.

The matrix files of this directory (the input of both solvers):
  tiny.json             hand-written: z = (z_0, z_1, z_2), objective (6, -4, 5), normalization (2, -4, 1); with
                        y = (z_0, z_2): maximise 1 + 4 y1 + 4 y2 subject to 3 - 5 y1 >= 0, the unit disc
                        [[1 + y1, y2], [y2, 1 - y1]] >= 0 and a 3 x 3 block with six different entries.
                        Exact: y = (3/5, 4/5), z = (3/5, 1/4, 4/5), optimum 33/5,
                        c - B.y = [0], [8/5, 4/5, 2/5], [14/5, 3/5, 11/5, -1/5, 8/5, 23/5],
                        multipliers 1/5, [[1, -2], [-2, 4]], 0.
  tiny_const.json       the same with two blocks that do not depend on the variables, first and third
  tiny_e1.json          the same problem with the normalization (1, 0, 0)
  tiny_scaled.json      the same with a prefactor, a DampedRational with a sample point, and sampleScalings:
                        sample scalings 3, 0.5 and 7
  tiny_basis.json       the same with bilinear bases and reduced scalings (they change SDPB's X and Y only)
  tiny_infeasible.json  an infeasible variant
  medium.json           48 blocks of the kinds that a bootstrap problem has, 13 unknowns, short decimal numbers:
                        3 linear rows, a block of constants, 39 unitarity discs, 5 larger blocks (3 x 3 and 5 x 5);
                        written by gen_medium.py (python3 gen_medium.py > medium.json)
  tiny_equality.json, tiny_padded.json, tiny_singular.json
                        the problem of tiny.json in the variables (y1, y2, z_2) with the normalization (3, 1, -5), each
                        with one constraint that has no interior: one more row, -3 + 5 y1 >= 0, which with the first row
                        is the equality y1 = 3/5 written as two opposite inequalities; the disc as a 3 x 3 block with a
                        row and a column of zeros; two blocks of constants more, [[1, 1], [1, 1]] and [0].  The optimum
                        is that of tiny.json, y = (3/5, 4/5), 33/5.  Written by gen_boundary.py (python3 gen_boundary.py DIR)

sdpb_small.tar.xz   SDPB's complete output folders for them, <label>/{run.txt, SHA256SUMS.out, out/...}:
  t_w1        tiny.json, 448 bits, gap 1e-15, --writeSolution=x,y,z,X,Y, one process
  t_strict    tiny.json, 768 bits, error thresholds 1e-150
  t_yz        tiny.json, --writeSolution y,z          t_def   no --writeSolution (x and y)
  c_empty     tiny.json, --writeSolution ""           t_maxit --maxIterations=3 (large numbers in every file)
  t_infeas    tiny_infeasible.json ("maxComplementarity exceeded")
  c_const     tiny_const.json      c_e1  tiny_e1.json      t_scaled  tiny_scaled.json
  m_loop      medium.json with the options that are usual in production runs: 448 bits, gap 1e-15, default
              error thresholds, 2 processes (hence c_minus_By.0 and iterations.0.json, which SDPB writes
              in the run with which it measures its blocks)
  m_strict    medium.json, 768 bits, error thresholds 1e-150       m_gap30   the same at gap 1e-30
  m_yz        medium.json, 448 bits, --writeSolution y,z
sdpb_boundary.tar.xz   SDPB on the three files with a constraint that has no interior (one process each):
  b_eq_loop, b_pad_loop, b_sing_loop        tiny_equality.json, tiny_padded.json, tiny_singular.json with the options
              of m_loop (448 bits, gap 1e-15, default error thresholds of 1e-30), --writeSolution=x,y,z,X,Y:
              "found primal-dual optimal solution" on all three; the complete output folders, as in sdpb_small.tar.xz
  b_eq_strict, b_pad_strict, b_sing_strict  the same files at 768 bits with error thresholds of 1e-150: SDPB ends the
              first and the third with an error (exit status 1 in run.txt; an empty out.txt; sdpb_error.txt holds the
              lines of its log: the Cholesky factorisation of a block "was not numerically HPD") and solves the second.
              Kept here: run.txt, out/out.txt and sdpb_error.txt

One more group of cases of tests/run.py compares scone with SDPB on three large matrix files.  Neither those
files nor SDPB's folders for them are part of this copy.  tests/run.py then skips these cases, says so in one
line of its summary, and runs every other case.

SHA256SUMS: the files of this directory.
