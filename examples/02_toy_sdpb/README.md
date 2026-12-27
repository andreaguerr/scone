# Example 2: the same problem as an SDPB matrix file

`problem.json` is the problem of example 1 in the format that SDPB's `pmp2sdp` reads,
with constants for polynomials. Its variables are z = (z0, y1, y2, y3, y4); the
normalization (1, 0, 0, 0, 0) fixes z0 = 1 and the objective is y4. Every constraint is
a matrix that must be positive semidefinite: the `U` record is [[2 - y2, y1], [y1, y2]],
the `D` record is [[1 + y3, y1], [y1, 1 - y3]], a linear row is a 1 x 1 block, and the
equality, which SDPB cannot state, is the pair of opposite 1 x 1 blocks
2 y1 + y2 + y3 - y4 >= 0 and -(2 y1 + y2 + y3 - y4) >= 0. scone recognises such a pair
and reads it as the equality; its report says so.

The answer is 13/5 = 2.6, as in example 1.

    cd examples/02_toy_sdpb
    ../../build/scone --pmp problem.json --out out --threads 2

`out/y.txt` holds y1 ... y4: the variables of the file without the one that the
normalization fixes, as in SDPB's `y.txt`. `expected_output.txt` and `expected_out.txt`
are the report and the file `out/out.txt` of one run, with every time replaced by the
letter T.

`sdpb_out.txt` and `sdpb_y.txt` are what SDPB wrote for this file: its `out.txt`, without
the line of its run time, and its `y.txt`. They come from SDPB 3.0.0-90-g72ad4d8b, with
`pmp2sdp --precision=768` and `sdpb --precision 768 --dualityGapThreshold 1e-12`.
Its two objectives, 2.5999999999990 and 2.6000000000010, enclose 2.6 as scone's two
bounds do, and its y agrees with scone's to 1.4e-12.

For a script that reads SDPB's output folder, scone writes that folder:

    ../../build/scone --pmp problem.json --outDir out/sdpb --threads 2

`out/sdpb` then holds the files that SDPB writes for this file, under the same names
and with numbers in SDPB's notation: `out.txt`, `y.txt`, `x_0.txt` to `x_5.txt` (the
multiplier of each of the six blocks), `iterations.json` and
`c_minus_By/c_minus_By.json` (every block of the file at the solution).
`examples/run_all.sh` makes this run too and compares `out/sdpb/out.txt` with
`sdpb_out.txt`: the same lines, the same `terminateReason`, and the two objectives
equal to ten digits. `docs/SDPB.md` describes the folder file by file.
