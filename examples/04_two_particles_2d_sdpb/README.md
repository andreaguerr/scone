# Example 4: the same bootstrap problem as an SDPB matrix file

`problem.json` states the problem of example 3 in SDPB's input format. SDPB has no
equality constraint, so the five conditions at the threshold were solved for five of
the unknowns before the file was written: 40 unknowns are left, and the file has 41
variables, the first of which the normalization fixes to 1. Each `U` record became a
2 x 2 block [[2 - Im T, Re T], [Re T, Im T]], each `C 2` record a real 4 x 4 block
[[1 + Re S, Im S], [Im S, 1 - Re S]], and the `P` records are blocks as they stand:
48 blocks in all. The program that wrote `problem.cone` wrote this file too, from the
same numbers; `docs/SDPB.md`, "From a matrix file to the native format", has the rules
for the other direction.

The optimum is that of example 3, 4.8391906773.

    cd examples/04_two_particles_2d_sdpb
    ../../build/scone --pmp problem.json --out out --threads 2

`expected_output.txt` and `expected_out.txt` are the report and the file `out/out.txt`
of one run, with every time replaced by the letter T.

The same file is an input for SDPB (`pmp2sdp`, then `sdpb`); `docs/SDPB.md` puts the
two command lines side by side. `sdpb_out.txt` and `sdpb_y.txt` are what SDPB wrote for
it: its `out.txt`, without the line of its run time, and its `y.txt`, from SDPB
3.0.0-90-g72ad4d8b with `pmp2sdp --precision=768` and
`sdpb --precision 768 --dualityGapThreshold 1e-12`. Its two objectives are
4.83919067727910 and 4.83919067728647. Its y agrees with scone's to 4e-5 on components
of size up to 512: the objective fixes y less sharply than it fixes the bound
(`docs/SDPB.md`, "The solution y").

For a script that reads SDPB's output folder, scone writes that folder:

    ../../build/scone --pmp problem.json --outDir out/sdpb --threads 2

`out/sdpb` then holds the files that SDPB writes for this file, under the same names
and with numbers in SDPB's notation: `out.txt`, `y.txt`, `x_0.txt` to `x_47.txt` (the
multiplier of each of the 48 blocks), `iterations.json` and
`c_minus_By/c_minus_By.json` (every block of the file at the solution).
`examples/run_all.sh` makes this run too and compares `out/sdpb/out.txt` with
`sdpb_out.txt`: the same lines, the same `terminateReason`, and the two objectives
equal to ten digits.
