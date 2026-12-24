# Examples

Seven small problems. Each folder holds the input, a README with the problem and its
answer, the exact command, and the output of one run.

| folder | problem | input | answer |
|---|---|---|---|
| `00_paper` | the example of the paper (its Appendix A), five lines: two unknowns, unitarity and a linear row | native (`--cone`) | 3/2, exactly |
| `01_toy` | four unknowns, written by hand: unitarity, a disc, two linear rows, an equality | native | 13/5, exactly |
| `02_toy_sdpb` | the same problem | SDPB matrix file (`--pmp`) | 13/5 |
| `03_two_particles_2d` | a two-particle S-matrix bootstrap problem in two dimensions (arXiv:1905.06905), 45 unknowns | native | 4.8391906773 |
| `04_two_particles_2d_sdpb` | the same problem | SDPB matrix file | 4.8391906773 |
| `05_cancelling_basis` | a polynomial of degree 50 in powers of x, a basis that cancels to 35 digits | native | 100^50 / 50!, exactly |
| `06_write_your_own` | one partial wave: unitarity and a linear row, written from Python and from Mathematica (`docs/WRITING.md`) | native | 4/5, exactly |

Each ends at once. The folders of the two matrix files also hold what SDPB wrote for
them, its `out.txt` and its `y.txt`, to compare.

    examples/run_all.sh

runs the seven (after `make`, from the top folder; two threads) and compares, for each
of the six from `01_toy` on, the two numbers of `out/out.txt` with the answer:
`dualObjective`, the bound that scone found, and `primalObjective`, its upper bound on
the optimum, must both lie within 1e-9 of the answer, relative to its size. scone itself is asked for a relative gap of 1e-12
between the two (its default), so three digits are left for the differences between
machines. The example of the paper runs with the command line that the paper prints,
`scone --cone example.cone --out result`, in the folder `out` of the example, so that
its two files are `out/result/out.txt` and `out/result/y.txt`. It passes when the run
ends with exit status 0 and the line `verdict: optimal, certified`, and its two numbers
enclose the answer, 1.5, with a relative gap of at most 1e-12.

The script then runs the two matrix files once more with `--outDir out/sdpb`. That
option writes the output folder that SDPB writes for a matrix file, with the same file
names and the same notation of numbers: `out.txt`, `y.txt`, one `x_<j>.txt` for each
block, `iterations.json` and `c_minus_By/c_minus_By.json`. (SDPB started with several
MPI processes leaves two more, `c_minus_By.0/` and `iterations.0.json`, from the short
run in which it measures its blocks before it distributes them; scone has no such run
and writes neither.) The script compares `out/sdpb/out.txt` with `sdpb_out.txt`, the
`out.txt` that SDPB itself wrote for the file: the same six lines in the same order
(the stored file is without the seventh, the run time), the same words in
`terminateReason`, and `primalObjective` and `dualObjective` equal to 1e-10, relative
to their size. Both solvers were asked for a relative gap of 1e-12, and the two
objectives of each enclose the optimum, so the objectives of the one can differ from
those of the other by a few times 1e-12 and no more: ten digits is what the two files
can share. On `02_toy_sdpb` they differ by 9e-13 and 9e-13, on
`04_two_particles_2d_sdpb` by 1.2e-12 and 5e-12.


The script prints one line per check, nine in all, and ends with exit status 0 if
all nine pass.

In every folder `expected_output.txt` is the report that one run printed on its standard
output, and `expected_out.txt` the file `out/out.txt` of that run (`result/out.txt` for
the example of the paper, run with its README's command). Every time in them is
replaced by the letter T: times differ from run to run, and how long scone takes is
measured in the paper (arXiv:2612.18881), not here.
