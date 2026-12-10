# Changelog

## 0.1.0 (2026-12-05)

The first public version. What it contains:

- **The solver.** A primal-dual interior-point method for problems of the form
  "maximise b.y subject to c + A y in a product of small cones": discs (unitarity),
  linear rows, equalities, second-order cones, small real symmetric and complex
  Hermitian positive-semidefinite blocks, and coupled-channel unitarity.
- **Where the digits go.** One change of variables in high precision (768 bits by
  default), computed by exact integer products modulo primes or by Gram-Schmidt;
  iterations in double-double arithmetic; and a precision ladder for the last
  iterations (`docs/HOW_IT_WORKS.md`).
- **The verdict.** A run ends as solved, with exit status 0, only when the solution
  passes a check against the input file and a certificate of the upper bound, both at
  high precision. The report prints a bound from below and an upper bound, each rounded
  to the safe side. A problem whose constraints are proved to contradict each other
  ends as infeasible, with exit status 3 (`docs/CERTIFICATE.md`, `docs/OUTPUT.md`).
- **Files written at very different scales.** The change of variables by exact integer
  products is kept beyond scales 2^40 apart, up to a limit that each run measures on
  its own result (with a second, longer computation where the first does not reach),
  when no exact zero of the triangular factor was lost. A run that kept them and ends
  without a certificate is made a second time with the products kept within 2^40
  (`docs/HOW_IT_WORKS.md`, section 2; `docs/LIMITS.md`).
- **A solution far from the start.** Where a path from the generic start ends without
  a solved result after it has been inside the feasible set and advanced by steps of a
  few per cent for 25 iterations in a row, the generic start is made again with a
  starting slack of 1e6, 1e12, 1e18 (for problems whose solution lies far from the
  start: positivity conditions with several correlators sampled at given points,
  positivity bounds of high order). The first path is always followed to its end first,
  and a run in which no larger start is certified ends with what that path gives
  (`docs/HOW_IT_WORKS.md`, section 3).
- **Matrix files: a second attempt.** A run on a matrix file that ends without a
  certificate after its reader took blocks for bounding that leave directions of the
  unknowns unseen is made a second time by the program itself, with no block taken for
  bounding (`docs/SDPB.md`, "A second attempt on a matrix file").
- **Input.** The native format, version 2 (`docs/FORMAT.md`), and SDPB matrix files
  whose polynomials are constants (`docs/SDPB.md`).
- **Output.** A report (`docs/OUTPUT.md`); `out.txt` and `y.txt` in SDPB's layout
  (`--out`); and, for a matrix file, the output folder that SDPB writes, with
  `c_minus_By`, `iterations.json` and the files of `--writeSolution` (`--outDir`).
- **The command line.** `--help` and `--version`; several objectives over the same
  constraints in one run (`--objectives`); the check of a given solution without a
  solve (`--eval-y`); every value checked against its range before any work
  (`docs/OPTIONS.md`).
- **Tests.** `make check`: about a thousand small problems with known answers, and
  two self-tests that compare the two fast kernels of the iteration, bit for bit, with
  a reference (`docs/INSTALL.md`). `python3 tests/writers.py`: the cases of the two
  Python tools that write an input file (`docs/DEVELOPING.md`).
- **Examples.** Six problems with known answers, each solved at once (`examples/`).
- **Tools.** Two checkers of a solution that share no code with the solver,
  `tools/check_cone.py` and `tools/check_solution.py`. Three tools that write an input
  file in the native format: `tools/scone_write.py` from Python, `tools/SconeWrite.wl`
  from Mathematica, and `tools/pmp_to_cone.py` from an SDPB matrix file
  (`docs/WRITING.md`).
- **Known limits.** `docs/LIMITS.md`.
