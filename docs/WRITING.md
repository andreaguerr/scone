# Writing a problem for scone

scone solves the problem that its input file states. Its own input is the **native
format** of `docs/FORMAT.md`: three header lines, then one **record** for each
constraint, which begins with the letter of its kind. Three tools write such a file:
`tools/scone_write.py` from Python, `tools/SconeWrite.wl` from Mathematica, and
`tools/pmp_to_cone.py` from a **matrix file**, the JSON input of the solver SDPB.

## The smallest complete problem

One partial wave has the amplitude T = y1 + i y2; the real numbers y1 and y2 are the
**unknowns**, what scone solves for. Unitarity says |1 + i T| <= 1, and one linear row
says Im T <= 2/5. Maximise Re T. The answer is 4/5 exactly: with y2 = 2/5, unitarity
leaves y1^2 <= 1 - (3/5)^2. In Python (`examples/06_write_your_own/write_problem.py`):

    from scone_write import Problem          # with the folder tools/ on sys.path
    p = Problem(2)                           # two unknowns, y1 and y2
    p.objective([1, 0])                      # maximise y1
    p.comment("One partial wave with the amplitude T = y1 + i y2: unitarity, |1 + i T| <= 1.")
    p.unitarity([1, (0, 1)])                 # the row g of T = g.y: g = (1, i)
    p.comment("The imaginary part of T is at most 2/5: 0.4 - y2 >= 0.")
    p.linear_inequality("0.4", [0, -1])      # the constant, then the row
    p.write("problem.cone")

In Mathematica (`write_problem.wl`, in the same folder):

    Get["../../tools/SconeWrite.wl"];
    result = SconeWrite["problem.cone",
      {y1, y2},                              (* two unknowns *)
      y1,                                    (* maximise y1 *)
      {SconeComment["One partial wave with the amplitude T = y1 + i y2: unitarity, |1 + i T| <= 1."],
       SconeUnitarity[y1 + I y2],
       SconeComment["The imaginary part of T is at most 2/5: 0.4 - y2 >= 0."],
       SconeLinear[2/5 - y2]}];
    If[result =!= "problem.cone", Exit[1]]   (* SconeWrite returns the name of the file; after an error of use, $Failed *)

Both write the same file, byte for byte:

    scone-cone-problem 3
    n 2
    objective 0 1 0
    # One partial wave with the amplitude T = y1 + i y2: unitarity, |1 + i T| <= 1.
    U 1 0 0 1
    # The imaginary part of T is at most 2/5: 0.4 - y2 >= 0.
    L 0.4 0 -1

Line 3 is the objective, its constant first: 0 + 1 y1 + 0 y2. The command
`build/scone --cone examples/06_write_your_own/problem.cone` certifies the answer: the
report says "optimal to the requested tolerance, certified at high precision",
with two bounds that enclose 4/5,

    bound: b.y                         = 7.99999999999...e-01
    upper bound on the optimum         = 8.00000000000...e-01

and its last line is `verdict: optimal, certified`, with exit status 0.

## One line for each kind of record

`each_record.py` and `each_record.wl` write one problem with a record of each of the
eight kinds, `each_record.cone`. Its maximum is 28/5 exactly, and scone certifies it. In
Python a row is a list with one number for each unknown or a dictionary that names those
that are not zero, a pair is a complex number or, in a matrix, an entry (constant, row),
and `half` is `Fraction(1, 2)`.

| record | the constraint | Python | Mathematica |
|---|---|---|---|
| `U` | `\|1 + i (y1 + i y2)\| <= 1` | `p.unitarity({"y1": 1, "y2": (0, 1)})` | `SconeUnitarity[y1 + I y2]` |
| `L` | `0.4 - y2 >= 0` | `p.linear_inequality(Fraction(2, 5), {"y2": -1})` | `SconeLinear[2/5 - y2]` |
| `D` | `\|y3 + i y1\| <= 1` | `p.disc(1, 0, {"y3": 1, "y1": (0, 1)})` | `SconeDisc[1, y3 + I y1]` |
| `E` | `2 y1 + y2 + y3 - y4 = 0` | `p.linear_equality(0, {"y1": 2, "y2": 1, "y3": 1, "y4": -1})` | `SconeEquality[2 y1 + y2 + y3 - y4]` |
| `Q` | `1 - y5 >= \|y5 + i y6\|` | `p.second_order_cone(1, {"y5": -1}, 0, {"y5": 1, "y6": (0, 1)})` | `SconeCone[1 - y5, y5 + I y6]` |
| `P 2` | `[[1, y7], [y7, 1]]` is positive semidefinite | `p.symmetric_matrix([[1, (0, {"y7": 1})], [(0, {"y7": 1}), 1]])` | `SconeSymmetric[{{1, y7}, {y7, 1}}]` |
| `H 2` | `[[1, conj w], [w, 1]]`, w = y8 + i y9, is positive semidefinite | `p.hermitian_matrix([[1], [(0, {"y8": 1, "y9": (0, 1)}), 1]])` | `SconeHermitian[{{1}, {y8 + I y9, 1}}]` |
| `C 2` | `[[1/2, y10], [y10, 1/2]]` has singular values at most 1 | `p.coupled_channels([[half, (0, {"y10": 1})], [(0, {"y10": 1}), half]])` | `SconeCoupled[{{1/2, y10}, {y10, 1/2}}]` |

**When a tool refuses**, its message names the item: `the 2nd record (linear inequality):
the row p has 3 numbers, and the problem has 2 unknowns`. It writes nothing, and a file
of the same name that an earlier run wrote stays as it was: a job must test that the
tool wrote the file before it starts scone. From Python, the writer and the converter
end with exit status 1. In Mathematica `SconeWrite` returns `$Failed` and the script
goes on: test what it returns, as the last line of the script above does.

## From an SDPB matrix file

The converter writes the problem of a matrix file in the native format. Each constraint
of a matrix file is a **block**, a matrix that must be positive semidefinite. The
converter is promised only for matrix files that `scone --pmp` itself reads.

    python3 tools/pmp_to_cone.py examples/02_toy_sdpb/problem.json toy.cone --check

`toy.cone` then holds the five records of `examples/01_toy/problem.cone`, number for
number; `--check` compares both files at random points, with fractions. Which record a
block becomes is decided exactly, on the decimal numbers of the file; `--help` states
each test. A 2k x 2k block that is not written as `U`, `D` or `C k` becomes `H k` only
if it is the real form [[A, -B], [B, A]] of a Hermitian matrix A + i B: symmetric, with
equal diagonal quarters and an antisymmetric lower left quarter B, number by number.

- **Several objectives.** A matrix file has variables z_0, ..., z_N; the normalization of
  example 2 fixes z_0 = 1. A list for `--objectives` begins with the line
  `scone-matrix-objectives 1` for the matrix file and `scone-objectives 3` for `toy.cone`
  (`docs/FORMAT.md`, "Two more files that scone reads"). "Maximise z_4" is the line
  `0 0 0 0 1` in both: for the matrix file the numbers of z_0, ..., z_4; for `toy.cone` the
  constant, which is the number of the fixed z_0, and then the four unknowns. scone refuses
  a list of the one kind given with a problem file of the other kind, at its line 1, with
  exit status 1. `--objectives IN OUT` converts IN.
- **A row far from the others.** For the largest y1 + y2 on the unit disc with the row
  2.5e155 - 1e155 y1 >= 0, scone certifies sqrt 2 from both files. Without the weights of
  the rows (`--row-weights off`) it refuses the converted file ("... in comparable units")
  and certifies the matrix file; with `--metric unitarity` it certifies both.
- **Both inputs.** Of the nineteen small matrix files of the package, twelve are
  certified from both with intervals that agree; one is certified from the converted
  file only; one is proved from both to have no solution; five are solved from neither
  at the default precision: with `--prec 900` the five converted files are certified,
  and so are the five matrix files. On some machines (Apple's arm64 builds among them)
  the run on the matrix file `tiny_singular.json` ends on a slack that is exactly zero,
  which no precision decides, and that file is then certified from its converted file
  only; `tests/writers.py` accepts either end for that one file.

## Three mistakes that cost digits

Every number is written with the digits that it is given with: 3/8 is written `0.375`. A
number whose decimal expansion does not end, `Fraction(1, 3)` in Python or `Sqrt[2]` in
Mathematica, is an error of use until the digits are given: `Problem(n, digits=60)`,
`"Digits" -> 60`. scone then certifies the file as it stands (`docs/FORMAT.md`, "Numbers
written with few digits"). Example: a polynomial of degree 20 with |f(x)| <= 1 at
x = 0, 1/20, ..., 1, whose leading coefficient is maximised. The answer,
40^20 / 20! = 4.5193420e13, is certified from rows of fractions.

1. **Rows computed in machine numbers**, the 16 digits of a Python float. The same rows
   as floats, `(k / 20) ** j`, are certified near 4.525e13, about one part in a thousand
   above the answer; the fourth digit depends on the machine, whose powers can differ in
   their last binary place. The one warning is a line of the writer, `scone_write: 882 of
   the numbers given were machine numbers ...`; `Problem(n, machine_numbers=False)`
   refuses them.
2. **Numbers printed with fewer digits than they were computed with.** The exact rows
   written with `digits=17` are certified at 4.5197e13, and with `digits=8` at 3.48e11.
   `str(x)` of an mpmath number prints as many digits as `mp.dps` is when it prints: 15
   at most after a block `with mp.workdps(50):` in which the number was computed. Hand
   the writer the number itself. If you give `digits`, give the number of digits that
   the numbers were computed with: 50 here, where `mp.dps + 5` is 20.
3. **An equality written as two rows that were rounded apart.** On the unit disc with
   y2 = y1 / 3 the largest y1 is 3 / sqrt 10 = 0.9487, and `E 0 1 -3` gives it. The rows
   `L 0 0.33333333 -1` and `L 0 -1 3` leave a thin wedge with its apex at the origin,
   in which the largest y1 is 0, and scone certifies that. Write an `E` record.

Not tried: `tools/SconeWrite.wl` was run with Mathematica 14.3 on Linux only. SDPB was
not run in the tests of these tools: that a converted file is the problem that SDPB
solves from the matrix file rests on scone's own reading of matrix files (`docs/SDPB.md`,
"The comparison that this page rests on").
