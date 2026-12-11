# Example 1: a problem written by hand

Four unknowns y1 ... y4. With the amplitude T = y1 + i y2, unitarity |1 + i T| <= 1
(record `U`); the disc |y3 + i y1| <= 1 (record `D`); the linear rows y2 <= 0.4 and
y3 >= 0 (records `L`); and the equality y4 = 2 y1 + y2 + y3 (record `E`). Maximise y4.
`problem.cone` has a comment before each record.

The answer is exactly 13/5 = 2.6, at y = (4/5, 2/5, 3/5, 13/5): on the first disc the
row y2 <= 0.4 limits y1 to 0.8 (because 0.8^2 + (0.4 - 1)^2 = 1), the second disc then
limits y3 to 0.6, and 2 (0.8) + 0.4 + 0.6 = 2.6.

    cd examples/01_toy
    ../../build/scone --cone problem.cone --out out --threads 2

Expected: the result "optimal to the requested tolerance, certified at high precision",
a bound just below 2.6 and an upper bound just above it, the last line `verdict:
optimal, certified`, and exit status 0. `expected_output.txt` is the
report of one run and `expected_out.txt` its file `out/out.txt`, both with every time
replaced by the letter T. On another machine the numbers at the level of rounding
differ: the residual columns of the two tables, `eta`, `|e|`, the last number of the
line `relative gap`, and the digits of the two bounds beyond the gap. `docs/OUTPUT.md`
explains the report line by line.
