# Example 5: a basis that nearly cancels

A polynomial of degree 50, f(x) = y1 + y2 x + ... + y51 x^50, must satisfy |f(x)| <= 1
at the 51 points x = 0, 0.02, 0.04, ..., 1 (two records `L` for each point). Maximise
its leading coefficient y51.

The answer is exactly 100^50 / 50! = 3.287949416633158...e+35. By Lagrange's formula
the leading coefficient of f is the sum over the points x_k of f(x_k) divided by the
product of the differences x_k - x_j; these products alternate in sign from one point
to the next, so the sum is largest when f(x_k) alternates between +1 and -1.

It is not a bootstrap problem. It is here because its unknowns are coefficients in a
basis whose functions nearly cancel, as those of a bootstrap ansatz do: the powers of x
on the interval from 0 to 1. The report says how much:

    cancellation depth of the basis ~ 2^116 (1e35)

That is more than the 32 digits in which the iterations run, and they run all the same,
because the change of variables was made at 768 bits.

    cd examples/05_cancelling_basis
    ../../build/scone --cone problem.cone --out out --threads 2

`expected_output.txt` and `expected_out.txt` are the report and the file `out/out.txt`
of one run, with every time replaced by the letter T. Two things to try:

- `--work double`: the iterations run in machine numbers of 16 digits, and still
  enclose the optimum to about ten digits. The line `result:` of the report then says
  "NOT solved to the requested tolerance: the certificate holds", with exit status 1,
  because the gap of 1e-12 that is asked by default is not reached.
- `--prec 192`: the data are held with too few bits for this cancellation, and the
  change of variables stops with the message that an unknown is linearly dependent on
  the previous ones. `--prec 256` is enough.

`make_problem.py` wrote `problem.cone`, and writes the same problem for another degree:
`python3 make_problem.py 20 > small.cone`.
