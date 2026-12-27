A matrix file for tests/writers.py, the cases of the tools that write the native format.

normalized_block.json
    A problem with polynomial constraints, sampled: 5 variables, 39 blocks (26 of size 1, 13 of size 2), numbers
    of 80 digits.  Its normalization, (49.69, -26.2, -42.33, -30.6, -22.65), is not a unit vector: it is a
    contraction v^T M v of the 2 x 2 block M that stands as block 12, with v = (0.4, 1.1).  With the
    normalization imposed, the three entries of that block therefore depend on two rows only, and they do so to
    the last digit that was written and not exactly.  The optimum is -17/16, by the construction of the problem.
    scone --pmp certifies the file.  It takes block 12 for a bound on the unknowns: with --metric unitarity the
    first run ends without a certificate, at a point whose objective is the optimum, and the second attempt, in
    which no block is taken for bounding, certifies the file.  The file that tools/pmp_to_cone.py writes from it,
    26 linear rows and 13 matrices P 2 after the normalization as an equality, is certified at -17/16.
