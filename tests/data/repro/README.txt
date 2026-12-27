Files on which a build of scone once printed a bound that the file does not have, or a sentence that is not
true.  tests/run.py runs them (the group "bounds at the border of the readers") and compares the two numbers
that every report prints, exactly, with the optimum of the file, which is known without the solver.

What the files have in common is a number that the solver knows to far fewer digits than --prec holds.

zerorow_K230.cone, zerorow_Q_K230.cone, zerorow_farblock_K230.cone, zerorow_fuzz_b4_0015.cone
    A coefficient of a matrix block or of a cone record is what an equality leaves of two terms of 1e230; the
    reader takes it for zero on the bound of that computation.  The optimum is sqrt(1.000001), 1.000001,
    sqrt(1.000001) and 8.001.  The files *_y_feasible.txt and zerorow_fuzz_b4_0015_y.txt are points that
    satisfy every constraint, with objectives 1.0000004, 1.0000008, 1.0000004 and 8.00099999999995:
    scone --cone FILE --eval-y POINT --prec 2048 shows it.  partrow_K230.cone is the first file with one more
    coefficient in the same entry.
lb*.cone, lowbound_K747.cone, active_block_lam.cone
    The objective is K (a y1 + b y2) + ... next to the equality a y1 + b y2 = 0, with K up to 1e300 or 2^747,
    and one more equality holds a number at 1e20100 or 1e25000, which makes the reader eliminate in rounded
    numbers (lb13_M300_s7_nofar.cone is without that number).  Optimum 2 for the files lb*, 2.99999957 for
    the other two.
eqfar0033_k15_o100_J100_c100.cone, eqfar0112_k134_o230_J100_c100.cone, eqfar0082_k50_o230_J100_c0.cone
    Random problems of the same kind, built from a pair of exact solutions.  Optimum 74, -1687/5 and
    1e30 + 91.
norm0013_K80_J100.json, norm0110_K0_J225.json, norm_infeasible_K240.json, norm_flat_K240.json,
norm_dropped_K240_S245.json, norm_two_K240.json
    Matrix files (--pmp) whose normalisation is not a unit vector.  Every one has a feasible point, and every
    block depends on its variables, by 1e-240 in some.  The objective of norm0013_K80_J100.json is -5 times
    its normalisation, so it is -5 at every point; norm0110_K0_J225.json has the optimum -577.
third.cone, twothirds.cone
    Maximise y with 1 - 3 y >= 0 and with 2 - 3 y >= 0: the optimum is 1/3 and 2/3, and the last digit of a
    printed bound must be rounded to its safe side.
flat_scales.cone
    An objective that is zero for every y, over linear rows written from 1e-126 to 1e129.  Every feasible
    point is optimal, with the value 0, at any --prec at which the file is read.
bounding_seed1_K6.json, bounding_seed6_K6.json
    Matrix files (--pmp) of the kind of the mixed-correlator problem of the conformal bootstrap, for the group
    "second attempt" of tests/run.py: a polynomial problem with 5 unknowns and three blocks (one 2 x 2 of degree 2,
    two 1 x 1 of degrees 3 and 2) with small decimal coefficients, sampled at the 7 Chebyshev points of K = 6
    on the half line x >= 0 (x = 3 (1 + t) / (1 - t); the points inf, 41.78, 9, 3, 1, 0.2154, 0), every block
    divided by its largest number and written with 80 significant digits: 21 blocks, the 2 x 2 block at blocks
    0 to 6, the two 1 x 1 blocks at blocks 7 to 13 and 14 to 20.  The normalisation is a quadratic form of the
    2 x 2 block at x = 0 (block 6), v^T M v with v = (2/5, 11/10), so the three entries of block 6 depend on two
    rows only, up to the rounding of the 80th digit, and whether the reader takes that block for bounding (for
    a block that bounds the unknowns, as a unitarity disc does) is decided by the sign of what the rounding
    left: it does in the first file and not in the second, which is the same construction with other random
    numbers.  The block sees 2 of the 4 directions and bounds nothing.  A run that relies on it ends without a
    certificate at any --prec from 522 bits on (tried up to 2048), and is certified below that; the second file
    is always certified.  For the first file the program now makes a second attempt, in which no block is
    taken for bounding, and that one is certified.
    The optimum of both is -17/16, to the rounding of the 80th digit.  The proof, from the numbers of a file
    alone, in fractions: (1) objective + 17/16 normalization = -(c1 u^T M_3 u + c2 M_11 + c3 M_20) as vectors
    over the five variables, to 1e-80 of their size, with M_j the coefficients of block j, u = (-3, 2) and
    (c1, c2, c3) = (4402, 91.5, 84) for the first file, u = (-3, 3) and (600, 45, 5) for the second; the three
    terms are not negative where the blocks are positive semidefinite, so no point with normalization . z = 1
    that satisfies the blocks has an objective above -17/16; (2) the point z = (0, -20/977, 0, 0, -20/977),
    for the second file (25/1557, 25/1557, -50/519, 25/1557, 125/1557), has normalization . z = 1 and
    objective . z = -17/16 exactly, and satisfies every block (block 11 with the value zero, to 1e-82).
bounding_two_blocks_K12.json
    A matrix file of the same kind with 4 unknowns and two blocks (one 2 x 2 of degree 2, one 1 x 1 of degree 3),
    sampled at the 13 Chebyshev points of K = 12: 26 blocks, the 2 x 2 block at blocks 0 to 12.  The normalisation
    is again a quadratic form of the 2 x 2 block at x = 0 (block 12), which the reader takes for bounding and
    which bounds nothing; here the same block at x = infinity (block 0) is a bounding block in fact, and the four
    rows of the two together see all three directions.  No direction is unseen, so the second attempt of the
    program is not made, and the run ends without a certificate at the default --prec (it is certified at 512
    bits, where block 12 is not taken for bounding, and with no block taken for bounding).  The optimum is -17/16.

direct_list_constant_first.cone, direct_list_constant_first.txt, direct_groups_behind.cone
    Two files on which the direct start fails and the run of --direct off behind it must arrive (random boxes, some at scales
    far apart).  The first, with its list of objectives and --row-weights off: the first objective is constant and its
    direct start fails, and the objective after it needs the run behind it.  The second, 34 unknowns of which 30 are bounded
    alone: its change of variables is made by Gram-Schmidt and has no groups of unknowns, and the run behind the direct start
    may not use them either.  Both must end certified by default and with --direct off.

none_multipliers_that_cancel.cone
    A file without a solution, by a margin of 1e-2: 32 unknowns, linear records and records P 2, some with rows down to 1e-8 of
    their constants.  The multipliers of the path grow in a direction in which their parts of A^T x cancel, and prove it after
    about ten iterations.  Where each multiplier goes as far as it can by itself (Ipm::own_steps), whatever that leaves of
    A^T x + b, the cancelling is undone, and the run ends with exit status 1.
none_long_feasible_set.cone, path_long_feasible_set.cone
    Random problems whose feasible set is long in a few directions (discs, linear records and records P 2 in 4 and in 7 unknowns).
    To the first a row was added that asks for more than its optimum: no point satisfies it, and the multipliers of the path show it
    after about 17 iterations.  The second is certified after about 20.  A rule for the steps far from the path that lets the
    slacks too go each as far as it can takes 111 iterations for the first, without a proof, and 40 for the second.
path_y_on_its_way.cone, path_constant_objective.cone
    Two random problems about the end of a path.  In the first, with --work mp192/dd, the last iterates have the gap that is asked
    while c + A y lies outside the cone by a little, and by less from one to the next: the path has to go on until it is inside.
    In the second the objective is zero, so every iterate has the gap, and the path may not wait for y at a large mu.
path_without_interior.cone
    A random problem whose feasible set has no interior (discs and records P, 21 unknowns and two equalities).  No version certifies it.  The path comes as near as
    its digits allow, and then the multipliers are lost: rho goes from 1e-15 to 1e30.  A path that goes on from there makes 40 more
    iterations, each at hundreds of times the usual price in the entry mp192/dd.
path_rho_from_rounding.cone, path_scales_far_apart.cone
    Two random problems of 5 and 10 unknowns, with coefficients from 1e-64 to 1e19 and from 1e-65 to 1e60, for --work double.  rho, the
    bound on what the multipliers miss of their equation, is below 1 at one iterate or more and then stands above 1e9, by rounding
    alone, while x.s and A^T x + b go on falling as they should.  That is no loss of the multipliers: where the path is ended at such
    iterates, the first file needs a second attempt, and the second has no certificate.
