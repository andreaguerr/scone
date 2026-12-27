The files of the cases "larger starts" of tests/run.py (src/main.cpp, "THE LARGER STARTS").

far_solution.cone
    A problem whose solution lies far from where the generic start begins, in a feasible set that nothing bounds:
    50 variables, one equality (the normalization n.z = 1), 1508 linear records and 781 records P 2; the reader
    eliminates one variable and drops 44 records that do not depend on the others, which leaves 49 unknowns and
    3777 rows.  In the solver's variables the solution has unknowns of the size 5e8, the generic start of the
    size 1.
    It is a cut of the mixed-correlator problem among the public test inputs of SDPB (the problem with two
    correlators of docs/LIMITS.md): its 45 polynomial blocks with the first 10 of the 55 components of each of
    its five groups of variables, sampled at a list of points on which the feasible set of the cut is still
    unbounded, with the normalization of that input.  The objective is not that of the input: it is a + theta w,
    with a the objective of the input, w the sum of the traces of all records of the file, and theta just below
    the value from which on the objective grows without bound along the unbounded directions (theta is in the
    comment line of the file).  With the objective a itself the file is solved from the centring.
    The optimum lies between -1.062654827779668 and -1.062654827779412 (two certified runs that do not use the
    larger starts: one start with the starting slack 1e12, and a centring that is allowed 2000 iterations).
    The default run certifies it from the direct start, in about 50 iterations.  What a run with --direct off does on it, for
    which it is here: the centring does not arrive within its 200 iterations; the path from the generic
    start comes inside the feasible set far from the central path and advances by steps of a few per cent.
    That path uses the 200 iterations of the entry in double-double without arriving.  With the default ladder
    the entry at 192 bits goes on and arrives, after nearly as many iterations again: the run is then the run
    that it was before the larger starts, and nothing of them is printed.  With --work dd the path ends there
    without a result; the program has recorded on it the sign of a solution far from the start (25 iterations
    in a row of that kind, here from about the 90th on), so the generic start is made again with the starting
    slack 1e6, and that start arrives in fewer than 100 iterations, in double-double.  (A run under the developer setting SCONE_ONE_ATTEMPT=1 makes no
    larger start: with --work dd it ends with exit status 1.)

objective_without_optimum.txt
    The objective line of the same file (line 3, its constant first) with theta larger by one part in 1e9, written with
    60 digits: with it the objective grows without bound, and no start can arrive.
