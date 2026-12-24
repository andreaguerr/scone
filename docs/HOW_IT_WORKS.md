# How scone works

scone is a primal-dual interior-point method for a problem with a few hundred unknowns
and thousands of small constraints. What sets it apart is where it spends its digits:
several hundred bits once, to change variables; about 32 digits in the iterations; and
several hundred bits again at the end, to check the answer. A run goes through four
stages, in this order:

1. it reads the file and turns every constraint into a small matrix (section 1);
2. it changes variables, once, at high precision (section 2);
3. it iterates in double-double arithmetic, with more digits only where they run out
   (sections 3 to 5);
4. it certifies the result at high precision (section 6).

This page describes them in that order and then follows one small example through all
four. *High precision* means `--prec` bits, 768 by default (231 decimal digits).
*Double-double* is the arithmetic in which one number is held as the sum of two machine
numbers, about 32 decimal digits. The paper (arXiv:2612.18881) has the derivations and the
measurements; this page gives no times.

## 1. Reading: every constraint is a small matrix

For the solver every record of the input is a small real symmetric matrix that depends
on a few rows a.y of the unknowns y and must be positive semidefinite. Below, S is the
complex number that a disc bounds: 1 + i g.y for `U`, s_0 + s.y for `D`, with radius r
(1 for `U`).

| record | matrix | size |
|---|---|---|
| `U`, `D` | [[r + Re S, Im S], [Im S, r - Re S]] | 2 x 2 |
| `Q` | [[t + Re z, Im z], [Im z, t - Re z]] | 2 x 2 |
| `L` | the row itself | 1 x 1 |
| `P d` | the matrix itself | d x d |
| `H d` | [[Re M, -Im M], [Im M, Re M]] | 2d x 2d |
| `C k` | 1 + [[Re S, Im S], [Im S, -Re S]], with S the k x k matrix of the record | 2k x 2k |

As S is symmetric, the matrix of `C` has the eigenvalues 1 + s and 1 - s for every
singular value s of S: it is positive semidefinite exactly when no s exceeds 1.

Unitarity, `U`, is 2 Im T >= |T|^2 for the amplitude T = g.y, that is (2 - u) u >= w^2
with u = Im T and w = Re T: a rotated second-order cone in three dimensions. It is
carried in the coordinates (2 - u, w, u), in which a small slack is a small number, and
rescaled so that u and w are of order one whatever the size of the amplitude. A partial
wave of high spin near threshold can be as small as 1e-170 and keeps all of its digits.

The numbers of the file are decimal strings, that is exact fractions, and what the
reader decides before the solve it decides on those fractions: it eliminates the
equalities, reads two opposite inequalities as the equality they state, drops a record
that says nothing about y, and ends the run with exit status 3 where the file
contradicts itself. Fractions are computed only where they are needed: an ordinary
record is settled at no cost by a first look at the rounded numbers, each with a bound
on its error. The head of the report names every such step with its lines
(`docs/FORMAT.md`; `docs/LIMITS.md`, "What the reader does to the file"). The solver
then works on rounded numbers at `--prec` bits, and the reader hands on, for every
number that it has touched, a bound on what the rounded number can differ from the
number of the file. The certificate (section 6) counts these bounds.

## 2. One change of variables, at high precision

Write the rows of all constraints as a matrix A, with one column for each unknown. In
the basis of a bootstrap ansatz these columns nearly cancel, and this cancellation is
what calls for hundreds of digits. The report prints its size as the "cancellation
depth of the basis": 2^116 means that the columns cancel to 116 bits, 35 digits.

scone replaces the unknowns y by new ones, R y, with R a triangular matrix chosen so
that the rows in the new variables, A R^-1, have orthonormal columns. In the new
variables nothing cancels, and the iterations can run in double-double. The change is
made once, at a precision above the cancellation depth, and undone once, when y is
written. The option `--ortho` chooses between two ways to compute it.

*By exact integer products* (`--ortho fast`). Every number is written as an integer
times a power of two. A product of two integer matrices is computed without any
rounding from its remainders modulo a few dozen primes just below 2^24: modulo one
prime the product is an ordinary matrix product in machine numbers. Every remainder
is kept below 2^23 in absolute value, so a product of two is below 2^46, and the sum
is reduced again after every 128 such products: every sum is an integer below 2^53,
hence exact. The integers are then put together again from their remainders. The routine finds R^-1 in two steps. It first
takes 2n + 64 random combinations of the rows (n is the number of unknowns) and
orthogonalises those, which gives an approximate R^-1; the random numbers come from a
fixed seed, so every run does the same. It then corrects that result once against the
rows themselves. Last it forms the new rows, A R^-1, row by row: each is the product of
the row of the file with the R^-1 that is kept, to 2^-261 of its size. Before anything
is used the routine checks its own result; if a check fails, or the problem is outside
its range, it says so and the second way takes over. Because it is integer arithmetic,
the result is the same on every machine, with every compiler and on any number of
threads.

*By modified Gram-Schmidt* at `--prec` bits (`--ortho gs`), column by column in
multiple-precision arithmetic. It is the slower way. It also decides whether the
unknowns are independent: when what is left of a column, once the previous ones are
taken out of it, is less than 2^-(prec - 100) of the column, the run stops and names
the unknown. This is why `--prec` must exceed the cancellation depth by 100 bits.

With `--ortho auto`, the default, the first way is used when three things hold. The
inner product that defines "orthonormal" is over all rows. The `--gap` asked is not
below 3e-67, which is the 2^-261 of the exact products with 40 bits to spare. And the
constraints of the file are written at scales that the exact products can carry. Up to
2^40 between the scales of the file they always can. Beyond that scone looks at the
result that it has computed, in a run with the default rule of the gap, a `--gap` of
1e-30 or larger, no `--eval-y`, and input files that can be read a second time (see "A
second attempt" below), on any file but a matrix file with blocks of both kinds read
under `--metric all` (below), whose exact products are kept within 2^40 only: it checks
that the entries of R^-1 that the zeros of the rows show to be zero in exact arithmetic
came out zero, and then measures, with one product of the new rows with themselves in
double-double, how far their columns are from orthonormal. The measure gives the limit
of this run (2^66 to 2^68 in the runs seen). A file whose scales lie within that limit
keeps the exact products. A file beyond it is read a second time, and the exact products
are computed again with 120 bits after the binary point of R^-1 in the place of 72,
checked and measured again (a limit near 2^91 in the runs seen), and kept if that limit
holds the scales. A scale that the whole file shows, a file written as a whole at 1e155,
is compared with 2^40 in every case. Where the rows have weights ("A weight for each
row", below), all this is about the scales that the weights leave, and few files are
beyond 2^40. Otherwise the second way is used; it also takes
over when the first cannot certify its result, which happens when the cancellation is
deeper than the routine was built for, about 2^490. The line under `preconditioning` in
the report says why, and what was measured. No verdict depends on the choice: the y that
is written is checked against the file either way.

**A second attempt.** Exact products that were kept beyond 2^40 are as valid as any:
the routine has checked the same two things about them, and the certificate decides as
it always does. What can differ is whether the run arrives: the new rows are those of
the file to 2^-261 of their size, where Gram-Schmidt holds them to the bits of
`--prec`, and at a tight tolerance the iteration or the certificate can end without a
result where the second way has one. So if a run that kept them ends with exit status
1, scone starts itself again on the same command line with the exact products kept
only within 2^40, and the report holds both attempts: a line that begins `NOTE: the run
above kept the exact products` stands between them and says that everything below it
is the second attempt. The exit status and the output files are those of the second
attempt. Such a run is made at most twice. A first attempt that kept them makes no larger
start (section 3): that is left to the second attempt. Because the second attempt reads
the files of the command line again, a run whose problem file or `--objectives` file is
a pipe keeps the exact products within 2^40 only. So does a file named as the standard
input or as an open descriptor (`/dev/stdin`, `/dev/fd/N`), unless that name leads to a
regular file that the system opens anew from its beginning, as Linux does and macOS does
not. If a file of the command line is gone, or is no longer a regular file, by the time the second attempt would start, the run ends with
the report of the first attempt and one line on the standard error that names the file
and `--ortho gs`, which computes the change of variables as the second attempt would.

The inner product is the sum over all constraint rows (`--metric all`, the default for
both kinds of file), or over the rows of the records that bound the size of an amplitude
(`--metric unitarity`). A native file enters it in its own units, but for the weights of
the next paragraph. The reader of a matrix
file takes some of its blocks for bounding, those that bound the unknowns as a unitarity
disc does: under `--metric all` these enter the sum in the frame in which they bound the
unknowns, and every other block with its own rows; under `--metric unitarity` the sum is
over the rows of the bounding blocks alone, as version 0.1.0 took it for every matrix
file. On a matrix file that has blocks of both kinds, the inner product over all rows is
what lets the exact products compute the change of variables; a run on such a file that
does not end with a certificate is made again as under `--metric unitarity`
(`docs/SDPB.md`, "A second attempt on a matrix file"), and its exact products are kept
within 2^40 only, so that the run that follows it is always that one and never the
second attempt of exact products kept beyond 2^40 ("A second attempt", above). After the
change of variables every block is brought to unit size, and if all constraints show one
common scale, that scale is divided out.

**A weight for each row.** The slack of a constraint is its value at y, positive where the
constraint holds with room to spare. Before the path, the solver moves from a first point
to one well inside all constraints; this is the centring of section 3. It starts with a
slack of one for every block, in the units that this inner product sets. That is a good start for a row whose
numbers are of order one. It is a bad one for a row whose numbers are all tiny, such as
the unitarity condition of a high spin near threshold: at the point where the centring
should arrive, the slack of that row is many orders of magnitude below one, and the
iterations are spent on that distance. So, under `--metric all`, each row enters the
inner product divided by a power of two near its *natural size*, the largest value that
the row can take while y satisfies the constraints. For example, take the disc
|1 + i (y1 + i y2)| <= 1 next to the row y2 <= 1/2, written with all its numbers
multiplied by 1e30:

    U 1 0 0 1
    L 0.5e30 0 -1e30

With the weights, the maximum of y1 takes 4 iterations of the centring and 10 of the
path. Without them the centring does not arrive in 200 iterations, and the path from the
generic start takes 86 more.

The natural size is an estimate, made from the numbers of the file in two steps. First
every unknown gets a unit, about the largest value that it can take by itself before a
constraint is violated: 1 for y1 where the file says |y1| <= 1, and 1e20 where it says
|1e-20 y1| <= 1. A constraint that limits an unknown on one side only does not make its
unit small: next to |y1| <= 1, the row y1 >= -1e-20 leaves it at 1. Then the size of a
row is the largest constant of its block, or 1000 times the length of the row with every
unknown in its unit, if that is smaller. A row of a block without constants, such as
y1 >= 0, has the second number only. In a block that does not bound its entries from
above, such as y1 >= -1e-20, a diagonal entry can be much larger than the constants: the
largest of them, in these units, then stands in the place of the constant.

The power of two is put back, exactly, wherever a row is used. The constraints, their
slacks, their multipliers and the certificate are those of the file: the weights change
the start and the variables in which the solver works, and not the problem. If every
weight lies within 2^12 of one, none is used, and the run is that of `--row-weights off`,
bit for bit; most files whose numbers are of order one are of this kind. Otherwise the
report says

    each row enters that inner product with a weight of its own, from 2^-100 to 2^-1 (--row-weights off: without them)

An estimate can be wrong, and two things stand behind it. If a row that was taken for
smaller than its constants turns out to be the only one that sees some combination of
the unknowns, then it is its constant that bounds that combination: the file is read
again without weights, and the report says so. And a run with weights that ends without a
certificate within the gap asked, or stops in its change of variables, is made again from
the start without them: a line that begins `NOTE: in the run
above each row of the constraints entered the inner product` stands between the two
reports, and everything below it is the output of the same command line with
`--row-weights off`, with the second attempts of that run where it makes one. The weights
are not used where no such run could follow (a list of `--objectives` that comes through
a pipe), under `--gap-rule distance`, with `--eval-y` and with `--dump-rows`.

`--ortho` is not `--qr`. The first is about this one change of variables; the second
(section 5) is about a factorisation inside the iterations.

## 3. Centring, then path following

Every constraint j has a *multiplier*, a small positive semidefinite matrix x_j: the
dual variable that SDPB calls x. At the optimum the product of each block with its
multiplier vanishes. The *central path* is the curve of points at which every such
product is the same multiple mu of the unit matrix; it runs through the inside of the
feasible set and ends at the optimum as mu goes to zero. The number mu is called the
complementarity.

The iteration follows that path by Newton steps, with two standard devices of
interior-point methods: the Nesterov-Todd scaling, which treats a block and its
multiplier symmetrically, and the predictor-corrector step of Mehrotra, a first step
aimed at the optimum followed by a correction back towards the path. A generic start
outside the feasible set can crawl on these problems, whose feasible sets are often
unbounded in directions that the imposed constraints barely see. scone therefore first
*centres*: it moves by Newton steps to a point of the central path (the first table of
the report), and then follows the path to the optimum (the second table). If the
centring fails, a generic start is tried; `--no-center` goes to the generic start at
once.

**A solution far from the start.** The generic start begins outside the feasible set: at
its first point it adds a multiple of the unit matrix to the slack matrix of every
constraint, so that the smallest eigenvalue of every one is at least 1, the *starting
slack*. Where nothing bounds the unknowns (positivity conditions with several
correlators sampled at given points, positivity bounds of high order) the solution can
lie at unknowns many orders of magnitude larger than those of that start. The path then
comes inside the feasible set far from the central path and advances by steps of a few
per cent, for hundreds of iterations, and can end without a result. scone follows the
first path from the generic start to its own end and only watches it: it records
whether, for 25 iterations in a row of one entry of `--work`, y satisfied every
constraint, the multipliers were far from their equation (the column `rho` of the table
above 10) and both step lengths were below 0.2. If that path ends with a result that the
run reports as solved, nothing else happens. If it ends without one and the sign was
recorded, the generic start is made again with the starting slack 1e6, then 1e12, then
1e18. Each of these is a path like any other, and the same certificate decides: the
first whose result is solved is reported. On these starts the watch acts: an entry of
`--work` that shows the sign again is ended, and the next starting slack is tried. If
none of them gives a solved result, the generic start is made once more as it was made
first, without the watch, and the run ends with what that path gives: the report
repeats the lines of the first path and then gives the result. The report has a NOTE
after the first path, a NOTE for every larger start that gave no result, and a last
NOTE that says which start gave the result (`docs/OUTPUT.md`, "After the tables").

**What this does not do, and what it costs.** A solution whose unknowns are more than
about 1e18 times those of the start is not reached. A problem that a larger start
solves costs the first path and the start that arrives; a run that ends with exit
status 1 after the sign was recorded costs the first path twice and three larger starts
between the two. The count of path iterations of the report, and `iterations.json`, are
those of the start that gave the result (and of a path from a centred point before it);
the NOTEs carry the iterations of the other starts, and the times are those of the
whole run. With several objectives each objective is treated by itself and begins with
the starting slack 1 again; an objective that follows one whose result came from a
larger start begins with what that start left for it (the deepest feasible point of the
run, what the entries of `--work` keep), as after any other path. No larger start is
made under `--gap-rule distance`, nor in a first attempt that kept the exact products
beyond 2^40 (section 2). On a matrix file that is run a second or a third time
(`docs/SDPB.md`, "A second attempt on a matrix file"), all of this happens in each run
by itself.

Two things can stop the centring for a reason that no precision changes, and both are
decided in exact fractions on the numbers of the file. If some constraints can hold
only with equality, such as three rows whose sum vanishes, no point lies strictly
inside all of them: the centring stops, and the report names the lines and says to
write them as equalities. If the same test shows that the constraints cannot hold at
all, as for the unit disc with the row y1 >= 2, the run ends as infeasible, with exit
status 3 (`docs/CERTIFICATE.md`, the section on the verdict "infeasible").

## 4. The ladder of `--work`: digits only where they are needed

The option `--work` is a list of arithmetics, the precision ladder. An entry takes over
from the one before it when that one has come to the end of its digits, and starts from
the best iterate that it had. The default is `dd,mp192/dd`:

- `dd`: iterate and factorise in double-double;
- `mp192/dd`: carry the iterate in multiple precision at 192 bits, and keep the
  factorisation in double-double, with iterative refinement: each solve is corrected at
  192 bits by conjugate gradients, with the double-double factor as preconditioner.

An entry `mpN` iterates and factorises at N bits; `double` is machine numbers. No entry
can have more bits than `--prec`. Within an entry that factorises in double-double, the
factor is taken from a QR decomposition of the scaled rows once the matrix of the Newton
system has become too ill-conditioned for a Cholesky factor (section 5). With a
`--prec` below 192 and no `--work`, the ladder is `dd,mp<prec>/dd`, and with a `--prec`
below 107 it is `dd` alone; the report says which ladder it uses.

To the default ladder the program adds entries by itself, `mp256` or more, two at most
for an objective and never above `--prec`: when the last entry has come to the end of
its digits at a point where the certificate holds and the bounds are not yet within the
gap, and when the multipliers at the end of the path are refused by the certificate for
want of digits. The report says "One more entry is added to the ladder, mp384
(multiprecision throughout; --work dd,mp192/dd,mp384 names the ladder)". A ladder that
is given with `--work` is left as it is; if it is too short, the run ends with exit
status 1 and, as a rule, names the ladder that goes further (`docs/LIMITS.md`, "The
precision ladder and the fast QR route", has the exception).

An entry does not decide that the run is solved. When its own, cheaper test says that
the gap is reached, it *offers* its point to the certificate (section 6). If the
certificate holds and its bounds are within the gap, the run ends. If it holds and the
bounds are not yet within the gap, the same entry goes on from that point. If it
refuses, the next entry takes over. The column `rho` of the second table is the
entry's measure of how far the multipliers are from their equation; the verdict never
rests on it.

## 5. Inside an iteration: one product, and one factorisation

**The product.** Each iteration needs the n x n matrix N = Ah^T Ah (the Schur
complement of the Newton system), where Ah holds the m constraint rows, each multiplied
by the scaling of its constraint at the current point: m n^2 / 2 multiplications and
additions in double-double. Its count of operations grows like (rows) x (unknowns)^2,
and so does that of other steps, among them the factorisation through QR near the
optimum (below) and the change of variables, which is made once (section 2).
N is formed by a blocked product (`src/syrk_tiles.hpp`). The matrix is
cut into tiles, each of which belongs to one thread at a time; the rows go through in
blocks of 32 that stay in the fastest cache; and within a block a product is added to
the running sum with six floating-point operations, two of them fused multiply-adds.
The trick is to start the sum from a number larger than everything the block will add
to it, so that the rounding error of each addition can be recovered exactly. The error
of an entry N_kl is bounded by (1243 + 3 m / 32) u^2 sqrt(N_kk N_ll) to first order in
u = 2^-53. The result depends on the data alone: the same bits on any number of
threads. This is the part of the program that needs a correctly rounded fused
multiply-add and a compiler that leaves sums and products as they are written
(`docs/INSTALL.md`); `make check` tests it on its own against exact sums.

**The factorisation.** N is factorised by Cholesky. Near the optimum N becomes too
ill-conditioned for that in double-double, and the factor is then taken from the
scaled rows themselves: Ah = Q R with R triangular, and the transpose of R is the
factor that Cholesky would have given, with an error that grows with the condition of
Ah and not with that of N, which is its square. The report says "the last iterations
factorised through QR". The option `--qr` chooses how R is computed.

- `--qr gs`: by a Gram-Schmidt loop over the columns, in the arithmetic in which the
  entry factorises.
- `--qr fast`, the default: a faster routine is asked first (`src/qr_precond.hpp`). It
  factorises the leading halves of the double-double numbers, which are machine
  numbers, by Householder reflections; multiplies every row by the inverse of that
  factor in double-double, which leaves a matrix with nearly orthonormal columns; and
  factorises the product of that matrix with itself by Cholesky. The product of the
  two factors is R.

The fast routine is asked only **from 64 unknowns and 4 rows for each unknown**, and
only where the factorisation is in double-double (the entries `dd` and `mpN/dd`).
Everywhere else the loop computes the factor with either value of the option. The
routine either answers with a factor or declines. The solver checks every factor that
it gets against the rows, with two random vectors that are new for every
factorisation, and takes the loop where the routine declines or the check refuses.
After three such calls in a row it stops asking for the rest of that run of the entry.
The report counts every case:

    18 factorisations through QR in ... s: 13 by the fast routine; 5 by the Gram-Schmidt loop because the routine gave no factor, 0 because the check refused its factor

or, where the routine is not asked,

    4 factorisations through QR in ... s, all by the Gram-Schmidt loop (the fast routine is asked from 64 unknowns and 4 rows for each: here 166 rows, 40 unknowns)

The first line is that of a problem of the test suite (`tests/run.py`) with 81 unknowns
and 2,682 rows, run with `--row-weights off`, which is none of the files of `docs/LIMITS.md`; the second is that of
`examples/03_two_particles_2d` with `--gap 1e-18`. Neither value of `--qr` can make a result wrong:
the certificate (section 6) computes the factors that it needs by the loop, and
evaluates everything else from the data at `--prec` bits. The two values give iterates
that differ in their last bits, hence the same bounds to the gap and not the same digits
of y beyond it. `docs/LIMITS.md` says what was measured of the routine and what was not.

## 6. The certificate, at high precision

The input file is read again, and every constraint is evaluated in its original form at
the y that is written, at `--prec` bits, each value with a bound on its rounding error.
Then multipliers inside the cone are exhibited that prove an upper bound on the optimum:
with e what they miss of their equation, lam a lower bound on their smallest eigenvalue
and sigma a lower bound on the smallest singular value of the rows, the number
eta = |e| / (sigma lam) must be at most 1/2, and every feasible point then has an
objective of at most b.y + (1 + eta) x.s. Everything is evaluated from the data as the
solver holds them at `--prec` bits, with the bounds that the reader and the change of
variables handed on; from the iteration only y and the multipliers are taken. A run
ends as solved only if both checks pass and the two bounds are within `--gap`.

`docs/CERTIFICATE.md` has the statement, a worked example, the errors that are counted
term by term, and the three things that are covered by a standard estimate of their
rounding, and not by a bound on every term: the change of variables, when Gram-Schmidt
computes it; the lower bounds sigma and mu, when they come from a factorisation in the
arithmetic of the iteration; and the unknowns that the equalities of a native file
eliminate, when they are computed again for the y that is written.

## 7. One example through the four stages

`examples/05_cancelling_basis`: a polynomial of degree 50, f(x) = y1 + y2 x + ... +
y51 x^50, with |f(x)| <= 1 at the 51 points x = 0, 0.02, ..., 1; maximise y51. The
exact answer is 100^50 / 50! = 3.28794941663315806703...e+35.

    build/scone --cone examples/05_cancelling_basis/problem.cone --threads 2

*Reading.* 102 records `L`, 51 unknowns, 102 constraint rows; no equality, nothing to
restate.

*Change of variables.* The report says

    preconditioning: ... (change of variables by exact products modulo primes: ...); metric from 102 bounding blocks (102 rows); cancellation depth of the basis ~ 2^116 (1e35)

The powers of x on the interval from 0 to 1 cancel to 35 digits, more than the 32 of
double-double. With `--prec 150` the data do not hold that cancellation with 100 bits
to spare, and the run stops: "variable 27 of the file ... is linearly dependent on the
previous ones: the problem is rank deficient at 150 bits (raise --prec)". `--prec 256`
is enough.

*Iterations.* One Newton iteration centres the point at mu = 3.0. Fifteen iterations
in double-double follow the path: the complementarity mu falls from 3.0 to 6.5e-15,
and the column `cert.gap` from 1.0 to 6.6e-14, below the gap of 1e-12. The second entry
of the ladder is not needed. This problem does not reach the QR route; where a problem
of this size does, the loop computes the factor, because 51 unknowns are fewer than 64.

*Certificate.*

    result: optimal to the requested tolerance, certified at high precision: ...
      bound: b.y                         = 3.287949416632881080871851589630967900700e+35
      upper bound on the optimum         = 3.287949416633314493521702205310734292884e+35
      relative gap 6.591e-14  ...
      certificate at 768 bits: eta = 9.41e-05 (limit 0.5), lam = 1.74e-15, sigma = 1.00e+00, |e| = 1.63e-19, 0 correction solves

The exact answer lies between the two bounds. (The digits beyond the gap differ from
one machine to the next.)

*The ladder at work.* With `--gap 1e-30` double-double is not enough. The entry `dd`
makes 22 iterations and offers its point; the certificate holds, with a relative gap
of 4.7e-27, and the entry goes on until it is at the end of its digits, at 1.5e-27.
The entry `mp192/dd` makes one iteration and reaches 1.5e-29. The program then adds
`mp256`, which makes one more, and the run ends certified with a relative gap of
1.5e-31 and bounds that agree with the exact answer to 30 digits. With `--gap 1e-60`
the entries added are `mp384` and `mp448`, and the two bounds are

    bound: b.y                         = 3.287949416633158067031630695468583499888e+35
    upper bound on the optimum         = 3.287949416633158067031630695468583499889e+35

where the exact answer continues ...4998881. With `--work double`, machine numbers
alone, the run ends with exit status 1 and `NOT solved to the requested tolerance: the
certificate holds`: two proved bounds with a relative gap of 1.3e-11.

## 8. Several objectives over the same constraints

With `--objectives FILE` the file is read and the change of variables made once, and
each objective is centred starting from the centred point of the one before. For a
family of nearby objectives, such as a fan of directions in a plane of couplings, most
of the work is shared.

## 9. What is written, and the source

The report on the standard output is the result (`docs/OUTPUT.md`). On request the run
also writes files in SDPB's layout: `--out DIR` an `out.txt` and a `y.txt`, and for a
matrix file `--outDir DIR` the whole folder that SDPB writes (`docs/SDPB.md`). The
numbers of these files come from the final check (section 6), not from the iteration.

    src/main.cpp            the driver: options, precision ladder, certificate, report
    src/cone.hpp            the native format: reader, elimination of the equalities, final check
    src/pmp.hpp             SDPB matrix files; the change of variables and its two ways
    src/ortho_modular.hpp   the change of variables by exact integer products
    src/modmat.hpp          exact integer matrix products modulo primes
    src/ipm.hpp             centring and path following
    src/syrk_tiles.hpp      the product of the Schur complement in double-double
    src/qr_precond.hpp      the fast routine of the QR route
    src/qr_check.hpp        the check of its factor
    src/sdpb_out.hpp        the output folder in SDPB's layout
    src/mp.hpp, dd.hpp, real.hpp, smallmat.hpp
                            number types (MPFR, double-double) and small dense linear algebra
    tests/                  the test suite and the self-tests of the product and of the QR route
    tools/                  independent checkers of a solution; tools that write an input file

The line `time: read ... + precondition ... + ... objective(s) ...`, at the end of a
report, says where the time of that run went. In a run that ends with exit status 0
and whose every objective is certified it is followed by one more line, the last,
`verdict: optimal, certified`.
