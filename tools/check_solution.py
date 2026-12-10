#!/usr/bin/env python
"""Independent check of a solution against a PMP JSON file (degree zero).

    python3 check_solution.py problem.json y1.txt [y2.txt ...]

(with a python3 that has the package python-flint)

Does not share any code with the solver: it reads the SDPB input file itself,
evaluates every block M_j(y) = M_j0 + sum_k y_k M_jk in ball arithmetic and
reports the objective, the smallest eigenvalue over all blocks and how many
blocks are not positive semidefinite.  y files are in SDPB's y.txt layout
("n 1" on the first line, then one number per line); the normalization must be
a unit vector (the constant term is the variable it selects).

A verdict is taken on the ball itself: "not positive semidefinite" and "positive
semidefinite" are certain, and a block whose balls do not decide is reported as
undecided.  A block of size 1 or 2 is decided on its entries (a >= 0, c >= 0 and
a c - b^2 >= 0), so that a value which is exactly zero satisfies its constraint;
a larger block by elimination without pivoting, in which a pivot that is exactly
zero is accepted where its whole row is exactly zero.

The input of SDPB has no equality: one is stated as two opposite 1 x 1 blocks,
p(y) >= 0 and -p(y) >= 0 (the second may be the first times any negative number).
At a y with finitely many digits one of the two is then negative by rounding.  Such
pairs are found on the numbers of the file, exactly, and are tested as the equality
they state: |p(y)| at most tol times the size of its terms, with tol = 10^-(d/2)
for a y written with d significant digits, never above 1e-15.

The working precision is 1000 bits, or what the digits of the y files call for
when that is more (3.33 bits for each digit, and 64 to spare).

Exit status: 0 every block holds for every y; 1 a block is not positive
semidefinite, or an equality is not satisfied; 3 nothing is violated but something
is undecided; 2 bad usage, or a file that cannot be read; 4 an error of this
program itself (its traceback is printed: a failure of the checker must not pass
for the verdict "violated").
"""
import json
import re
import sys
import time
import traceback
from fractions import Fraction

from flint import arb, ctx

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)   # a number of a file may have any number of digits; Python stops at 4300 unless told

NUMBER = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
PARTS = re.compile(r"([+-]?)([0-9]*)\.?([0-9]*)(?:[eE]([+-]?)([0-9]+))?")
EXACT_REACH = 20000   # decimal places beyond which a number is not turned into a fraction


def stop(msg):
    sys.stderr.write(msg + "\n")
    sys.exit(2)


def bits_for(digits):
    """the working precision that a y of this many digits calls for: 3.33 bits a digit, and 64 to spare"""
    return int(digits * 3.3219281) + 65


def read_y(path):
    """The numbers of a y file, as text, and the significant digits of the longest: what an
    equality can be asked to hold to, and what the working precision must carry."""
    try:
        lines = open(path, errors="replace").read().split("\n")
    except OSError as e:
        stop(f"{path}: {e.strerror}")
    head = lines[0].split()
    if len(head) != 2 or not head[0].isdigit() or head[1] != "1":
        stop(f'{path}, line 1: expected "n 1"')
    n = int(head[0])
    toks = [t.strip() for t in lines[1:1 + n]]
    if len(toks) != n:
        stop(f"{path}: {n} numbers announced, {len(toks)} lines follow")
    digits = 0
    for k, t in enumerate(toks):
        if not NUMBER.fullmatch(t):
            stop(f"{path}, line {k + 2}: '{t[:40]}' is not a number")
        _, ip, fp, _, _ = PARTS.fullmatch(t).groups()
        digits = max(digits, len((ip + fp).lstrip("0")))
    return toks, digits


def state_of(x):
    """x must be >= 0:  +1 it certainly is, -1 it certainly is not, 0 the ball does not decide"""
    return 1 if x >= 0 else (-1 if x < 0 else 0)


def block_state(mat, d):
    """Is the symmetric d x d matrix of balls positive semidefinite?  +1 it certainly is, -1 it
    certainly is not, 0 the balls do not decide.  With it a number for the report: the
    smallest eigenvalue for d = 1 and 2, the smallest pivot of the elimination for larger d."""
    if d == 1:
        return state_of(mat[0][0]), mat[0][0]
    if d == 2:
        a, b, c = mat[0][0], mat[1][0], mat[1][1]
        lam = (a + c) / 2 - (((a - c) / 2) ** 2 + b * b).sqrt()
        parts = [state_of(a), state_of(c), state_of(a * c - b * b)]
        return (-1 if -1 in parts else 1 if all(p == 1 for p in parts) else 0), lam
    # Elimination without pivoting.  With every pivot so far positive, the matrix is positive
    # semidefinite if and only if what is left (the Schur complement) is.  A pivot that is
    # negative settles it; so does a pivot that is exactly zero next to an entry of its row
    # that is not zero.  A pivot that is exactly zero with a row of exact zeros is passed over.
    A = [[mat[i][j] for j in range(d)] for i in range(d)]
    lo = None
    for k in range(d):
        piv = A[k][k]
        if lo is None or piv.mid() < lo.mid():
            lo = piv
        if piv > 0:
            for i in range(k + 1, d):
                f = A[i][k] / piv
                for j in range(k + 1, d):
                    A[i][j] = A[i][j] - f * A[k][j]
        elif piv < 0:
            return -1, piv
        elif piv.is_zero():
            rest = [A[i][k] for i in range(k + 1, d)]
            if any(r != 0 for r in rest):
                return -1, piv
            if not all(r.is_zero() for r in rest):
                return 0, piv
        else:
            return 0, piv
    return 1, lo


def fraction(text):
    """A number of the file as a fraction; None if it is not a decimal string, or if its power
    of ten is beyond EXACT_REACH (the fraction of 1e-300000 has 300000 digits)."""
    if not isinstance(text, str) or not NUMBER.fullmatch(text):
        return None
    sign, ip, fp, es, ed = PARTS.fullmatch(text).groups()
    m = int(ip + fp)
    if m == 0:
        return Fraction(0)
    e = (int(ed) * (-1 if es == "-" else 1) if ed else 0) - len(fp)
    if abs(e) > EXACT_REACH:
        return None
    m = -m if sign == "-" else m
    return Fraction(m * 10 ** e) if e >= 0 else Fraction(m, 10 ** -e)


def direction(blk):
    """The coefficients of a 1 x 1 block, divided by the size of the first one that is not
    zero: two blocks state the same inequality if and only if they have the same direction,
    and opposite ones if one is the other with every sign changed.  None if the block is not
    of size 1, has no coefficient other than zero, or has a number that is not turned into a
    fraction."""
    pol = blk["polynomials"]
    if len(pol) != 1:
        return None
    coef = [fraction(v[0]) for v in pol[0][0]]
    if any(c is None for c in coef):
        return None
    first = next((c for c in coef if c != 0), None)
    if first is None:
        return None
    return tuple(c / abs(first) for c in coef)


def opposite_pairs(blocks):
    """The 1 x 1 blocks that state an equality with another one: block -> the block that is
    kept as the equality (the first of its group).  Found by a hash of the direction first,
    then confirmed on the fractions themselves."""
    seen, want = {}, []
    for j, blk in enumerate(blocks):
        u = direction(blk)
        if u is None:
            continue
        seen.setdefault(hash(u), []).append(j)
        want.append((j, hash(tuple(-c for c in u))))
    paired = {}
    for j, hn in want:
        for k in seen.get(hn, []):
            if k == j or (j in paired and k in paired):
                continue
            u, v = direction(blocks[j]), direction(blocks[k])
            if u == tuple(-c for c in v):
                first = min(paired.get(j, j), paired.get(k, k), j, k)
                paired[j] = paired[k] = first
    return paired


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    t0 = time.time()
    try:
        pmp = json.load(open(sys.argv[1]))
    except OSError as e:
        stop(f"{sys.argv[1]}: {e.strerror}")
    except ValueError as e:
        stop(f"{sys.argv[1]}: not a JSON file ({e})")
    ys = [(path,) + read_y(path) for path in sys.argv[2:]]
    ctx.prec = max([1000] + [bits_for(digits) for _, _, digits in ys])
    try:
        obj = [arb(x) for x in pmp["objective"]]
        nrm = pmp["normalization"]
        blocks = pmp["PositiveMatrixWithPrefactorArray"]
    except (KeyError, TypeError, ValueError) as e:
        stop(f"{sys.argv[1]}: not an SDPB matrix file with objective, normalization and PositiveMatrixWithPrefactorArray ({e})")
    nz = len(obj)
    ic = [i for i, x in enumerate(nrm) if float(x) != 0.0]
    if len(ic) != 1 or float(nrm[ic[0]]) != 1.0:
        stop(f"{sys.argv[1]}: the normalization is not a unit vector")
    ic = ic[0]
    print(f"{sys.argv[1]}: {nz - 1} variables, {len(blocks)} blocks (loaded in {time.time() - t0:.0f} s); {ctx.prec} bits")
    paired = opposite_pairs(blocks)
    if paired:
        shown = ", ".join(str(j) for j in sorted(paired)[:12]) + (", ..." if len(paired) > 12 else "")
        print(f"  {len(paired)} of these are 1 x 1 blocks that state an equality (two opposite blocks state one) and are tested as one: "
              f"block{'s' if len(paired) > 1 else ''} {shown}, counting from 0")
    sols = []
    for path, toks, digits in ys:
        if len(toks) != nz - 1:
            stop(f"{path}: {len(toks)} numbers, and the file has {nz - 1} variables")
        y = [arb(t) for t in toks]
        sols.append((path, y[:ic] + [arb(1)] + y[ic:], arb(10) ** (-max(digits // 2, 15))))
    stats = [dict(worst=None, nviol=0, nund=0, worst_block=-1, nsat=0, first_viol=-1, first_und=-1, eq=0, eq_viol=0, eq_und=0, eq_worst=None)
             for _ in sols]
    near = arb("1e-6")
    for bi, blk in enumerate(blocks):
        pol = blk["polynomials"]
        d = len(pol)
        # parse the lower triangle once
        ent = [[[arb(v[0]) for v in pol[i][j]] for j in range(i + 1)] for i in range(d)]
        for si, (path, z, tol) in enumerate(sols):
            st = stats[si]
            if bi in paired:
                # one of the blocks of an equality: the equality is tested once, on the first block of its group
                if paired[bi] != bi:
                    continue
                value, size = arb(0), arb(0)
                for a, b in zip(ent[0][0], z):
                    value += a * b
                    size += abs(a * b)
                st["eq"] += 1
                if abs(value) <= tol * size:
                    pass
                elif abs(value) > tol * size:
                    st["eq_viol"] += 1
                else:
                    st["eq_und"] += 1
                rel = abs(value) / size if size > 0 else arb(0)
                if st["eq_worst"] is None or rel.mid() > st["eq_worst"].mid():
                    st["eq_worst"] = rel
                continue
            mat = [[None] * d for _ in range(d)]
            for i in range(d):
                for j in range(i + 1):
                    acc = arb(0)
                    for a, b in zip(ent[i][j], z):
                        acc += a * b
                    mat[i][j] = acc
                    mat[j][i] = acc
            state, lam = block_state(mat, d)
            if st["worst"] is None or lam.mid() < st["worst"].mid():
                st["worst"], st["worst_block"] = lam, bi
            if state < 0:
                st["nviol"] += 1
                if st["first_viol"] < 0:
                    st["first_viol"] = bi
            elif state == 0:
                st["nund"] += 1
                if st["first_und"] < 0:
                    st["first_und"] = bi
            if abs(lam.mid()) < near:
                st["nsat"] += 1
    status = 0
    for (path, z, tol), st in zip(sols, stats):
        val = arb(0)
        for a, b in zip(obj, z):
            val += a * b
        print(f"\n{path}")
        print(f"  objective              = {val.str(30, radius=False)}")
        if st["worst"] is not None:
            print(f"  smallest eigenvalue    = {st['worst'].str(4, radius=False)}  (block {st['worst_block']}; for a block larger than 2 x 2, its smallest pivot)")
        print(f"  blocks not PSD         = {st['nviol']} of {len(blocks) - len(paired)}" + (f"  (the first is block {st['first_viol']})" if st["nviol"] else ""))
        if st["nund"]:
            print(f"  blocks undecided       = {st['nund']}  (the first is block {st['first_und']}): at {ctx.prec} bits the balls do not decide their sign")
        print(f"  blocks within 1e-6 of the boundary = {st['nsat']}")
        if st["eq"]:
            print(f"  equalities not satisfied = {st['eq_viol']} of {st['eq']}" + (f", {st['eq_und']} undecided" if st["eq_und"] else "") +
                  f"  (pairs of opposite 1 x 1 blocks; largest residual relative to its terms {st['eq_worst'].str(3, radius=False)}, tolerance {tol.str(3, radius=False)})")
        if st["nviol"] or st["eq_viol"]:
            status = 1
        elif (st["nund"] or st["eq_und"]) and status == 0:
            status = 3
    print(f"\ndone in {time.time() - t0:.0f} s")
    sys.exit(status)


if __name__ == "__main__":
    try:
        main()
    except Exception:   # (sys.exit is not an Exception: the verdicts and the refusals above pass through)
        traceback.print_exc()
        sys.stderr.write("check_solution.py: an error of the checker itself, not a verdict on the solution\n")
        sys.exit(4)
