#!/usr/bin/env python3
"""A small matrix file of the kind a bootstrap problem gives, for the tests of scone's SDPB output:
unitarity discs as 2 x 2 blocks, larger symmetric blocks ("sky" blocks), linear rows as 1 x 1 blocks and
blocks that do not depend on the variables; normalization (1, 0, ..., 0); every number a short decimal.

    python3 gen_medium.py > medium.json

The amplitude is f(x) = P(x) + i Q(x), P of degree 5 and Q of degree 6 with real coefficients, the 13
unknowns; z = (1, q0, p0, q1, p1, ..., q5, p5, q6).  Unitarity 2 Im f >= |f|^2 is imposed at x = j / 40,
j = 1 .. 39, as [[2 - Q, P], [P, Q]] >= 0.  f = i (q0 = 1) is strictly inside every constraint."""
import json
import random
from fractions import Fraction as Fr

NQ, NP = 7, 6            # coefficients of Q and of P
N = NQ + NP              # unknowns
def dec(q):
    q = Fr(q)
    s = "-" if q < 0 else ""
    q = abs(q)
    k = 0
    while (q * 10 ** k).denominator != 1:
        k += 1
        assert k < 40
    digits = str((q * 10 ** k).numerator).rjust(k + 1, "0")
    return s + (digits[:-k] + "." + digits[-k:] if k else digits)

def entry(const, coef):                      # const + sum_k coef[k] y_k   ->  one polynomial (a constant) per variable of the file
    return [[dec(const)]] + [[dec(coef.get(k, 0))] for k in range(N)]
iq = lambda k: 2 * k                         # index of q_k among the unknowns
ip = lambda k: 2 * k + 1                     # index of p_k
def block(rows):
    return {"prefactor": {"base": "1", "constant": "1", "poles": []}, "polynomials": rows}

rng = random.Random(20261129)
blocks = []
# three linear rows first, as the loop writes its constant blocks first
blocks.append(block([[entry(Fr(3, 2), {ip(0): -1, ip(1): Fr(-2, 5)})]]))                  # 1.5 - p0 - 0.4 p1 >= 0
blocks.append(block([[entry(10, {iq(1): 1})]]))                                             # 10 + q1 >= 0: never active
blocks.append(block([[entry(Fr(1, 5), {iq(0): 1, iq(1): Fr(1, 2), iq(2): Fr(1, 4)})]]))     # Q(1/2) truncated at degree 2, + 0.2 >= 0
# a block that does not depend on the variables
blocks.append(block([[entry(2, {}), entry(1, {})], [entry(1, {}), entry(3, {})]]))
# the discs
for j in range(1, 40):
    x = Fr(j, 40)
    Q = {iq(k): x ** k for k in range(NQ)}
    P = {ip(k): x ** k for k in range(NP)}
    blocks.append(block([[entry(2, {k: -v for k, v in Q.items()}), entry(0, P)], [entry(0, P), entry(0, Q)]]))
# larger blocks: C + sum_k y_k A_k with small rational entries; they do not see q0, so f = i is inside them
def sym(d, const_diag, density, scale):
    rows = [[None] * d for _ in range(d)]
    for a in range(d):
        for b in range(a + 1):
            const = Fr(const_diag) if a == b else Fr(rng.randint(-2, 2), 4)
            coef = {}
            for k in range(1, N):
                if rng.random() < density:
                    coef[k] = Fr(rng.randint(-4, 4), 4) * scale
            rows[a][b] = rows[b][a] = entry(const, coef)
    return block(rows)
for d, cd, dens, sc in ((5, 3, 0.25, 1), (3, 2, 0.4, 1), (5, 4, 0.3, Fr(1, 2)), (3, 1, 0.5, Fr(1, 4)), (5, 2, 0.2, 1)):
    blocks.append(sym(d, cd, dens, sc))
# the objective: Re f at x = 0.6 plus a little of the slope of Im f at 0
obj = {ip(k): Fr(3, 5) ** k for k in range(NP)}
obj[iq(1)] = Fr(1, 4)
pmp = {"objective": ["0"] + [dec(obj.get(k, 0)) for k in range(N)],
       "normalization": ["1"] + ["0"] * N,
       "PositiveMatrixWithPrefactorArray": blocks}
print(json.dumps(pmp))
