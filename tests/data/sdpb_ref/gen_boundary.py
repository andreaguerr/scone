#!/usr/bin/env python3
"""Three variants of the hand-written problem tiny.json in which one constraint has no interior:

    python3 gen_boundary.py DIR       writes DIR/tiny_equality.json, DIR/tiny_padded.json, DIR/tiny_singular.json

The problem (README.txt): maximise 1 + 4 y1 + 4 y2 subject to 3 - 5 y1 >= 0, the unit disc
[[1 + y1, y2], [y2, 1 - y1]] >= 0 and a 3 x 3 block; y = (3/5, 4/5), optimum 33/5.  Here it is written in the
variables z = (y1, y2, z_2) with the normalization (3, 1, -5), so that the variable that the normalization fixes
is a quotient by 5 and is rounded: an entry c + a y1 + b y2 has the coefficients (3 c + a, c + b, -5 c).

  tiny_equality.json   one more row, -3 + 5 y1 >= 0: with the first row it says y1 = 3/5, an equality written as
                       two opposite inequalities (the usual way to give one to SDPB).  The optimum is the same.
  tiny_padded.json     the disc as a 3 x 3 block with a third row and column of zeros
  tiny_singular.json   two blocks more that do not depend on y: [[1, 1], [1, 1]] and [0]

Each of these sets has no point at which every block is positive definite.  SDPB solves the three files; scone's
iteration needs such a point (README.md, "Using scone in place of SDPB")."""
import os
import sys

N = (3, 1, -5)


def entry(c, a, b):
    return '[["%d"], ["%d"], ["%d"]]' % (N[0] * c + a, N[1] * c + b, N[2] * c)


def block(rows):
    if len(rows) == 1:
        return "    { \"polynomials\": [ [ %s ] ] }" % entry(*rows[0][0])
    return "    { \"polynomials\": [\n%s ] }" % ",\n".join("        [ " + ",  ".join(entry(*e) for e in row) + " ]" for row in rows)


ROW = [[(3, -5, 0)]]
OPPOSITE = [[(-3, 5, 0)]]
DISC = [[(1, 1, 0), (0, 0, 1)], [(0, 0, 1), (1, -1, 0)]]
Z = (0, 0, 0)
PADDED = [DISC[0] + [Z], DISC[1] + [Z], [Z, Z, Z]]
BIG = [[(2, 0, 1), (0, 1, 0), (0, 1, -1)], [(0, 1, 0), (3, 0, -1), (1, 1, 0)], [(0, 1, -1), (1, 1, 0), (4, 1, 0)]]
ONES = [[(1, 0, 0), (1, 0, 0)], [(1, 0, 0), (1, 0, 0)]]
ZERO = [[Z]]

FILES = {
    "tiny_equality.json": [ROW, OPPOSITE, DISC, BIG],
    "tiny_padded.json": [ROW, PADDED, BIG],
    "tiny_singular.json": [ROW, ONES, DISC, BIG, ZERO],
}

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    for name, blocks in FILES.items():
        with open(os.path.join(out, name), "w") as f:
            f.write('{\n  "objective": %s,\n  "normalization": %s,\n  "PositiveMatrixWithPrefactorArray": [\n%s\n  ]\n}\n'
                    % ('["%d", "%d", "%d"]' % (N[0] * 1 + 4, N[1] * 1 + 4, N[2] * 1), '["%d", "%d", "%d"]' % N, ",\n".join(block(b) for b in blocks)))
