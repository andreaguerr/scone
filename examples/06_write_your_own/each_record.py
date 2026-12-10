#!/usr/bin/env python3
"""Write each_record.cone into this folder: one problem with a record of each of the eight kinds.

    python3 each_record.py

Ten unknowns.  The first four records are those of examples/01_toy without its row y3 >= 0,
and their answer is that of the example, y4 = 13/5.  Each of the other four records bounds
one more unknown: y5 <= 1/2, y7 <= 1, y8 <= 1 and y10 <= 1/2.  The objective is their sum,
y4 + y5 + y7 + y8 + y10, and its maximum is 13/5 + 1/2 + 1 + 1 + 1/2 = 28/5 exactly.
"""
import os
import sys
from fractions import Fraction

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from scone_write import Problem

i = (0, 1)                               # the imaginary unit: a complex number is a pair (real part, imaginary part)
half = Fraction(1, 2)
p = Problem(10)
p.objective({"y4": 1, "y5": 1, "y7": 1, "y8": 1, "y10": 1})

p.comment("U, unitarity: |1 + i T| <= 1 with T = y1 + i y2.")
p.unitarity({"y1": 1, "y2": i})
p.comment("L, a linear inequality: 0.4 - y2 >= 0.")
p.linear_inequality(Fraction(2, 5), {"y2": -1})
p.comment("D, a disc: |y3 + i y1| <= 1.")
p.disc(1, 0, {"y3": 1, "y1": i})
p.comment("E, a linear equality: 2 y1 + y2 + y3 - y4 = 0.")
p.linear_equality(0, {"y1": 2, "y2": 1, "y3": 1, "y4": -1})
p.comment("Q, a second-order cone: 1 - y5 >= |y5 + i y6|.  It allows y5 <= 1/2.")
p.second_order_cone(1, {"y5": -1}, 0, {"y5": 1, "y6": i})
p.comment("P, a real symmetric matrix that is positive semidefinite: [[1, y7], [y7, 1]].  It allows |y7| <= 1.")
p.symmetric_matrix([[1, (0, {"y7": 1})],
                    [(0, {"y7": 1}), 1]])
p.comment("H, a Hermitian matrix that is positive semidefinite: [[1, conj w], [w, 1]] with w = y8 + i y9.")
p.comment("The lower triangle is given: the entries (1,1), (2,1), (2,2).  It allows |w| <= 1.")
p.hermitian_matrix([[1],
                    [(0, {"y8": 1, "y9": i}), 1]])
p.comment("C, coupled channels: S = [[1/2, y10], [y10, 1/2]] has its singular values at most 1.  It allows |y10| <= 1/2.")
p.coupled_channels([[half, (0, {"y10": 1})],
                    [(0, {"y10": 1}), half]])
p.write(os.path.join(here, "each_record.cone"))
