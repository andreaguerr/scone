#!/usr/bin/env python3
"""Write the smallest problem of docs/WRITING.md, problem.cone, into this folder.

    python3 write_problem.py

One partial wave with the amplitude T = y1 + i y2.  Unitarity says |1 + i T| <= 1, and one
linear row says that the imaginary part of T is at most 2/5.  Maximise the real part of T.
The answer is 4/5 exactly: with y2 = 2/5, unitarity leaves y1^2 <= 1 - (3/5)^2.
"""
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools"))
from scone_write import Problem

p = Problem(2)                           # two unknowns, y1 and y2
p.objective([1, 0])                      # maximise y1
p.comment("One partial wave with the amplitude T = y1 + i y2: unitarity, |1 + i T| <= 1.")
p.unitarity([1, (0, 1)])                 # the row g of T = g.y: g = (1, i)
p.comment("The imaginary part of T is at most 2/5: 0.4 - y2 >= 0.")
p.linear_inequality("0.4", [0, -1])      # the constant, then the row
p.write(os.path.join(here, "problem.cone"))
