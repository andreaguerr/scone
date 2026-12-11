#!/usr/bin/env python3
"""Write the problem of this example, for any degree, to the standard output.

    python3 make_problem.py [N] > problem.cone        (N = 50 gives the file of this folder)

The problem: a polynomial f(x) = y_0 + y_1 x + ... + y_N x^N must satisfy |f(x)| <= 1 at the
N + 1 points x = 0, 1/N, 2/N, ..., 1.  Maximise its leading coefficient y_N.  The answer is
(2N)^N / N!, exactly; it is printed on the standard error.

N must be a product of twos and fives (10, 16, 20, 25, 32, 40, 50, ...), so that every number
of the file is a decimal string without rounding.  Only the Python standard library is used.
"""
import sys
from fractions import Fraction
from math import factorial


def decimal_string(value):
    """the exact decimal string of a fraction whose denominator is a product of twos and fives"""
    digits = 0
    while (value * 10 ** digits).denominator != 1:
        digits += 1
    whole = int(value * 10 ** digits)
    text = "%0*d" % (digits + 1, abs(whole))
    if digits:
        text = text[:-digits] + "." + text[-digits:]
    return ("-" if whole < 0 else "") + text


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 50
    rest = n
    for prime in (2, 5):
        while rest % prime == 0:
            rest //= prime
    if n < 1 or rest != 1:
        sys.exit("make_problem.py: N must be a product of twos and fives, such as 20 or 50")
    answer = Fraction((2 * n) ** n, factorial(n))
    out = ["scone-cone-problem 3", "n %d" % (n + 1), "objective 0 " + " ".join(["0"] * n + ["1"])]   # the constant 0 first
    out.append("# The unknowns y1 ... y%d are the coefficients of 1, x, ..., x^%d in a polynomial f(x)." % (n + 1, n))
    out.append("# Line 3 says: maximise the coefficient of x^%d." % n)
    out.append("# Two records L for each of the %d points x = k/%d: 1 - f(x) >= 0 and 1 + f(x) >= 0." % (n + 1, n))
    out.append("# A record L holds the constant, then the coefficients of the unknowns: here the powers of x.")
    out.append("# The answer is (2 N)^N / N! with N = %d: %.16e" % (n, float(answer)))
    for k in range(n + 1):
        x = Fraction(k, n)
        powers = [x ** j for j in range(n + 1)]
        out.append("# x = %s" % decimal_string(x))
        out.append("L 1 " + " ".join(decimal_string(-p) for p in powers))
        out.append("L 1 " + " ".join(decimal_string(p) for p in powers))
    sys.stdout.write("\n".join(out) + "\n")
    sys.stderr.write("the answer, (2 N)^N / N! with N = %d: %.16e\n" % (n, float(answer)))


if __name__ == "__main__":
    main()
