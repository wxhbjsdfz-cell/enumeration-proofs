"""Exact checks for the all-lag method in Sections 12 through 15."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from test_growth import adjusted, compositions  # noqa: E402
from exact import (TOP, MU, enclosure, factorial_factor, numerators, prefix,
                   raw_kernels, series_polynomials)  # noqa: E402
from hanna import series  # noqa: E402
from polynomial import Poly, T, X, exponential, logarithm  # noqa: E402


def x_coeff(p, s, b, factor):
    """Extract [x^b] p(x, x exp x, s) times 1, Phi or exp(-x)."""
    out = Q(0)
    for (i, j, k), c in p.terms.items():
        m = b-i-j
        if m < 0:
            continue
        if factor == "phi":
            # x exp(T) = sum_h x^(h+1) exp(h*x)/h!
            v = sum(Q((j+h)**(m-1-h), factorial(h)*factorial(m-1-h))
                    for h in range(m))
        else:
            v = Q((j-int(factor == "inverse"))**m, factorial(m))
        out += c*s**k*v
    return out


def direct_weights(s, n, b, c):
    """Enumerate all positions of the marked part from the composition weights."""
    large = n-b
    forward, inverse = Q(0), Q(0)
    for k in range(1, b+1):
        for rest in compositions(b-k):
            w = prod(c[i] for i in rest)
            for position in range(len(rest)+1):
                parts = rest[:position]+(large,)+rest[position:]
                forward += w*adjusted(s, n, k, parts)
    for rest in compositions(b):
        t = len(rest)
        inverse += (-1)**t*comb(n-2, t)*prod(c[i] for i in rest)
    return forward, inverse


class ExactTests(unittest.TestCase):
    def test_algebra_and_interpolation(self):
        bp, cp = series_polynomials(10)
        self.assertEqual(exponential(logarithm(bp)), bp)
        for s in (-1, 17, 87):
            _, b, c = series(s, 10)
            self.assertEqual([p.evaluate(1, 0, s) for p in bp], b)
            self.assertEqual([p.evaluate(1, 0, s) for p in cp], c)
        self.assertEqual((T**2*X**3).theta(), (5+2*X)*T**2*X**3)
        self.assertEqual(Poly(7).theta(), 0)

    def test_factorial_multiplier(self):
        # Out-of-grid evaluations with a separate truncated product.
        for b in (1, 5, 19, 67):
            row = [1]+[0]*8
            for a in range(b):
                row = [sum(a**j*row[i-j] for j in range(i+1)) for i in range(9)]
            for q in range(9):
                self.assertEqual(sum(v*b**i for i, v in enumerate(factorial_factor(q))),
                                 row[q])

    def test_generating_functions_by_marking(self):
        limit = 8
        f, g, inv = raw_kernels(limit)
        for s in (-1, 0, 3, 13):
            c = series(s, limit)[2]
            for b in range(limit+1):
                fw = [x_coeff(u, s, b, "phi")+x_coeff(v, s, b, "plain")
                      for u, v in zip(f, g)]
                bw = [x_coeff(u, s, b, "inverse") for u in inv]
                self.assertFalse(any(fw[b+1:]+bw[b+1:]))
                # Degrees at most b. Test b+1 distinct n with a unique maximum.
                for n in range(2*b+2, 3*b+3):
                    pair = tuple(sum(n**(b-j)*v for j, v in enumerate(row[:b+1]))
                                 for row in (fw, bw))
                    self.assertEqual(pair, direct_weights(s, n, b, c), (s, n, b))

    def test_polynomial_degree_and_bounds(self):
        v, a = numerators(3)
        for vector in (v, a):
            for j, p in enumerate(vector):
                self.assertEqual(p.degree_s(), 2*j)
                self.assertEqual(p.coeff_s(2*j), TOP**j/factorial(j))
        self.assertEqual(prefix(enclosure(TOP, 0, 3), 12), "0.354519276953")
        self.assertEqual(prefix(enclosure(a[1], 0, 3), 12), "-3.054051111951")
        # The scaled leading coefficient kappa is positive irrespective of s.
        self.assertGreater(enclosure(TOP, 0, 3)[0], 0)
        self.assertTrue(enclosure(MU**2, 0, 2)[0] <= 1 <= enclosure(MU**2, 0, 2)[1])
        with self.assertRaises(ArithmeticError):
            prefix((Q(1, 5), Q(1, 3)), 3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
