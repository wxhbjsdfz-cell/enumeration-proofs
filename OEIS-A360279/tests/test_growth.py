"""Finite independent checks for the growth theorem and its algebra."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from certify import bracket  # noqa: E402
from hanna import direct, parameters, series, IDS  # noqa: E402


def compositions(n):
    if n == 0:
        yield ()
    else:
        for i in range(1, n+1):
            for rest in compositions(n-i):
                yield (i,) + rest


def weight(s, n, k, j):
    # Formula before introducing V. The rising product is 1 for j=1.
    D = (k-1)*n + k*(s+1)
    numerator = (n+s)*comb(n, k-1)*prod(D+a for a in range(1, j))
    return Q(numerator, factorial(j))


def adjusted(s, n, k, parts):
    j = len(parts)
    deduction = 1 if j == 1 else sum(weight(s, n-i, k, j-1) for i in parts)/j
    return weight(s, n, k, j) - deduction


def multiply(a, b, n):
    return [sum(a[j]*b[m-j] for j in range(m+1)) for m in range(n+1)]


def power(a, m, n):
    # Slow literal multiplication for a separate check of the definition.
    v = [1]+[0]*n
    for _ in range(m):
        v = multiply(a, v, n)
    return v


def asymptotic_weights(s, h, t):
    a = Q(h**t, factorial(h)*factorial(t))
    delta = int(h+t == 0)
    b = (s - Q(h*(h-1), 2))*a - delta
    if t:
        b += ((h+1)*(s+1) + Q(t-1, 2))*Q(h**(t-1), factorial(h)*factorial(t-1))
    return a, b


def leading_coefficients(s, h, t):
    # Evaluate the polynomial of Eq. (main one-large-part weight) on r+1
    # integers. Forward differences recover the two top coefficients.
    j, k, r = t+1, h+1, h+t+1
    start = 2*r+4
    vals = [j*adjusted(s, n, k, (n-r,)+(1,)*t)
            for n in range(start, start+r+1)]
    while len(vals) > 2:
        vals = [b-a for a, b in zip(vals, vals[1:])]
    top = (vals[1]-vals[0])/factorial(r)
    second = vals[0]/factorial(r-1) - (r*start + Q(r*(r-1), 2))*top
    return top, second


class GrowthTests(unittest.TestCase):
    def test_original_equation_by_multiplication(self):
        for s in (-1, 0, 2, 5, 11):
            a = series(s, 10)[0]
            for n in range(1, 11):
                left = power(a, n+1, n)[n]
                right = power([1]+power(a, n+s, n-1), n+1, n)[n]
                self.assertEqual(left, right)

    def test_independent_diagonal_method(self):
        for s in [*IDS, 6, 13, 97]:
            a, b, c = series(s, 48)
            self.assertEqual(a, direct(s, 48), s)
            self.assertEqual(c[1:3], [1, s+2])
            self.assertEqual(multiply(b, [1]+[-v for v in c[1:]], 48), [1]+[0]*48)
        self.assertEqual(series(-1, 0), ([1], [1], [0]))
        for args in [(-2, 1), (0, -1)]:
            with self.assertRaises(ValueError):
                series(*args)

    def test_positive_adjusted_weights_and_marking(self):
        for s in (-1, 0, 1, 5, 19):
            a, b, c = series(s, 11)
            for n in range(1, 12):
                cn, bn = Q(1), Q(1)
                mass = [Q(0)]*(n+1)
                for k in range(1, n):
                    for parts in compositions(n-k):
                        j = len(parts)
                        u, v = weight(s, n, k, j), adjusted(s, n, k, parts)
                        self.assertTrue(0 <= v <= u)
                        if s == -1 and k == 1 and j > 1:
                            self.assertEqual(v, 0)
                        bn += u*prod(c[i] for i in parts)
                        cn += v*prod(c[i] for i in parts)
                        pos = parts.index(max(parts))  # first maximum in a tie
                        mass[n-parts[pos]] += v*prod(c[i] for z, i in enumerate(parts) if z != pos)
                self.assertEqual(bn, b[n])
                self.assertEqual(cn, c[n])
                self.assertEqual(1+sum(mass[l]*c[n-l] for l in range(1, n)), c[n])
                if n >= 2:
                    inv = sum(Q((-1)**(len(v)-1)*comb(n-1, len(v)), n-1)
                              * prod(c[i] for i in v) for v in compositions(n))
                    self.assertEqual(inv, a[n])

    def test_first_two_coefficients_by_interpolation(self):
        for s in (-1, 0, 5, 27):
            for h in range(7):
                for t in range(7):
                    self.assertEqual(leading_coefficients(s, h, t), asymptotic_weights(s, h, t),
                                     (s, h, t))

    def test_growth_root_and_exponents(self):
        # Prefix displayed in A360279, retrieved on 14 December 2026.
        digits = "212460658362428979182788257469892417168625966405109072311208201831692886"
        lo, hi, scale = bracket()
        unit = scale // 10**(len(digits)-1)
        self.assertEqual(lo//unit, int(digits))
        self.assertEqual((hi-1)//unit, int(digits))
        with localcontext() as ctx:
            ctx.prec = 64
            for s in [*IDS, 10, 79]:
                r, d, alpha = parameters(s, 64)
                self.assertLess(abs(d*d.ln() - r.exp()), Decimal("1e-60"))
                T = r*r.exp()
                mu = 1 + (1+r)*T
                # Unsimplified first-order mass from the analytic proof.
                B = s - T**2/2 + (s+1)*r*(1+T) + r*r*T/2 - r
                second = mu**2-1 + r*T*(2+r)
                mass = B + second/2 - alpha*mu + (s+2)*r*r*T
                self.assertLess(abs(mass), Decimal("1e-59"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
