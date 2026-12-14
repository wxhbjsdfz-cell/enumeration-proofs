"""Small exact arithmetic for Q[x,T,s] and truncated series in z.

The exponent triples of a polynomial are in that order. When differentiating
in x we treat T as x*exp(x) and s as constant. No computer algebra package
or analytic evaluation is needed.
"""
from __future__ import annotations

from fractions import Fraction as Q
from math import lcm

Power = tuple[int, int, int]
ORIGIN = (0, 0, 0)


class Poly:
    """Sparse polynomial with rational coefficients. Operations return new objects."""

    __slots__ = ("terms",)

    def __init__(self, data: dict[Power, Q] | int | Q):
        if isinstance(data, dict):
            self.terms = {p: q for p, q in data.items() if q}
        else:
            self.terms = {ORIGIN: Q(data)} if data else {}

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        return self.terms == poly(other).terms

    def __neg__(self):
        return Poly({p: -q for p, q in self.terms.items()})

    def __add__(self, other):
        other = poly(other)
        if not other:
            return self
        if not self:
            return other
        ans = self.terms.copy()
        for p, w in other.terms.items():
            ans[p] = ans.get(p, 0) + w
        return Poly(ans)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, (int, Q)):
            if other == 0:
                return ZERO
            if other == 1:
                return self
            return Poly({p: q*other for p, q in self.terms.items()})
        if not self or not other:
            return ZERO
        # Clear denominators once before the convolution. In particular,
        # its inner loop uses only integer multiplication and addition.
        da, left = self.integer_terms()
        db, right = other.integer_terms()
        out = {}
        for (a, b, c), w in left:
            for (i, j, k), r in right:
                p = (a+i, b+j, c+k)
                out[p] = out.get(p, 0) + w*r
        return Poly({p: Q(v, da*db) for p, v in out.items() if v})

    def integer_terms(self):
        den = lcm(*(v.denominator for v in self.terms.values()))
        return den, [(p, v.numerator*(den//v.denominator)) for p, v in self.terms.items()]

    __rmul__ = __mul__

    def __truediv__(self, n: int):
        return self * Q(1, n)

    def __pow__(self, n: int):
        if n < 0:
            raise ValueError("only polynomial powers are supported")
        power, ans = self, ONE
        while n:
            if n % 2:
                ans = ans*power
            n //= 2
            if n:
                power = power*power
        return ans

    def coeff_s(self, degree: int):
        return Poly({(i, j, 0): r for (i, j, k), r in self.terms.items() if k == degree})

    def degree_s(self):
        return max((k for _, _, k in self.terms), default=-1)

    def theta(self):
        """Euler derivative x*d/dx, given T = x*exp(x)."""
        out = {}
        for (i, j, k), r in self.terms.items():
            for index, multiplier in ((i, i+j), (i+1, j)):
                if multiplier:
                    key = (index, j, k)
                    out[key] = out.get(key, 0) + multiplier*r
        return Poly(out)

    def evaluate(self, x, t, s):
        return sum(r*x**i*t**j*s**k for (i, j, k), r in self.terms.items())


def poly(n):
    return n if isinstance(n, Poly) else Poly(n)


ZERO, ONE = Poly(0), Poly(1)
X, T, S = (Poly({p: Q(1)}) for p in [(1, 0, 0), (0, 1, 0), (0, 0, 1)])


def multiply(a: list[Poly], b: list[Poly], length: int) -> list[Poly]:
    """Product of two series, keeping powers 0 through length-1."""
    out = [ZERO]*length
    for i, u in enumerate(a[:length]):
        if u:
            for j, v in enumerate(b[:length-i]):
                if v:
                    out[i+j] += u*v
    return out


def exponential(a: list[Poly]) -> list[Poly]:
    """Formal exponential, using (exp f)' = f' exp f."""
    if a[0]:
        raise ValueError("exponent needs zero constant term")
    ans = [ONE]
    for n in range(1, len(a)):
        ans.append(sum((i*a[i]*ans[n-i] for i in range(1, n+1)), ZERO)/n)
    return ans


def logarithm(a: list[Poly]) -> list[Poly]:
    """Formal logarithm, using f (log f)' = f'."""
    if a[0] != ONE:
        raise ValueError("logarithm needs constant term one")
    ans = [ZERO]
    for n in range(1, len(a)):
        ans.append(a[n]-sum((i*ans[i]*a[n-i] for i in range(1, n)), ZERO)/n)
    return ans


def interpolate(values: list) -> list[Q]:
    """Ordinary coefficients of the polynomial taking values at 0,1,... ."""
    row = list(map(Q, values))
    out = [Q(0)]*len(row)
    choose = [Q(1)]  # binomial(x, j) in the monomial basis
    for j in range(len(values)):
        for i, v in enumerate(choose):
            out[i] += row[0]*v
        row = [b-a for a, b in zip(row, row[1:])]
        choose = [(a-j*b)/(j+1) for a, b in
                  zip([Q(0)]+choose, choose+[Q(0)])]
    return out
