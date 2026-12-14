"""All-lag formulas for the asymptotic corrections, by exact polynomial algebra.

The output polynomials V[j], A[j] are the numerators after multiplication by
mu^(3*j). Their variables x,T,s stand for rho, rho*exp(rho), shift. The default
mode uses rational bounds to certify the displayed decimal prefixes.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, lcm
from hanna import IDS, series
from certify import bracket, log_bounds
from polynomial import Poly, ONE, ZERO, S, X, T, exponential, logarithm, multiply, interpolate

MU = 1 + (1+X)*T
NUM = S*(1+X) + (1+(S+3)*X*(1+X))*T + (X+X**2/2)*T**2  # mu * alpha_s
SIGMA2 = (1+3*X+X**2)*T
TOP = ((1+2*X)*MU**2-SIGMA2)/2


def series_polynomials(limit):
    """B and C at x*z. Degrees in s at index n>0 are at most n-1."""
    samples = [series(s, limit) for s in range(limit)]

    def extract(i, n):
        values = [row[i][n] for row in samples[:n]]
        return Poly({(n, 0, k): w for k, w in enumerate(interpolate(values))})

    b = [ONE]+[extract(1, n) for n in range(1, limit+1)]
    c = [ZERO]+[extract(2, n) for n in range(1, limit+1)]
    return b, c


def raw_kernels(order):
    """Return F,G,J with K=Phi(x)*F+G and inverse kernel exp(-x)*J.

    All series here are in z=1/n. At fixed z order, the dependence on x
    retains the contributions from every possible lag.
    """
    b, c = series_polynomials(order+1)
    log_b = logarithm(b)
    log_div = log_b[1:]  # log B(xz) / z
    if log_div[0] != X:
        raise ArithmeticError("unexpected linear coefficient")

    def head(i):
        # H_{1/z-i}(xz) divided by Phi(x)
        length = order-i+1
        inner = [ZERO]+[log_div[j] + (S+1-i)*log_b[j] for j in range(1, length)]
        log_factor = logarithm([ONE]+[T*u for u in exponential(inner)])
        e = [ZERO]+[log_factor[j+1] - i*log_factor[j] + (S+2)*log_b[j]
                    for j in range(1, length)]
        return multiply([ONE, S-i], exponential(e), length)

    f = head(0)
    for i in range(1, order+1):
        for j, coefficient in enumerate(head(i)):
            f[i+j] -= c[i]*coefficient
    g = [ZERO]+[-v for v in b[1:order+1]]
    inv = exponential([ZERO]+[2*log_b[i]-log_div[i] for i in range(1, order+1)])
    return f, g, inv


@lru_cache(None)
def factorial_factor(q):
    """M_q(b) = [z^q] product_{a=0}^{b-1} (1-az)^(-1), a polynomial of degree <= 2q."""
    values = []
    row = [1]+[0]*q
    for b in range(2*q+1):
        values.append(row[q])
        for i in range(1, q+1):
            row[i] += b*row[i-1]
    return tuple(interpolate(values))


def moments(nums, log_derivative):
    """D[q,k] after removing the common analytic factor.

    Apply all derivatives before evaluating x at rho. For Phi, exp(-x)
    and 1, the logarithmic Euler derivatives are MU, -X and 0.
    """
    order = len(nums)-1
    jets = []
    for a, p in enumerate(nums):
        jet = [p]
        for _ in range(2*(order-a)):
            jet.append(jet[-1].theta()+log_derivative*jet[-1])
        jets.append(jet)
    return [[sum((w*jets[a][k+l]
                  for a in range(q-k+1)
                  for l, w in enumerate(factorial_factor(q-k-a)) if w), ZERO)
             for k in range(q+1)] for q in range(order+1)]


def responses(components, order):
    """R[i,q] or S[i,q], including the factor mu^q and the shift of exponent by i."""
    total = [[ZERO]*(q+1) for q in range(order+1)]
    for nums, log_derivative in components:
        table = moments(nums[:order+1], log_derivative)
        for q, row in enumerate(table):
            for k, value in enumerate(row):
                total[q][k] += value
    out = {}
    powers = [MU**j for j in range(order+1)]
    for i in range(order+1):
        factors = [ONE]
        for k in range(1, order-i+1):
            factors.append(factors[-1]*((i+k-1)*MU-NUM)/k)
        for q in range(order-i+1):
            out[i, q] = sum((v*factors[k]*powers[q-k]
                             for k, v in enumerate(total[q])), ZERO)
    return out


def numerators(order):
    """Return the exact polynomial numerators V_j and A_j through given order."""
    if order < 0:
        raise ValueError("order must be nonnegative")
    f, g, inv = raw_kernels(order+1)
    r = responses([(f, MU), (g, ZERO)], order+1)
    back = responses([(inv, -X)], order)
    for i in range(order+1):
        if r[i, 0] != ONE or r[i, 1] != i*MU**2 or back[i, 0] != ONE:
            raise ArithmeticError("the mass, first moment or inverse normalization failed")
    v, a = [ONE], [ONE]
    for j in range(1, order+1):
        v.append(-sum((v[i]*r[i, j+1-i]*MU**(2*(j-1-i))
                       for i in range(j)), ZERO)/j)
        a.append(sum((v[i]*back[i, j-i]*MU**(2*(j-i)) for i in range(j+1)), ZERO))
        for p in (v[j], a[j]):
            if p.degree_s() != 2*j or p.coeff_s(2*j) != TOP**j/factorial(j):
                raise ArithmeticError("unexpected polynomial degree or leading coefficient")
    return v, a


@lru_cache(None)
def constants():
    """Enclosures for x=rho, T=log(d), mu using only rational signs."""
    lo, hi, scale = bracket()
    d0, d1 = Q(lo, scale), Q(hi, scale)
    x0, x1 = Q(int(scale/d1), scale), Q(int(scale/d0)+1, scale)
    t0, t1 = log_bounds(d0, 110)[0], log_bounds(d1, 110)[1]
    # Round outward to keep powers of T small in bit size.
    t0 = Q(int(t0*scale), scale)
    t1 = Q(int(t1*scale)+1, scale)
    return x0, x1, t0, t1, 1+(1+x0)*t0, 1+(1+x1)*t1


def enclosure(p, shift, power):
    """Enclose p(rho,T,shift) / mu^power, respecting all signs."""
    x0, x1, t0, t1, m0, m1 = constants()
    # Use one denominator for every monomial, then divide by mu^power.
    den, terms = p.integer_terms()
    scale = lcm(*(q.denominator for q in (x0, x1, t0, t1)))
    degree = max((i+j for (i, j, _), _ in terms), default=0)
    xp, xq, tp, tq, sp = [[int(q*scale)**i for i in range(degree+1)]
                           for q in (x0, x1, t0, t1, Q(1))]
    lo, hi = 0, 0
    for (i, j, k), c in terms:
        w = c*shift**k*sp[degree-i-j]
        if w >= 0:
            lo += w*xp[i]*tp[j]
            hi += w*xq[i]*tq[j]
        else:
            lo += w*xq[i]*tq[j]
            hi += w*xp[i]*tp[j]
    low, high = Q(lo, den*sp[-1]), Q(hi, den*sp[-1])
    return low/(m1 if low >= 0 else m0)**power, high/(m0 if high >= 0 else m1)**power


def prefix(interval, places):
    """A certified decimal prefix, always truncated towards zero."""
    lo, hi = interval
    scale = 10**places
    a, b = int(lo*scale), int(hi*scale)
    if lo > hi or a != b or lo*hi < 0:
        raise ArithmeticError("insufficient precision for the requested prefix")
    whole, frac = divmod(abs(a), scale)
    return f"{'-' if a < 0 else ''}{whole}.{frac:0{places}d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--order", type=int, default=3)
    ap.add_argument("--places", type=int, default=40)
    ap.add_argument("--shift", type=int, help="evaluate one integer s >= -1 instead of all seven")
    ap.add_argument("--polynomials", action="store_true",
                    help="emit exact numerator coefficients in x,T,s as CSV")
    opt = ap.parse_args()
    if opt.places < 1:
        ap.error("places must be positive")
    if opt.shift is not None and (opt.shift < -1 or opt.polynomials):
        ap.error("use --shift with s >= -1 in decimal output mode")
    v, a = numerators(opt.order)
    if opt.polynomials:
        print("series,j,x_power,T_power,s_power,coefficient")
        for name, vector in [("V", v), ("A", a)]:
            for n, p in enumerate(vector):
                for (i, j, k), value in sorted(p.terms.items()):
                    print(name, n, i, j, k, value, sep=",")
    else:
        print("id", "s", "alpha", *(f"b{i}" for i in range(1, len(a))), sep=",")
        for s in (IDS if opt.shift is None else [opt.shift]):
            name = IDS.get(s, "")
            fields = [enclosure(NUM, s, 1)] + [enclosure(a[i], s, 3*i)
                                               for i in range(1, len(a))]
            print(name, s, *(prefix(q, opt.places) for q in fields), sep=",")


if __name__ == "__main__":
    main()
