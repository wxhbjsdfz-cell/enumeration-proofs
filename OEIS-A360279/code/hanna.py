"""Exact coefficients for Hanna's family and numerical evaluation of its exponents.

Python 3.10+, standard library only. Both coefficient algorithms use integer arithmetic.
Final divisions are checked for exactness. Decimal arithmetic is reserved for diagnostics.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from math import comb, factorial, lcm

IDS = {-1: "A360231", 0: "A302702", 1: "A302703", 2: "A360234",
       3: "A360235", 4: "A360236", 5: "A360237"}


def exact(num: int, den: int) -> int:
    q, r = divmod(num, den)
    if r:
        raise ArithmeticError(f"unexpected remainder {r} modulo {den}")
    return q


def _parameters(s: int, limit: int) -> None:
    if not isinstance(s, int) or not isinstance(limit, int) or s < -1 or limit < 0:
        raise ValueError("expected an integer shift >= -1 and a nonnegative limit")


def series(s: int, limit: int) -> tuple[list[int], list[int], list[int]]:
    """Return A, B, C through limit by the transformed recurrence in the paper.

    powers[m][j] = [y^m] C(y)^j.  The j=0 column has one nonzero entry.
    The constant term in each b_n for n>0 comes from k=n, separately.
    O(limit^3) arithmetic operations and O(limit^2) integers.
    """
    _parameters(s, limit)
    a, b, c = [1], [1], [0]
    powers = [[1]]
    # Clear denominators of W and of the Lagrange inversion weights.
    scale = lcm(*range(1, limit + 1))
    divs = [0] + [scale // j for j in range(1, limit + 1)]
    for n in range(1, limit + 1):
        bn = scale
        choose_h = 1
        for k in range(1, n):
            D = (k - 1)*n + k*(s + 1)
            m = n - k
            # j * W(n,k,j) = (n+s) binom(n,k-1) binom(D+j-1,j-1).
            part, rising = 0, 1
            row = powers[m]
            for j in range(1, m + 1):
                part += rising * row[j] * divs[j]
                rising = rising * (D + j) // j
            bn += (n + s) * choose_h * part
            choose_h = choose_h * (n - k + 1) // k
        b.append(exact(bn, scale))
        c.append(b[n] - sum(c[i]*b[n-i] for i in range(1, n)))
        if c[n] < 1:
            raise ArithmeticError("positive recurrence violated")
        row = [0, c[n]]
        for j in range(2, n+1):
            row.append(sum(c[i]*powers[n-i][j-1] for i in range(1, n-j+2)))
        powers.append(row)
        if n == 1:
            a.append(1)
        else:
            an = sum((-1)**t * comb(n-2, t) * divs[t+1] * row[t+1]
                     for t in range(n-1))
            a.append(exact(an, scale))
    return a, b, c


def direct(s: int, limit: int) -> list[int]:
    """Solve the original diagonal equation, without B, C or inversion.

    With U=A-1, update [x^m]U^j first for j>=2, then solve for a_m.
    The extra factor n+1 is left in place until the final subtraction.
    """
    _parameters(s, limit)
    a, powers = [1], [[1]]
    for n in range(1, limit + 1):
        row = [0, 0]
        for j in range(2, n+1):
            row.append(sum(a[i] * powers[n-i][j-1] for i in range(1, n-j+2)))
        lhs = sum(comb(n+1, j) * row[j] for j in range(2, n+1))
        rhs = 0
        for k in range(1, n+1):
            exponent = k * (n + s)
            coeff = sum(comb(exponent, j)*value
                        for j, value in enumerate(powers[n-k]))
            rhs += comb(n+1, k)*coeff
        row[1] = exact(rhs-lhs, n+1)
        powers.append(row)
        a.append(row[1])
    return a


def parameters(s: int, digits: int = 50) -> tuple[Decimal, Decimal, Decimal]:
    """Numerical (rho, d, alpha_s) by Newton iteration with guard digits."""
    _parameters(s, 0)
    if digits < 8:
        raise ValueError("use at least eight significant digits")
    with localcontext() as ctx:
        ctx.prec = digits + 12
        r = Decimal("0.47")
        for _ in range(digits.bit_length() + 4):
            t = r * r.exp()
            # log P(r) = log r + r exp(r)
            r -= (r.ln() + t) * r / (1 + (1+r)*t)
        t = r*r.exp()
        mu = 1 + (1+r)*t
        alpha = (s*(1+r) + (1+(s+3)*r*(1+r))*t + (r+r*r/2)*t*t) / mu
        d = 1/r
        ctx.prec = digits
        return +r, +d, +alpha


def diagnostics(s: int, a: list[int], c: list[int], digits: int = 42):
    """Effective growth, power and amplitudes. These estimates are not bounds."""
    with localcontext() as ctx:
        ctx.prec = digits
        rho, d, alpha = parameters(s, digits+8)
        for n in range(2, len(a)):
            if a[n-1] == 0:
                raise ArithmeticError("ratio undefined")
            ratio = Decimal(a[n]) / (n*a[n-1])
            scale = Decimal(factorial(n)) * d**n * Decimal(n)**alpha
            yield n, ratio, n*(ratio/d-1), a[n]/scale, Decimal(a[n])/c[n]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shift", type=int)
    parser.add_argument("limit", type=int)
    parser.add_argument("--diagnostics", action="store_true")
    parser.add_argument("--direct", action="store_true", help="also use the defining identity")
    args = parser.parse_args()
    a, _, c = series(args.shift, args.limit)
    if args.direct and a != direct(args.shift, args.limit):
        raise ArithmeticError("the two methods disagree")
    if args.diagnostics:
        rho, d, alpha = parameters(args.shift)
        print(f"rho = {rho}\nd   = {d}\nalpha = {alpha}")
        print("n ratio effective_alpha amplitude a_over_c")
        for n, *values in diagnostics(args.shift, a, c):
            print(n, *(f"{v:.14g}" for v in values))
    else:
        for i, value in enumerate(a):
            print(i, value)


if __name__ == "__main__":
    main()
