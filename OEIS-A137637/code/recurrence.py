"""OEIS A137637. Integer sum, Mathar recurrence and an exact telescoper."""
from __future__ import annotations

import argparse
from fractions import Fraction
from math import comb, factorial


def term(n: int, k: int) -> int:
    if not 0 <= k <= n:
        return 0
    return comb(2*k+2, k)*comb(2*k+2, n-k)


def direct(n: int) -> int:
    return sum(term(n, k) for k in range(n + 1))


def mathar(n: int) -> tuple[int, ...]:
    return (-(n+2)*(73*n-24), 2*(70*n*n+184*n+211), 1113*n*n+126*n+604,
            4*(456*n*n-525*n+122), 4*(310*n*n-696*n+291), 2*(79*n-63)*(2*n-5))


def values(limit: int) -> list[int]:
    """Compute all values through limit, solving the recurrence from n=2."""
    if limit < 0:
        return []
    a = [1, 6][:limit+1]
    for n in range(2, limit + 1):
        p = mathar(n)
        total = sum(p[j]*a[n-j] for j in range(1, min(5, n)+1))
        answer, rem = divmod(-total, p[0])
        if rem:
            raise ArithmeticError(f"division failed at {n}")
        a.append(answer)
    return a


def C(n: int, k: int) -> int:
    return ((280*n*n+1034*n+180)*k*k
            + (12*n**3+172*n*n+1394*n-60)*k + 12*(n-2)*(n-3)*(n-4))


def G(n: int, k: int) -> Fraction:
    """Boundary-safe certificate, with reciprocal factorial zero on negatives."""
    if k < 0:
        raise ValueError("k must be nonnegative")
    if n-k < 0 or 3*k+4-n < 0:
        return Fraction(0)
    top = (factorial(2*k+2)//factorial(k+1))**2 * C(n, k)
    return Fraction(top, factorial(n-k)*factorial(3*k+4-n))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("limit", type=int)
    parser.add_argument("--direct", action="store_true")
    args = parser.parse_args()
    if args.limit < 0:
        parser.error("choose a nonnegative limit")
    seq = map(direct, range(args.limit+1)) if args.direct else values(args.limit)
    for n, value in enumerate(seq):
        print(n, value)


if __name__ == "__main__":
    main()
