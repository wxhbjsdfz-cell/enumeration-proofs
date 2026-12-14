"""Exact rank certificates and a basis for every order/degree box of A137637.

Polynomials are coefficient lists, constant first. Column (i,j) represents
x^i theta^j, hence contributes (n-i)^j times a[n-i]. No sequence terms enter
the construction. Only the Python standard library is used.
"""
from __future__ import annotations

from fractions import Fraction
from functools import reduce
from math import comb, gcd, lcm
import argparse


def add(*parts):
    result = [0] * max((len(p) for p in parts), default=0)
    for poly in parts:
        for j, a in enumerate(poly):
            result[j] += a
    return result


def mul(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return result


def scale(p, c):
    return [a*c for a in p]


def theta(p):
    return [i*a for i, a in enumerate(p)]


D = [1, -4, -8, -4]
E = mul([1, 1], D)
H = add(scale(E, -2), scale([0]+D, -2),
        scale(mul([1, 1], [a//2 for a in theta(D)]), -1))
P = [1, -2, -4, -2]


def matrix(r, d):
    """Matrix of x^i E^(d-j) Q_j in the monomial basis."""
    if min(r, d) < 0:
        raise ValueError("negative order or degree")
    Q, powers = [P], [[1]]
    for j in range(d):
        Q.append(add(mul(E, theta(Q[j])),
                     mul(add(H, scale(theta(E), -j)), Q[j])))
        powers.append(mul(E, powers[-1]))
    bases = [mul(powers[d-j], Q[j]) for j in range(d+1)]
    columns = [[0]*i + b + [0]*(r-i) for i in range(r+1) for b in bases]
    return [list(row) for row in zip(*columns, strict=True)]


def minor_mod(M, omit=None, prime=101):
    """Determinant modulo prime of a full-row square minor."""
    A = [[x % prime for i, x in enumerate(row) if i != omit] for row in M]
    n = len(A)
    if any(len(row) != n for row in A):
        raise ValueError("expected a square minor")
    det = 1
    for j in range(n):
        pivot = next((i for i in range(j, n) if A[i][j]), None)
        if pivot is None:
            return 0
        if j != pivot:
            A[j], A[pivot] = A[pivot], A[j]
            det = -det
        det = det*A[j][j] % prime
        inv = pow(A[j][j], -1, prime)
        for i in range(j+1, n):
            f = A[i][j]*inv
            for k in range(j, n):
                A[i][k] = (A[i][k]-f*A[j][k]) % prime
    return det % prime


def basis(M):
    """Primitive integer representatives for a rational nullspace basis."""
    A = [list(map(Fraction, row)) for row in M]
    height, width = len(A), len(A[0])
    pivots = []
    for j in range(width):
        row = len(pivots)
        i = next((i for i in range(row, height) if A[i][j]), None)
        if i is None:
            continue
        A[i], A[row] = A[row], A[i]
        a = A[row][j]
        A[row] = [v/a for v in A[row]]
        for i in range(height):
            if i != row and A[i][j]:
                a = A[i][j]
                A[i] = [v-a*w for v, w in zip(A[i], A[row])]
        pivots.append(j)
    for free in sorted(set(range(width)) - set(pivots)):
        v = [Fraction(0)]*width
        v[free] = Fraction(1)
        for i, p in enumerate(pivots):
            v[p] = -A[i][free]
        den = lcm(*(q.denominator for q in v))
        integers = [int(den*q) for q in v]
        divisor = reduce(gcd, integers)
        yield [v // divisor for v in integers]


def lag_polynomials(vector, d):
    """Change (n-i)^j coefficients back to ordinary polynomials in n."""
    polys = []
    for i in range(len(vector)//(d+1)):
        block = vector[i*(d+1):(i+1)*(d+1)]
        polys.append([sum(block[j]*comb(j, a)*(-i)**(j-a) for j in range(a, d+1))
                      for a in range(d+1)])
    return polys


def evaluate(p, n):
    return sum(v*n**i for i, v in enumerate(p))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("order", type=int, nargs="?")
    parser.add_argument("degree", type=int, nargs="?")
    args = parser.parse_args()
    if (args.order is None) != (args.degree is None):
        parser.error("give both order and degree or neither")
    if args.order is None:
        for r, d, omit in [(4, 3, None), (6, 1, None), (5, 2, 17)]:
            M = matrix(r, d)
            print(f"r={r} d={d} size={len(M)}x{len(M[0])} omit={omit} "
                  f"det_mod_101={minor_mod(M, omit)}")
        boxes = [(4, 4), (5, 2), (7, 1)]
    else:
        boxes = [(args.order, args.degree)]
    for r, d in boxes:
        M = matrix(r, d)
        solutions = list(basis(M))
        print(f"r={r} d={d} dimension={len(solutions)}")
        for vector in solutions:
            print("  coefficients in ascending powers of n, one list per lag")
            for i, poly in enumerate(lag_polynomials(vector, d)):
                print(f"  p_{i} = {poly}")


if __name__ == "__main__":
    main()
