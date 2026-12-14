"""Recover the certificate from the six conjectured multipliers.

After removing common factorials both sides are polynomials of bidegree at
most (7,6). The 8 by 7 grid is an exact identity test, including grid points
where the original factorial factors vanish.
"""
from math import prod
from recurrence import C, mathar
from relations import basis


def fall(x, j):
    return prod(x-i for i in range(j))


def recover():
    equations = []
    for n in range(8):
        for k in range(7):
            u, v = n-k, 3*k+7-n
            lhs = (k+1)*sum(p*fall(u, i)*fall(v, 5-i)
                            for i, p in enumerate(mathar(n)))
            forward = (k+2)*4*(2*k+3)**2*u
            current = (k+2)*fall(v, 3)
            row = [n**i * (forward*(k+1)**j - current*k**j)
                   for j in range(3) for i in range(4)]
            equations.append(row + [-lhs])
    vector, = basis(equations)
    if vector[-1] != 1:
        raise ArithmeticError("unexpected normalization")
    for n in range(4):
        for k in range(3):
            if C(n, k) != sum(vector[4*j+i]*n**i*k**j
                              for j in range(3) for i in range(4)):
                raise ArithmeticError("recovered certificate differs from C")
    return [vector[i:i+4] for i in (0, 4, 8)]


if __name__ == "__main__":
    for j, p in enumerate(recover()):
        print(f"[k^{j}] C in ascending powers of n: {p}")
