"""No network, no external library, no floating point."""
from hashlib import sha256
from math import comb
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from discover import recover  # noqa: E402
from recurrence import G, direct, mathar, term, values  # noqa: E402
from relations import basis, evaluate, lag_polynomials, matrix, minor_mod  # noqa: E402

TABLE = "102ec4fdf0b64a23abecfd1ea43f5ddfc0482dd369b3825f3ad6733f85109509"


def columns(N):
    """Accumulate all columns of the defining sum via adjacent binomials."""
    a = [0]*(N+1)
    for k in range(N+1):
        w = comb(2*k+2, k)
        for j in range(min(2*k+2, N-k)+1):
            a[k+j] += w
            w = w*(2*k+2-j)//(j+1)
    return a


def bareiss(M):
    """Independent fraction-free determinant over Z for the three minors."""
    A = [row[:] for row in M]
    prev, sign, size = 1, 1, len(A)
    for k in range(size-1):
        i = next((i for i in range(k, size) if A[i][k]), None)
        if i is None:
            return 0
        if i != k:
            A[i], A[k] = A[k], A[i]
            sign *= -1
        piv = A[k][k]
        for i in range(k+1, size):
            for j in range(k+1, size):
                v, rem = divmod(piv*A[i][j] - A[i][k]*A[k][j], prev)
                if rem:
                    raise ArithmeticError("Bareiss division was not exact")
                A[i][j] = v
        prev = piv
    return sign*A[-1][-1]


class Check(unittest.TestCase):
    def test_sum_and_published_digest(self):
        a = values(1000)
        self.assertEqual(values(-1), [])
        self.assertEqual(values(0), [1])
        self.assertEqual(a, columns(1000))
        self.assertEqual(a[:101], [direct(n) for n in range(101)])
        raw = "".join(f"{i} {v}\n" for i, v in enumerate(a)).encode("ascii")
        self.assertEqual(sha256(raw).hexdigest(), TABLE)

    def test_certificate_including_vanishing_terms(self):
        for n in range(101):
            self.assertEqual(G(n, 0), -48 if n < 2 else 0)
            self.assertEqual(G(n, n+1), 0)
            for k in range(n+3):
                lhs = sum(v*term(n-i, k) for i, v in enumerate(mathar(n)))
                self.assertEqual(lhs, G(n, k+1) - G(n, k), (n, k))

    def test_recover_certificate(self):
        self.assertEqual(recover(), [[-288, 312, -108, 12], [-60, 1394, 172, 12],
                                     [180, 1034, 280, 0]])

    def test_rank_witnesses(self):
        for r, d, omit, result in [(4, 3, None, 29), (6, 1, None, 92), (5, 2, 17, 72)]:
            M = matrix(r, d)
            self.assertEqual(minor_mod(M, omit), result)
            square = [[x for j, x in enumerate(row) if j != omit] for row in M]
            self.assertEqual(bareiss(square) % 101, result)

    def test_spaces_and_residuals(self):
        a = columns(120)
        for r in range(9):
            for d in range(6):
                M = matrix(r, d)
                vectors = list(basis(M))
                self.assertEqual(len(vectors), max(0, (r-3)*d-3), (r, d))
                for v in vectors:
                    self.assertTrue(all(sum(x*y for x, y in zip(v, row)) == 0 for row in M))
                    p = lag_polynomials(v, d)
                    if (r, d) == (5, 2):
                        for n in range(3):
                            self.assertEqual(tuple(evaluate(poly, n) for poly in p), mathar(n))
                    for n in range(max(0, r-3), len(a)):
                        self.assertEqual(sum(evaluate(poly, n)*a[n-i]
                                             for i, poly in enumerate(p) if i <= n), 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
