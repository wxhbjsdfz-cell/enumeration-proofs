"""Compute normalized inverse-power corrections from sections 7, 10 and 11.

The lag sums are truncated at --cutoff. These numbers are diagnostics, not
certified enclosures. No high-order terms of the original sequence are fitted.
Only c[1] through c[order+2] are used. Python standard library, 3.10+.
"""
from __future__ import annotations

import argparse
from decimal import Decimal as D, localcontext
from functools import lru_cache
from math import comb, factorial
from hanna import parameters, series


def corrections(s: int, order: int = 3, cutoff: int = 44, digits: int = 44):
    """Return leading-normalized coefficients for c, for a, and four residuals."""
    if order < 0 or cutoff < order+2 or digits < 10:
        raise ValueError("need order >= 0, cutoff >= order+2, digits >= 10")
    with localcontext() as ctx:
        ctx.prec = digits
        r, _, alpha = parameters(s, digits)
        mu = 1 + (1+r)*r*r.exp()
        L = order+1  # one extra degree is needed in the transformed equation
        _, _, c = series(s, L+1)
        fact = [factorial(i) for i in range(cutoff+2)]
        rp = [r**i for i in range(cutoff+1)]
        unit = (D(1),)+(D(0),)*L
        zero = (D(0),)*(L+1)

        def add(p, q):
            return tuple(a+b for a, b in zip(p, q))

        def scale(p, a):
            return tuple(a*b for b in p)

        def shift(p, a):
            if a > L:
                return zero
            return (D(0),)*a + p[:L+1-a]

        def mul(p, q):
            return tuple(sum(p[i]*q[j-i] for i in range(j+1)) for j in range(L+1))

        def linear(p, a, b):
            return add(scale(p, a), shift(scale(p, b), 1))

        def binomial(b, exponent):
            # (1-b z)^exponent
            row = [D(1)]
            for i in range(1, L+1):
                row.append(row[-1] * (i-1-exponent)*b/i)
            return tuple(row)

        @lru_cache(None)
        def normW(h, t, nu):
            # z^(h+t+1) W(1/z-nu, h+1, t+1)
            p = linear(unit, 1, s-nu)
            for a in range(h):
                p = linear(p, 1, -nu-a)
            for i in range(1, t+1):
                p = linear(p, h, (h+1)*(s+1) - h*nu+i)
            return scale(p, D(1)/(fact[h]*fact[t+1]))

        def fixedW(b, h, t):
            # W(b,h+1,t), with t>=1
            q = h*b+(h+1)*(s+1)
            return D((b+s)*comb(b, h)*comb(q+t-1, t-1))/t

        # small[t][e] = [y^e](C/y)^t
        small = [[1]+[0]*L]
        for _ in range(cutoff):
            small.append([sum(c[1+i]*small[-1][e-i] for i in range(e+1))
                          for e in range(L+1)])

        kernels = [zero for _ in range(cutoff+1)]
        for h in range(cutoff):
            for t in range(cutoff-h):
                base = h+t+1
                head = scale(normW(h, t, 0), t+1)
                for e in range(min(L, cutoff-base)+1):
                    b = base+e
                    u = small[t][e]
                    # Sum jV over the ordered small parts, retaining their weights.
                    vec = scale(head, u)
                    if base <= L:
                        const = fixedW(b, h, t) if t else D(1)
                        vec = add(vec, shift(scale(unit, -const*u), base))
                    if t:
                        for i in range(e+1):
                            m = t*c[i+1]*small[t-1][e-i]
                            if m:
                                vec = add(vec, shift(scale(normW(h, t-1, i+1), -m), 1))
                    kernels[b] = add(kernels[b], shift(vec, e))

        common, den = [], unit
        for b in range(cutoff+1):
            if b:
                den = mul(den, binomial(b-1, -1))
            common.append(scale(mul(den, binomial(b, alpha)), rp[b]))
            kernels[b] = mul(kernels[b], common[b])

        # responses[j] is the normalized kernel applied to n^(-j).
        responses = []
        for j in range(order+1):
            p = zero
            for b in range(1, cutoff+1):
                p = add(p, mul(kernels[b], binomial(b, -j)))
            responses.append(shift(p, j))
        check = (responses[0][0]-1, responses[0][1],
                 sum(b*kernels[b][0] for b in range(1, cutoff+1))-mu)
        v = [D(1)]
        for j in range(1, order+1):
            v.append(-sum(v[i]*responses[i][j+1] for i in range(j))/(j*mu))

        # Apply the alternating inverse transform. Group t+e=b before expanding.
        inverse = [zero for _ in range(cutoff+1)]
        falling = unit
        for t in range(cutoff+1):
            if t:
                falling = linear(falling, 1, -(t+1))
            for e in range(min(order, cutoff-t)+1):
                val = D((-1)**t * small[t][e])/fact[t]
                inverse[t+e] = add(inverse[t+e], scale(shift(falling, e), val))
        answer = zero
        for b in range(cutoff+1):
            profile = zero
            for j in range(order+1):
                profile = add(profile, scale(shift(binomial(b, -j), j), v[j]))
            answer = add(answer, mul(mul(inverse[b], common[b]), profile))
        beta = scale(answer, r.exp())[:order+1]
        return tuple(v), beta, check+(beta[0]-1,)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shift", type=int)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--cutoff", type=int, default=44)
    parser.add_argument("--digits", type=int, default=44)
    args = parser.parse_args()
    c, a, err = corrections(args.shift, args.order, args.cutoff, args.digits)
    print("j  v_j  b*_s,j")
    for i, (v, b) in enumerate(zip(c, a)):
        print(i, f"{v:.18g}", f"{b:.18g}")
    print("max absolute residual in mass, first correction, mean, inverse constant")
    print(f"{max(map(abs,err)):.4g}")


if __name__ == "__main__":
    main()
