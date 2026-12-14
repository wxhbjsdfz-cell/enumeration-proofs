"""Validate a decimal bracket for d by rational arithmetic only.

For x > 1, log(x)=2*atanh((x-1)/(x+1)). Both positive series in this
calculation have explicit geometric majorants for their omitted tails.
"""
from fractions import Fraction as Q

from hanna import parameters


def log_bounds(x: Q, terms: int) -> tuple[Q, Q]:
    if x < 1 or terms < 1:
        raise ValueError
    v = (x-1)/(x+1)
    total = Q(0)
    p = v
    for k in range(terms):
        total += 2*p/(2*k+1)
        p *= v*v
    return total, total + 2*p/((2*terms+1)*(1-v*v))


def exp_bounds(x: Q, terms: int) -> tuple[Q, Q]:
    if not 0 <= x <= 1 or terms < 1:
        raise ValueError
    total = Q(0)
    p = Q(1)
    for k in range(terms):
        total += p
        p *= x/(k+1)
    return total, total + p/(1-x/(terms+1))


def residual(x: Q, terms: int) -> tuple[Q, Q]:
    low, high = log_bounds(x, terms)
    left, right = exp_bounds(1/x, terms)
    return x*low-right, x*high-left


def bracket(places: int = 75, terms: int = 110) -> tuple[int, int, int]:
    """The untrusted Newton estimate proposes endpoints. Fractions prove signs."""
    if places < 1:
        raise ValueError
    d = parameters(0, places+18)[1]
    scale = 10**places
    value = Q(d)*scale
    lo = value.numerator // value.denominator
    hi = lo + 1
    if not (residual(Q(lo, scale), terms)[1] < 0 < residual(Q(hi, scale), terms)[0]):
        raise ArithmeticError("bracket not certified")
    return lo, hi, scale


if __name__ == "__main__":
    lo, hi, scale = bracket()
    print(f"{lo}/{scale} < d")
    print(f"d < {hi}/{scale}")
    print("Exact endpoint signs verified with 110 terms for each series.")
