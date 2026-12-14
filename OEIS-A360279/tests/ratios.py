"""Out-of-sample check of inverse-power coefficients using successive ratios.

No amplitude from a data fit is used. Supply --data with the seven local files
for faster verification, or omit it to regenerate the coefficients from scratch.
"""
from decimal import Decimal as D, localcontext
import argparse
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from hanna import IDS, parameters, series  # noqa: E402
from corrections import corrections  # noqa: E402
from exact import enclosure, numerators, prefix  # noqa: E402


def profile(v, n):
    return sum(b / D(n)**j for j, b in enumerate(v))


def ratio_errors(s, a, beta, n):
    _, d, alpha = parameters(s)
    actual = D(a[n])/(n*a[n-1])
    uncorrected = d*(D(n)/(n-1))**alpha
    return [abs(actual - uncorrected*profile(beta[:k+1], n)/profile(beta[:k+1], n-1))
            for k in range(len(beta))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path)
    args = parser.parse_args()
    refs = {f: h for h, f in (row.split() for row in
            (ROOT / "results" / "bfiles.sha256").read_text().splitlines())}
    polynomials = numerators(5)[1]
    print("id,s,n,b1,b2,b3,b4,b5,error0,error1,error2,error3,error4,error5,"
          "cutoff_change,cutoff60_vs_exact")
    with localcontext() as ctx:
        ctx.prec = 50
        for s, name in IDS.items():
            if args.data:
                file = "b" + name[1:] + ".txt"
                raw = (args.data/file).read_bytes()
                if hashlib.sha256(raw).hexdigest() != refs[file]:
                    raise ValueError(f"unexpected data file {file}")
                a = [int(row.split()[1]) for row in raw.splitlines()]
            else:
                a = series(s, 300)[0]
            _, v, _ = corrections(s, 3, 48, 50)
            _, w, err = corrections(s, 3, 60, 50)
            change = max(abs(x-y) for x, y in zip(v, w))
            if max(map(abs, err)) >= D("1e-24") or change >= D("2e-15"):
                raise ArithmeticError("check lag truncation and precision")
            # Section 14 accounts for all lags. Compare its first three
            # corrections with the separate implementation at cutoff 60.
            exact = [D(1)] + [D(prefix(enclosure(polynomials[j], s, 3*j), 50))
                              for j in range(1, 6)]
            discrepancy = max(abs(x-y) for x, y in zip(exact, w))
            if discrepancy >= D("1e-18"):
                raise ArithmeticError("the two correction algorithms disagree")
            for n in (100, 200, 300):
                errors = ratio_errors(s, a, exact, n)
                if n == 300 and (errors[3] >= errors[0]/1000 or errors[5] >= D("1.67e-11")):
                    raise ArithmeticError("unexpected relative accuracy")
                print(name, s, n, *(f"{x:.12f}" for x in exact[1:]),
                      *(f"{e:.6e}" for e in errors), f"{change:.3e}",
                      f"{discrepancy:.3e}", sep=",", flush=True)


if __name__ == "__main__":
    main()
