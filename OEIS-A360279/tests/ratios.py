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
    print("id,s,n,b1,b2,b3,error0,error1,error2,error3,cutoff_change")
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
            for n in (100, 200, 300):
                errors = ratio_errors(s, a, w, n)
                if n == 300 and errors[-1] >= errors[0]/1000:
                    raise ArithmeticError("unexpected relative accuracy")
                print(name, s, n, *(f"{x:.12f}" for x in w[1:]),
                      *(f"{e:.6e}" for e in errors), f"{change:.3e}", sep=",", flush=True)


if __name__ == "__main__":
    main()
