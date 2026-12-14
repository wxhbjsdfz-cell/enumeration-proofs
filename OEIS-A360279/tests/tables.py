"""Long check against the seven OEIS data files. No network access."""
import argparse
import hashlib
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from hanna import IDS, diagnostics, parameters, series  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, help="also check local OEIS b-files byte for byte")
    ap.add_argument("--shift", type=int, choices=IDS, help="run just one shift")
    opts = ap.parse_args()
    refs = {f: h for h, f in (ln.split() for ln in
            (ROOT / "results" / "bfiles.sha256").read_text().splitlines())}
    print("id,s,n,ratio,effective_alpha,alpha,scaled_a,a_over_c")
    for s, name in IDS.items():
        if opts.shift is not None and s != opts.shift:
            continue
        limit = 400 if s == -1 else 300
        file = "b" + name[1:] + ".txt"
        a, _, c = series(s, limit)
        raw = "".join(f"{i} {v}\n" for i, v in enumerate(a)).encode("ascii")
        if hashlib.sha256(raw).hexdigest() != refs[file]:
            raise ValueError(f"digest mismatch for {file}")
        if opts.data is not None and (opts.data / file).read_bytes() != raw:
            raise ValueError(f"bytes differ for {file}")
        print(f"{name} matched for 0..{limit}", file=sys.stderr, flush=True)
        alpha = parameters(s)[2]
        for n, ratio, exponent, amplitude, ac in diagnostics(s, a, c):
            if n in (50, 100, 200, 300, 400):
                print(f"{name},{s},{n},{ratio:.14f},{exponent:.14f},{alpha:.14f},"
                      f"{amplitude:.14g},{ac:.14f}", flush=True)


if __name__ == "__main__":
    main()
