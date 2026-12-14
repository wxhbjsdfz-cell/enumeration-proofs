"""Run the two Python test suites and compare regenerated evidence.

By default this is a short offline check. --full also recomputes all long
tables. --data DIR implies --full and requires all eight local OEIS b-files.
"""
import argparse
from difflib import unified_diff
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
ROW = ROOT / "OEIS-A137637"
GROWTH = ROOT / "OEIS-A360279"


def run(cwd: Path, *args: str, expected: Path | None = None) -> None:
    print(f"[{cwd.name}] python {' '.join(args)}", flush=True)
    res = subprocess.run([sys.executable, "-B", *args], cwd=cwd, check=True,
                         stdout=subprocess.PIPE if expected else None)
    if expected:
        before = expected.read_text(encoding="ascii").splitlines()
        after = res.stdout.decode("ascii").splitlines()
        if before != after:
            diff = unified_diff(before, after, fromfile=expected.name, tofile="computed", n=1)
            raise SystemExit("\n".join(list(diff)[:15]))
        print(f"  matched {expected.name} ({len(after)} lines)", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true", help="recompute both long tables")
    ap.add_argument("--data", type=Path, help="also check against local OEIS b-files")
    opts = ap.parse_args()
    data = opts.data.resolve() if opts.data else None
    extra = ["--data", str(data)] if data else []
    run(ROW, "tests/test_recurrence.py")
    run(ROW, "code/relations.py", expected=ROW / "results/relations.txt")
    if data:
        run(ROW, "code/recurrence.py", "1000", expected=data / "b137637.txt")
    run(GROWTH, "tests/test_growth.py")
    run(GROWTH, "tests/test_exact.py")
    run(GROWTH, "code/certify.py", expected=GROWTH / "results/bracket.txt")
    if opts.full or data:
        run(GROWTH, "code/exact.py", "--order", "5", "--places", "50",
            expected=GROWTH / "results/corrections.csv")
        run(GROWTH, "tests/tables.py", *extra, expected=GROWTH / "results/diagnostics.csv")
        run(GROWTH, "tests/ratios.py", *extra, expected=GROWTH / "results/ratios.csv")
    print("All requested Python checks passed.")


if __name__ == "__main__":
    main()
