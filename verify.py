"""Reproduce the finite calculations in the public value-set snapshot.

Default: Python standard library only. --windows adds NumPy. --sieve runs
the full 24,000 screen, which may take considerably longer.
"""
import argparse
import ast
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = ROOT / "checks"
EXPECTED = CHECKS / "results"


def run(name, *args):
    print("Running", name, *args, flush=True)
    result = subprocess.run(
        [sys.executable, "-B", "-X", "utf8", str(CHECKS / name), *args],
        cwd=ROOT, capture_output=True, encoding="utf-8", check=True,
    )
    print(result.stdout, end="")
    return result.stdout.strip()


def compare(name, output):
    expected = (EXPECTED / name).read_text(encoding="utf-8").strip()
    if output != expected:
        raise SystemExit(f"Output differs from {name}")


def audit_windows(lines, extra):
    # V2-054 section 4 specifies which of O,Q,R,V applies to each short case.
    # Indexing the tuple below starts at zero. The other columns are diagnostics.
    cols = {"PP5":3, "U5":3, "U5h":3, "J5":0, "J5h":0, "J5r":1}
    maxima = {}
    counts = {}
    for row in lines.splitlines():
        label, data = row.split(maxsplit=1)
        if label in cols:
            score = list(map(int, data.split()))[cols[label]]
        else:
            count, pair = data.split(maxsplit=1)
            counts[label] = int(count)
            score, word = ast.literal_eval(pair)
        maxima[label] = score
    assert counts == {"HP":352, "P":68, "H":76}
    assert set(maxima) == set(cols) | set(counts)
    assert max(maxima.values()) == 166275249 and 6*max(maxima.values()) < 10**9
    rows = [row.split(maxsplit=2) for row in extra.splitlines()]
    assert len(rows) == 3 and all(v[:2] == ["HPX", "1866"] for v in rows)
    values = [ast.literal_eval(v[2])[0] for v in rows]
    assert values == [123715482, 124505783, 122038236]
    assert 8*max(values) < 10**9


def audit_sieve(lines):
    raw = lines.splitlines()
    assert len(raw) == 4 and raw[-1] == "UNRESOLVED"
    n, counts = raw[0].split(maxsplit=1)
    assert int(n) == 24000
    assert ast.literal_eval(counts) == dict(templates=603, max_degree=200,
        orders=2724, complete=2, passes=2, distinct_n=47)
    profiles = [ast.literal_eval(r) for r in raw[1:-1]]
    assert {x for x, _ in profiles} == {
        (22800, 5, 6, 5, (2, 2, 190), (2,)),
        (22800, 5, 4, 15, (2, 190), (2,)),
    }
    assert all(z == [((6, 9, 10, 15, 25, 57, 128), 4)] for _, z in profiles)
    print("Expected two survivors. The exclusion uses V5-006 section 4.")


def main():
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Use Python 3.10+ without -O or PYTHONOPTIMIZE")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", action="store_true")
    parser.add_argument("--sieve", action="store_true")
    args = parser.parse_args()
    for name in ["examples", "fibers", "degree12", "margins", "residual"]:
        compare(name + ".txt", run(name + ".py"))
    if args.windows:
        first = run("V2-054.py")
        second = run("V2-057.py")
        compare("V2-054.txt", first)
        compare("V2-057.txt", second)
        audit_windows(first, second)
    if args.sieve:
        hist = run("original/check.py")
        assert (CHECKS / "original-log.txt").read_text(encoding="utf-8").strip().endswith(hist)
        audit_sieve(run("original/V5-005-check.py", "24000"))
    print("PASS: selected finite calculations only.")


if __name__ == "__main__":
    main()
