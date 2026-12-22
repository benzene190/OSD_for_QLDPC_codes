"""Rebuild or smoke-test the fixed-size BB144 quantum memory experiments."""
import argparse
import csv
from itertools import zip_longest
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
REP = ROOT / "replication"
BP = ROOT / "bp_osd"
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1")
for flag in ("PYTHONOPTIMIZE", "SKIP_VALID", "MEAN"):
    ENV.pop(flag, None)


def run(args, cwd, output=None):
    cmd = [str(x) for x in args]
    if output is None:
        subprocess.run(cmd, cwd=cwd, env=ENV, check=True)
    else:
        with output.open("wb") as out:
            subprocess.run(cmd, cwd=cwd, env=ENV, stdout=out, check=True)


def compare_csv(actual, reference):
    """Compare CSV fields, ignoring platform-specific line endings."""
    with actual.open(encoding="utf-8", newline="") as lhs, \
            reference.open(encoding="utf-8", newline="") as rhs:
        for i, (a, b) in enumerate(zip_longest(csv.reader(lhs), csv.reader(rhs)), 1):
            if a != b:
                raise ValueError(f"{actual.name}, row {i}: generated {a!r}, expected {b!r}")
    print(f"Verified {actual.name}", flush=True)


def reproduce():
    dest = REP / "rerun"
    dest.mkdir(exist_ok=True)
    run([sys.executable, REP / "bb144_compare.py"], dest, dest / "main.csv")
    run([sys.executable, REP / "heuristics.py"], dest)
    run([sys.executable, REP / "data.py"], dest)
    for name in ("main.csv", "lists.csv", "heuristics.csv", "simulated.csv"):
        compare_csv(dest / name, REP / "results" / name)
    print("Replication passed. Outputs are in replication/rerun/.")


def native_smoke():
    with tempfile.TemporaryDirectory(prefix="bb144-") as temp:
        folder = Path(temp)
        run([sys.executable, BP / "bb144.py"], folder)
        run([sys.executable, BP / "pairs.py"], folder, folder / "pairs.txt")
        for name in ("bb144.dat", "pairs.txt"):
            if (folder / name).read_text() != (BP / "results" / name).read_text():
                raise ValueError(f"Mismatch in {name}")
        exe = folder / "bb"
        run([ENV.get("CXX", "c++"), "-std=c++17", "-O3", "-Wall", "-Wextra",
             BP / "bb.cpp", "-o", exe], folder)
        out = folder / "smoke.csv"
        run([exe, "basis", "nms", 20, 5000, 123456, ".03"], folder, out)
        with out.open(newline="") as f:
            rows = list(csv.DictReader(f))
        if len(rows) != 42 or len({(r["basis"], r["list"]) for r in rows}) != 42:
            raise ValueError("Expected 6 ordering methods and 7 lists per ordering")
        full = {r["basis"]: int(r["errors_fallback"]) for r in rows if r["list"] == "full"}
        for r in rows:
            diff = int(r["errors_fallback"]) - full[r["basis"]]
            if not (0 < int(r["fallback"]) < 5000 and int(r["shots"]) == 5000
                    and diff == int(r["full_only"]) - int(r["list_only"])):
                raise ValueError(f"Invalid paired counts: {r}")
    print("Native smoke test passed (5,000 samples, 42 comparisons).")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    test = sub.add_parser("test", help="Run Python checks on fixtures and simulated samples")
    test.add_argument("--cpp", action="store_true", help="Also compile and run a short C++ test")
    sub.add_parser("reproduce", help="Rebuild and compare the four replication CSV files")
    bp = sub.add_parser("bp", help="Recompute BP+OSD experiments on Linux, macOS or WSL")
    bp.add_argument("--all", action="store_true", help="Include every control and timing run")
    args = p.parse_args()
    if args.command == "test":
        run([sys.executable, "-m", "unittest", "discover", "-s", "tests", "-v"], ROOT)
        run([sys.executable, BP / "check.py"], BP / "results")
        if args.cpp:
            native_smoke()
    elif args.command == "reproduce":
        reproduce()
    elif args.command == "bp":
        run(["sh", "reproduce.sh"] + (["all"] if args.all else []), BP)
        print("BP checks passed. Outputs are in bp_osd/rerun/.")


if __name__ == "__main__":
    if sys.version_info < (3, 9):
        raise SystemExit("Run with Python 3.9 or newer")
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"Run failed: {error}")
