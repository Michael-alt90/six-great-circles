"""Run the exact checks from a clean checkout, with no network access."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
if sys.version_info < (3, 10) or not __debug__:
    raise SystemExit("Use Python 3.10+ and enable assertions.")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--full", action="store_true",
                    help="also compile the Cartesian calculation (g++ and GMP)")
args = parser.parse_args()


def check_files():
    manifest = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    seen = set()
    for row in manifest:
        digest, path = row.split("  ", 1)
        target = (root / path).resolve()
        if not target.is_relative_to(root) or path in seen:
            raise SystemExit(f"Invalid manifest entry for {path}")
        if hashlib.sha256(target.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"File differs from manifest: {path}")
        seen.add(path)
    required = {"verify.py","proof/universal.json","proof/universal.py","proof/controls.py",
                "checks/cartesian.cpp","checks/cartesian.py","checks/examples.py",
                "Six_Circle_Cubature.pdf","paper/Six_Circle_Cubature.tex"}
    if not required <= seen:
        raise SystemExit("Missing manifest entries.")
    print(f"PASS  {len(seen)} listed files match SHA-256", flush=True)


def run(file, *extra, reject=False):
    command = [sys.executable, "-I", "-B", str(root / file), *extra]
    result = subprocess.run(command, cwd=root, text=True, capture_output=True)
    if result.stderr:
        sys.stderr.write(result.stderr)
    if result.returncode != (1 if reject else 0):
        sys.stderr.write(result.stdout)
        raise SystemExit(f"Unexpected exit from {file} {extra}")
    if reject and result.stdout.splitlines()[-1:] != ["REJECT"]:
        raise SystemExit("Control failed without a mathematical rejection.")
    return result.stdout


def expected(actual, ref):
    if actual.splitlines() != (root / ref).read_text(encoding="utf-8").splitlines():
        raise SystemExit("Output differs from " + ref + "\n" + actual)


check_files()
output = run("proof/universal.py") + run("proof/controls.py")
expected(output, "proof/expected.txt")
print("PASS  190 pole and 187 mean sums vanish. Both altered inputs rejected.", flush=True)
examples = run("checks/examples.py")
expected(examples, "checks/examples.txt")
print(examples.rstrip(), flush=True)
if args.full:
    for label in ["pass", "alter-test", "alter-scale"]:
        inputs = [] if label == "pass" else ["proof/universal.json", label]
        actual = run("checks/cartesian.py", *inputs, reject=bool(inputs))
        # Dictionary iteration and the order of the equivalent terms are
        # irrelevant. We compare the reported counts and zero residuals.
        expected(actual, f"checks/{label}.txt")
        print("PASS  Cartesian " + label, flush=True)
print("All requested checks passed.")
