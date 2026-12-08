"""Rebuild the independent numerical, Lean, custody and figure deliverables."""
import argparse
import json
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import algebra_checks
import audit
import custody
import lean_check
import make_figures
import summarize
import squared


def emit(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n")


def build(root):
    results = root/"results"
    results.mkdir(exist_ok=True)
    measurements = audit.execute(progress=True)
    emit(results/"measurements.json", measurements)
    algebra = algebra_checks.execute()
    emit(results/"algebra.json", algebra)
    emit(results/"squared.json", squared.execute())
    provenance = custody.check_custody()
    emit(results/"custody.json", provenance)
    emit(results/"lean.json", lean_check.verify())
    # The pinned live subprocess checks have their own entry point and evidence.
    baseline = json.loads((HERE/"results/baseline.json").read_text())
    emit(results/"summary.json", summarize.digest(measurements, algebra, provenance, baseline))
    make_figures.render(measurements, root/"figures")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not args.check:
        build(HERE)
        return
    with TemporaryDirectory(prefix=".fresh-", dir=HERE) as scratch:
        root = Path(scratch)
        build(root)
        generated = sorted(p.relative_to(root) for p in root.rglob("*") if p.is_file())
        different = [str(p) for p in generated if not (HERE/p).is_file() or
                     (HERE/p).read_bytes() != (root/p).read_bytes()]
        if different:
            raise SystemExit("Reproduction mismatch: "+", ".join(different))
        print(f"CHECK PASSED: {len(generated)} generated files match byte for byte.")


if __name__ == "__main__":
    main()
