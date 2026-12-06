"""Recompute the analysis from retained samples and exact graph rules."""
import argparse
from hashlib import sha256
from pathlib import Path

from contour import validations
from contour_run import run as contour
from gem import exact_polynomials, run as gem
from lean_check import verify
from summarize import CONTOURS, read, summarize


def equal_numeric(a, b, label):
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), label
        for k in a:
            equal_numeric(a[k], b[k], f"{label}.{k}")
    elif isinstance(a, (list, tuple)):
        assert isinstance(b, (list, tuple)) and len(a) == len(b), label
        for index, (x, y) in enumerate(zip(a, b)):
            equal_numeric(x, y, f"{label}[{index}]")
    elif isinstance(a, float):
        assert isinstance(b, (float, int)) and abs(a-b) <= 1e-12 * max(1, abs(a), abs(b)), (label, a, b)
    else:
        assert a == b, (label, a, b)


def check():
    manifest = read("manifest.json")
    for name, expected in manifest.items():
        assert sha256(Path(name).read_bytes()).hexdigest() == expected, name
    print(f"{len(manifest)} SHA-256 checks", flush=True)
    gem_rows = gem()
    equal_numeric(gem_rows, read("gem_results.json"), "gem")
    polys = exact_polynomials()
    equal_numeric(polys, read("gem_polynomials.json"), "exact polynomial")
    print(f"{len(gem_rows)} GEM sector-order records and {len(polys)} exact polynomials", flush=True)
    rows = []
    for name, args in CONTOURS:
        expected = read(name + ".json")
        cpu = expected.pop("timing")
        row, *_ = contour(*args)
        equal_numeric(row, expected, name)
        rows.append({**row, "timing": cpu})
        print(name, "recomputed", flush=True)
    calculated = summarize(gem_rows, rows, validations())
    equal_numeric(calculated, read("summary.json"), "summary")
    lean = verify()
    equal_numeric(lean, read("lean_status.json"), "lean")
    print(f'{lean["theorems"]} Lean theorems, {lean["mutations"]} mutations, summary matched', flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    check()
