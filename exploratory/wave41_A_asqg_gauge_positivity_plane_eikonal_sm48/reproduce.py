"""Regenerate, seal or verify the local Wave 41 artifact bundle."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ARTIFACT = ROOT / "artifacts" / "wave41-A-asqg-gauge-positivity-plane-eikonal-sm48-2026-12-07"
BASE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
FREEZE = "fbbf400e9d3b4faa72c8094176955b18afde5c34"
FROZEN = ["design_gate.json", "verdict.py", "tests/conftest.py", "tests/test_gate.py"]
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
THREAD_ENV = {
    name: "1" for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                           "VECLIB_MAXIMUM_THREADS", "LEAN_NUM_THREADS")
}


def run(*args, capture=True):
    return subprocess.run(args, cwd=ROOT, check=True, capture_output=capture, text=True)


def git_provenance():
    assert run("git", "rev-parse", f"{FREEZE}^").stdout.strip() == BASE
    run("git", "merge-base", "--is-ancestor", FREEZE, "HEAD")
    diff = run("git", "diff", "--no-ext-diff", FREEZE, "--",
               *(str((HERE / name).relative_to(ROOT)) for name in FROZEN)).stdout
    assert diff == ""
    for commit in (FREEZE, "HEAD"):
        for sha in QUARANTINED:
            result = subprocess.run(["git", "merge-base", "--is-ancestor", sha, commit],
                                    cwd=ROOT, capture_output=True)
            assert result.returncode == 1, (sha, commit, result.returncode)
    allowed = (str(HERE.relative_to(ROOT)) + "/", str(ARTIFACT.relative_to(ROOT)) + "/")
    changed = run("git", "diff", "--name-only", BASE, "HEAD").stdout.splitlines()
    assert all(name.startswith(allowed) for name in changed)
    commits = run("git", "log", "--format=%B", BASE + "..HEAD").stdout.encode()
    assert forbidden().search(commits) is None


def forbidden():
    return re.compile(b"(?i:" + b"o" + b"r" + b"x)|" + b"/" + b"Users" + b"/|" + b"ab0a" + b"e252")


def canonical_json(result):
    return json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"


def generate_products(destination):
    from calculate import results
    from crosscheck_independent import check
    from figures import generate
    from lean_verify import verify

    raw = results()
    (destination / "results.json").write_text(canonical_json(raw))
    (destination / "crosscheck.json").write_text(canonical_json(check(raw)))
    (destination / "lean-verification.json").write_text(canonical_json(verify()))
    generate(raw, destination / "figures")


def manifest(folder):
    rows = []
    for file in sorted(path for path in folder.rglob("*") if path.is_file()):
        if file == folder / "SHA256SUMS":
            continue
        content = file.read_bytes()
        assert forbidden().search(content) is None, file.name
        rows.append(f"{hashlib.sha256(content).hexdigest()}  {file.relative_to(folder).as_posix()}")
    return "\n".join(rows) + "\n"


def verify_figures(folder):
    from PIL import Image

    table = {}
    for name in ("gauge-plane", "eikonal-and-cc"):
        with Image.open(folder / "figures" / f"{name}.png") as png:
            png.verify()
        with Image.open(folder / "figures" / f"{name}.png") as png:
            dpi = png.info["dpi"]
            assert all(abs(value - 300) < 0.01 for value in dpi)
            dimensions = png.size
        fonts = run("pdffonts", str(folder / "figures" / f"{name}.pdf")).stdout.splitlines()[2:]
        assert fonts and all("Arial" in row.split()[0] and " yes " in row for row in fonts), fonts
        table[name] = {"png_pixel_dimensions": dimensions, "png_dpi": dpi,
                       "pdf_embedded_fonts": [row.split()[0] for row in fonts]}
    return table


def strict_json(path):
    def reject_constant(text):
        raise ValueError(text)

    def reject_duplicates(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key {key}")
            out[key] = value
        return out

    return json.loads(path.read_text(), parse_constant=reject_constant, object_pairs_hook=reject_duplicates)


def main():
    os.environ.update(THREAD_ENV)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--mirror", type=Path)
    args = parser.parse_args()
    git_provenance()
    passed = run(sys.executable, "-B", "-m", "pytest", "-q", "-W", "error",
                 "-p", "no:cacheprovider", str(HERE / "tests")).stdout
    match = re.search(r"\b(\d+) passed\b", passed)
    assert match, passed

    with TemporaryDirectory(prefix="w41-replay-") as temporary:
        product = Path(temporary)
        generate_products(product)
        audit = {"pytest_tests_passed": int(match[1]), "figure_formats": verify_figures(product)}
        (product / "verification.json").write_text(canonical_json(audit))
        if args.check:
            for path in product.rglob("*"):
                if path.is_file():
                    existing = ARTIFACT / path.relative_to(product)
                    assert path.read_bytes() == existing.read_bytes(), path.name
        else:
            for path in product.rglob("*"):
                if path.is_file():
                    destination = ARTIFACT / path.relative_to(product)
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    destination.write_bytes(path.read_bytes())

    for file in ARTIFACT.glob("*.json"):
        strict_json(file)
    expected = manifest(ARTIFACT)
    if args.check:
        assert (ARTIFACT / "SHA256SUMS").read_text() == expected
    else:
        (ARTIFACT / "SHA256SUMS").write_text(expected)

    if args.mirror:
        assert manifest(args.mirror) == expected
        assert (args.mirror / "SHA256SUMS").read_text() == expected
    print(passed.strip())
    print(f"{len(expected.splitlines())} manifest entries verified")


if __name__ == "__main__":
    main()
