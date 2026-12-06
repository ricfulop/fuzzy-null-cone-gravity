"""Regenerate or byte-check the audit, Lean replay, and figures."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import struct
import subprocess
from tempfile import TemporaryDirectory

from audit import build
from make_figure import make_figure
from verify_lean import run_check

ROOT = Path(__file__).resolve().parent
PINS = {
    "design_gate.json": "00a97b5870a7659f5ad443bc4fc63ca1650b87ae7265b34addfd5db0e566e0fa",
    "verdict.py": "721070e6f87349a913953418b6256c99e93917c943872009682e34fd1c605c32",
    "test_gate.py": "c60d277409309c6c18bfa41cd88565a2ac85d723d365919e7078b02e58fa166c",
}
OUTPUT = ("results.json", "verification.json", "summary.png", "summary.pdf")
SOURCES = {
    *PINS, "Certificate.lean", "README.md", "audit.py", "make_figure.py", "report.md",
    "reproduce.py", "test_audit.py", "verify_lean.py",
}


def reject_constant(value):
    raise ValueError(f"Non-finite JSON value: {value}")


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def byte_audit(root):
    expected = SOURCES | set(OUTPUT)
    actual = {child.name for child in root.iterdir()}
    if expected != actual:
        raise RuntimeError(f"Directory inventory drift: {sorted(expected ^ actual)}")
    banned = bytes((111, 114, 120))
    host_path = b"/" + b"Users/"
    for name in sorted(expected):
        path = root / name
        if path.is_symlink() or not path.is_file():
            raise RuntimeError(f"Expected a regular file: {name}")
        contents = path.read_bytes()
        if banned in contents or host_path in contents:
            raise RuntimeError(f"Disallowed committed bytes in {name}")
        if path.suffix == ".json":
            json.loads(contents.decode(), parse_constant=reject_constant,
                       object_pairs_hook=unique_object)
    for name, pin in PINS.items():
        if sha256((root / name).read_bytes()).hexdigest() != pin:
            raise RuntimeError(f"Frozen pin mismatch in {name}")


def dump(path, result):
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False,
                               sort_keys=True) + "\n", encoding="utf-8")


def check_figure(root):
    png = (root / "summary.png").read_bytes()
    i = 8
    dpi_ok = False
    while i < len(png):
        length = int.from_bytes(png[i:i+4], "big")
        if png[i+4:i+8] == b"pHYs":
            dpi_ok = struct.unpack(">IIB", png[i+8:i+8+length]) == (11811, 11811, 1)
        i += 12 + length
    if not dpi_ok:
        raise RuntimeError("PNG does not have 300 dpi metadata")
    fonts = subprocess.check_output(["pdffonts", root / "summary.pdf"], text=True)
    entries = [line.split() for line in fonts.splitlines()[2:] if line.strip()]
    if not entries or any(not re.fullmatch(r"(?:[A-Z]{6}\+)?Arial(?:MT)?", row[0])
                          or row[-5] != "yes" for row in entries):
        raise RuntimeError(f"PDF must embed Arial only:\n{fonts}")
    labels = subprocess.check_output(["pdftotext", root / "summary.pdf", "-"], text=True)
    if "$" in labels or "Missing c0 section" not in labels:
        raise RuntimeError("Unexpected figure label text")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="require byte-identical outputs")
    args = parser.parse_args()
    if args.check:
        byte_audit(ROOT)
    results = build()
    lean_result = run_check()
    with TemporaryDirectory(dir=ROOT) as temp:
        dest = Path(temp)
        os.environ["MPLCONFIGDIR"] = str(dest)
        dump(dest / "results.json", results)
        make_figure(results, dest)
        check_figure(dest)
        dump(dest / "verification.json", {
            "lean": lean_result,
            "figure_checks": ["300 dpi metadata", "Arial-only PDF fonts", "plain-text labels"],
            "frozen_sha256": PINS,
            "deterministic_outputs": list(OUTPUT),
        })
        for name in OUTPUT:
            generated = (dest / name).read_bytes()
            if args.check:
                if (ROOT / name).read_bytes() != generated:
                    raise RuntimeError(f"Reproduction mismatch for {name}")
            else:
                (ROOT / name).write_bytes(generated)
    byte_audit(ROOT)
    print(f"{results['verdict']} | {len(OUTPUT)} files | "
          f"{lean_result['theorems_and_axiom_checks']} Lean theorems | "
          f"{lean_result['mutations_rejected']} false propositions rejected")


if __name__ == "__main__":
    main()
