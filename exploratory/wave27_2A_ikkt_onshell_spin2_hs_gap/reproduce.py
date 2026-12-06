"""Rebuild or byte-check the exact audit, Lean status and summary images."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

from figures import render_summary
from lean_check import verify_lean
from saddle import build_results
from verdict import AFFIRMATIVE, NO_GO, PROXY, classify


BASE = Path(__file__).resolve().parent
FROZEN = {
    "design_gate.json": "3e6201c1c5c86b9544a86b6e5e00fcb23d89d0bb405cd35488ddc19376e233b1",
    "verdict.py": "70c9128367ec6269899a060d3f78b4f862cfb21397913ed3f88d4d7b1f83d360",
}


def exact_json(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def audit():
    results = build_results()
    # Classical stationary point defined with finite-rank domain variations.
    # Physical predicates require the one-loop reduced matrix-source response.
    evidence = dict.fromkeys(AFFIRMATIVE, False)
    evidence["admissible_saddle"] = not any(results["soft_tree"]["eom_residual_coefficients"])
    evidence[NO_GO] = False
    evidence[PROXY] = False
    return {
        **results,
        "evidence": evidence,
        "verdict": classify(evidence),
        "fabricated_proxy_spectrum_used": evidence[PROXY],
        "frozen_sha256": FROZEN,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for file, digest in FROZEN.items():
        assert sha256((BASE / file).read_bytes()).hexdigest() == digest, file

    results = audit()
    lean = verify_lean(BASE)
    png, pdf = BytesIO(), BytesIO()
    render_summary(results, png, pdf)
    files = {
        "result.json": exact_json(results),
        "lean_status.json": exact_json(lean),
        "summary.png": png.getvalue(),
        "summary.pdf": pdf.getvalue(),
    }
    for name, data in files.items():
        path = BASE / name
        if args.check:
            if path.read_bytes() != data:
                raise SystemExit(f"Replay mismatch in {name}")
        else:
            path.write_bytes(data)
    mode = "matched" if args.check else "wrote"
    print(f"{mode} {len(files)} generated files; verified {len(FROZEN)} frozen hashes")
    print(f"Lean: {lean['theorems']} theorems, {len(lean['live_mutations_rejected'])} live failures")
    print(results["verdict"])


if __name__ == "__main__":
    main()
