"""Replay compact calculations, certificates and figures byte for byte."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from audit import calculate
from figures import draw
from verify_lean import verify

HERE = Path(__file__).resolve().parent
ARTIFACT_NAME = "wave27-2A2-ikkt-1loop-gravity-ppn-hs-gap-2026-12-06"
DEFAULT_OUTPUT = (HERE.parents[1] / "artifacts" / ARTIFACT_NAME
                  if HERE.parent.name == "exploratory" else HERE)
FROZEN = {
    "design_gate.json": "66a8ddf7d8507447e8389dbef21890b15065934e336d5a53ea903cc77d7b157a",
    "verdict.py": "a707a960b68447702742e97373ee97d5251fe809d8c49f112cacb3a20286a3a7",
    "test_gate.py": "3a727935d30cdd366cb6623d96cfdf19d80dc2a7673712894bb0ed9a5aae6df8",
}


def write(folder):
    proofs = verify()
    result = calculate()
    hashes = {name: hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in FROZEN}
    if hashes != FROZEN:
        raise ValueError("Task-0 source changed")
    result.update({
        "frozen_sha256": hashes,
        "task_0_commit": "c8ea8b3817a4e18a58448a79cbe6491d673a71b8",
        "base_commit": "86058231da7fe02bdb454ce7ff76a36a8bbbe6a9",
        "ancestry_exit_codes": {"c3c4dca": 1, "a0a5f68": 1, "417c8be": 1, "origin/main": 0},
        "predecessor_sha256": {
            "report.md": "c67fc7715554b5b5363aafbbb05215b56aa3a7571bd559f1f95a9d20ed230401",
            "methods.md": "b8f0465577335ba69b6f1b0e1313df60858e661a7e8ee1cb64e4161beeab018c",
            "result.json": "4a37049a349077cf00c0b969b7183651a8661df81f7ba256ea67cc09277f781c",
        },
        "uv_eft_gate_reference_sha256":
            "382afb53176e2b82d4c238ac40295bce95f2882b4f95dbedae966ecd1f82bb66",
        "lean": proofs,
    })
    folder.mkdir(parents=True, exist_ok=True)
    (folder/"result.json").write_text(json.dumps(result, indent=2, sort_keys=True,
                                                allow_nan=False) + "\n")
    draw(result, folder)
    return tuple(folder/name for name in ("result.json", "summary.png", "summary.pdf"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory() as tmp:
            for path in write(Path(tmp)):
                if path.read_bytes() != (args.output/path.name).read_bytes():
                    raise SystemExit(f"Replay differs: {path.name}")
        print("Three generated files match byte for byte. Frozen hashes and Lean verified.")
    else:
        write(args.output)


if __name__ == "__main__":
    main()
