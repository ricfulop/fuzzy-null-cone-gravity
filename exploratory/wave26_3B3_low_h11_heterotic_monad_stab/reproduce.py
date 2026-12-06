"""Regenerate results and figures, or verify their bytes in either checkout."""

import argparse
import json
from pathlib import Path

from audit import results
from figures import render
from verify_lean import check as check_lean


ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    values = results()
    outputs = {"results.json": (json.dumps(values, indent=2, sort_keys=True, allow_nan=False)
                                + "\n").encode("utf-8")}
    outputs.update(render(values))
    for name, expected in outputs.items():
        path = ROOT / name
        if args.check:
            if path.read_bytes() != expected:
                raise SystemExit(f"Replay mismatch: {name}")
        else:
            path.write_bytes(expected)
    theorems, mutations = check_lean()
    print(f"{len(outputs)}/{len(outputs)} outputs {'byte-identical' if args.check else 'written'}. "
          f"Lean {theorems} theorems, {mutations}/{mutations} live proof failures.")


if __name__ == "__main__":
    main()
