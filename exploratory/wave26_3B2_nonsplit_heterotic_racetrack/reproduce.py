"""Regenerate deterministic results and summary figures in this directory."""

import argparse
import json
from pathlib import Path

from audit import run
from figures import render

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare against saved outputs")
    args = parser.parse_args()
    results = run()
    expected = render(results)
    expected["results.json"] = (
        json.dumps(results, allow_nan=False, indent=2, sort_keys=True) + "\n"
    ).encode()
    for name, data in sorted(expected.items()):
        path = ROOT / name
        if args.check:
            if not path.is_file() or path.read_bytes() != data:
                raise SystemExit(f"Mismatch: {name}")
        else:
            path.write_bytes(data)
        print(f"{'checked' if args.check else 'wrote'} {name}")
    print(f"{len(expected)} reproducible outputs")


if __name__ == "__main__":
    main()
