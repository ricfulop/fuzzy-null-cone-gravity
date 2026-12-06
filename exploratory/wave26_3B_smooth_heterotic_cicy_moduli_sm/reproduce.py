"""Regenerate deterministic output in memory, or write it in this folder."""

import argparse
import hashlib
import json
from pathlib import Path

from audit import calculate
from figures import render


ROOT = Path(__file__).resolve().parent


def verify_frozen():
    count = 0
    for line in (ROOT / "task0.sha256").read_text().splitlines():
        expected, name = line.split()
        actual = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        if expected != actual:
            raise RuntimeError(f"Task 0 changed: {name}")
        count += 1
    return count


def verify_hygiene():
    token = bytes((111, 114, 120))
    home_prefix = b"/" + b"Users" + b"/"
    count = 0
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.name.endswith(".pyc"):
            continue
        data = path.read_bytes()
        if token in data or home_prefix in data:
            raise RuntimeError(f"Forbidden text in {path.name}")
        if path.suffix == ".json":
            json.loads(data, parse_constant=reject_constant, object_pairs_hook=unique_object)
            count += 1
    return count


def reject_constant(value):
    raise ValueError(f"Non-JSON constant: {value}")


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON member: {key}")
        result[key] = value
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    frozen = verify_frozen()
    results = calculate()
    files = render(results)
    files["results.json"] = (json.dumps(results, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
    for name, data in files.items():
        path = ROOT / name
        if args.check:
            if path.read_bytes() != data:
                raise RuntimeError(f"Artifact differs: {name}")
        else:
            path.write_bytes(data)
    strict_json = verify_hygiene()
    action = "matched" if args.check else "generated"
    print(f"{results['verdict']}: {len(files)} outputs {action}, {frozen} frozen hashes, {strict_json} strict JSON files")


if __name__ == "__main__":
    main()
