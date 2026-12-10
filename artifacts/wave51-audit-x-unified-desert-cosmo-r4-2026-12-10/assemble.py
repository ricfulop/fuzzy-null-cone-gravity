"""Assemble the frozen gate's source files and manifest from the probe part files.

Each probe writes results/parts/<part>.json with schema 1, the pinned baseline and a
measurements object.  This script merges the parts of each source, requires that the
merged keys are exactly the criterion keys the frozen gate assigns to that source,
writes results/probe_a.json, probe_b.json, probe_c.json, probe_d.json and
lean_audit.json, checks results/spark_ledger.json (written by spark_ledger.py), and
writes results/manifest.json.  With --check it rebuilds everything in memory and
compares bytes with the files on disk instead of writing.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
PARTS = RESULTS / "parts"
GATE = json.loads((HERE / "design_gate.json").read_text())
BASELINE = GATE["baseline"]

SOURCE_PARTS = {
    "probe_a": ["a_replay.json"],
    "probe_b": ["b_oracle.json", "b_boxes.json", "b_decay.json"],
    "probe_c": ["c_reheat.json", "c_kinetic.json"],
    "probe_d": ["d_eft.json", "d_repair.json"],
    "lean": ["lean.json"],
}


class AssemblyError(Exception):
    pass


def dumps(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def _reject_constant(name):
    raise AssemblyError(f"non-finite JSON constant {name}")


def load(path: Path):
    return json.loads(path.read_text(), parse_constant=_reject_constant)


def required_keys(source: str) -> set:
    return {c["key"] for c in GATE["criteria"] if c["source"] == source}


def _check_value(key, value, where):
    if isinstance(value, bool) or isinstance(value, str):
        return
    if isinstance(value, (int, float)):
        if value != value or value in (float("inf"), float("-inf")):
            raise AssemblyError(f"{where}: {key} is not finite")
        return
    raise AssemblyError(f"{where}: {key} has unsupported type {type(value).__name__}")


def build_source(source: str) -> dict:
    merged, parts = {}, {}
    for name in SOURCE_PARTS[source]:
        path = PARTS / name
        if not path.is_file():
            raise AssemblyError(f"missing part results/parts/{name}")
        obj = load(path)
        if not isinstance(obj, dict) or obj.get("schema") != 1 or obj.get("baseline") != BASELINE:
            raise AssemblyError(f"part {name} has wrong schema or baseline")
        meas = obj.get("measurements")
        if not isinstance(meas, dict) or not meas:
            raise AssemblyError(f"part {name} lacks measurements")
        overlap = set(meas) & set(merged)
        if overlap:
            raise AssemblyError(f"part {name} repeats keys {sorted(overlap)}")
        for key, value in meas.items():
            _check_value(key, value, name)
        merged.update(meas)
        parts[f"results/parts/{name}"] = sha256_bytes(path.read_bytes())
    need = required_keys(source)
    missing, extra = sorted(need - set(merged)), sorted(set(merged) - need)
    if missing or extra:
        raise AssemblyError(f"{source}: missing {missing}, unexpected {extra}")
    return {
        "schema": 1,
        "baseline": BASELINE,
        "source": source,
        "measurements": {k: merged[k] for k in sorted(merged)},
        "parts": parts,
    }


def check_spark_ledger() -> None:
    path = HERE / GATE["sources"]["spark"]
    if not path.is_file():
        raise AssemblyError("missing results/spark_ledger.json (run spark_ledger.py)")
    obj = load(path)
    if obj.get("schema") != 1 or obj.get("baseline") != BASELINE:
        raise AssemblyError("spark ledger has wrong schema or baseline")
    meas = obj.get("measurements")
    need = required_keys("spark")
    if not isinstance(meas, dict) or set(meas) != need:
        raise AssemblyError("spark ledger measurements do not match the gate's spark keys")
    for key, value in meas.items():
        _check_value(key, value, "spark_ledger")


def build_all() -> dict:
    """Return {relative path: text} for every file this script owns."""
    out = {}
    for source in SOURCE_PARTS:
        out[GATE["sources"][source]] = dumps(build_source(source))
    check_spark_ledger()
    digests = {}
    for source, rel in GATE["sources"].items():
        if rel in out:
            digests[rel] = sha256_bytes(out[rel].encode())
        else:
            digests[rel] = sha256_bytes((HERE / rel).read_bytes())
    out[GATE["manifest"]] = dumps({"baseline": BASELINE, "files": digests})
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="compare with files on disk; write nothing")
    args = parser.parse_args(argv)
    try:
        files = build_all()
    except AssemblyError as exc:
        print(f"assembly failed: {exc}", file=sys.stderr)
        return 2
    if args.check:
        bad = [rel for rel, text in files.items()
               if not (HERE / rel).is_file() or (HERE / rel).read_text() != text]
        if bad:
            print("assembly differs: " + ", ".join(sorted(bad)), file=sys.stderr)
            return 1
        print(f"assembly matches ({len(files)} files)")
        return 0
    for rel, text in files.items():
        (HERE / rel).write_text(text)
    print(f"assembled {len(files)} files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
