"""Frozen disk evidence classifier and import boundary."""
import argparse
import ast
from decimal import Decimal
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
DESIGN = json.loads((ROOT / "design_gate.json").read_text(), parse_float=Decimal)
TARGET = "wave58_einstein_lightbending_1loop_dispersion"
LOCAL = {"verdict", "kernel", "born", "dispersion", "ews", "formal", "plots"}
ALLOWED = LOCAL | {
    "__future__", "argparse", "ast", "cmath", "collections", "decimal", "functools",
    "hashlib", "itertools", "json", "math", "matplotlib", "mpmath", "numpy", "os",
    "pathlib", "re", "scipy", "shutil", "subprocess", "sys", "tempfile",
}


def need(condition, label):
    if not condition:
        raise ValueError(label)


def check_imports(root=ROOT):
    for path in root.glob("*.py"):
        if path.name == "target_regression.py":
            continue
        tree = ast.parse(path.read_text(), filename=path.name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                need(not node.level, path.name + " relative import")
                names = [node.module]
            elif isinstance(node, ast.Name):
                need(node.id not in {"__import__", "eval", "exec"}, path.name + " loader")
                continue
            elif isinstance(node, ast.Attribute):
                need(node.attr not in {"import_module", "exec_module"}, path.name + " loader")
                continue
            else:
                continue
            need(all(name.split(".")[0] in ALLOWED for name in names), path.name + " import")


def pairs(items):
    obj = {}
    for key, value in items:
        need(key not in obj, "duplicate key")
        obj[key] = value
    return obj


def invalid_constant(_):
    raise ValueError("non-finite JSON constant")


def parse(blob):
    return json.loads(blob, object_pairs_hook=pairs, parse_float=Decimal,
                      parse_constant=invalid_constant)


def shape(obj, keys, label):
    need(type(obj) is dict and obj.keys() == set(keys), label + " keys")


def real(n, label):
    need(type(n) in (int, Decimal), label + " number type")
    n = Decimal(n)
    need(n.is_finite() and (not n or -300 <= n.adjusted() <= 12), label + " numeric range")
    return n


def integer(n, label):
    need(type(n) is int and 0 <= n <= 10000, label + " count")
    return n


def boolean(flag, label):
    need(type(flag) is bool, label + " boolean")
    return flag


def classify(blob):
    try:
        return evaluate(parse(blob))
    except (ValueError, ArithmeticError, RecursionError, TypeError) as exc:
        return {"verdict": "REFUTED", "reason": "invalid evidence", "details": [str(exc)]}


def evaluate(doc):
    ranges = DESIGN["ranges"]
    counts_fixed = DESIGN["target"]
    minima = DESIGN["minima"]
    flags = {"target_replay", "target_mirror", "scope_flags_accurate", "regulators_distinct",
             "massless_feeds_dispersion", "target_proof_semantic_gap"}
    stresses = {"bare_projected", "one_sided", "two_sided", "positive_generator_shift"}
    shape(doc, {"schema_version", "baseline", "metrics", "counts", "flags", "stress",
                "budget", "tamper", "evidence_sha256"}, "evidence")
    need(type(doc["schema_version"]) is int and doc["schema_version"] == 1, "schema version")
    need(doc["baseline"] == DESIGN["baseline"], "baseline")
    shape(doc["metrics"], ranges, "metrics")
    shape(doc["counts"], counts_fixed.keys() | minima.keys() | {"new_mutations", "target_mutations"}, "counts")
    shape(doc["flags"], flags, "flags")
    shape(doc["stress"], stresses, "stress")
    shape(doc["budget"], DESIGN["budget"], "budget")
    need(all(integer(n, k) == DESIGN["budget"][k] for k, n in doc["budget"].items()), "budget")
    need(type(doc["evidence_sha256"]) is str and
         re.fullmatch("[0-9a-f]{64}", doc["evidence_sha256"]) is not None, "evidence digest")
    bad = []
    for name, (low, high) in ranges.items():
        n = real(doc["metrics"][name], name)
        if low == 0:
            need(n >= 0, name + " negative residual")
        if name == "born_channels":
            integer(doc["metrics"][name], name)
        if not low <= n <= high:
            bad.append(name)
    counts = {key: integer(value, key) for key, value in doc["counts"].items()}
    for key, expected in counts_fixed.items():
        if counts[key] != expected:
            bad.append(key)
    for key, least in minima.items():
        if counts[key] < least:
            bad.append(key)
    need(counts["new_mutations"] <= counts["new_lean"], "new mutation overcount")
    need(counts["target_mutations"] <= counts["lean"], "target mutation overcount")
    if counts["new_mutations"] != counts["new_lean"] or counts["target_mutations"] != counts["lean"]:
        bad.append("mutation survival")
    for key, value in doc["flags"].items():
        boolean(value, key)
    for key in ("target_replay", "target_mirror", "scope_flags_accurate", "regulators_distinct"):
        if not doc["flags"][key]:
            bad.append(key)
    stress = {key: real(value, key) for key, value in doc["stress"].items()}
    if stress["positive_generator_shift"] < DESIGN["ews_floor"]:
        bad.append("positive-generator shift")
    if stress["two_sided"] >= DESIGN["ews_floor"]:
        bad.append("missing two-sided control")
    tamper = doc["tamper"]
    need(type(tamper) is list and len(tamper) == counts["tamper_cases"], "tamper count mismatch")
    names = set()
    qualifications = []
    for row in tamper:
        shape(row, {"case", "accepted"}, "tamper row")
        name = row["case"]
        need(type(name) is str and re.fullmatch("[a-z][a-z0-9_]{1,79}", name) is not None
             and name not in names, "tamper case")
        names.add(name)
        if boolean(row["accepted"], name):
            qualifications.append(name)
    for key in ("bare_projected", "one_sided"):
        if stress[key] < DESIGN["ews_floor"]:
            qualifications.append(key + " signed stress counterexample")
    if doc["flags"]["target_proof_semantic_gap"]:
        qualifications.append("target proof semantic gap")
    if not doc["flags"]["massless_feeds_dispersion"]:
        qualifications.append("heavy-only dispersion; universal IR and loop-cut closure are separate")
    if bad:
        return {"verdict": "REFUTED", "reason": "scoped gates failed", "details": sorted(bad)}
    if qualifications:
        return {"verdict": "AMENDED", "reason": "scope or verification qualification",
                "details": sorted(qualifications)}
    return {"verdict": "CONFIRMED", "reason": "scoped gates passed", "details": []}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("evidence", nargs="?", type=Path, default=ROOT / "results/evidence.json")
    args = parser.parse_args()
    check_imports()
    print(json.dumps(classify(args.evidence.read_bytes()), sort_keys=True))
