"""Repair-set runner for Probe D (F0, F1, F2, F3, F123).

In its own fresh isolated checkout of the baseline it builds each set from R4's archived result
files plus the lane's substitution files results/parts/subs_<SET>_*.json (applied in sorted file-name
order, then the rehash hooks named in their "rehash" lists), writes them into a fresh sibling copy of
R4's lane, and runs R4's unchanged verdict.py on it in a child process.

    python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/repair_sets.py \
        [--subs-dir DIR] [--out FILE] [--work-dir DIR]

Exits non-zero, writing nothing, when any of F1, F2, F3 has no substitution file.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path
import shutil
import sys

import isolated as iso

SETS = ("F1", "F2", "F3")
ALL_SETS = ("F0", "F1", "F2", "F3", "F123")
HOOK_ORDER = ("parameter_sha256", "phi1_state", "two_loop_coverage", "spark_manifest")
EDITABLE = iso.RESULT_FILES
PARAMETER_SHA_PATHS = (
    ("parameter_sha256",),
    ("rge", "parameter_sha256"),
    ("cosmology", "parameter_sha256"),
    ("kinetics", "parameter_sha256"),
    ("eft", "parameter_sha256"),
    ("spark_manifest", "parameter_sha256"),
    ("rge", "controls", "parameter_sha256"),
)


class RepairError(Exception):
    """A substitution set that cannot be applied faithfully (fail closed)."""


# ---------------------------------------------------------------- rehash hooks
def spark_payloads(evidence: dict) -> dict[str, object]:
    """The payload objects R4's _verify_spark_manifest binds (verdict.py:345-352)."""
    rge = evidence["rge"]
    return {
        "spark_boxes.json": {"parameter_sha256": evidence["parameter_sha256"],
                             "2": rge["grids"]["2"], "3": rge["grids"]["3"]},
        "spark_controls.json": rge["controls"],
    }


def hook_parameter_sha256(files: dict) -> None:
    ev = files["results/evidence.json"]
    digest = iso.canonical_digest(ev["parameters"])
    for path in PARAMETER_SHA_PATHS:
        node = ev
        for key in path[:-1]:
            node = node[key]
        if path[-1] not in node:
            raise RepairError("missing parameter_sha256 binding " + ".".join(path))
        node[path[-1]] = digest


def hook_phi1_state(files: dict) -> None:
    ev = files["results/evidence.json"]
    ev["rge"]["phi1_state_sha256"] = iso.canonical_digest(ev["rge"]["phi1_state"])
    ev["kinetics"]["phi1_state_sha256"] = iso.canonical_digest(ev["kinetics"]["phi1_state"])


def hook_two_loop_coverage(files: dict) -> None:
    rge = files["results/evidence.json"]["rge"]
    rge["two_loop_coverage_sha256"] = iso.canonical_digest(rge["two_loop_coverage_manifest"])


def hook_spark_manifest(files: dict) -> None:
    """Recompute sha256 and bytes of every listed payload; keep the payload files in sync."""
    ev = files["results/evidence.json"]
    payloads = spark_payloads(ev)
    for fname, meta in ev["spark_manifest"]["files"].items():
        if fname not in payloads:
            raise RepairError("spark_manifest lists an unknown payload " + fname)
        rel = "results/" + fname
        derived = json.loads(iso.canonical_payload_bytes(payloads[fname]))
        if files.get("_edited", {}).get(rel) and files[rel] != derived:
            raise RepairError(f"{rel} was edited but disagrees with the evidence copy the reducer binds")
        raw = iso.canonical_payload_bytes(payloads[fname])
        meta["sha256"] = iso.sha256_bytes(raw)
        meta["bytes"] = len(raw)
        files[rel] = derived


HOOKS = {
    "parameter_sha256": hook_parameter_sha256,
    "phi1_state": hook_phi1_state,
    "two_loop_coverage": hook_two_loop_coverage,
    "spark_manifest": hook_spark_manifest,
}


# ---------------------------------------------------------------- substitution files
def load_subs(subs_dir: Path) -> dict[str, list[tuple[str, dict]]]:
    out = {s: [] for s in SETS}
    for path in sorted(Path(subs_dir).glob("subs_*.json")):
        name = path.name
        set_name = name[len("subs_"):].split("_", 1)[0]
        if set_name not in SETS:
            raise RepairError(f"substitution file for unknown set: {name}")
        obj = json.loads(path.read_text())
        if not isinstance(obj, dict) or obj.get("schema") != 1 or obj.get("baseline") != iso.BASELINE:
            raise RepairError(f"wrong schema or baseline in {name}")
        if obj.get("set") != set_name:
            raise RepairError(f"set field disagrees with file name in {name}")
        edits, hooks = obj.get("edits"), obj.get("rehash", [])
        if not isinstance(edits, list) or not isinstance(hooks, list) or any(h not in HOOKS for h in hooks):
            raise RepairError(f"malformed edits or unknown rehash hook in {name}")
        for e in edits:
            if (not isinstance(e, dict) or e.get("file") not in EDITABLE or "value" not in e
                    or not isinstance(e.get("path"), list) or not e["path"]
                    or any(type(k) not in (str, int) for k in e["path"])):
                raise RepairError(f"malformed edit in {name}")
        out[set_name].append((name, obj))
    return out


def _apply_edit(root, path: list, value) -> bool:
    """Replace the value at path; returns True when a new final dict key was added."""
    node = root
    for key in path[:-1]:
        if isinstance(node, dict) and isinstance(key, str) and key in node:
            node = node[key]
        elif isinstance(node, list) and type(key) is int and 0 <= key < len(node):
            node = node[key]
        else:
            raise RepairError("edit path does not exist: " + json.dumps(path))
    last = path[-1]
    if isinstance(node, dict) and isinstance(last, str):
        added = last not in node
        node[last] = deepcopy(value)
        return added
    if isinstance(node, list) and type(last) is int and 0 <= last < len(node):
        node[last] = deepcopy(value)
        return False
    raise RepairError("edit path does not exist: " + json.dumps(path))


def _overlaps(a: tuple, b: tuple) -> bool:
    n = min(len(a), len(b))
    return a[:n] == b[:n]


def collect_edits(set_names: tuple[str, ...], subs: dict) -> tuple[list[dict], list[str], list[str]]:
    """Ordered edits and hooks of the given sets; conflicts = same or nested path, different set
    (or file) and different value."""
    edits, hooks, conflicts = [], [], []
    for s in set_names:
        for name, obj in subs[s]:
            for e in obj["edits"]:
                edits.append({"set": s, "src": name, "file": e["file"], "path": list(e["path"]),
                              "value": e["value"]})
            hooks.extend(h for h in obj.get("rehash", []) if h not in hooks)
    for i, a in enumerate(edits):
        for b in edits[i + 1:]:
            if a["file"] != b["file"] or a["src"] == b["src"]:
                continue
            if _overlaps(tuple(a["path"]), tuple(b["path"])):
                same = a["path"] == b["path"] and json.dumps(a["value"], sort_keys=True) == json.dumps(
                    b["value"], sort_keys=True)
                if not same:
                    conflicts.append(f"{a['file']}:{json.dumps(a['path'])} {a['src']} vs {b['src']}")
    return edits, [h for h in HOOK_ORDER if h in hooks], conflicts


def build_set(base_files: dict, set_names: tuple[str, ...], subs: dict) -> tuple[dict, dict]:
    files = {rel: deepcopy(obj) for rel, obj in base_files.items()}
    edits, hooks, conflicts = collect_edits(set_names, subs)
    if conflicts:
        raise RepairError("conflicting edits: " + "; ".join(conflicts))
    edited, added = {}, 0
    for e in edits:
        added += _apply_edit(files[e["file"]], e["path"], e["value"])
        edited[e["file"]] = True
    files["_edited"] = edited
    for h in hooks:
        HOOKS[h](files)
    files.pop("_edited")
    return files, {"edits": len(edits), "hooks": hooks, "added_keys": added,
                   "edited_files": sorted(edited)}


# ---------------------------------------------------------------- runner
def run_sets(subs: dict, work: Path) -> dict:
    co = iso.Checkout(work, "r4_repair").create()
    log = work / "repair_sets.log"
    table = {}
    try:
        base = {rel: iso.load_json(co.lane / rel) for rel in iso.RESULT_FILES}
        archived = iso.load_json(co.lane / "results" / "verdict.json")
        plan = {"F0": (), "F1": ("F1",), "F2": ("F2",), "F3": ("F3",), "F123": SETS}
        for set_id, names in plan.items():
            row = {"label": None, "reason": None, "edits": 0, "hooks": [], "executed": False}
            try:
                files, info = build_set(base, names, subs)
                row.update(info)
            except RepairError as exc:
                row["reason"] = "fail closed: " + str(exc)
                table[set_id] = row
                continue
            copy = co.copy_lane(f"repair_{set_id}")
            for rel in iso.RESULT_FILES:
                iso.write_result_file(copy, rel, files[rel])
            if set_id == "F0":
                row["files_parse_equal_untouched"] = all(
                    iso.load_json(copy / rel) == iso.load_json(co.lane / rel) for rel in iso.RESULT_FILES)
                row["files_byte_identical"] = all(
                    (copy / rel).read_bytes() == (co.lane / rel).read_bytes() for rel in iso.RESULT_FILES)
            res = iso.reduce_in_child(co, copy, log=log)
            shutil.rmtree(copy)
            row.update(label=res.get("label"), reason=res.get("reason"),
                       executed=not res.get("crashed") and res.get("verdict_py_sha256") == iso.R4_VERDICT_SHA
                       and res.get("verdict_py_in_lane") is True)
            if set_id == "F0":
                row["output_equals_archived_verdict"] = res.get("output") == archived
            table[set_id] = row
        split = {}
        if len(subs["F1"]) > 1:
            for name, obj in subs["F1"]:
                entry = {"label": None, "reason": None, "executed": False}
                try:
                    files, info = build_set(base, ("F1",), dict(subs, F1=[(name, obj)]))
                except RepairError as exc:
                    entry["reason"] = "fail closed: " + str(exc)
                    split[name] = entry
                    continue
                copy = co.copy_lane("repair_F1_only_" + name[len("subs_F1_"):-len(".json")])
                for rel in iso.RESULT_FILES:
                    iso.write_result_file(copy, rel, files[rel])
                res = iso.reduce_in_child(co, copy, log=log)
                shutil.rmtree(copy)
                entry.update(label=res.get("label"), reason=res.get("reason"), edits=info["edits"],
                             hooks=info["hooks"],
                             executed=not res.get("crashed") and res.get("verdict_py_sha256") == iso.R4_VERDICT_SHA
                             and res.get("verdict_py_in_lane") is True)
                split[name] = entry
    finally:
        co.remove()
    f0 = table["F0"]
    meas = {
        "I_repair_sets_run": sum(1 for s in ALL_SETS if table[s]["executed"]),
        "I_repair_identity_F0": bool(f0["executed"] and f0.get("files_parse_equal_untouched")
                                     and f0.get("output_equals_archived_verdict")),
    }
    for s in ALL_SETS:
        meas[f"D_repair_{s}_closure"] = bool(table[s]["executed"] and table[s]["label"] == iso.CLOSURE)
    diag = {"sets": table, "checkout_removed": co.removed(), "hook_order": list(HOOK_ORDER),
            "reading": ("Edits apply in sorted subs file-name order; hooks run once per set in the fixed "
                        "dependency order hook_order; spark_manifest derives each payload from the evidence "
                        "copy R4 binds (verdict.py:345-352), rewrites the payload file and leaves 'chunks' "
                        "untouched; a set that cannot be built fails closed and is not counted as run.")}
    if split:
        diag["f1_split"] = {"sets": split,
                            "reading": ("diagnostic only, not a gate input: F1 rebuilt from each of its "
                                        "substitution files alone and reduced by R4's unchanged verdict.py, "
                                        "to attribute an F1 failure to one substitution")}
    return {"measurements": meas, "diagnostics": diag}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--subs-dir", default=str(iso.LANE / "results" / "parts"))
    ap.add_argument("--out", default=str(iso.LANE / "results" / "parts" / "d_repair.json"))
    ap.add_argument("--work-dir", default=None)
    args = ap.parse_args()
    try:
        subs = load_subs(Path(args.subs_dir))
    except RepairError as exc:
        print(f"invalid substitution files: {exc}", file=sys.stderr)
        return 2
    missing = [s for s in SETS if not subs[s]]
    if missing:
        print("missing subs for " + ", ".join(missing), file=sys.stderr)
        return 2
    work = iso.make_work_dir(args.work_dir, "repair-")
    out = run_sets(subs, work)
    out["diagnostics"]["subs_files"] = {s: [name for name, _ in subs[s]] for s in SETS}
    iso.write_part(Path(args.out), iso.part_file("repair_sets.py", out["measurements"], out["diagnostics"]))
    print(iso.lane_json_text(out["measurements"]), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
