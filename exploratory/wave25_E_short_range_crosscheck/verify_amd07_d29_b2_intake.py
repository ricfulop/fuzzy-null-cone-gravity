"""Pre-ship probe of the AMD-07 B2 trilayer intake against decision D29 (matrix e8927e35).

D29 (decisions.tsv row 30) asks _evaluate_b2_moritz_trilayers to enforce:
  R1  O7 boolean consistency across the top-level row, b1_mark_key and b1_mark_provenance;
  R2  full 5-tuple deduplication: identical records merge once; conflicting duplicates are rejected;
  R3  strict native-int witness vector components (no int(x) coercion);
  R4  witness vector length == h21_minus.
R5 is a control that is already implemented: top-level o7_hits_S and s_is_o7 must be native bool.
R3b is this probe's reading of "strict witness vector": a malformed witness entry must be rejected,
not silently dropped. It is not an explicit D29 item and is reported separately.

Each case mutates one copy of a live certified trilayer row (B1 handoff, sha pinned) and calls the
frozen function, which is loaded from git at e8927e35 and not modified. A case is a GAP when D29 requires
a rejection or a merge and the function instead returns normally with the defect. Any exception other
than TypeError or ValueError is a probe defect (status probe_error), never a verdict.

The probe also replicates build_all()'s two pin checks: EXPECTED_GATE_SHA256 and EXPECTED_CLASSIFIER_SHA256
in reproduce.py against the bytes at the same commit. A mismatch makes build_all() raise before any data
is read. A census of the live B1 and B1b evaluated files reports identical 5-tuples, and whether the live
witnesses already satisfy the strict native-int and h21_minus rules.

Sources are read with git show; lean_check is stubbed because this intake does not use it. Nothing is
written; the live files are read only.
Run from this folder:  python3 -I -B verify_amd07_d29_b2_intake.py
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
MATRIX_COMMIT = "e8927e35"
MATRIX_DIR = "exploratory/wave25_E_link4_inverse_filter_matrix"
SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
B2_DIR = SCRATCH / "wave25-B2-ks-pfv-chirality-2026-12-04"
B1_PATH = B2_DIR / "b1_handoff_evaluated.json"
B1B_PATH = B2_DIR / "b1b_handoff_evaluated.json"
B1_SHA256 = "dcd33c18268fd10d19fae780bfc87a3fa5b194427b7e77146e5ad191066ac4f3"
B1B_SHA256 = "b72cf93d0bcaef67a7077be952fa8c427f3faca8fa7f4730902777b03f4a9f0b"
TRILAYER = "CERTIFIED_H3_MINUS_LCS_TRILAYER"
FAIL_CLOSED = (TypeError, ValueError)


def git_show(rel: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{MATRIX_COMMIT}:{MATRIX_DIR}/{rel}"],
        check=True,
        capture_output=True,
    ).stdout


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_source(name: str, rel: str) -> types.ModuleType:
    data = git_show(rel)
    module = types.ModuleType(name)
    module.__file__ = f"{MATRIX_COMMIT}:{MATRIX_DIR}/{rel}"
    sys.modules[name] = module
    exec(compile(data.decode("utf-8"), module.__file__, "exec"), module.__dict__)
    return module


def read_live(path: Path, expected_sha: str) -> bytes:
    raw = path.read_bytes()
    if sha256(raw) != expected_sha:
        raise RuntimeError(f"{path.name} sha mismatch: {sha256(raw)}")
    return raw


def passing_index(row: dict[str, Any]) -> int:
    for idx, w in enumerate(row["all_certified_pfv_witnesses"]):
        if isinstance(w, dict) and w.get("all_pass") is True and isinstance(w.get("M"), list) and isinstance(w.get("K_std"), list):
            return idx
    raise ValueError("template row has no passing witness")


def build_cases(row: dict[str, Any]) -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = []
    widx = passing_index(row)

    def add(name: str, requirement: str, payload: dict[str, Any], expect: str) -> None:
        cases.append({"name": name, "requirement": requirement, "payload": payload, "expect": expect})

    add("baseline_trilayer_row", "control", {"results": [copy.deepcopy(row)]}, "accept")

    r = copy.deepcopy(row)
    r["s_is_o7"] = "false"
    add("R5_top_s_is_o7_string", "R5", {"results": [r]}, "reject")
    r = copy.deepcopy(row)
    r["o7_hits_S"] = "false"
    add("R5_top_o7_hits_S_string", "R5", {"results": [r]}, "reject")

    r = copy.deepcopy(row)
    r["o7_hits_S"] = not row["o7_hits_S"]
    add("R1_top_o7_hits_S_asymmetric", "R1", {"results": [r]}, "reject")
    for where in ("b1_mark_key", "b1_mark_provenance"):
        r = copy.deepcopy(row)
        r[where]["o7_hits_S"] = not row["o7_hits_S"]
        add(f"R1_{where}_o7_hits_S_asymmetric", "R1", {"results": [r]}, "reject")
        r = copy.deepcopy(row)
        r[where]["s_is_o7"] = (not row["s_is_o7"]) if isinstance(row["s_is_o7"], bool) else True
        add(f"R1_{where}_s_is_o7_asymmetric", "R1", {"results": [r]}, "reject")
    r = copy.deepcopy(row)
    r["b1_mark_provenance"]["o7_hits_S"] = "false"
    add("R1_b1_mark_provenance_o7_hits_S_string", "R1", {"results": [r]}, "reject")

    add("R2_identical_duplicate_merges", "R2", {"results": [copy.deepcopy(row), copy.deepcopy(row)]}, "merge_once")
    r2 = copy.deepcopy(row)
    k_vec = r2["all_certified_pfv_witnesses"][widx]["K_std"]
    k_vec[0] = int(k_vec[0]) + 1000
    add("R2_conflicting_duplicate_rejected", "R2", {"results": [copy.deepcopy(row), r2]}, "reject")

    for label, value in (("M0_float", 1.5), ("M0_bool", True), ("M0_string", "2")):
        r = copy.deepcopy(row)
        r["all_certified_pfv_witnesses"][widx]["M"][0] = value
        add(f"R3_witness_{label}", "R3", {"results": [r]}, "reject")
    r = copy.deepcopy(row)
    r["all_certified_pfv_witnesses"][widx]["K_std"][0] = 1.5
    add("R3_witness_K0_float", "R3", {"results": [r]}, "reject")

    r = copy.deepcopy(row)
    r["all_certified_pfv_witnesses"].append("corrupt entry")
    add("R3b_malformed_entry_rejected", "R3b", {"results": [r]}, "reject")

    r = copy.deepcopy(row)
    r["all_certified_pfv_witnesses"][widx]["M"] = r["all_certified_pfv_witnesses"][widx]["M"][:-1]
    add("R4_witness_M_one_short", "R4", {"results": [r]}, "reject")
    r = copy.deepcopy(row)
    r["all_certified_pfv_witnesses"][widx]["K_std"] = r["all_certified_pfv_witnesses"][widx]["K_std"] + [0]
    add("R4_witness_K_std_one_long", "R4", {"results": [r]}, "reject")
    return cases


def run(rep: types.ModuleType, payload: dict[str, Any]) -> dict[str, Any]:
    try:
        res = rep._evaluate_b2_moritz_trilayers(payload)
    except FAIL_CLOSED as exc:
        return {"status": "rejected", "error": type(exc).__name__, "message": str(exc)[:160]}
    except Exception as exc:  # a probe defect, never a verdict
        return {"status": "probe_error", "error": type(exc).__name__, "message": str(exc)[:160]}
    return {
        "status": "accepted",
        "marks_evaluated": res["marks_evaluated"],
        "trilayer_pfv_appearances": res["trilayer_pfv_appearances_across_marks"],
        "trilayer_distinct_flux": res["trilayer_distinct_vertex_flux_tuples"],
        "reconciled": res["all_trilayer_witness_counts_reconciled"],
        "distinct_geometry": res["distinct_mark_geometry_tuples"],
    }


def met(case: dict[str, Any], outcome: dict[str, Any], baseline: dict[str, Any]) -> bool:
    status = outcome["status"]
    if status == "probe_error":
        return False
    expect = case["expect"]
    if expect == "accept":
        return status == "accepted"
    if expect == "reject":
        return status == "rejected"
    if expect == "merge_once":
        return status == "accepted" and all(
            outcome[k] == baseline[k] for k in ("marks_evaluated", "trilayer_pfv_appearances", "trilayer_distinct_flux")
        )
    raise ValueError(expect)


def o7_consistent(row: dict[str, Any]) -> bool:
    for field in ("o7_hits_S", "s_is_o7"):
        top = row.get(field)
        for where in ("b1_mark_key", "b1_mark_provenance"):
            if (row.get(where) or {}).get(field) != top:
                return False
    return True


def witness_checks(rows: list[dict[str, Any]]) -> dict[str, int]:
    """Would D29's strict-int and h21_minus rules reject any live passing witness?"""
    passing = [
        (r, w)
        for r in rows
        for w in r.get("all_certified_pfv_witnesses", [])
        if isinstance(w, dict) and w.get("all_pass") is True and isinstance(w.get("M"), list) and isinstance(w.get("K_std"), list)
    ]
    components = [x for _, w in passing for x in (*w["M"], *w["K_std"])]
    return {
        "passing_witnesses": len(passing),
        "witness_components_not_native_int": sum(1 for x in components if type(x) is not int),
        "witness_vectors_off_h21_minus": sum(
            1 for r, w in passing if len(w["M"]) != r.get("h21_minus") or len(w["K_std"]) != r.get("h21_minus")
        ),
    }


def census(rep: types.ModuleType, clf: types.ModuleType, path: Path, expected_sha: str) -> dict[str, Any]:
    data = clf.loads_strict_json_decimal(read_live(path, expected_sha).decode("utf-8"))
    res = rep._evaluate_b2_moritz_trilayers(data)
    groups: dict[tuple[Any, ...], list[str]] = {}
    for m in res["marks"]:
        key = (m["b2_vertex_hash_id"], m["primal_fan_sha256"], tuple(m["parity_t"]), m["target_ray"], m["S_type"])
        groups.setdefault(key, []).append(m["polytope_id"])
    return {
        "marks_evaluated": res["marks_evaluated"],
        "distinct_mark_geometry_tuples": res["distinct_mark_geometry_tuples"],
        "identical_5tuple_groups": sorted(ids for ids in groups.values() if len(ids) > 1),
        "trilayer_pfv_appearances": res["trilayer_pfv_appearances_across_marks"],
        "trilayer_distinct_flux": res["trilayer_distinct_vertex_flux_tuples"],
        "all_reconciled": res["all_trilayer_witness_counts_reconciled"],
        "all_fail_closed": res["all_fail_closed"],
        "nested_o7_consistent_with_top": all(o7_consistent(r) for r in data["results"]),
        "upstream_dedup_merges": len(data.get("deduplicated_record_merges", [])),
        **witness_checks(data["results"]),
    }


def build_report() -> dict[str, Any]:
    gate_bytes = git_show("design_gate.json")
    clf_bytes = git_show("classifier.py")
    repro_bytes = git_show("reproduce.py")
    clf = load_source("classifier", "classifier.py")
    sys.modules["lean_check"] = types.ModuleType("lean_check")  # stub: the B2 intake does not use it
    rep = load_source("reproduce", "reproduce.py")

    gate_sha, clf_sha = sha256(gate_bytes), sha256(clf_bytes)
    b1_rows = clf.loads_strict_json_decimal(read_live(B1_PATH, B1_SHA256).decode("utf-8"))["results"]
    template = copy.deepcopy(next(r for r in b1_rows if r.get("lcs_pfv_scope") == TRILAYER))
    cases = build_cases(template)
    baseline = run(rep, cases[0]["payload"])

    results = []
    for case in cases:
        outcome = run(rep, case["payload"])
        results.append(
            {
                "name": case["name"],
                "requirement": case["requirement"],
                "expect": case["expect"],
                "status": outcome["status"],
                "met": met(case, outcome, baseline),
                "outcome": outcome,
            }
        )

    return {
        "pins": {
            "design_gate_sha256": gate_sha,
            "classifier_sha256": clf_sha,
            "reproduce_sha256": sha256(repro_bytes),
            "b1_handoff_sha256": B1_SHA256,
            "b1b_handoff_sha256": B1B_SHA256,
        },
        "reproduce_pins": {
            "expected_gate_sha256": rep.EXPECTED_GATE_SHA256,
            "expected_classifier_sha256": rep.EXPECTED_CLASSIFIER_SHA256,
            "gate_pin_matches": gate_sha == rep.EXPECTED_GATE_SHA256,
            "classifier_pin_matches": clf_sha == rep.EXPECTED_CLASSIFIER_SHA256,
        },
        "template": {
            "polytope_id": template["polytope_id"],
            "S_type": template["S_type"],
            "h21_minus": template["h21_minus"],
            "mirror_lattice_index": template["mirror_lattice_index"],
            "witness_count": len(template["all_certified_pfv_witnesses"]),
            "passing_vector_lengths_M_K": sorted(
                {(len(w["M"]), len(w["K_std"])) for w in template["all_certified_pfv_witnesses"] if w.get("all_pass") is True}
            ),
        },
        "baseline": baseline,
        "census": {
            "B1": census(rep, clf, B1_PATH, B1_SHA256),
            "B1b": census(rep, clf, B1B_PATH, B1B_SHA256),
        },
        "cases": results,
        "unmet": [r["name"] for r in results if not r["met"]],
        "probe_errors": [r["name"] for r in results if r["status"] == "probe_error"],
    }


def main() -> int:
    print(json.dumps(build_report(), indent=2, sort_keys=True, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
