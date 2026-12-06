"""Post-ship probe of the AMD-07 B2 intakes against decision D29 (matrix 2b51d60f, the AMD-07 ship).
The pre-ship pins at e8927e35 are in git history (commits ead4867d and 12910676).

D29 (decisions.tsv row 30) asks _evaluate_b2_moritz_trilayers to enforce:
  R1  O7 boolean consistency across the top-level row, b1_mark_key and b1_mark_provenance;
  R2  full 5-tuple deduplication: identical records merge once; conflicting duplicates are rejected;
  R3  strict native-int witness vector components (no int(x) coercion);
  R4  witness vector length == h21_minus.
R5 is a control that is already implemented: top-level o7_hits_S and s_is_o7 must be native bool.

Groups outside D29's explicit list, reported separately:
  R3b a malformed witness entry must be rejected, not silently dropped;
  R2b the geometry key (parity, target ray, primal-fan digest, S_type) must be shape-checked, and must agree
      between key and provenance, before dedup (calcite #2148). D29's 5-tuple is the closest explicit item;
  R2c torsion metadata must be native (index int, flag bool) and satisfy flag == (index == 1), on both the
      B2 trilayer path and the raw B1b torsion-free path (_evaluate_b1b_torsion_free_handoff) (calcite #2156);
  R6 every row of a same-key duplicate must pass its gravity intake, whichever row comes first (calcite #2665).

Templates are live rows, each copied and mutated once per case, with input shas pinned:
  A  the first CERTIFIED_H3_MINUS_LCS_TRILAYER row of the B1 handoff (KS_75_3_08: index 2, torsion_free false,
     two passing witnesses). Used for R1-R5, R3b, and the R2b/R2c B2 mutations.
  B  the B1b-evaluated KS_74_4_05 row (index 1, torsion_free true): the row calcite cites in #2148 and #2156.
     Used for the R2b/R2c B2 mutations.
  C  the raw B1b candidate KS_74_4_05 (parent only): the R2b/R2c B1b-path mutations.

A case is a GAP when its requirement needs a rejection or a merge and the matrix function instead returns
normally with the defect. Any exception other than TypeError or ValueError is a probe defect (status
probe_error), never a verdict.

The probe also replicates build_all()'s two pin checks: EXPECTED_GATE_SHA256 and EXPECTED_CLASSIFIER_SHA256
in reproduce.py against the bytes at the same commit. A census reports identical 5-tuples, whether live
witnesses satisfy the strict native-int and h21_minus rules, whether live geometry keys pass the shape and
agreement checks, and whether live torsion metadata passes the native and flag checks. Each R2b B2 case also
reports the outcome of [original, mutated] as a pair.

Sources are read with git show; lean_check is stubbed because these intakes do not use it. Nothing is
written; the live files are read only.
Run from this folder:  python3 -I -B verify_amd07_d29_b2_intake.py
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
MATRIX_COMMIT = "2b51d60f"
MATRIX_DIR = "exploratory/wave25_E_link4_inverse_filter_matrix"
SCRATCH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
B2_DIR = SCRATCH / "wave25-B2-ks-pfv-chirality-2026-12-04"
B1_PATH = B2_DIR / "b1_handoff_evaluated.json"
B1B_PATH = B2_DIR / "b1b_handoff_evaluated.json"
B1B_RAW_PATH = SCRATCH / "wave25-B1b-moritz-trilayer-screen-2026-12-04" / "b1b_to_b2_handoff.json"
B1_SHA256 = "dcd33c18268fd10d19fae780bfc87a3fa5b194427b7e77146e5ad191066ac4f3"
B1B_SHA256 = "b72cf93d0bcaef67a7077be952fa8c427f3faca8fa7f4730902777b03f4a9f0b"
B1B_RAW_SHA256 = "bbb78f428d014a9a4d165ef5c48e52717ee0a07c2ded032a8f68343068faf1c8"
TRILAYER = "CERTIFIED_H3_MINUS_LCS_TRILAYER"
TEMPLATE_A_ID = "KS_75_3_08"
TEMPLATE_B_ID = "KS_74_4_05"
# Synthetic companion alias (calcite #2530): same five-field key and witness payload, distinct ID and path.
# The ID sorts before TEMPLATE_B_ID and the path after its path, so sorting the two lists separately mispairs them.
ALIAS_CONTROL_ID = "KS_74_3_99_ALIAS"
ALIAS_CONTROL_PATH = "candidates[5]"  # first raw index past the five upstream candidates; candidates[1] is KS_74_4_28 (calcite #2613)
FAIL_CLOSED = (TypeError, ValueError)
FAN_SHA = re.compile(r"[0-9a-f]{64}")


def git_show(rel: str) -> bytes:
    return subprocess.run(
        ["git", "-C", str(LANE), "show", f"{MATRIX_COMMIT}:{MATRIX_DIR}/{rel}"],
        check=True,
        capture_output=True,
    ).stdout


def require_matrix_commit() -> None:
    """Fail fast, naming GIT_DIR, when the matrix commit is unreadable from this lane.

    A bare copy of the lane has no object store, so each git show would fail deep inside the loader. Replays
    outside the repository need GIT_DIR=<repo>/.git (for a worktree, the main repository's .git).
    """
    done = subprocess.run(
        ["git", "-C", str(LANE), "rev-parse", "--verify", "--quiet", f"{MATRIX_COMMIT}^{{commit}}"],
        capture_output=True,
        text=True,
    )
    if done.returncode != 0:
        raise RuntimeError(
            f"matrix commit {MATRIX_COMMIT} is not readable from {LANE}; "
            "set GIT_DIR to the repository's .git directory and rerun"
        )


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


def unique_row(rows: list[dict[str, Any]], polytope_id: str) -> dict[str, Any]:
    hits = [r for r in rows if r.get("polytope_id") == polytope_id]
    if len(hits) != 1:
        raise ValueError(f"expected one row for {polytope_id}, found {len(hits)}")
    return copy.deepcopy(hits[0])


def with_fields(row: dict[str, Any], **fields: Any) -> dict[str, Any]:
    r = copy.deepcopy(row)
    r.update(fields)
    return r


def with_section(row: dict[str, Any], section: str, key: str, value: Any) -> dict[str, Any]:
    r = copy.deepcopy(row)
    r[section][key] = value
    return r


def add_case(
    cases: list[dict[str, Any]],
    name: str,
    requirement: str,
    fn: str,
    payload: dict[str, Any],
    expect: str,
    pair_with: dict[str, Any] | None = None,
) -> None:
    case: dict[str, Any] = {"name": name, "requirement": requirement, "fn": fn, "payload": payload, "expect": expect}
    if pair_with is not None:
        case["pair_with"] = pair_with
    cases.append(case)


def trilayer_cases(row: dict[str, Any]) -> list[dict[str, Any]]:
    """Template A: R5 controls, R1 O7 consistency, R2 identical and conflicting duplicates, R3, R3b, R4."""
    cases: list[dict[str, Any]] = []
    widx = passing_index(row)

    def add(name: str, requirement: str, payload: dict[str, Any], expect: str) -> None:
        add_case(cases, name, requirement, "b2", payload, expect)

    add("R5_top_s_is_o7_string", "R5", {"results": [with_fields(row, s_is_o7="false")]}, "reject")
    add("R5_top_o7_hits_S_string", "R5", {"results": [with_fields(row, o7_hits_S="false")]}, "reject")

    add("R1_top_o7_hits_S_asymmetric", "R1", {"results": [with_fields(row, o7_hits_S=not row["o7_hits_S"])]}, "reject")
    for where in ("b1_mark_key", "b1_mark_provenance"):
        add(
            f"R1_{where}_o7_hits_S_asymmetric",
            "R1",
            {"results": [with_section(row, where, "o7_hits_S", not row["o7_hits_S"])]},
            "reject",
        )
        flipped = (not row["s_is_o7"]) if isinstance(row["s_is_o7"], bool) else True
        add(f"R1_{where}_s_is_o7_asymmetric", "R1", {"results": [with_section(row, where, "s_is_o7", flipped)]}, "reject")
    add(
        "R1_b1_mark_provenance_o7_hits_S_string",
        "R1",
        {"results": [with_section(row, "b1_mark_provenance", "o7_hits_S", "false")]},
        "reject",
    )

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


def geometry_variants_b2(row: dict[str, Any]) -> list[tuple[str, dict[str, Any]]]:
    prov_parity = list(row["b1_mark_provenance"]["parity_t"])
    conflicting_s_type = "dP0" if row["S_type"] == "F0" else "F0"
    return [
        ("parity_boolean", with_section(row, "b1_mark_provenance", "parity_t", [bool(x) for x in prov_parity])),
        ("parity_three_entries", with_section(row, "b1_mark_provenance", "parity_t", prov_parity[:3])),
        ("parity_nonbinary", with_section(row, "b1_mark_provenance", "parity_t", [2] + prov_parity[1:])),
        ("target_ray_fractional", with_section(row, "b1_mark_provenance", "target_ray", 1.5)),
        ("fan_digest_malformed", with_section(row, "b1_mark_provenance", "primal_fan_sha256", "not-a-sha256")),
        ("fan_digest_key_vs_provenance", with_section(row, "b1_mark_key", "primal_fan_sha256", "f" * 64)),
        ("S_type_key_vs_top_level", with_section(row, "b1_mark_key", "S_type", conflicting_s_type)),
    ]


def torsion_variants(row: dict[str, Any]) -> list[tuple[str, dict[str, Any]]]:
    idx, tf = row["mirror_lattice_index"], row["mirror_torsion_free"]
    return [
        ("index_bool_true", with_fields(row, mirror_lattice_index=True)),
        ("index_float_1p9", with_fields(row, mirror_lattice_index=1.9)),
        ("torsion_string_false", with_fields(row, mirror_torsion_free="false")),
        ("torsion_int_1", with_fields(row, mirror_torsion_free=1)),
        ("contradiction_index", with_fields(row, mirror_lattice_index=1 if idx != 1 else 2)),
        ("contradiction_torsion", with_fields(row, mirror_torsion_free=not tf)),
    ]


def b2_geometry_torsion_cases(row: dict[str, Any]) -> list[dict[str, Any]]:
    """R2b and R2c on one B2 template row (A or B). Each mutation is one copy of the row."""
    tag = row["polytope_id"]
    cases: list[dict[str, Any]] = []
    add_case(cases, f"baseline_b2_{tag}", "control", "b2", {"results": [copy.deepcopy(row)]}, "accept")
    for suffix, mutated in geometry_variants_b2(row):
        add_case(
            cases,
            f"R2b_b2_{tag}_{suffix}",
            "R2b",
            "b2",
            {"results": [mutated]},
            "reject",
            pair_with=copy.deepcopy(row),
        )
    for suffix, mutated in torsion_variants(row):
        add_case(cases, f"R2c_b2_{tag}_{suffix}", "R2c", "b2", {"results": [mutated]}, "reject")
    return cases


def b1b_geometry_torsion_cases(cand: dict[str, Any]) -> list[dict[str, Any]]:
    """R2b and R2c on the raw B1b parent candidate (its nested F0 record is left untouched)."""
    cases: list[dict[str, Any]] = []
    add_case(cases, "baseline_b1b_candidate", "control", "b1b", {"candidates": [copy.deepcopy(cand)]}, "accept")
    parity = list(cand["parity_t"])
    variants = [
        ("parity_boolean", with_fields(cand, parity_t=[bool(x) for x in parity])),
        ("parity_three_entries", with_fields(cand, parity_t=parity[:3])),
        ("parity_nonbinary", with_fields(cand, parity_t=[2] + parity[1:])),
        ("target_ray_fractional", with_fields(cand, target_ray=1.5)),
        ("fan_digest_malformed", with_fields(cand, primal_fan_sha256="not-a-sha256")),
    ]
    for suffix, mutated in variants:
        add_case(cases, f"R2b_b1b_{suffix}", "R2b", "b1b", {"candidates": [mutated]}, "reject")
    for suffix, mutated in torsion_variants(cand):
        add_case(cases, f"R2c_b1b_{suffix}", "R2c", "b1b", {"candidates": [mutated]}, "reject")
    return cases


def b1b_flag_cases(cand: dict[str, Any]) -> list[dict[str, Any]]:
    """Calcite #2539: the direct B1b intake accepts non-bool O7 flags and exports bool(value) (a reading of D29 R1)."""
    cases: list[dict[str, Any]] = []
    for field in ("o7_hits_S", "o_plane_disjoint_S"):
        for suffix, value in (("string_false", "false"), ("int_0", 0), ("int_1", 1), ("null", None)):
            add_case(
                cases,
                f"R1b_direct_b1b_{field}_{suffix}",
                "R1b",
                "b1b",
                {"candidates": [with_fields(cand, **{field: value})]},
                "reject",
            )
    add_case(
        cases,
        "R1b_control_o_plane_native_bool_accepted",
        "control",
        "b1b",
        {"candidates": [with_fields(cand, o_plane_disjoint_S=not cand["o_plane_disjoint_S"])]},
        "accept",
    )
    return cases


def run(rep: types.ModuleType, payload: dict[str, Any], fn: str = "b2") -> dict[str, Any]:
    try:
        res = rep._evaluate_b1b_torsion_free_handoff(payload) if fn == "b1b" else rep._evaluate_b2_moritz_trilayers(payload)
    except FAIL_CLOSED as exc:
        return {"status": "rejected", "error": type(exc).__name__, "message": str(exc)[:160]}
    except Exception as exc:  # a probe defect, never a verdict
        return {"status": "probe_error", "error": type(exc).__name__, "message": str(exc)[:160]}
    if fn == "b1b":
        rec = res["records"][0]  # the parent is expanded first
        return {
            "status": "accepted",
            "provenance_records": res["provenance_records_evaluated"],
            "all_torsion_free_index_1": res["all_torsion_free_index_1"],
            "exported_index": rec["mirror_lattice_index"],
            "exported_torsion_free": rec["mirror_torsion_free"],
            "exported_parity_t": rec["parity_t"],
            "exported_target_ray": rec["target_ray"],
            "exported_primal_fan": rec["primal_fan_sha256"],
            "exported_o7_hits_S": rec["o7_hits_S"],
            "exported_o_plane_disjoint_S": rec["o_plane_disjoint_S"],
            "gate_5_open": rec["gate_5_open"],
        }
    mark = res["marks"][0] if res["marks"] else {}
    return {
        "status": "accepted",
        "marks_evaluated": res["marks_evaluated"],
        "trilayer_pfv_appearances": res["trilayer_pfv_appearances_across_marks"],
        "trilayer_distinct_flux": res["trilayer_distinct_vertex_flux_tuples"],
        "reconciled": res["all_trilayer_witness_counts_reconciled"],
        "distinct_geometry": res["distinct_mark_geometry_tuples"],
        "exported_index": mark.get("mirror_lattice_index"),
        "exported_torsion_free": mark.get("mirror_torsion_free"),
        "exported_parity_t": mark.get("parity_t"),
        "exported_target_ray": mark.get("target_ray"),
        "exported_primal_fan": mark.get("primal_fan_sha256"),
        "exported_S_type": mark.get("S_type"),
        "mark_sources": [[m["polytope_id"], list(m["source_record_ids"])] for m in res["marks"]],
        "mark_pairs": [[m["polytope_id"], list(m["source_record_ids"]), m.get("source_provenance_paths")] for m in res["marks"]],
        "gravity_slot": mark.get("gravity_slot"),
        "aggregate_status": mark.get("aggregate_status"),
        "gate_5_open": mark.get("gate_5_open"),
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
        counts_ok = status == "accepted" and all(
            outcome[k] == baseline[k] for k in ("marks_evaluated", "trilayer_pfv_appearances", "trilayer_distinct_flux")
        )
        if not counts_ok or "source_id" not in case:
            return counts_ok
        # After the merge, exactly one mark carries the duplicated row's source ID (calcite #2480).
        carriers = [sids for _, sids in outcome["mark_sources"] if case["source_id"] in sids]
        return len(carriers) == 1
    if expect == "merge_once_pairs":
        counts_ok = status == "accepted" and all(
            outcome[k] == baseline[k] for k in ("marks_evaluated", "trilayer_pfv_appearances", "trilayer_distinct_flux")
        )
        if not counts_ok:
            return False
        # One merged mark must carry exactly the input (source_record_id, source_provenance_path) pairs, in any order.
        carriers = [m for m in outcome["mark_pairs"] if case["source_id"] in m[1]]
        if len(carriers) != 1 or carriers[0][2] is None or len(carriers[0][1]) != len(carriers[0][2]):
            return False
        return set(zip(carriers[0][1], carriers[0][2])) == set(case["expected_pairs"])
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


def geometry_ok(row: dict[str, Any]) -> bool:
    """Shape and key/provenance agreement of the geometry key, checked before any dedup."""
    prov = row.get("b1_mark_provenance") or {}
    mk = row.get("b1_mark_key") or {}
    fan, parity, ray = prov.get("primal_fan_sha256"), prov.get("parity_t"), prov.get("target_ray")
    return all(
        [
            isinstance(fan, str) and FAN_SHA.fullmatch(fan) is not None,
            fan == mk.get("primal_fan_sha256"),
            isinstance(parity, list) and len(parity) == 4 and all(type(x) is int and x in (0, 1) for x in parity),
            parity == mk.get("parity_t"),
            type(ray) is int and ray >= 0,
            ray == mk.get("target_ray"),
            row.get("S_type") == mk.get("S_type") == prov.get("S_type"),
            row.get("b2_vertex_hash_id") == mk.get("b2_vertex_hash_id"),
        ]
    )


def geometry_census(rows: list[dict[str, Any]]) -> dict[str, int]:
    return {"records": len(rows), "passing": sum(1 for r in rows if geometry_ok(r))}


def torsion_ok(index: Any, flag: Any) -> bool:
    return type(index) is int and index > 0 and type(flag) is bool and flag == (index == 1)


def torsion_census(records: list[dict[str, Any]]) -> dict[str, int]:
    return {
        "records": len(records),
        "passing": sum(1 for r in records if torsion_ok(r.get("mirror_lattice_index"), r.get("mirror_torsion_free"))),
    }


def raw_b1b_records(data: dict[str, Any]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for cand in data["candidates"]:
        out.append(cand)
        if cand.get("f0_o7_disjoint_mark") is not None:
            out.append(cand["f0_o7_disjoint_mark"])
    return out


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


def raw_direct_census(rep: types.ModuleType, raw: dict[str, Any]) -> dict[str, Any]:
    # The direct B1b intake keeps every provenance record; the identical five-field pair is reported as one shared group.
    res = rep._evaluate_b1b_torsion_free_handoff(raw)
    return {
        "provenance_records_evaluated": res["provenance_records_evaluated"],
        "distinct_geometry_tuples": res["distinct_geometry_tuples"],
        "shared_geometry_provenance_groups": sorted(
            sorted(group["source_ids"]) for group in res["shared_geometry_provenance_groups"]
        ),
        "upstream_dedup_merges": len(raw.get("deduplicated_record_merges", [])),
    }


def source_pairs_census(rows: list[dict[str, Any]]) -> dict[str, Any]:
    merged = next(r for r in rows if r["polytope_id"] == "KS_74_4_04")
    return {
        "rows": len(rows),
        "aligned": sum(1 for r in rows if len(r["source_record_ids"]) == len(r["source_provenance_paths"])),
        "KS_74_4_04_pairs": sorted([list(p) for p in zip(merged["source_record_ids"], merged["source_provenance_paths"])]),
    }


WITNESS_MUTATIONS = ("K_pub", "p", "N_matrix", "Q_PFV", "all_pass_contradiction")
CONTROL_MUTATION = "K_std_control"


def mutate_witness(row: dict[str, Any], widx: int, name: str) -> dict[str, Any]:
    # Single certificate-field mutations that leave the five-field key and (M, K_std) unchanged (calcite #2599).
    r = copy.deepcopy(row)
    w = r["all_certified_pfv_witnesses"][widx]
    if name == "K_pub":
        w["K_pub"][0] = int(w["K_pub"][0]) + 1
    elif name == "p":
        w["p"][0] = "1/3"
    elif name == "N_matrix":
        w["N_matrix"][0][0] = int(w["N_matrix"][0][0]) + 1
    elif name == "Q_PFV":
        w["Q_PFV"] = "8"
    elif name == "all_pass_contradiction":
        w["checks"]["cone_interior"] = False  # all_pass stays True
    elif name == "all_pass_flip":
        w["all_pass"] = False  # control (swift-voxel #2688): the passing set shrinks, so the duplicate signature must see it
    elif name == CONTROL_MUTATION:
        w["K_std"][0] = int(w["K_std"][0]) + 1000  # moves the (vertex, M, K_std) flux tuple; visible beside the clean row
    else:
        raise ValueError(name)
    return r


def evaluate_json(rep: types.ModuleType, rows: list[dict[str, Any]]) -> str:
    # The matrix's evaluated output as canonical JSON, tagged with its status; a probe defect is never a verdict.
    try:
        return "accepted:" + json.dumps(rep._evaluate_b2_moritz_trilayers({"results": rows}), sort_keys=True, default=str)
    except FAIL_CLOSED as exc:
        return "rejected:" + type(exc).__name__
    except Exception as exc:
        return "probe_error:" + type(exc).__name__


def witness_blindness_census(rep: types.ModuleType, row: dict[str, Any]) -> dict[str, Any]:
    # Calcite #2599: can the matrix output tell a one-field certificate change from the clean row, alone or beside it?
    # Only the duplicate context exposes K_std, through the (vertex, M, K_std) flux set.
    widx = passing_index(row)
    single_clean = evaluate_json(rep, [copy.deepcopy(row)])
    dup_clean = evaluate_json(rep, [copy.deepcopy(row), copy.deepcopy(row)])
    census: dict[str, Any] = {}
    for name in (*WITNESS_MUTATIONS, CONTROL_MUTATION):
        mutated = mutate_witness(row, widx, name)
        single = evaluate_json(rep, [copy.deepcopy(mutated)])
        dup = evaluate_json(rep, [copy.deepcopy(row), mutated])
        census[name] = {
            "single_row": {"status": single.split(":", 1)[0], "identical": single == single_clean},
            "duplicate": {"status": dup.split(":", 1)[0], "identical": dup == dup_clean},
        }
    return census


def f0_path_swap_census(rep: types.ModuleType, rows: list[dict[str, Any]]) -> dict[str, Any]:
    # Calcite #2560: swapping the two F0 alias paths of KS_74_4_04 leaves the matrix's evaluated output unchanged.
    swapped = copy.deepcopy(rows)
    row = next(r for r in swapped if r["polytope_id"] == "KS_74_4_04")
    if len(row["source_provenance_paths"]) != 2:
        raise ValueError("KS_74_4_04 must carry exactly two provenance paths")
    row["source_provenance_paths"] = list(reversed(row["source_provenance_paths"]))
    clean, swap = evaluate_json(rep, copy.deepcopy(rows)), evaluate_json(rep, swapped)
    return {"status": swap.split(":", 1)[0], "identical_to_clean": swap == clean}


def gravity_order_cases(row: dict[str, Any]) -> list[dict[str, Any]]:
    # Calcite #2665: a merged duplicate's gravity intake is never validated, so the order of the two rows decides.
    malformed = copy.deepcopy(row)
    malformed["short_range_gravity_intake"]["unsupported_field"] = 1
    return [
        {
            "name": "R6_gravity_unsupported_field_second_row_rejected",
            "fn": "b2",
            "requirement": "R6",
            "expect": "reject",
            "payload": {"results": [copy.deepcopy(row), copy.deepcopy(malformed)]},
        },
        {
            "name": "R6_gravity_unsupported_field_first_row_rejected",
            "fn": "b2",
            "requirement": "R6",
            "expect": "reject",
            "payload": {"results": [copy.deepcopy(malformed), copy.deepcopy(row)]},
        },
    ]


def gravity_conflict_cases(row: dict[str, Any], lee_id: str) -> list[dict[str, Any]]:
    # Calcite #2678: two individually valid gravity intakes on one key. The merge never classifies the second row,
    # so the first row's gravity status and aggregate survive, and the order of the pair decides the result.
    unmatched = copy.deepcopy(row)
    unmatched["short_range_gravity_intake"] = {"model": "unmatched"}
    matched = copy.deepcopy(row)
    matched["short_range_gravity_intake"] = {
        "model": "single_yukawa",
        "matched_single_yukawa": True,
        "construction": lee_id,
        "harmonics_complete": True,
        "alpha": [1, 1],
        "range_um": [50, 50],
    }
    return [
        {
            "name": "R2_gravity_conflict_unmatched_then_matched_rejected",
            "fn": "b2",
            "requirement": "R2",
            "expect": "reject",
            "payload": {"results": [copy.deepcopy(unmatched), copy.deepcopy(matched)]},
        },
        {
            "name": "R2_gravity_conflict_matched_then_unmatched_rejected",
            "fn": "b2",
            "requirement": "R2",
            "expect": "reject",
            "payload": {"results": [copy.deepcopy(matched), copy.deepcopy(unmatched)]},
        },
    ]


def gravity_decimal_cases(row: dict[str, Any], clf: types.ModuleType) -> list[dict[str, Any]]:
    # Calcite #2694: Decimal-valued gravity intakes. B2 serialization raises TypeError on them, and a duplicate's
    # second row is never classified, so the outcome of a same-key pair depends on the order of its rows.
    base = f'"model":"single_yukawa","matched_single_yukawa":true,"harmonics_complete":true,"construction":"{clf.LEE_CONSTRUCTION_ID}"'
    integer = clf.loads_strict_json_decimal("{" + base + ',"alpha":[1,1],"range_um":[50,50]}')
    alias = clf.loads_strict_json_decimal("{" + base + ',"alpha":[1.0,1e0],"lambda_um":[5e1,50.0]}')
    shifted = clf.loads_strict_json_decimal(
        "{" + base + ',"alpha":[1.000000000000000000000001,1.000000000000000000000001],"range_um":[50,50]}'
    )

    def with_intake(intake: Any) -> dict[str, Any]:
        out = copy.deepcopy(row)
        out["short_range_gravity_intake"] = copy.deepcopy(intake)
        return out

    i_row, a_row, s_row = with_intake(integer), with_intake(alias), with_intake(shifted)
    u_row = with_intake({"model": "unmatched"})
    cases: list[dict[str, Any]] = []
    add_case(cases, "R7_decimal_single_alias_accepted", "R7", "b2", {"results": [copy.deepcopy(a_row)]}, "accept")
    add_case(cases, "R7_decimal_single_shifted_accepted", "R7", "b2", {"results": [copy.deepcopy(s_row)]}, "accept")
    add_case(
        cases, "R7_decimal_order_accepted_alias_first", "R7", "b2",
        {"results": [copy.deepcopy(a_row), copy.deepcopy(i_row)]}, "accept",
    )
    add_case(
        cases, "R7_decimal_order_accepted_integer_first", "R7", "b2",
        {"results": [copy.deepcopy(i_row), copy.deepcopy(a_row)]}, "accept",
    )
    add_case(
        cases, "R7_decimal_conflict_integer_first_then_shifted_rejected", "R7", "b2",
        {"results": [copy.deepcopy(i_row), copy.deepcopy(s_row)]}, "reject",
    )
    add_case(
        cases, "R7_decimal_conflict_unmatched_first_then_alias_rejected", "R7", "b2",
        {"results": [copy.deepcopy(u_row), copy.deepcopy(a_row)]}, "reject",
    )
    add_case(
        cases, "R7_decimal_conflict_alias_first_then_unmatched_rejected", "R7", "b2",
        {"results": [copy.deepcopy(a_row), copy.deepcopy(u_row)]}, "reject",
    )
    return cases


def build_report() -> dict[str, Any]:
    require_matrix_commit()
    gate_bytes = git_show("design_gate.json")
    clf_bytes = git_show("classifier.py")
    repro_bytes = git_show("reproduce.py")
    clf = load_source("classifier", "classifier.py")
    sys.modules["lean_check"] = types.ModuleType("lean_check")  # stub: these intakes do not use it
    rep = load_source("reproduce", "reproduce.py")

    gate_sha, clf_sha = sha256(gate_bytes), sha256(clf_bytes)
    b1_rows = clf.loads_strict_json_decimal(read_live(B1_PATH, B1_SHA256).decode("utf-8"))["results"]
    b1b_rows = clf.loads_strict_json_decimal(read_live(B1B_PATH, B1B_SHA256).decode("utf-8"))["results"]
    b1b_raw = clf.loads_strict_json_decimal(read_live(B1B_RAW_PATH, B1B_RAW_SHA256).decode("utf-8"))
    template_a = copy.deepcopy(next(r for r in b1_rows if r.get("lcs_pfv_scope") == TRILAYER))
    if template_a["polytope_id"] != TEMPLATE_A_ID:
        raise ValueError(f"template A is {template_a['polytope_id']}, expected {TEMPLATE_A_ID}")
    template_b = unique_row(b1b_rows, TEMPLATE_B_ID)
    cand_c = unique_row(b1b_raw["candidates"], TEMPLATE_B_ID)

    baseline = run(rep, {"results": [copy.deepcopy(template_a)]}, "b2")
    full_b1b = run(rep, {"results": copy.deepcopy(b1b_rows)}, "b2")
    duplicate_b = {"results": copy.deepcopy(b1b_rows) + [copy.deepcopy(template_b)]}
    alias_b = copy.deepcopy(template_b)
    alias_b["source_record_ids"] = [ALIAS_CONTROL_ID]
    alias_b["source_provenance_paths"] = [ALIAS_CONTROL_PATH]
    alias_payload = {"results": copy.deepcopy(b1b_rows) + [alias_b]}
    cases = (
        trilayer_cases(template_a)
        + b2_geometry_torsion_cases(template_a)
        + b2_geometry_torsion_cases(template_b)
        + b1b_geometry_torsion_cases(cand_c)
        + b1b_flag_cases(cand_c)
        + [
            {
                "name": "R2_full_b1b_KS_74_4_05_duplicate_merges_to_64",
                "fn": "b2",
                "requirement": "R2",
                "expect": "merge_once",
                "payload": duplicate_b,
                "baseline_outcome": full_b1b,
                "source_id": TEMPLATE_B_ID,
            },
            {
                "name": "R2_pairs_full_b1b_KS_74_4_05_alias_merge",
                "fn": "b2",
                "requirement": "R2",
                "expect": "merge_once_pairs",
                "payload": alias_payload,
                "baseline_outcome": full_b1b,
                "source_id": TEMPLATE_B_ID,
                "expected_pairs": list(zip(template_b["source_record_ids"], template_b["source_provenance_paths"]))
                + [(ALIAS_CONTROL_ID, ALIAS_CONTROL_PATH)],
            },
            *[
                {
                    "name": f"R2_conflict_witness_{name}_duplicate_rejected",
                    "fn": "b2",
                    "requirement": "R2",
                    "expect": "reject",
                    "payload": {
                        "results": [copy.deepcopy(template_b), mutate_witness(template_b, passing_index(template_b), name)]
                    },
                }
                for name in WITNESS_MUTATIONS
            ],
            *gravity_order_cases(template_b),
            *gravity_conflict_cases(template_b, clf.LEE_CONSTRUCTION_ID),
            *gravity_decimal_cases(template_b, clf),
            {
                "name": "R2_control_witness_all_pass_flip_duplicate_rejected",
                "fn": "b2",
                "requirement": "R2",
                "expect": "reject",
                "payload": {
                    "results": [copy.deepcopy(template_b), mutate_witness(template_b, passing_index(template_b), "all_pass_flip")]
                },
            },
        ]
    )

    results = []
    for case in cases:
        outcome = run(rep, case["payload"], case["fn"])
        entry: dict[str, Any] = {
            "name": case["name"],
            "fn": case["fn"],
            "requirement": case["requirement"],
            "expect": case["expect"],
            "status": outcome["status"],
            "met": met(case, outcome, case.get("baseline_outcome", baseline)),
            "outcome": outcome,
        }
        if "pair_with" in case:
            pair_payload = {"results": [copy.deepcopy(case["pair_with"]), copy.deepcopy(case["payload"]["results"][0])]}
            entry["pairing"] = run(rep, pair_payload, "b2")
        results.append(entry)

    by_requirement: dict[str, dict[str, int]] = {}
    for r in results:
        slot = by_requirement.setdefault(r["requirement"], {"met": 0, "total": 0})
        slot["met"] += int(r["met"])
        slot["total"] += 1

    return {
        "pins": {
            "design_gate_sha256": gate_sha,
            "classifier_sha256": clf_sha,
            "reproduce_sha256": sha256(repro_bytes),
            "b1_handoff_sha256": B1_SHA256,
            "b1b_handoff_sha256": B1B_SHA256,
            "b1b_raw_handoff_sha256": B1B_RAW_SHA256,
        },
        "reproduce_pins": {
            "expected_gate_sha256": rep.EXPECTED_GATE_SHA256,
            "expected_classifier_sha256": rep.EXPECTED_CLASSIFIER_SHA256,
            "gate_pin_matches": gate_sha == rep.EXPECTED_GATE_SHA256,
            "classifier_pin_matches": clf_sha == rep.EXPECTED_CLASSIFIER_SHA256,
        },
        "template": {
            "polytope_id": template_a["polytope_id"],
            "S_type": template_a["S_type"],
            "h21_minus": template_a["h21_minus"],
            "mirror_lattice_index": template_a["mirror_lattice_index"],
            "mirror_torsion_free": template_a["mirror_torsion_free"],
            "witness_count": len(template_a["all_certified_pfv_witnesses"]),
            "passing_vector_lengths_M_K": sorted(
                {(len(w["M"]), len(w["K_std"])) for w in template_a["all_certified_pfv_witnesses"] if w.get("all_pass") is True}
            ),
        },
        "template_b": {
            "polytope_id": template_b["polytope_id"],
            "lcs_pfv_scope": template_b.get("lcs_pfv_scope"),
            "S_type": template_b["S_type"],
            "mirror_lattice_index": template_b["mirror_lattice_index"],
            "mirror_torsion_free": template_b["mirror_torsion_free"],
            "parity_t": list(template_b["b1_mark_provenance"]["parity_t"]),
            "target_ray": template_b["b1_mark_provenance"]["target_ray"],
            "witness_count": len(template_b["all_certified_pfv_witnesses"]),
        },
        "baseline_template_b": run(rep, {"results": [copy.deepcopy(template_b)]}, "b2"),
        "b1b_template": {
            "id": cand_c["id"],
            "polytope_id": cand_c["polytope_id"],
            "mirror_lattice_index": cand_c["mirror_lattice_index"],
            "mirror_torsion_free": cand_c["mirror_torsion_free"],
            "parity_t": list(cand_c["parity_t"]),
            "target_ray": cand_c["target_ray"],
        },
        "baseline": baseline,
        "census": {
            "B1": census(rep, clf, B1_PATH, B1_SHA256),
            "B1b": census(rep, clf, B1B_PATH, B1B_SHA256),
        },
        "geometry_census": {
            "B1": geometry_census(b1_rows),
            "B1b_evaluated": geometry_census(b1b_rows),
        },
        "torsion_census": {
            "B1": torsion_census(b1_rows),
            "B1b_evaluated": torsion_census(b1b_rows),
            "B1b_raw_records": torsion_census(raw_b1b_records(b1b_raw)),
        },
        "full_b1b_baseline": full_b1b,
        "source_pairs_census": source_pairs_census(b1b_rows),
        "witness_blindness_census": witness_blindness_census(rep, template_b),
        "f0_path_swap_census": f0_path_swap_census(rep, b1b_rows),
        "raw_direct_b1b": raw_direct_census(rep, b1b_raw),
        "by_requirement": by_requirement,
        "cases": results,
        "unmet": [r["name"] for r in results if not r["met"]],
        "probe_errors": [r["name"] for r in results if r["status"] == "probe_error"],
    }


def main() -> int:
    print(json.dumps(build_report(), indent=2, sort_keys=True, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
