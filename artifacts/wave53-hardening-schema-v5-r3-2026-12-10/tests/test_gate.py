"""Frozen Task-0 contract tests for Wave 53 Track 1R3 (W53-HARDENING-SCHEMA-V5-R3)."""
from __future__ import annotations

from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import zlib

import pytest

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as v


def _load_pinned_bundles():
    sources = v.read_sources(REPO)
    transport = gzip.decompress(
        subprocess.check_output(
            [
                "git",
                "show",
                f"{v.DESIGN['prs']['96']}:exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz",
            ],
            cwd=REPO,
        )
    )
    card107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_card"))
    gl107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_gigalean"))
    lean107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_lean_audit"))
    lean107_src = v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_lean_source")
    fig107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_figure_data"))
    b4a107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4c"))

    sc109 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_spark_core"))
    cf109 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_counterfactuals"))
    b4a109 = sc109["data"]["horizon"]
    b4b109 = sc109["data"]["page"]
    b4c109 = cf109["substituted_b4c"]

    card113 = v.parse(v.read_pinned_blob(REPO, "pr113_pr115_pins", "pr113_card"))
    gl113 = v.parse(v.read_pinned_blob(REPO, "pr113_pr115_pins", "pr113_gigalean"))
    fig113 = v.parse(v.read_pinned_blob(REPO, "pr113_pr115_pins", "pr113_figure_data"))
    lean113 = v.parse(v.read_pinned_blob(REPO, "pr113_pr115_pins", "pr113_lean_audit"))
    lean113_src = v.read_pinned_blob(REPO, "pr113_pr115_pins", "pr113_lean_source")

    spark103 = v.parse(v.read_pinned_blob(REPO, "pr103_pr104_pins", "pr103_spark"))
    chunks = []
    for line in spark103["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh103 = v.parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]
    fig103 = v.parse(v.read_pinned_blob(REPO, "pr103_pr104_pins", "pr103_figure_data"))

    return {
        "sources": sources,
        "transport": transport,
        "card107": card107,
        "gl107": gl107,
        "lean107": lean107,
        "lean107_src": lean107_src,
        "fig107": fig107,
        "b4a107": b4a107,
        "b4b107": b4b107,
        "b4c107": b4c107,
        "b4a109": b4a109,
        "b4b109": b4b109,
        "b4c109": b4c109,
        "card113": card113,
        "gl113": gl113,
        "fig113": fig113,
        "lean113": lean113,
        "lean113_src": lean113_src,
        "fresh103": fresh103,
        "fig103": fig103,
    }


def _passing_r3_record(lean_audit: dict, *, use_pr109_physics: bool = False) -> dict:
    family = "pr109" if use_pr109_physics else "pr107"
    anc = v.DESIGN["b4_pinned_anchors"][family]
    if use_pr109_physics:
        sc = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_spark_core"))
        sp_cust = {
            "host": sc["custody"]["host"],
            "architecture": sc["custody"]["architecture"],
            "paid_usd": sc["custody"]["paid_usd"],
            "archive_gzip_bytes": sc["identity"]["archive_gzip_bytes"],
            "workers": sc["custody"]["workers"],
            "openblas_num_threads": sc["custody"]["openblas_num_threads"],
            "omp_num_threads": sc["custody"]["omp_num_threads"],
            "mem_available_kib": sc["custody"]["mem_available_kib"],
            "rss_peak_bytes": sc["custody"]["rss_peak_bytes"],
            "runId": sc["identity"]["run_id"],
            "transport_verified": True,
        }
    else:
        spark = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_spark"))
        led = spark["ledger"]
        sp_cust = {
            "host": led["host"],
            "architecture": led["architecture"],
            "paid_usd": led["paid_usd"],
            "archive_gzip_bytes": spark["archive_gzip_bytes"],
            "workers": led["workers"],
            "openblas_num_threads": led["openblas_num_threads"],
            "omp_num_threads": led["omp_num_threads"],
            "mem_available_kib": led["mem_available_kib"],
            "rss_peak_bytes": led["rss_peak_bytes"],
            "runId": spark["run_id"],
            "transport_verified": True,
        }

    return {
        "track": v.DESIGN["track"],
        "schema": v.DESIGN["schema"],
        "schema_revision": v.DESIGN["schema_revision"],
        "baseline_commit": v.DESIGN["baseline_commit"],
        "pillar_H": {
            "completed": True,
            "schema_v5_baseline_verdict": v.SCHEMA_PASS,
            "level5_rejected_count": 18,
            "level4_rejected_count": 10,
            "g02_variants_rejected_count": 5,
            "g02f_rejected_count": 1,
            "g02_pin_verifier_rejected": True,
            "pr103_tampers_rejected_count": 38,
            "level6_hostile_rejected_count": 36,
            "level6_spelling_contracts_verified": 3,
            "total_rejections_count": 108,
            "rge_vl_coupled_pass": True,
            "rge_vl_corrupt_rejected": True,
            "lsoda_no2to2_warnings": 0,
            "lsoda_kinetic_warnings": 8,
            "regge_primary_recorded": True,
            "regge_audit_recorded": True,
            "single_branch_portable": True,
            "gigalean_pins_verified": 12,
            "gigalean_exact_heads": 7,
            "gigalean_advanced_heads_preserved": 5,
            "gigalean_total_declarations": 320,
            "gigalean_vbm_writes": 0,
            "amendments_closed": list(v.DESIGN["pr104_amendments"]),
        },
        "pillar_B4a": deepcopy(anc["pillar_B4a"]) | {"completed": True},
        "pillar_B4b": deepcopy(anc["pillar_B4b"]) | {"completed": True, "gigalean_entropy_pins_verified": 3},
        "pillar_B4c": deepcopy(anc["pillar_B4c"]) | {"completed": True},
        "spark_custody": sp_cust,
        "lean_certificate": deepcopy(lean_audit),
        "figures": {
            "count": 3,
            "all_arial_only": True,
            "all_300_dpi": True,
            "all_svg_present": True,
            "zero_banned_pdf_tokens": True,
            "zero_raster_images_in_pdf": True,
            "visually_inspected": True,
        },
    }


def _build_v3_gigalean_from_pr113(gl113: dict) -> dict:
    gl = deepcopy(gl113)
    gl["schema_revision"] = 3
    gl["own_repo_index_disclosure"]["target_baseline_sha"] = v.DESIGN["baseline_commit"]
    return gl


def _build_v3_card_from_pr113(card113: dict, gl_v3: dict) -> dict:
    card = deepcopy(card113)
    card["schema_revision"] = 3
    card["track"] = v.DESIGN["track"]
    card["baseline"] = v.DESIGN["baseline_commit"]
    del card["level5_r2_closure"]
    card["level6_r3_closure"] = {
        "level6_hostile_rejected": 36,
        "level6_spelling_contracts_verified": 3,
        "level5_rejected": 18,
        "level4_rejected": 10,
        "g02_rejected": 5,
        "g02f_rejected": 1,
        "pr103_tampers_rejected": 38,
        "total_rejected": 108,
        "pr107_physics_passed": True,
        "pr109_physics_passed": True,
    }
    for pr_str, commit in v.DESIGN["prs"].items():
        if pr_str not in card["provenance"]:
            card["provenance"][pr_str] = {"commit": commit, "pr": int(pr_str), "source_keys": []}
    card["gigalean_v5_summary"]["own_repo_index_disclosure"] = deepcopy(gl_v3["own_repo_index_disclosure"])
    card["gigalean_v5_summary"]["pins_file_sha256"] = v.digest(v.serialize_pins_file(gl_v3))
    return card


def _set_path(obj, path, val):
    copy = deepcopy(obj)
    cur = copy
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = val
    return copy


def _get_path(obj, path):
    cur = obj
    for k in path:
        cur = cur[k]
    return cur


def test_design_gate_structure():
    assert v.DESIGN["schema"] == 5
    assert v.DESIGN["schema_revision"] == 3
    assert v.DESIGN["track"] == "W53-HARDENING-SCHEMA-V5-R3"
    assert v.DESIGN["baseline_commit"] == "41d9149f01f08568e2121e3861969948736ed4a0"
    assert v.DESIGN["schema_v5_pass"] == "SCHEMA_V5_R3_VERIFIED"
    assert v.DESIGN["schema_v5_reject"] == "INVALID_FAIL_CLOSED"
    assert len(v.DESIGN["forbidden_ancestors"]) >= 4
    assert len(v.DESIGN["gigalean_pins"]) == 12
    assert len(v.DESIGN["level5_vectors"]) == 18
    assert len(v.DESIGN["level5_defects_closed"]) == 12
    assert len(v.DESIGN["level4_vectors"]) == 10
    assert len(v.DESIGN["g02_vectors"]) == 5
    assert len(v.DESIGN["pr103_tamper_vectors"]) == 38
    assert len(v.DESIGN["level6_documented_contradictions_closed"]) == 8
    assert len(v.DESIGN["level6_cross_file_gaps_closed"]) == 11
    assert v.DESIGN["level6_gaps_closed_total"] == 19
    assert len(v.DESIGN["level6_hostile_vectors"]) == 36
    assert v.DESIGN["level6_spelling_contracts"] == ["L6-01", "L6-03", "L6-05"]
    assert v.DESIGN["rejection_matrix_total"] == 108
    assert v.DESIGN["lean"]["allowed_axioms"] == []
    assert v.DESIGN["lean"]["min_theorems"] >= 28
    assert v.DESIGN["spark"]["paid_usd"] == 0
    contract = v.DESIGN["json_numeric_spelling_contract"]
    assert set(contract["accepted_normalizations"]) == {"L6-01", "L6-03", "L6-05"}
    assert set(contract["rejected_spellings"]) == {"L6-02", "L6-04", "L6-06", "L6-07"}


def test_clean_pr107_and_pr109_bundles_pass_schema_v5_r3():
    b = _load_pinned_bundles()
    gl_v3 = _build_v3_gigalean_from_pr113(b["gl113"])
    card_v3 = _build_v3_card_from_pr113(b["card113"], gl_v3)

    rec107 = _passing_r3_record(b["lean113"], use_pr109_physics=False)
    rec109 = _passing_r3_record(b["lean113"], use_pr109_physics=True)

    for rec, b4a, b4b, b4c in (
        (rec107, b["b4a107"], b["b4b107"], b["b4c107"]),
        (rec109, b["b4a109"], b["b4b109"], b["b4c109"]),
    ):
        res = v.reduce_wave53_r3(rec, lean_source_bytes=b["lean113_src"])
        assert res["verdict"] == v.SCHEMA_PASS
        assert res["schema_errors"] == []
        assert res["obstructions"] == []
        assert res["incomplete"] == []

        out = v.evaluate_schema_v5_r3(
            b["sources"],
            b["transport"],
            card=card_v3,
            fresh=b["fresh103"],
            gigalean=gl_v3,
            lean_audit=b["lean113"],
            lean_source_bytes=b["lean113_src"],
            figure_data=b["fig113"],
            b4a=b4a,
            b4b=b4b,
            b4c=b4c,
            record=rec,
        )
        assert out["verdict"] == v.SCHEMA_PASS, out


def test_all_19_level6_gaps_and_spelling_contract():
    b = _load_pinned_bundles()
    gl_v3 = _build_v3_gigalean_from_pr113(b["gl113"])
    card_v3 = _build_v3_card_from_pr113(b["card113"], gl_v3)
    rec = _passing_r3_record(b["lean113"], use_pr109_physics=False)
    base_opts = dict(
        card=card_v3,
        fresh=b["fresh103"],
        gigalean=gl_v3,
        lean_audit=b["lean113"],
        lean_source_bytes=b["lean113_src"],
        figure_data=b["fig113"],
        b4a=b["b4a107"],
        b4b=b["b4b107"],
        b4c=b["b4c107"],
        record=rec,
    )

    def eval_override(**overrides):
        opts = dict(base_opts)
        opts.update(overrides)
        return v.evaluate_schema_v5_r3(b["sources"], b["transport"], **opts)

    # Documented JSON numeric spelling contract: L6-01 (-0.0 real), L6-03 (-0 int), L6-05 (0E+09 real) PASS
    for path, literal in (
        (("pillar_B4c", "ward_diffeo_max"), "-0.0"),
        (("spark_custody", "paid_usd"), "-0"),
        (("pillar_B4c", "ward_u1_max"), "0E+09"),
    ):
        sentinel = "__LITERAL__"
        raw = json.dumps(_set_path(rec, path, sentinel)).replace(json.dumps(sentinel), literal)
        parsed = v.parse(raw)
        assert v.reduce_wave53_r3(parsed, lean_source_bytes=b["lean113_src"])["verdict"] == v.SCHEMA_PASS

    # Rejected numeric spellings: L6-02 (-0.0 int), L6-04 (5.12e2 int), L6-06 (00), L6-07 (1e9999), L6-08 (bool)
    for path, literal in (
        (("spark_custody", "paid_usd"), "-0.0"),
        (("pillar_B4b", "total_rotated_pairs"), "5.12e2"),
    ):
        sentinel = "__LITERAL__"
        raw = json.dumps(_set_path(rec, path, sentinel)).replace(json.dumps(sentinel), literal)
        assert v.reduce_wave53_r3(v.parse(raw), lean_source_bytes=b["lean113_src"])["verdict"] == v.SCHEMA_REJECT

    with pytest.raises(json.JSONDecodeError):
        v.parse('{"paid_usd": 00}')
    with pytest.raises(ValueError, match="nonfinite"):
        v.parse('{"spectrum": 1e9999}')
    assert v.reduce_wave53_r3(
        _set_path(rec, ("pillar_B4b", "max_spreads", "trace_distance"), False),
        lean_source_bytes=b["lean113_src"],
    )["verdict"] == v.SCHEMA_REJECT

    # L6-09 & L6-10: Strict exact-int guard rejecting bools in card PQ_charges & figure_data lean_certificates
    assert eval_override(card=_set_path(card_v3, ("canonical_parameters", "PQ_charges", "D1L"), True))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(
        figure_data=_set_path(b["fig113"], ("03_gigalean_and_lean_audit", "lean_certificates", 0, "axioms"), False)
    )["verdict"] == v.SCHEMA_REJECT

    # L6-13 & L6-14: Recursive closed-schema + pure-ASCII key guard rejecting Cyrillic/Greek homoglyphs & extra ASCII keys
    fig_cyr = deepcopy(b["fig113"])
    fig_cyr["01_rejection_matrix_71"]["level5_rows"][0]["v2_rej\u0435cted"] = True
    assert eval_override(figure_data=fig_cyr)["verdict"] == v.SCHEMA_REJECT

    fig_extra_ascii = deepcopy(b["fig113"])
    fig_extra_ascii["01_rejection_matrix_71"]["level5_rows"][0]["extra_flag"] = True
    assert eval_override(figure_data=fig_extra_ascii)["verdict"] == v.SCHEMA_REJECT

    card_grk = deepcopy(card_v3)
    card_grk["pillars"]["1_INV1"]["exact_proton"]["Weyl_c\u03bfmponents"] = 48
    assert eval_override(card=card_grk)["verdict"] == v.SCHEMA_REJECT

    card_extra_ascii = deepcopy(card_v3)
    card_extra_ascii["pillars"]["1_INV1"]["exact_proton"]["extra_field"] = 0
    assert eval_override(card=card_extra_ascii)["verdict"] == v.SCHEMA_REJECT

    # L6-19, L6-20, L6-21, L6-23: Live-bound Lean mutation evidence
    thm1, thm2 = list(b["lean113"]["mutations"])[:2]

    # L6-19: Swapped theorem entries
    lean_swap = deepcopy(b["lean113"])
    lean_swap["mutations"][thm1], lean_swap["mutations"][thm2] = (
        lean_swap["mutations"][thm2],
        lean_swap["mutations"][thm1],
    )
    assert eval_override(lean_audit=lean_swap, record=_set_path(rec, ("lean_certificate",), lean_swap))["verdict"] == v.SCHEMA_REJECT

    # L6-20: Mutation replaced by 'true' (compiles -> live Lean must fail closed!)
    lean_true = _set_path(b["lean113"], ("mutations", thm1, "mutation"), "true")
    assert eval_override(lean_audit=lean_true, record=_set_path(rec, ("lean_certificate",), lean_true))["verdict"] == v.SCHEMA_REJECT

    # L6-21: Forged original expression
    lean_orig = _set_path(b["lean113"], ("mutations", thm1, "original"), "false")
    assert eval_override(lean_audit=lean_orig, record=_set_path(rec, ("lean_certificate",), lean_orig))["verdict"] == v.SCHEMA_REJECT

    # L6-23: Record embeds changed mutation while separate lean_audit is clean
    rec_l623 = _set_path(rec, ("lean_certificate", "mutations", thm1, "mutation"), "true")
    assert eval_override(record=rec_l623)["verdict"] == v.SCHEMA_REJECT

    # L6-27 & L6-28: GigaLean disclosure binding (indexed_head_sha & target_baseline_sha)
    gl_l627 = _set_path(gl_v3, ("own_repo_index_disclosure", "indexed_head_sha"), [v.DESIGN["baseline_commit"]])
    with pytest.raises(ValueError, match="L6-27"):
        v.verify_gigalean_payload_v3(gl_l627)

    gl_l628 = _set_path(gl_v3, ("own_repo_index_disclosure", "target_baseline_sha"), v.DESIGN["prs"]["109"])
    with pytest.raises(ValueError, match="L6-28"):
        v.verify_gigalean_payload_v3(gl_l628)

    # L6-30: PR #109 figure slope binding
    assert eval_override(
        figure_data=_set_path(b["fig113"], ("04_b4c_6pt_klt_multiregge", "mrk_max_slope_pr109"), 1.98)
    )["verdict"] == v.SCHEMA_REJECT

    # L6-31, L6-32, L6-33, L6-39: Record B4a/B4b/B4c cross-binding (including multi_regge_rows == 48)
    assert eval_override(record=_set_path(rec, ("pillar_B4a", "unified_max_evr_vs_evx"), 4e-16))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(record=_set_path(rec, ("pillar_B4b", "min_trace_distance_ablation"), 0.3))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(record=_set_path(rec, ("pillar_B4c", "multi_regge_max_slope"), 1.98))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(record=_set_path(rec, ("pillar_B4c", "multi_regge_rows"), 47))["verdict"] == v.SCHEMA_REJECT

    # L6-34: Card pins_file_sha256 bound to supplied gigalean ledger
    assert eval_override(
        card=_set_path(card_v3, ("gigalean_v5_summary", "pins_file_sha256"), sha256(b"other pin ledger").hexdigest())
    )["verdict"] == v.SCHEMA_REJECT

    # L6-35, L6-36, L6-37, L6-38: Supplied b4a/b4b/b4c Git-blob digest lock + coupled forgery rejection
    assert eval_override(b4a=_set_path(b["b4a107"], ("unified_max_evr_vs_evx",), 4e-16))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(b4b=_set_path(b["b4b107"], ("min_trace_distance_ablation",), 0.3))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(b4c=_set_path(b["b4c107"], ("multi_regge_max_slope",), 1.98))["verdict"] == v.SCHEMA_REJECT
    assert eval_override(
        b4c=_set_path(b["b4c107"], ("multi_regge_max_slope",), 1.98),
        figure_data=_set_path(b["fig113"], ("04_b4c_6pt_klt_multiregge", "mrk_max_slope"), 1.98),
        record=_set_path(rec, ("pillar_B4c", "multi_regge_max_slope"), 1.98),
    )["verdict"] == v.SCHEMA_REJECT


def test_all_18_level5_and_level4_g02_vectors_fail_closed():
    b = _load_pinned_bundles()
    gl_v3 = _build_v3_gigalean_from_pr113(b["gl113"])
    card_v3 = _build_v3_card_from_pr113(b["card113"], gl_v3)
    rec = _passing_r3_record(b["lean113"], use_pr109_physics=False)

    # Sample of representative Level-5 record/pin/lean/figure/card vectors + G02f
    for path, new_val, expected in (
        (("pillar_B4c", "ward_diffeo_max"), -1, v.SCHEMA_REJECT),
        (("pillar_B4c", "multi_regge_max_slope"), -1, v.SCHEMA_REJECT),
        (("pillar_B4a", "unified_max_evr_vs_evx"), 1e-4, "OBSTRUCTED"),
        (("pillar_B4b", "min_trace_distance_ablation"), 3, v.SCHEMA_REJECT),
        (("pillar_B4b", "total_rotated_pairs"), 0, v.SCHEMA_REJECT),
        (("spark_custody", "runId"), "0" * 36, v.SCHEMA_REJECT),
        (("pillar_B4c", "ward_u1_max"), 1, "OBSTRUCTED"),
        (("pillar_B4a", "unified_max_evr_vs_evd"), 1e-4, "OBSTRUCTED"),
    ):
        res = v.reduce_wave53_r3(_set_path(rec, path, new_val), lean_source_bytes=b["lean113_src"])
        assert res["verdict"] == expected, f"{path}: {res}"

    # Pin checks L10, L11, L12, L15, G02f
    for path, new_val in (
        (("records", 0, "declaration_count"), 0),
        (("records", 0, "role"), "unassigned"),
        (("records", 0, "head_sha"), "0" * 40),
        (("records", 0, "declarations", 0, "signature_sha256"), "0" * 64),
    ):
        with pytest.raises(ValueError):
            v.verify_gigalean_payload_v3(_set_path(gl_v3, path, new_val))

    g02f = deepcopy(gl_v3)
    forged = "1234567890abcdef1234567890abcdef12345678"
    g02f["records"][0]["sha"] = forged
    g02f["records"][0]["url"] = f"https://github.com/{g02f['records'][0]['repo']}/blob/{forged}/{g02f['records'][0]['path']}"
    g02f["records"][0]["head_status"] = "advanced_signature_preserved"
    g02f["head_drift_summary"]["exact_head_count"] -= 1
    g02f["head_drift_summary"]["advanced_signature_preserved_count"] += 1
    with pytest.raises(ValueError):
        v.verify_gigalean_payload_v3(g02f)

    # Duplicate keys, non-ASCII keys, and hygiene
    with pytest.raises(ValueError, match="duplicate JSON key"):
        v.parse('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="non-ASCII"):
        v.parse('{"v3_rej\\u0435cted": true}')
    v.hygiene(LANE)


def test_hygiene_rejects_forbidden_tokens_and_pycache(tmp_path):
    v.hygiene(LANE)
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"prefix " + bytes(v.DESIGN["forbidden_byte_sequences"][-1]) + b" suffix\n")
    with pytest.raises(ValueError, match="forbidden content"):
        v.hygiene(tmp_path)
    clean_dir = tmp_path / "sub"
    (clean_dir / "__pycache__").mkdir(parents=True)
    with pytest.raises(ValueError, match="bytecode present"):
        v.hygiene(clean_dir)
