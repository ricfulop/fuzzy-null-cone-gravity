"""Frozen Task-0 contract tests for Wave 55 Track 4 (W55-SCHEMA-V5-V4-CLOSURE)."""
from __future__ import annotations

from copy import deepcopy
from decimal import Decimal
import gzip
from hashlib import sha256
import json
import math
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


def _load_pinned_v4_fixtures():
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
    b4a107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4a"))
    b4b107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4b"))
    b4c107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4c"))

    sc109 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_spark_core"))
    cf109 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_counterfactuals"))
    b4a109 = sc109["data"]["horizon"]
    b4b109 = sc109["data"]["page"]
    b4c109 = cf109["substituted_b4c"]

    card120 = v.parse(v.read_pinned_blob(REPO, "pr120_pr122_pins", "pr120_card"))
    gl120 = v.parse(v.read_pinned_blob(REPO, "pr120_pr122_pins", "pr120_gigalean"))
    fig120 = v.parse(v.read_pinned_blob(REPO, "pr120_pr122_pins", "pr120_figure_data"))
    lean120 = v.parse(v.read_pinned_blob(REPO, "pr120_pr122_pins", "pr120_lean_audit"))
    lean120_src = v.read_pinned_blob(REPO, "pr120_pr122_pins", "pr120_lean_source")

    spark103 = v.parse(v.read_pinned_blob(REPO, "pr103_pr104_pins", "pr103_spark"))
    chunks = []
    for line in spark103["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh103 = v.parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]

    gl_v4 = deepcopy(gl120)
    gl_v4["schema_revision"] = 4
    gl_v4["own_repo_index_disclosure"]["target_baseline_sha"] = v.DESIGN["baseline_commit"]
    gl_v4_bytes = v.serialize_pins_file(gl_v4)

    card_v4 = deepcopy(card120)
    card_v4["schema_revision"] = 4
    card_v4["track"] = v.DESIGN["track"]
    card_v4["baseline"] = v.DESIGN["baseline_commit"]
    del card_v4["level6_r3_closure"]
    card_v4["level7_v4_closure"] = {
        "combined_fortress_total": 137,
        "g02_rejected": 5,
        "g02f_rejected": 1,
        "legacy_total_rejected": 108,
        "level4_rejected": 10,
        "level5_rejected": 18,
        "level6_hostile_rejected": 36,
        "level6_spelling_contracts_verified": 3,
        "level7_binding_gaps": 0,
        "level7_fixtures_passed": 29,
        "level7_wrong_acceptances": 0,
        "level7_wrong_rejections": 0,
        "pr103_tampers_rejected": 38,
        "pr107_physics_passed": True,
        "pr109_physics_passed": True,
    }
    for pr_str, commit in v.DESIGN["prs"].items():
        if pr_str not in card_v4["provenance"]:
            card_v4["provenance"][pr_str] = {"commit": commit, "pr": int(pr_str), "source_keys": []}
    card_v4["gigalean_v5_summary"]["own_repo_index_disclosure"] = deepcopy(gl_v4["own_repo_index_disclosure"])
    card_v4["gigalean_v5_summary"]["pins_file_sha256"] = v.digest(gl_v4_bytes)

    return {
        "sources": sources,
        "transport": transport,
        "fresh103": fresh103,
        "b4a107": b4a107,
        "b4b107": b4b107,
        "b4c107": b4c107,
        "b4a109": b4a109,
        "b4b109": b4b109,
        "b4c109": b4c109,
        "gl_v4": gl_v4,
        "gl_v4_bytes": gl_v4_bytes,
        "card_v4": card_v4,
        "fig120": fig120,
        "lean120": lean120,
        "lean120_src": lean120_src,
    }


def _passing_v4_record(lean_audit: dict, gl_bytes: bytes, *, use_pr109_physics: bool = False) -> dict:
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
        "b4_custody": {
            "pr_family": family,
            "spark_run_id": anc["spark_run_id"],
            "b4a_semantic_sha256": anc["b4a_semantic_sha256"],
            "b4b_semantic_sha256": anc["b4b_semantic_sha256"],
            "b4c_semantic_sha256": anc["b4c_semantic_sha256"],
        },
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
            "level7_fixtures_passed": 29,
            "level7_wrong_acceptances": 0,
            "level7_wrong_rejections": 0,
            "level7_binding_gaps": 0,
            "combined_fortress_total": 137,
            "gigalean_pins_file_sha256": v.digest(gl_bytes),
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
            "count": 2,
            "all_arial_only": True,
            "all_300_dpi": True,
            "all_svg_present": True,
            "zero_banned_pdf_tokens": True,
            "zero_raster_images_in_pdf": True,
            "visually_inspected": True,
        },
    }


def _set_path(obj, path, val):
    copy = deepcopy(obj)
    cur = copy
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = val
    return copy


def _replace_raw_literal(doc: dict, path: tuple, literal: str) -> bytes:
    sentinel = "__V4_LITERAL__"
    raw = v.dump_json(_set_path(doc, path, sentinel)).decode("utf-8")
    replaced = raw.replace(json.dumps(sentinel), literal)
    assert replaced != raw
    return replaced.encode("utf-8")


def test_design_gate_v4_structure():
    d = v.DESIGN
    assert d["schema"] == 5
    assert d["schema_revision"] == 4
    assert d["track"] == "W55-SCHEMA-V5-V4-CLOSURE"
    assert d["baseline_commit"] == "26d29d13d580c2a014bf83c50076253320c75c74"
    assert d["schema_v5_pass"] == "SCHEMA_V5_V4_VERIFIED"
    assert d["schema_v5_reject"] == "INVALID_FAIL_CLOSED"
    assert d["rollup_pass"] == "MASTER_ROLLUP_VERIFIED"
    assert d["rollup_reject"] == "MASTER_ROLLUP_NOT_VERIFIED"
    assert len(d["forbidden_ancestors"]) >= 4
    assert len(d["gigalean_pins"]) == 12
    assert d["legacy_rejection_matrix_total"] == 108
    assert d["level7_fixture_total"] == 29
    assert d["combined_fortress_total"] == 137
    assert set(d["canonical_lean_certificates"]) == {"pr103", "pr107", "pr113", "pr120", "wave55_v4"}
    assert d["rollup"]["required_prs"] == list(range(103, 123))
    assert d["rollup"]["lean_census_contract"]["at_122_base"] == 9325
    assert d["rollup"]["lean_census_contract"]["historical_unmerged_entry_delta"] == 18
    assert d["rollup"]["lean_census_contract"]["historical_ledger_tally_at_122"] == 9343
    assert d["rollup"]["boundary_4_contract"]["amplitude_external_legs"] == 6
    assert d["rollup"]["boundary_4_contract"]["amplitude_kinematic_points"] == 8
    assert d["figures"]["min_count"] == 2


def test_clean_pr107_and_pr109_bundles_and_cli_pass_v4():
    f = _load_pinned_v4_fixtures()
    rec107 = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=False)
    rec109 = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=True)

    for rec, b4a, b4b, b4c in (
        (rec107, f["b4a107"], f["b4b107"], f["b4c107"]),
        (rec109, f["b4a109"], f["b4b109"], f["b4c109"]),
    ):
        res = v.reduce_wave55_v4(
            rec,
            lean_source_bytes=f["lean120_src"],
            gigalean_bytes=f["gl_v4_bytes"],
            gigalean=f["gl_v4"],
            card=f["card_v4"],
            repo=REPO,
        )
        assert res["verdict"] == v.SCHEMA_PASS, res
        assert res["schema_errors"] == []
        assert res["obstructions"] == []
        assert res["incomplete"] == []

        out = v.evaluate_schema_v5_v4(
            f["sources"],
            f["transport"],
            card=f["card_v4"],
            fresh=f["fresh103"],
            gigalean=f["gl_v4"],
            gigalean_bytes=f["gl_v4_bytes"],
            lean_audit=f["lean120"],
            lean_source_bytes=f["lean120_src"],
            figure_data=f["fig120"],
            b4a=b4a,
            b4b=b4b,
            b4c=b4c,
            record=rec,
            repo=REPO,
        )
        assert out["verdict"] == v.SCHEMA_PASS, out


def test_l7_14_canonical_lean_pin_rejects_true_substitution():
    f = _load_pinned_v4_fixtures()
    rec = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=False)
    cert = deepcopy(f["lean120"])
    name, entry = next(iter(cert["mutations"].items()))
    old_sig = f"theorem {name} : {entry['original']} = true".encode("utf-8")
    edited = f["lean120_src"].replace(old_sig, f"theorem {name} : true = true".encode("utf-8"), 1)
    assert edited != f["lean120_src"]
    cert["mutations"][name]["original"] = "true"
    cert["source_sha256"] = sha256(edited).hexdigest()
    altered_rec = _set_path(rec, ("lean_certificate",), cert)

    # Full-bundle API must fail closed
    out_bundle = v.evaluate_schema_v5_v4(
        f["sources"],
        f["transport"],
        card=f["card_v4"],
        fresh=f["fresh103"],
        gigalean=f["gl_v4"],
        gigalean_bytes=f["gl_v4_bytes"],
        lean_audit=cert,
        lean_source_bytes=edited,
        figure_data=f["fig120"],
        b4a=f["b4a107"],
        b4b=f["b4b107"],
        b4c=f["b4c107"],
        record=altered_rec,
        repo=REPO,
    )
    assert out_bundle["verdict"] == v.SCHEMA_REJECT
    assert "L7-14" in out_bundle["reason"]

    # Single-record reducer must also fail closed
    out_rec = v.reduce_wave55_v4(
        altered_rec,
        lean_source_bytes=edited,
        gigalean_bytes=f["gl_v4_bytes"],
        card=f["card_v4"],
        repo=REPO,
    )
    assert out_rec["verdict"] == v.SCHEMA_REJECT
    assert any("L7-14" in err for err in out_rec["schema_errors"])


def test_l7_16_and_l7_17_mandatory_gigalean_and_card_pin_binding():
    f = _load_pinned_v4_fixtures()
    rec = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=False)
    base_bundle = dict(
        card=f["card_v4"],
        fresh=f["fresh103"],
        gigalean=f["gl_v4"],
        gigalean_bytes=f["gl_v4_bytes"],
        lean_audit=f["lean120"],
        lean_source_bytes=f["lean120_src"],
        figure_data=f["fig120"],
        b4a=f["b4a107"],
        b4b=f["b4b107"],
        b4c=f["b4c107"],
        record=rec,
        repo=REPO,
    )

    # L7-16: omitted pin ledger on full-bundle API -> INVALID_FAIL_CLOSED
    out_l716 = v.evaluate_schema_v5_v4(
        f["sources"], f["transport"], **(base_bundle | {"gigalean": None, "gigalean_bytes": None})
    )
    assert out_l716["verdict"] == v.SCHEMA_REJECT
    assert "L7-16" in out_l716["reason"]

    # L7-16: omitted raw bytes with parsed dict supplied -> INVALID_FAIL_CLOSED
    out_nobytes = v.evaluate_schema_v5_v4(
        f["sources"], f["transport"], **(base_bundle | {"gigalean_bytes": None})
    )
    assert out_nobytes["verdict"] == v.SCHEMA_REJECT

    # L7-17: altered card pin digest with omitted ledger -> INVALID_FAIL_CLOSED
    bad_card = _set_path(f["card_v4"], ("gigalean_v5_summary", "pins_file_sha256"), "0123456789abcdef" * 4)
    out_l717_omit = v.evaluate_schema_v5_v4(
        f["sources"], f["transport"], **(base_bundle | {"card": bad_card, "gigalean": None, "gigalean_bytes": None})
    )
    assert out_l717_omit["verdict"] == v.SCHEMA_REJECT

    # L7-17: altered card pin digest with ledger supplied -> INVALID_FAIL_CLOSED
    out_l717_with = v.evaluate_schema_v5_v4(
        f["sources"], f["transport"], **(base_bundle | {"card": bad_card})
    )
    assert out_l717_with["verdict"] == v.SCHEMA_REJECT

    # Record reducer surface: missing gigalean_bytes or missing card or altered card pin digest -> INVALID_FAIL_CLOSED
    res_no_gl = v.reduce_wave55_v4(rec, lean_source_bytes=f["lean120_src"], card=f["card_v4"], repo=REPO)
    assert res_no_gl["verdict"] == v.SCHEMA_REJECT
    res_no_card = v.reduce_wave55_v4(rec, lean_source_bytes=f["lean120_src"], gigalean_bytes=f["gl_v4_bytes"], repo=REPO)
    assert res_no_card["verdict"] == v.SCHEMA_REJECT
    res_bad_card = v.reduce_wave55_v4(
        rec, lean_source_bytes=f["lean120_src"], gigalean_bytes=f["gl_v4_bytes"], card=bad_card, repo=REPO
    )
    assert res_bad_card["verdict"] == v.SCHEMA_REJECT


def test_l7_29_pr_family_custody_binding_cli_and_bundle():
    f = _load_pinned_v4_fixtures()
    rec107 = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=False)
    rec109 = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=True)

    # Mix ALL 3 PR #109 B4 pillars under PR #107 custody (L7-29) AND single-pillar mixes (F1, F2, F3)
    for pillars in (("pillar_B4a", "pillar_B4b", "pillar_B4c"), ("pillar_B4a",), ("pillar_B4b",), ("pillar_B4c",)):
        mixed = deepcopy(rec107)
        for pkey in pillars:
            mixed[pkey] = deepcopy(rec109[pkey])

        res_cust = v.reduce_wave55_v4(
            mixed, lean_source_bytes=f["lean120_src"], gigalean_bytes=f["gl_v4_bytes"], card=f["card_v4"], repo=REPO
        )
        assert res_cust["verdict"] == v.SCHEMA_REJECT, f"{pillars}: {res_cust}"

        res_gate = v.reduce_threshold_gate_v4(
            mixed, lean_source_bytes=f["lean120_src"], gigalean_bytes=f["gl_v4_bytes"], card=f["card_v4"], repo=REPO
        )
        assert res_gate["verdict"] == v.SCHEMA_REJECT, f"{pillars} gate: {res_gate}"

        res_bundle = v.evaluate_schema_v5_v4(
            f["sources"],
            f["transport"],
            card=f["card_v4"],
            fresh=f["fresh103"],
            gigalean=f["gl_v4"],
            gigalean_bytes=f["gl_v4_bytes"],
            lean_audit=f["lean120"],
            lean_source_bytes=f["lean120_src"],
            figure_data=f["fig120"],
            b4a=f["b4a107"],
            b4b=f["b4b107"],
            b4c=f["b4c107"],
            record=mixed,
            repo=REPO,
        )
        assert res_bundle["verdict"] == v.SCHEMA_REJECT, f"{pillars} bundle: {res_bundle}"


def test_l7_05_and_l7_18_exact_decimal_parser_and_bounds():
    f = _load_pinned_v4_fixtures()
    rec = _passing_v4_record(f["lean120"], f["gl_v4_bytes"], use_pr109_physics=False)
    common = dict(lean_source_bytes=f["lean120_src"], gigalean_bytes=f["gl_v4_bytes"], card=f["card_v4"], repo=REPO)

    # L7-05: negative decimal underflow -1e-10000 parses as exact Decimal < 0 and fails closed
    raw_neg_under = _replace_raw_literal(rec, ("pillar_B4c", "ward_u1_max"), "-1e-10000")
    parsed_neg_under = v.parse(raw_neg_under)
    assert type(parsed_neg_under["pillar_B4c"]["ward_u1_max"]) is Decimal
    assert parsed_neg_under["pillar_B4c"]["ward_u1_max"] < Decimal("0")
    assert v.reduce_wave55_v4(parsed_neg_under, **common)["verdict"] == v.SCHEMA_REJECT
    assert v.reduce_threshold_gate_v4(parsed_neg_under, **common)["verdict"] == v.SCHEMA_REJECT

    # L7-02, L7-03, L7-04, L6-06, L6-07: NaN, Infinity, 1e10000, 00, 1e9999 rejected at parse
    for bad_raw in (b'{"x": NaN}', b'{"x": Infinity}', b'{"x": 1e10000}', b'{"x": 1e9999}'):
        with pytest.raises(ValueError, match="nonfinite"):
            v.parse(bad_raw)
    with pytest.raises(json.JSONDecodeError):
        v.parse(b'{"paid_usd": 00}')

    # L7-06: 5e-324 passes exact decimal threshold gate
    raw_sub = _replace_raw_literal(rec, ("pillar_B4c", "ward_u1_max"), "5e-324")
    assert v.reduce_threshold_gate_v4(v.parse(raw_sub), **common)["verdict"] == v.SCHEMA_PASS

    # L7-18, L7-19, L7-20: strict decimal Regge ceiling around 2
    raw_18 = _replace_raw_literal(rec, ("pillar_B4c", "multi_regge_max_slope"), "1.9999999999999999")
    raw_19 = _replace_raw_literal(rec, ("pillar_B4c", "multi_regge_max_slope"), "2.0")
    raw_20 = _replace_raw_literal(rec, ("pillar_B4c", "multi_regge_max_slope"), "2.0000000000000001")
    assert v.reduce_threshold_gate_v4(v.parse(raw_18), **common)["verdict"] == v.SCHEMA_PASS
    assert v.reduce_threshold_gate_v4(v.parse(raw_19), **common)["verdict"] == "OBSTRUCTED"
    assert v.reduce_threshold_gate_v4(v.parse(raw_20), **common)["verdict"] == "OBSTRUCTED"

    # L7-21, L7-22, L7-23: BLAS threshold edges
    cut = float(v.DESIGN["tolerances"]["b4a_unified_cross_driver_max"])
    assert v.reduce_threshold_gate_v4(_set_path(rec, ("pillar_B4a", "unified_max_evr_vs_evx"), cut - 1e-16), **common)["verdict"] == v.SCHEMA_PASS
    assert v.reduce_threshold_gate_v4(_set_path(rec, ("pillar_B4a", "unified_max_evr_vs_evx"), cut + 1e-16), **common)["verdict"] == "OBSTRUCTED"
    assert v.reduce_threshold_gate_v4(_set_path(rec, ("pillar_B4a", "unified_max_evr_vs_evx"), math.nextafter(cut, 0)), **common)["verdict"] == v.SCHEMA_PASS

    # 3/3 permitted spellings L6-01 (-0.0 real), L6-03 (-0 int), L6-05 (0E+09 real) PASS custody_bound AND threshold_gate
    for path, lit in (
        (("pillar_B4c", "ward_diffeo_max"), "-0.0"),
        (("spark_custody", "paid_usd"), "-0"),
        (("pillar_B4c", "ward_u1_max"), "0E+09"),
    ):
        parsed = v.parse(_replace_raw_literal(rec, path, lit))
        assert v.reduce_wave55_v4(parsed, **common)["verdict"] == v.SCHEMA_PASS
        assert v.reduce_threshold_gate_v4(parsed, **common)["verdict"] == v.SCHEMA_PASS

    # L6-02 (-0.0 int), L6-04 (5.12e2 int), L6-11 (leading-space canonical record key) FAIL CLOSED
    for path, lit in (
        (("spark_custody", "paid_usd"), "-0.0"),
        (("pillar_B4b", "total_rotated_pairs"), "5.12e2"),
    ):
        parsed = v.parse(_replace_raw_literal(rec, path, lit))
        assert v.reduce_wave55_v4(parsed, **common)["verdict"] == v.SCHEMA_REJECT

    rec_l611 = deepcopy(rec)
    rec_l611["pillar_B4a"][" areas_checked"] = rec_l611["pillar_B4a"].pop("areas_checked")
    assert v.reduce_wave55_v4(rec_l611, **common)["verdict"] == v.SCHEMA_REJECT


def test_master_rollup_v4_reducer_boundaries():
    groups = dict.fromkeys(v.DESIGN["rollup"]["required_groups"], True)
    prs = list(range(103, 123))
    ledger = {
        "before_103": 8792,
        "delta_103_to_120": 509,
        "at_120": 9301,
        "delta_121": 0,
        "delta_122": 24,
        "base": 9325,
        "historical_unmerged_entry_delta": 18,
        "historical_ledger_tally": 9343,
        "new": 36,
        "total": 9361,
        "pr_delta_reconciles": True,
    }
    b4_inv = {
        "amplitude_external_legs": 6,
        "amplitude_kinematic_points": 8,
        "blas_max_abs": Decimal("1.1431894559424265e-23"),
        "reference_max_rel": Decimal("3.8044853542151907e-16"),
    }
    b4_chk = {
        "eight_external_legs_mhv_nmhv": False,
        "six_external_legs_eight_kinematic_configs": True,
        "full_precision_blas_bounds": True,
    }
    l7_out = {"total": 29, "holds": 29, "wrong_acceptance": 0, "wrong_rejection": 0, "binding_gap": 0}

    assert v.reduce_master_rollup_v4(
        groups, prs, ledger,
        boundary_4_invariants=b4_inv, boundary_4_checks=b4_chk,
        schema_v4_verdict=v.SCHEMA_PASS, level7_outcomes=l7_out,
    ) == v.ROLLUP_PASS

    # Dropping a PR, altering ledger, falsely claiming 8 external legs, or leaving any L7 gap fails closed
    assert v.reduce_master_rollup_v4(
        groups, prs[:-1], ledger,
        boundary_4_invariants=b4_inv, boundary_4_checks=b4_chk,
        schema_v4_verdict=v.SCHEMA_PASS, level7_outcomes=l7_out,
    ) == v.ROLLUP_REJECT
    assert v.reduce_master_rollup_v4(
        groups, prs, ledger | {"base": 9319},
        boundary_4_invariants=b4_inv, boundary_4_checks=b4_chk,
        schema_v4_verdict=v.SCHEMA_PASS, level7_outcomes=l7_out,
    ) == v.ROLLUP_REJECT
    assert v.reduce_master_rollup_v4(
        groups, prs, ledger,
        boundary_4_invariants=b4_inv, boundary_4_checks=b4_chk | {"eight_external_legs_mhv_nmhv": True},
        schema_v4_verdict=v.SCHEMA_PASS, level7_outcomes=l7_out,
    ) == v.ROLLUP_REJECT
    assert v.reduce_master_rollup_v4(
        groups, prs, ledger,
        boundary_4_invariants=b4_inv, boundary_4_checks=b4_chk,
        schema_v4_verdict=v.SCHEMA_PASS, level7_outcomes=l7_out | {"binding_gap": 1, "holds": 28},
    ) == v.ROLLUP_REJECT


def test_hygiene_rejects_forbidden_tokens_symlinks_and_bytecode(tmp_path):
    v.hygiene(LANE)
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"prefix " + bytes(v.DESIGN["forbidden_byte_sequences"][-1]) + b" suffix\n")
    with pytest.raises(ValueError, match="forbidden content"):
        v.hygiene(tmp_path)
    sym_dir = tmp_path / "sym"
    sym_dir.mkdir()
    (sym_dir / "link").symlink_to(bad)
    with pytest.raises(ValueError, match="symlink present"):
        v.hygiene(sym_dir)
    bc_dir = tmp_path / "bc"
    (bc_dir / "__pycache__").mkdir(parents=True)
    with pytest.raises(ValueError, match="bytecode present"):
        v.hygiene(bc_dir)
