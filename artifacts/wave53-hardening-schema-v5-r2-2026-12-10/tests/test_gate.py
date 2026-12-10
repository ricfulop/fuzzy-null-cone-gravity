"""Frozen Task-0 contract tests for Wave 53 Track 1R (W53-HARDENING-SCHEMA-V5-R2)."""
from __future__ import annotations

from copy import deepcopy
import gzip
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

    spark103 = v.parse(v.read_pinned_blob(REPO, "pr103_pr104_pins", "pr103_spark"))
    chunks = []
    for line in spark103["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh103 = v.parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]
    fig103 = v.parse(v.read_pinned_blob(REPO, "pr103_pr104_pins", "pr103_figure_data"))

    return (
        sources,
        transport,
        card107,
        fresh103,
        gl107,
        lean107,
        lean107_src,
        fig107,
        fig103,
        b4a107,
        b4b107,
        b4c107,
    )


def _passing_r2_record(lean_audit: dict, *, use_pr109_physics: bool = False) -> dict:
    b4a = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4a"))
    b4b = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4b"))
    b4c = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_b4c"))
    spark = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_spark"))
    led = spark["ledger"]

    if use_pr109_physics:
        sc = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_spark_core"))
        cf = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr109_counterfactuals"))
        h109 = sc["data"]["horizon"]
        p109 = sc["data"]["page"]
        c109 = cf["substituted_b4c"]
        p_b4a = {
            "completed": True,
            "areas_checked": h109["areas_checked"],
            "dims_checked": h109["dims_checked"],
            "matrices_compared": h109["matrices_compared"],
            "skipped": h109["skipped"],
            "mpmath_dps": h109["mpmath_dps"],
            "raw_max_evr_vs_evd": h109["raw_max_evr_vs_evd"],
            "unified_max_evr_vs_evd": h109["unified_max_evr_vs_evd"],
            "unified_max_evr_vs_evx": h109["unified_max_evr_vs_evx"],
            "unified_max_rel_vs_mp60": h109["unified_max_rel_vs_mp60"],
            "dressing_max_abs_vs_mp60": h109["dressing_max_abs_vs_mp60"],
            "max_svd_unitarity_defect": h109["max_svd_unitarity_defect"],
            "mp60_max_eigen_residual": h109["mp60_max_eigen_residual"],
        }
        p_b4b = {
            "completed": True,
            "configs_checked": p109["configs_checked"],
            "rotations_per_config": p109["rotations_per_config"],
            "total_rotated_pairs": p109["total_rotated_pairs"],
            "raw_step7_all_flip_sign": p109["raw_step7_all_flip_sign"],
            "max_spreads": p109["max_spreads"],
            "min_trace_distance_ablation": p109["min_trace_distance_ablation"],
            "min_renyi2_ablation": p109["min_renyi2_ablation"],
            "min_mutual_info_ablation": p109["min_mutual_info_ablation"],
            "gigalean_entropy_pins_verified": 3,
        }
        p_b4c = dict(c109)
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
        p_b4a = {
            "completed": True,
            "areas_checked": b4a["areas_checked"],
            "dims_checked": b4a["dims_checked"],
            "matrices_compared": b4a["matrices_compared"],
            "skipped": b4a["skipped"],
            "mpmath_dps": b4a["mpmath_dps"],
            "raw_max_evr_vs_evd": b4a["raw_max_evr_vs_evd"],
            "unified_max_evr_vs_evd": b4a["unified_max_evr_vs_evd"],
            "unified_max_evr_vs_evx": b4a["unified_max_evr_vs_evx"],
            "unified_max_rel_vs_mp60": b4a["unified_max_rel_vs_mp60"],
            "dressing_max_abs_vs_mp60": b4a["dressing_max_abs_vs_mp60"],
            "max_svd_unitarity_defect": b4a["max_svd_unitarity_defect"],
            "mp60_max_eigen_residual": b4a["mp60_max_eigen_residual"],
        }
        p_b4b = {
            "completed": True,
            "configs_checked": b4b["configs_checked"],
            "rotations_per_config": b4b["rotations_per_config"],
            "total_rotated_pairs": b4b["total_rotated_pairs"],
            "raw_step7_all_flip_sign": b4b["raw_step7_all_flip_sign"],
            "max_spreads": b4b["max_spreads"],
            "min_trace_distance_ablation": b4b["min_trace_distance_ablation"],
            "min_renyi2_ablation": b4b["min_renyi2_ablation"],
            "min_mutual_info_ablation": b4b["min_mutual_info_ablation"],
            "gigalean_entropy_pins_verified": 3,
        }
        p_b4c = {
            "completed": True,
            "sectors": b4c["sectors"],
            "kinematic_points": b4c["kinematic_points"],
            "exact_momentum_conservation_and_onshell": b4c["exact_momentum_conservation_and_onshell"],
            "ward_diffeo_max": b4c["ward_diffeo_max"],
            "ward_u1_max": b4c["ward_u1_max"],
            "klt_basis_max": b4c["klt_basis_max"],
            "soft_weinberg_max": b4c["soft_weinberg_max"],
            "soft_cs_max": b4c["soft_cs_max"],
            "soft_low_max": b4c["soft_low_max"],
            "double_soft_simul_pp_max": b4c["double_soft_simul_pp_max"],
            "double_soft_simul_mp_max": b4c["double_soft_simul_mp_max"],
            "double_soft_consec_pp_max": b4c["double_soft_consec_pp_max"],
            "double_soft_consec_mp_max": b4c["double_soft_consec_mp_max"],
            "collinear_2to1_max": b4c["collinear_2to1_max"],
            "collinear_3to2_max": b4c["collinear_3to2_max"],
            "pole_3particle_max": b4c["pole_3particle_max"],
            "multi_regge_rows": b4c["multi_regge_rows"],
            "multi_regge_max_slope": b4c["multi_regge_max_slope"],
        }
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
            "g02_pin_verifier_rejected": True,
            "pr103_tampers_rejected_count": 38,
            "total_rejections_count": 71,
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
        "pillar_B4a": p_b4a,
        "pillar_B4b": p_b4b,
        "pillar_B4c": p_b4c,
        "spark_custody": sp_cust,
        "lean_certificate": deepcopy(lean_audit),
        "figures": {
            "count": 3,
            "all_arial_only": True,
            "all_300_dpi": True,
            "zero_banned_pdf_tokens": True,
            "zero_raster_images_in_pdf": True,
            "visually_inspected": True,
        },
    }


def _build_v2_gigalean_from_pr107(gl107: dict) -> dict:
    """Construct a valid Schema v5 v2 GigaLean payload exercising 7 exact + 5 advanced heads."""
    adv_by_key = {
        (p["repo"], p["path"]): p["allowed_advanced_head_shas"]
        for p in v.DESIGN["gigalean_pins"]
    }
    records = []
    exact_cnt = 0
    adv_cnt = 0
    for rec in deepcopy(gl107["records"]):
        key = (rec["repo"], rec["path"])
        pinned = rec["sha"]
        adv_list = adv_by_key[key]
        if adv_list:
            new_sha = adv_list[0]
            rec["sha"] = new_sha
            rec["url"] = f"https://github.com/{rec['repo']}/blob/{new_sha}/{rec['path']}"
            rec["head_status"] = "advanced_signature_preserved"
            adv_cnt += 1
        else:
            rec["head_status"] = "exact"
            exact_cnt += 1
        rec["pinned_head_sha"] = pinned
        records.append(rec)
    return {
        "schema": 5,
        "schema_revision": 2,
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "endpoint": gl107["endpoint"],
        "corpus_stats": deepcopy(gl107["corpus_stats"]),
        "head_drift_summary": {
            "total_pins": len(records),
            "exact_head_count": exact_cnt,
            "advanced_signature_preserved_count": adv_cnt,
            "policy": "mandatory_declarations_sha256_zero_sorry_zero_axiom_separated_from_advisory_head_status",
        },
        "own_repo_index_disclosure": {
            "repo": "ricfulop/fuzzy-null-cone-gravity",
            "indexed_head_sha": ["af3a873cf942618a11eb3af8f24d527ebe325524"],
            "target_baseline_sha": v.DESIGN["baseline_commit"],
            "all_four_files_byte_identical_to_baseline": True,
        },
        "records": records,
    }


def test_design_gate_structure():
    assert v.DESIGN["schema"] == 5
    assert v.DESIGN["schema_revision"] == 2
    assert v.DESIGN["track"] == "W53-HARDENING-SCHEMA-V5-R2"
    assert v.DESIGN["baseline_commit"] == "b50525048a8bd52d5964c599cd2cb1967f596fcb"
    assert v.DESIGN["schema_v5_pass"] == "SCHEMA_V5_R2_VERIFIED"
    assert v.DESIGN["schema_v5_reject"] == "INVALID_FAIL_CLOSED"
    assert len(v.DESIGN["forbidden_ancestors"]) == 4
    assert len(v.DESIGN["gigalean_pins"]) == 12
    assert len(v.DESIGN["level5_vectors"]) == 18
    assert len(v.DESIGN["level5_defects_closed"]) == 12
    assert len(v.DESIGN["level4_vectors"]) == 10
    assert len(v.DESIGN["g02_vectors"]) == 5
    assert len(v.DESIGN["pr103_tamper_vectors"]) == 38
    assert v.DESIGN["rejection_matrix_total"] == 71
    assert v.DESIGN["lean"]["allowed_axioms"] == []
    assert v.DESIGN["lean"]["min_theorems"] >= 20
    assert v.DESIGN["spark"]["paid_usd"] == 0


def test_clean_pr107_and_pr109_physics_pass_schema_v5_r2():
    sources, transport, card107, fresh103, gl107, lean107, lean107_src, fig107, _fig103, b4a107, b4b107, b4c107 = (
        _load_pinned_bundles()
    )
    gl_v2 = _build_v2_gigalean_from_pr107(gl107)

    rec107 = _passing_r2_record(lean107, use_pr109_physics=False)
    rec109 = _passing_r2_record(lean107, use_pr109_physics=True)

    for rec in (rec107, rec109):
        res = v.reduce_wave53_r2(rec, lean_source_bytes=lean107_src)
        assert res["verdict"] == v.SCHEMA_PASS
        assert res["schema_errors"] == []
        assert res["obstructions"] == []
        assert res["incomplete"] == []

    for gl_payload in (gl107, gl_v2):
        out = v.evaluate_schema_v5_r2(
            sources,
            transport,
            card=card107,
            fresh=fresh103,
            gigalean=gl_payload,
            lean_audit=lean107,
            lean_source_bytes=lean107_src,
            figure_data=fig107,
            b4a=b4a107,
            b4b=b4b107,
            b4c=b4c107,
            record=rec107,
        )
        assert out["verdict"] == v.SCHEMA_PASS


def test_all_18_level5_vectors_fail_closed():
    sources, transport, card107, fresh103, gl107, lean107, lean107_src, fig107, _fig103, b4a107, b4b107, b4c107 = (
        _load_pinned_bundles()
    )
    rec = _passing_r2_record(lean107, use_pr109_physics=False)
    gl_v2 = _build_v2_gigalean_from_pr107(gl107)

    vectors = [
        ("L01", "record", ("pillar_B4c", "ward_diffeo_max"), -1, v.SCHEMA_REJECT),
        ("L02", "record", ("pillar_B4c", "multi_regge_max_slope"), -1, v.SCHEMA_REJECT),
        ("L03", "record", ("pillar_B4a", "unified_max_evr_vs_evx"), 1e-4, "OBSTRUCTED"),
        ("L04", "record", ("pillar_B4b", "min_trace_distance_ablation"), 3, v.SCHEMA_REJECT),
        ("L05", "record", ("pillar_B4b", "total_rotated_pairs"), 0, v.SCHEMA_REJECT),
        ("L06", "record", ("spark_custody", "runId"), "0" * 36, v.SCHEMA_REJECT),
        ("L07", "lean_audit", ("source_sha256",), "0" * 64, v.SCHEMA_REJECT),
        ("L08", "lean_audit", ("mutations",), {}, v.SCHEMA_REJECT),
        ("L09", "figure_data", ("04_b4c_6pt_klt_multiregge", "mrk_max_slope"), 2.1, v.SCHEMA_REJECT),
        ("L10", "pin", ("records", 0, "declaration_count"), 0, v.SCHEMA_REJECT),
        ("L11", "pin", ("records", 0, "role"), "unassigned", v.SCHEMA_REJECT),
        ("L12", "pin", ("records", 0, "head_sha"), "0" * 40, v.SCHEMA_REJECT),
        ("L13", "record", ("pillar_B4c", "ward_u1_max"), 1, "OBSTRUCTED"),
        ("L14", "lean_audit", ("axioms",), ["auditHypothesis"], v.SCHEMA_REJECT),
        ("L15", "pin", ("records", 0, "declarations", 0, "signature_sha256"), "0" * 64, v.SCHEMA_REJECT),
        ("L16", "figure_data", ("pr103_anchors", "regge_primary_max"), 2.1, v.SCHEMA_REJECT),
        ("L17", "card", ("provenance", "103", "commit"), "0" * 40, v.SCHEMA_REJECT),
        ("L18", "record", ("pillar_B4a", "unified_max_evr_vs_evd"), 1e-4, "OBSTRUCTED"),
    ]

    def mutate(obj, path, val):
        copy = deepcopy(obj)
        cur = copy
        for k in path[:-1]:
            cur = cur[k]
        cur[path[-1]] = val
        return copy

    for code, kind, path, new_val, expected_verdict in vectors:
        if kind == "record":
            res = v.reduce_wave53_r2(mutate(rec, path, new_val), lean_source_bytes=lean107_src)
            assert res["verdict"] == expected_verdict, f"{code}: got {res}"
        elif kind == "pin":
            for pin_doc in (gl107, gl_v2):
                mut = mutate(pin_doc, path, new_val)
                with pytest.raises(ValueError):
                    v.verify_gigalean_payload_v2(mut)
                out = v.evaluate_schema_v5_r2(
                    sources, transport, card=card107, fresh=fresh103, gigalean=mut,
                    lean_audit=lean107, lean_source_bytes=lean107_src, figure_data=fig107,
                    b4a=b4a107, b4b=b4b107, b4c=b4c107,
                )
                assert out["verdict"] == expected_verdict, f"{code}: got {out}"
        else:
            kwargs = dict(
                card=card107, fresh=fresh103, gigalean=gl_v2, lean_audit=lean107,
                lean_source_bytes=lean107_src, figure_data=fig107,
                b4a=b4a107, b4b=b4b107, b4c=b4c107,
            )
            kwargs[kind] = mutate(kwargs[kind], path, new_val)
            out = v.evaluate_schema_v5_r2(sources, transport, **kwargs)
            assert out["verdict"] == expected_verdict, f"{code}: got {out}"


def test_level4_g01_to_g10_and_g02_variants_fail_closed():
    sources, transport, card107, fresh103, gl107, lean107, lean107_src, _fig107, fig103, *_ = (
        _load_pinned_bundles()
    )
    gl_v2 = _build_v2_gigalean_from_pr107(gl107)

    def check_reject(**overrides):
        opts = dict(
            card=card107, fresh=fresh103, gigalean=gl_v2, lean_audit=lean107,
            lean_source_bytes=lean107_src, figure_data=fig103,
        )
        opts.update(overrides)
        out = v.evaluate_schema_v5_r2(sources, transport, **opts)
        assert out["verdict"] == v.SCHEMA_REJECT

    c01 = deepcopy(card107)
    c01["quarantine"]["moonshot"]["w1"] = "CLEARED"
    check_reject(card=c01)

    # G02a..G02e + forged unapproved advanced head
    g02a = deepcopy(gl_v2)
    g02a["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    g02a["records"][0]["declaration_count"] = 1
    g02a["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    check_reject(gigalean=g02a)

    g02b = deepcopy(gl_v2)
    g02b["records"][0]["declarations"][0]["signature_sha256"] = "1234567890abcdef" * 4
    check_reject(gigalean=g02b)

    g02c = deepcopy(gl_v2)
    g02c["records"][-1]["sorry_count"] = 1
    check_reject(gigalean=g02c)

    g02d = deepcopy(gl_v2)
    g02d["records"][-1]["custom_axioms"] = ["forgedAxiom"]
    check_reject(gigalean=g02d)

    g02e = deepcopy(gl_v2)
    g02e["records"][-1]["sha"] = "0" * 40
    check_reject(gigalean=g02e)

    # Forged arbitrary unapproved advanced head must ALSO fail closed offline
    g02f = deepcopy(gl_v2)
    forged_sha = "1234567890abcdef1234567890abcdef12345678"
    g02f["records"][0]["sha"] = forged_sha
    g02f["records"][0]["url"] = f"https://github.com/{g02f['records'][0]['repo']}/blob/{forged_sha}/{g02f['records'][0]['path']}"
    g02f["records"][0]["head_status"] = "advanced_signature_preserved"
    g02f["head_drift_summary"]["exact_head_count"] -= 1
    g02f["head_drift_summary"]["advanced_signature_preserved_count"] += 1
    check_reject(gigalean=g02f)

    c03 = deepcopy(card107)
    c03["pillars"]["4_Eikonal_3PM"]["A3"]["subtracted_box_anchor_delay_upper"] = 516.875
    check_reject(card=c03)

    c04 = deepcopy(card107)
    c04["spark_replay_summary"].update(points=1, AMD01_total=0, horizon_roots=0, stages=[])
    check_reject(card=c04)

    c05 = deepcopy(card107)
    f05 = deepcopy(fresh103)
    c05["spark_replay_summary"]["no_2to2_LSODA_fallback_calls"] = 0
    f05["reheat"]["no_2to2_LSODA_fallback_calls"] = 0
    check_reject(card=c05, fresh=f05)

    c06 = deepcopy(card107)
    c06["provenance"]["86"]["commit"] = "1234567890abcdef" * 2 + "12345678"
    check_reject(card=c06)

    c07 = deepcopy(card107)
    c07["calibration"]["W48_W292_GeV"] *= 2.0
    check_reject(card=c07)

    c08 = deepcopy(card107)
    c08["pillars"]["3_Scattering"]["c_hh"] = 1.0
    check_reject(card=c08)

    l09 = deepcopy(lean107)
    l09["axioms"] = ["sorryAx"]
    l09["sorry"] = 1
    check_reject(lean_audit=l09)

    d10 = deepcopy(fig103)
    d10["04_desert_grid"]["proton_floor_GeV"] = 1.0e14
    check_reject(figure_data=d10)


def test_closed_key_sets_duplicate_keys_and_bool_as_int_rejected():
    lean107 = v.parse(v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_lean_audit"))
    lean107_src = v.read_pinned_blob(REPO, "pr107_pr109_pins", "pr107_lean_source")
    rec = _passing_r2_record(lean107)

    # Extra unknown key at top-level and inside pillars must fail closed
    extra_top = deepcopy(rec)
    extra_top["unknown_extra_key"] = 1
    assert v.reduce_wave53_r2(extra_top, lean_source_bytes=lean107_src)["verdict"] == v.SCHEMA_REJECT

    extra_b4a = deepcopy(rec)
    extra_b4a["pillar_B4a"]["phantom_field"] = 0.0
    assert v.reduce_wave53_r2(extra_b4a, lean_source_bytes=lean107_src)["verdict"] == v.SCHEMA_REJECT

    # Omitted required key must fail closed
    missing_b4b = deepcopy(rec)
    del missing_b4b["pillar_B4b"]["total_rotated_pairs"]
    assert v.reduce_wave53_r2(missing_b4b, lean_source_bytes=lean107_src)["verdict"] == v.SCHEMA_REJECT

    # Bool disguised as int must fail closed
    bool_int = deepcopy(rec)
    bool_int["spark_custody"]["paid_usd"] = False
    assert v.reduce_wave53_r2(bool_int, lean_source_bytes=lean107_src)["verdict"] == v.SCHEMA_REJECT

    # Duplicate JSON keys & nonfinite values
    with pytest.raises(ValueError, match="duplicate JSON key"):
        v.parse('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="nonfinite"):
        v.parse('{"a": NaN}')
    with pytest.raises(ValueError, match="nonfinite"):
        v.parse('{"a": -Infinity}')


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
