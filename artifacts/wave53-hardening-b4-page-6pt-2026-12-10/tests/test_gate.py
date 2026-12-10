"""Frozen Task-0 contract tests for Wave 53 Track 1 (W53-HARDENING-B4-PAGE-6PT)."""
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


def _load_pr103_bundle():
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
    pr103_dir = REPO / "exploratory/wave52_toe_unified_verifier/results"
    card = v.parse((pr103_dir / "toe_parameter_card.json").read_bytes())
    lean_audit = v.parse((pr103_dir / "lean_audit.json").read_bytes())
    fig_data = v.parse((pr103_dir / "figure_data.json").read_bytes())
    spark_saved = v.parse((pr103_dir / "spark_replay.json").read_bytes())
    gl_raw = v.parse((pr103_dir / "gigalean_crossref.json").read_bytes())

    gl = deepcopy(gl_raw)
    gl["mode"] = "read_only_get_only"
    gl["vbm_writes_performed"] = 0
    for rec in gl["records"]:
        rec["sorry_count"] = 0
        rec["axiom_count"] = 0
        rec["custom_axioms"] = []

    chunks = []
    for line in spark_saved["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh = v.parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]
    return sources, transport, card, fresh, gl, lean_audit, fig_data


def _passing_wave53_record() -> dict:
    return {
        "pillar_H": {
            "completed": True,
            "schema_v5_baseline_verdict": v.SCHEMA_PASS,
            "level4_rejected_count": 10,
            "g02_pin_verifier_rejected": True,
            "pr103_tampers_rejected_count": 38,
            "rge_vl_coupled_pass": True,
            "rge_vl_corrupt_rejected": True,
            "lsoda_no2to2_warnings": 0,
            "lsoda_kinetic_warnings": 8,
            "regge_primary_recorded": True,
            "regge_audit_recorded": True,
            "single_branch_portable": True,
            "gigalean_pins_verified": 12,
            "gigalean_vbm_writes": 0,
            "amendments_closed": list(v.DESIGN["pr104_amendments"]),
        },
        "pillar_B4a": {
            "completed": True,
            "areas_checked": [2097152, 4194304],
            "dims_checked": [396, 342],
            "matrices_compared": 24,
            "skipped": 0,
            "mpmath_dps": 60,
            "raw_max_evr_vs_evd": 1.60e-14,
            "unified_max_evr_vs_evd": 1.25e-23,
            "unified_max_rel_vs_mp60": 1.90e-16,
            "dressing_max_abs_vs_mp60": 1.0e-22,
            "max_svd_unitarity_defect": 1.0e-15,
            "mp60_max_eigen_residual": 5.0e-57,
        },
        "pillar_B4b": {
            "completed": True,
            "configs_checked": 4,
            "rotations_per_config": 128,
            "raw_step7_all_flip_sign": True,
            "max_spreads": {
                "spectrum": 2.4e-14,
                "renyi2": 4.5e-14,
                "mutual_info": 5.6e-14,
                "trace_distance": 4.8e-14,
            },
            "min_trace_distance_ablation": 0.19,
            "min_renyi2_ablation": 0.09,
            "min_mutual_info_ablation": 0.11,
            "gigalean_entropy_pins_verified": 3,
        },
        "pillar_B4c": {
            "completed": True,
            "sectors": ["hhhhhh", "hhhh_gg", "hhhh_psipsi"],
            "kinematic_points": 8,
            "exact_momentum_conservation_and_onshell": True,
            "ward_diffeo_max": 0.0,
            "ward_u1_max": 0.0,
            "klt_basis_max": 0.0,
            "soft_weinberg_max": 1.0e-70,
            "soft_cs_max": 1.0e-60,
            "soft_low_max": 1.0e-40,
            "double_soft_simul_pp_max": 1.0e-30,
            "double_soft_simul_mp_max": 1.0e-30,
            "double_soft_consec_pp_max": 1.0e-13,
            "double_soft_consec_mp_max": 1.0e-11,
            "collinear_2to1_max": 1.0e-12,
            "collinear_3to2_max": 2.0e-9,
            "pole_3particle_max": 1.0e-14,
            "multi_regge_rows": 36,
            "multi_regge_max_slope": 1.9985,
        },
        "spark_custody": {
            "host": "spark-0808",
            "architecture": "aarch64",
            "paid_usd": 0,
            "archive_gzip_bytes": 120000,
            "workers": 3,
            "openblas_num_threads": 2,
            "omp_num_threads": 2,
            "mem_available_kib": 100000000,
            "rss_peak_bytes": 250000000,
            "transport_verified": True,
        },
        "lean_certificate": {
            "version": "4.36.0",
            "theorems": 30,
            "axioms": [],
            "warnings": 0,
            "external_imports": 0,
            "sorry": 0,
            "semantic_mutations_killed": 30,
            "source_sha256": "b" * 64,
        },
        "figures": {
            "count": 4,
            "all_arial_only": True,
            "all_300_dpi": True,
            "zero_banned_pdf_tokens": True,
            "visually_inspected": True,
        },
    }


def test_design_gate_structure():
    assert v.DESIGN["schema"] == 5
    assert v.DESIGN["track"] == "W53-HARDENING-B4-PAGE-6PT"
    assert v.DESIGN["baseline_commit"] == "5687dc29cd4e69748a14efe7f4fa9e0e227b1315"
    assert len(v.DESIGN["forbidden_ancestors"]) == 4
    assert len(v.DESIGN["gigalean_pins"]) == 12
    assert len(v.DESIGN["pr104_amendments"]) == 7
    assert len(v.DESIGN["level4_vectors"]) == 10
    assert v.DESIGN["lean"]["allowed_axioms"] == []
    assert v.DESIGN["lean"]["min_theorems"] >= 25
    assert v.DESIGN["spark"]["paid_usd"] == 0
    assert v.DESIGN["spark"]["max_workers"] <= 3


def test_schema_v5_baseline_and_level4_g01_to_g10_fail_closed():
    sources, transport, card, fresh, gl, lean_audit, fig_data = _load_pr103_bundle()
    base = v.evaluate_schema_v5(
        sources,
        transport,
        card=card,
        fresh=fresh,
        gigalean=gl,
        lean_audit=lean_audit,
        figure_data=fig_data,
        gigalean_roles={"pr103_pin"},
        min_lean_theorems=91,
    )
    assert base["verdict"] == v.SCHEMA_PASS

    def check_reject(**overrides):
        opts = dict(
            card=card,
            fresh=fresh,
            gigalean=gl,
            lean_audit=lean_audit,
            figure_data=fig_data,
            gigalean_roles={"pr103_pin"},
            min_lean_theorems=91,
        )
        opts.update(overrides)
        out = v.evaluate_schema_v5(sources, transport, **opts)
        assert out["verdict"] == v.SCHEMA_REJECT

    # G01: quarantine cleared
    c01 = deepcopy(card)
    c01["quarantine"]["moonshot"]["w1"] = "CLEARED"
    c01["quarantine"]["Theorem_A_finite_shell_UV_edge"] = 0.0
    check_reject(card=c01)

    # G02a: fabricated single-theorem 0x"a"*64 payload
    g02a = deepcopy(gl)
    g02a["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    g02a["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    check_reject(gigalean=g02a)

    # G02b: same declaration count, single corrupted signature_sha256
    g02b = deepcopy(gl)
    g02b["records"][0]["declarations"][0]["signature_sha256"] = "a" * 64
    check_reject(gigalean=g02b)

    # G02c: nonzero sorry_count
    g02c = deepcopy(gl)
    g02c["records"][0]["sorry_count"] = 1
    check_reject(gigalean=g02c)

    # G03: eikonal A3..A13 tampered
    c03 = deepcopy(card)
    c03["pillars"]["4_Eikonal_3PM"]["A3"]["subtracted_box_anchor_delay_upper"] = 516.875
    check_reject(card=c03)

    # G04: spark_replay_summary counts corrupted
    c04 = deepcopy(card)
    c04["spark_replay_summary"].update(points=1, AMD01_total=0, horizon_roots=0, stages=[])
    check_reject(card=c04)

    # G05: no_2to2_LSODA_fallback_calls zeroed in card + fresh
    c05 = deepcopy(card)
    f05 = deepcopy(fresh)
    c05["spark_replay_summary"]["no_2to2_LSODA_fallback_calls"] = 0
    f05["reheat"]["no_2to2_LSODA_fallback_calls"] = 0
    check_reject(card=c05, fresh=f05)

    # G06: non-Horizon provenance SHAs forged
    c06 = deepcopy(card)
    for prk in ("86", "88", "90", "100", "101"):
        c06["provenance"][prk]["commit"] = "0" * 40
    check_reject(card=c06)

    # G07: calibration W292/W411 scaling broken
    c07 = deepcopy(card)
    c07["calibration"]["W48_W292_GeV"] *= 2.0
    check_reject(card=c07)

    # G08: c_hh / c_R2 nonzero
    c08 = deepcopy(card)
    c08["pillars"]["3_Scattering"]["c_hh"] = 1.0
    c08["pillars"]["3_Scattering"]["c_R2"] = 1.0
    check_reject(card=c08)

    # G09: lean_audit sorry/axioms tampered
    l09 = deepcopy(lean_audit)
    l09["axioms"] = ["sorryAx", "forgedCustomAxiom"]
    l09["sorry"] = 1
    check_reject(lean_audit=l09)

    # G10: figure_data proton_floor distorted
    d10 = deepcopy(fig_data)
    d10["04_desert_grid"]["proton_floor_GeV"] = 1.0e14
    check_reject(figure_data=d10)


def test_rge_to_vl_tolerance_reconciliation():
    sources, _, _, _, _, _, _ = _load_pr103_bundle()
    evidence = sources["desert"]
    decay = evidence["rge"]["decay"]

    # 1. Fixed-mass exact widths pass within 2e-8
    fixed_ok = {
        "d_width_matrix_eigenvalues_GeV": list(decay["d_width_matrix_eigenvalues_GeV"]),
        "q_width_matrix_eigenvalues_GeV": list(decay["q_width_matrix_eigenvalues_GeV"]),
    }
    v.verify_rank_v5(evidence, fixed_ok)

    # 2. Fixed-mass shift by 1e-7 fails closed
    fixed_bad = deepcopy(fixed_ok)
    fixed_bad["d_width_matrix_eigenvalues_GeV"][0] *= 1.0 + 1e-7
    with pytest.raises(ValueError, match="VL fixed-mass width replay"):
        v.verify_rank_v5(evidence, fixed_bad)

    # 3. Coupled fresh-RGE shift of 6.12e-8 (inside 5e-7 RGE tol) with consistent widths PASSES!
    shift = 1.0 + 6.12e-8
    coupled_ok = {
        "coupled_M_D_GeV": decay["fixed_M_D_GeV"] * shift,
        "coupled_M_Q_GeV": decay["fixed_M_Q_GeV"] * shift,
        "d_width_matrix_eigenvalues_GeV": [w * shift for w in decay["d_width_matrix_eigenvalues_GeV"]],
        "q_width_matrix_eigenvalues_GeV": [w * shift for w in decay["q_width_matrix_eigenvalues_GeV"]],
    }
    v.verify_rank_v5(evidence, coupled_ok)

    # 4. Coupled fresh-RGE shift beyond 5e-7 fails closed
    big_shift = 1.0 + 8e-7
    coupled_too_big = {
        "coupled_M_D_GeV": decay["fixed_M_D_GeV"] * big_shift,
        "coupled_M_Q_GeV": decay["fixed_M_Q_GeV"] * big_shift,
        "d_width_matrix_eigenvalues_GeV": [w * big_shift for w in decay["d_width_matrix_eigenvalues_GeV"]],
        "q_width_matrix_eigenvalues_GeV": [w * big_shift for w in decay["q_width_matrix_eigenvalues_GeV"]],
    }
    with pytest.raises(ValueError, match="coupled RGE"):
        v.verify_rank_v5(evidence, coupled_too_big)

    # 5. Coupled fresh-RGE with width formula inconsistency > 2e-8 fails closed
    coupled_corrupt = deepcopy(coupled_ok)
    coupled_corrupt["d_width_matrix_eigenvalues_GeV"][0] *= 1.0 + 5e-8
    with pytest.raises(ValueError, match="coupled VL width formula"):
        v.verify_rank_v5(evidence, coupled_corrupt)


def test_reduce_wave53_verdict_truth_table():
    rec = _passing_wave53_record()
    res = v.reduce_wave53(rec)
    assert res["verdict"] == "BOUNDARY4_CLOSED_AND_HARDENED"
    assert res["obstructions"] == []
    assert res["incomplete"] == []

    # Incomplete pillar -> PARTIAL_BOUNDARY4
    part = deepcopy(rec)
    part["pillar_B4c"]["completed"] = False
    res_part = v.reduce_wave53(part)
    assert res_part["verdict"] == "PARTIAL_BOUNDARY4"

    # Physical obstruction: B4a unified cross-driver >= 1e-15 -> OBSTRUCTED
    obs_a = deepcopy(rec)
    obs_a["pillar_B4a"]["unified_max_evr_vs_evd"] = 2.0e-15
    assert v.reduce_wave53(obs_a)["verdict"] == "OBSTRUCTED"

    # Physical obstruction: B4b covariant spread >= 1e-13 -> OBSTRUCTED
    obs_b = deepcopy(rec)
    obs_b["pillar_B4b"]["max_spreads"]["trace_distance"] = 5.0e-13
    assert v.reduce_wave53(obs_b)["verdict"] == "OBSTRUCTED"

    # Physical obstruction: B4c multi-Regge slope >= 2.0 -> OBSTRUCTED
    obs_c = deepcopy(rec)
    obs_c["pillar_B4c"]["multi_regge_max_slope"] = 2.0001
    assert v.reduce_wave53(obs_c)["verdict"] == "OBSTRUCTED"

    # Physical obstruction: B4c Ward identity nonzero > 1e-20 -> OBSTRUCTED
    obs_w = deepcopy(rec)
    obs_w["pillar_B4c"]["ward_diffeo_max"] = 1e-18
    assert v.reduce_wave53(obs_w)["verdict"] == "OBSTRUCTED"


def test_parse_rejects_duplicate_keys_and_nonfinite():
    with pytest.raises(ValueError, match="duplicate JSON key"):
        v.parse('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="nonfinite"):
        v.parse('{"a": NaN}')
    with pytest.raises(ValueError, match="nonfinite"):
        v.parse('{"a": Infinity}')


def test_hygiene_rejects_forbidden_tokens(tmp_path):
    v.hygiene(LANE)
    bad = tmp_path / "bad.txt"
    bad.write_bytes(b"prefix " + bytes(v.DESIGN["forbidden_byte_sequences"][-1]) + b" suffix\n")
    with pytest.raises(ValueError, match="forbidden content"):
        v.hygiene(tmp_path)
