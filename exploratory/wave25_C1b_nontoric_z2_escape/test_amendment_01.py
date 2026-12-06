"""Acyclic Amendment-01 unit tests closing cipher #9179 X1 (MAJOR), X2 (MINOR), X3 (MINOR)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import verdict as v0
import verdict_guarded as vg

LANE_DIR = Path(__file__).resolve().parent


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _base_summary(**overrides: Any) -> dict[str, Any]:
    s: dict[str, Any] = {
        "schema_version": 1,
        "control_classification": "physical",
        "probe_grades": {
            "G1_upstream_pins_and_universal_tau41_pushforward": "VERIFIED_PASS",
            "G2_nontoric_global_base_family_geometry": "VERIFIED_PASS",
            "G3_multibase_fourfold_vertical_flux_rank": "VERIFIED_PASS",
            "G4_algebraic_g4_quantization_and_tadpole_audit": "VERIFIED_PASS",
            "G5_pure_init_lean_certificates": "VERIFIED_PASS",
            "G6_zero_import_crosscheck_figure_and_packaging": "VERIFIED_PASS",
        },
        "upstream_pins_verified_count": 12,
        "upstream_pins_expected_count": 12,
        "baseline_b0_exact_replay_pass": True,
        "bases_audited_count": 6,
        "distinct_picard_ranks_count": 3,
        "bases_with_rank_ge_3_vertical_flux": 4,
        "bases_clearing_fixed_base_component": 3,
        "bases_with_quantized_integral_g4_and_positive_tadpole": 1,
        "bases_with_zero_forced_fixed_components_and_quantized_g4": 1,
        "lean_theorem_count": 24,
        "lean_live_mutations_killed": 10,
        "lean_zero_imports": True,
        "lean_zero_classical_choice": True,
        "lean_zero_forbidden_tokens": True,
        "zero_import_crosscheck_pass": True,
        "figure_arial_only_pass": True,
        "every_leaf_handoff_tamper_pass": True,
        "remote_spend_usd": 0,
        "tracked_runs_count": 0,
        "link3_full_pass_claimed": False,
        "link4_gate5_claimed": False,
        "dim5_proton_decay_protected_by_z2": False,
        "moduli_stabilization_claimed": False,
        "c3_yukawa_rank3_claimed": False,
    }
    if "probe_grades" in overrides:
        s["probe_grades"].update(overrides.pop("probe_grades"))
    s.update(overrides)
    return s


def _write_raw_fixture(
    tmp_path: Path,
    *,
    num_bases: int = 5,
    ranks: list[int] | None = None,
    fixed_counts: list[int] | None = None,
    quantized_mask: list[bool] | None = None,
    g2_obstructed: bool = False,
    g3_obstructed: bool = False,
    g1_cond_note: str | None = None,
) -> dict[str, str]:
    gate0 = v0.strict_load_file(LANE_DIR / "design_gate.json")
    amend1 = v0.strict_load_file(LANE_DIR / "design_gate_amendment_01.json")

    res_dir = tmp_path / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    witness_path = res_dir / "obstruction_witness.json"
    witness_bytes = json.dumps({"witness": "documented_obstruction"}).encode("utf-8")
    witness_path.write_bytes(witness_bytes)
    witness_sha = _sha256_bytes(witness_bytes)

    if ranks is None:
        ranks = [2, 3, 4, 4, 5][:num_bases]
    if fixed_counts is None:
        fixed_counts = [1, 0, 0, 0, 0][:num_bases]
    if quantized_mask is None:
        quantized_mask = [False, True, False, False, False][:num_bases]

    h11s = [3, 4, 4, 5, 5][:num_bases]
    bids = [f"B{i}" for i in range(num_bases)]

    g1_doc: dict[str, Any] = {
        "control_classification": "physical",
        "upstream_pins_verified": {
            k: {"sha256": spec["sha256"], "bytes": spec["bytes"], "verified": True}
            for k, spec in gate0["upstream_pinned_inputs"].items()
        },
        "baseline_b0_replay": {
            k: spec["value"] for k, spec in amend1["baseline_b0_expected_targets"].items()
        },
        "conditional_scope_note": g1_cond_note,
    }
    g2_doc: dict[str, Any] = {
        "control_classification": "physical",
        "construction_obstructed": g2_obstructed,
        "bases": [
            {
                "base_id": bids[i],
                "h11_B": h11s[i],
                "fixed_base_component_count": fixed_counts[i],
                "c_perp_pic_B": True,
                "b2_meets_S": False,
                "gamma4_nonzero": True,
                "smooth_nontoric_verified": True,
            }
            for i in range(num_bases)
        ],
    }
    if g2_obstructed:
        g2_doc["obstruction_witness_file"] = "results/obstruction_witness.json"
        g2_doc["obstruction_witness_sha256"] = witness_sha

    g3_doc: dict[str, Any] = {
        "control_classification": "physical",
        "rank_obstructed": g3_obstructed,
        "fourfold_bases": [
            {
                "base_id": bids[i],
                "allowed_vertical_flux_rank": ranks[i],
                "c1_Y4_zero_verified": True,
            }
            for i in range(num_bases)
        ],
    }
    if g3_obstructed:
        g3_doc["obstruction_witness_file"] = "results/obstruction_witness.json"
        g3_doc["obstruction_witness_sha256"] = witness_sha

    g4_doc: dict[str, Any] = {
        "control_classification": "physical",
        "quantization_audits": [
            {
                "base_id": bids[i],
                "chi_10": 3,
                "chi_5bar_M": 3,
                "chi_H_C1": 0,
                "chi_H_C2": 0,
                "witten_shifted_quantization_integral": quantized_mask[i],
                "n_D3_integral": quantized_mask[i],
                "n_D3_nonnegative": True,
            }
            for i in range(num_bases)
        ],
    }
    if not any(quantized_mask):
        g4_doc["obstruction_witness_file"] = "results/obstruction_witness.json"
        g4_doc["obstruction_witness_sha256"] = witness_sha

    g5_doc: dict[str, Any] = {
        "control_classification": "physical",
        "lean_version": "4.36.0",
        "zero_imports": True,
        "zero_forbidden_tokens": True,
        "theorems": [
            {"name": f"thm_{i:02d}", "axioms": [] if i % 2 == 0 else ["propext"]}
            for i in range(1, 25)
        ],
        "mutations": [{"name": f"mut_{i:02d}", "rejected": True} for i in range(1, 11)],
    }

    g6_doc: dict[str, Any] = {
        "control_classification": "physical",
        "zero_import_crosscheck_pass": True,
        "figure_arial_only_pass": True,
        "every_leaf_handoff_tamper_pass": True,
        "remote_spend_usd": 0,
        "tracked_runs_count": 0,
        "link3_full_pass_claimed": False,
        "link4_gate5_claimed": False,
        "dim5_proton_decay_protected_by_z2": False,
        "moduli_stabilization_claimed": False,
        "c3_yukawa_rank3_claimed": False,
    }

    docs = {
        "results/g1_universal_tau41.json": g1_doc,
        "results/g2_base_family.json": g2_doc,
        "results/g3_fourfold_flux_rank.json": g3_doc,
        "results/g4_quantization_tadpole.json": g4_doc,
        "results/g5_lean_status.json": g5_doc,
        "results/g6_packaging_status.json": g6_doc,
    }
    manifest: dict[str, str] = {}
    for rel, obj in docs.items():
        raw = json.dumps(obj, indent=2, allow_nan=False).encode("utf-8")
        p = tmp_path / rel
        p.write_bytes(raw)
        manifest[rel] = _sha256_bytes(raw)
    return manifest


def test_frozen_d00_custody_and_amendment_json_strict() -> None:
    gate0, amend1, errors = vg.verify_frozen_d00_custody(LANE_DIR)
    assert errors == []
    assert gate0["lane_id"] == "C1b-NonToric-Z2-Escape"
    assert amend1["amendment_id"] == "AMEND-01"
    assert len(amend1["baseline_b0_expected_targets"]) == 10
    assert amend1["c1_content_commit_f384c2fc"]["commit"] == "f384c2fc0e737eb240504f29c76e0207bb4edcbb"
    assert set(amend1["amended_overall_verdict_classes"]) == vg.AMENDED_ALLOWED_VERDICTS


def test_x1_cipher_cases_a_through_e_route_honestly() -> None:
    # Case (A): vertical rank <= 2 on every base, G3 = G4 = OBSTRUCTED_SCOPED
    res_a = vg.evaluate_verdict_amendment_01(
        _base_summary(
            probe_grades={
                "G3_multibase_fourfold_vertical_flux_rank": "OBSTRUCTED_SCOPED",
                "G4_algebraic_g4_quantization_and_tadpole_audit": "OBSTRUCTED_SCOPED",
            },
            bases_with_rank_ge_3_vertical_flux=0,
            bases_with_quantized_integral_g4_and_positive_tadpole=0,
            bases_with_zero_forced_fixed_components_and_quantized_g4=0,
        )
    )
    assert res_a["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"
    assert res_a["gate_ok"] is True

    # Case (B): G3 = VERIFIED_PASS with rank3 = 0, G4 = OBSTRUCTED_SCOPED
    res_b = vg.evaluate_verdict_amendment_01(
        _base_summary(
            probe_grades={
                "G3_multibase_fourfold_vertical_flux_rank": "VERIFIED_PASS",
                "G4_algebraic_g4_quantization_and_tadpole_audit": "OBSTRUCTED_SCOPED",
            },
            bases_with_rank_ge_3_vertical_flux=0,
            bases_with_quantized_integral_g4_and_positive_tadpole=0,
            bases_with_zero_forced_fixed_components_and_quantized_g4=0,
        )
    )
    assert res_b["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"
    assert res_b["gate_ok"] is True

    # Case (C): Only 4 bases constructible, G2 = OBSTRUCTED_SCOPED, G4 = OBSTRUCTED_SCOPED
    res_c = vg.evaluate_verdict_amendment_01(
        _base_summary(
            probe_grades={
                "G2_nontoric_global_base_family_geometry": "OBSTRUCTED_SCOPED",
                "G4_algebraic_g4_quantization_and_tadpole_audit": "OBSTRUCTED_SCOPED",
            },
            bases_audited_count=4,
            distinct_picard_ranks_count=2,
            bases_with_rank_ge_3_vertical_flux=2,
            bases_clearing_fixed_base_component=1,
            bases_with_quantized_integral_g4_and_positive_tadpole=0,
            bases_with_zero_forced_fixed_components_and_quantized_g4=0,
        )
    )
    assert res_c["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"
    assert res_c["gate_ok"] is True

    # Case (D): >=5 bases, >=3 Picard ranks, rank3 >= 1, G4 = OBSTRUCTED_SCOPED
    res_d = vg.evaluate_verdict_amendment_01(
        _base_summary(
            probe_grades={
                "G4_algebraic_g4_quantization_and_tadpole_audit": "OBSTRUCTED_SCOPED",
            },
            bases_with_quantized_integral_g4_and_positive_tadpole=0,
            bases_with_zero_forced_fixed_components_and_quantized_g4=0,
        )
    )
    assert res_d["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION"
    assert res_d["gate_ok"] is True

    # Case (E): G1 = PASS_CONDITIONAL (with 12/12 pins & B0 replay PASS) + G4 = VERIFIED_PASS
    res_e = vg.evaluate_verdict_amendment_01(
        _base_summary(
            probe_grades={
                "G1_upstream_pins_and_universal_tau41_pushforward": "PASS_CONDITIONAL",
            },
        )
    )
    assert res_e["overall_verdict"] == "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS"
    assert res_e["gate_ok"] is True

    # Case (F): Unconditional candidate found
    res_f = vg.evaluate_verdict_amendment_01(_base_summary())
    assert res_f["overall_verdict"] == "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND"
    assert res_f["gate_ok"] is True

    # Case (G): OPEN
    res_g = vg.evaluate_verdict_amendment_01(
        _base_summary(probe_grades={"G4_algebraic_g4_quantization_and_tadpole_audit": "OPEN"})
    )
    assert res_g["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert res_g["gate_ok"] is True


def test_x2_raw_results_builder_all_physical_outcomes(tmp_path: Path) -> None:
    # 1. Global quantized candidate found (base B1 clears fixed component & quantizes)
    m1 = _write_raw_fixture(tmp_path / "c1")
    r1 = vg.evaluate_from_result_files(m1, tmp_path / "c1", gate_dir=LANE_DIR)
    assert r1["overall_verdict"] == "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND"
    assert r1["gate_ok"] is True

    # 2. Conditional quantized with base locus (only B0 with fixed_count=1 quantizes)
    m2 = _write_raw_fixture(
        tmp_path / "c2",
        fixed_counts=[1, 1, 0, 0, 0],
        quantized_mask=[True, False, False, False, False],
    )
    r2 = vg.evaluate_from_result_files(m2, tmp_path / "c2", gate_dir=LANE_DIR)
    assert r2["overall_verdict"] == "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS"

    # 3. Higher-rank algebraic quantization obstruction
    m3 = _write_raw_fixture(
        tmp_path / "c3",
        quantized_mask=[False, False, False, False, False],
    )
    r3 = vg.evaluate_from_result_files(m3, tmp_path / "c3", gate_dir=LANE_DIR)
    assert r3["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION"

    # 4. Universal rank <= 2 obstruction (Case A)
    m4 = _write_raw_fixture(
        tmp_path / "c4",
        ranks=[2, 2, 2, 2, 2],
        quantized_mask=[False, False, False, False, False],
        g3_obstructed=True,
    )
    r4 = vg.evaluate_from_result_files(m4, tmp_path / "c4", gate_dir=LANE_DIR)
    assert r4["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"

    # 5. Construction obstruction (<5 bases, Case C)
    m5 = _write_raw_fixture(
        tmp_path / "c5",
        num_bases=4,
        ranks=[2, 3, 3, 4],
        fixed_counts=[1, 0, 0, 0],
        quantized_mask=[False, False, False, False],
        g2_obstructed=True,
    )
    r5 = vg.evaluate_from_result_files(m5, tmp_path / "c5", gate_dir=LANE_DIR)
    assert r5["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"

    # 6. G1 PASS_CONDITIONAL with verified pins + B0 (Case E)
    m6 = _write_raw_fixture(tmp_path / "c6", g1_cond_note="Scoped upstream caveat logged")
    r6 = vg.evaluate_from_result_files(m6, tmp_path / "c6", gate_dir=LANE_DIR)
    assert r6["overall_verdict"] == "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS"

    # 7. Rank-2 + A(C1) escape on fixed-component-free base (no false GATE_ERROR)
    m7 = _write_raw_fixture(
        tmp_path / "c7",
        ranks=[2, 2, 2, 2, 2],
        fixed_counts=[1, 0, 0, 0, 0],
        quantized_mask=[False, True, False, False, False],
    )
    r7 = vg.evaluate_from_result_files(m7, tmp_path / "c7", gate_dir=LANE_DIR)
    assert r7["overall_verdict"] == "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND"


def test_x2_x3_live_raw_file_tamper_kills(tmp_path: Path) -> None:
    def _resign(root: Path, rel: str, mutator: Any) -> dict[str, str]:
        m = _write_raw_fixture(root)
        p = root / rel
        doc = json.loads(p.read_text("utf-8"))
        mutator(doc)
        raw = json.dumps(doc, indent=2, allow_nan=False).encode("utf-8")
        p.write_bytes(raw)
        m[rel] = _sha256_bytes(raw)
        return m

    # T1: Digest mismatch without re-signing
    d1 = tmp_path / "t1"
    m1 = _write_raw_fixture(d1)
    p1 = d1 / "results/g1_universal_tau41.json"
    p1.write_text(p1.read_text("utf-8") + " ", encoding="utf-8")
    assert vg.evaluate_from_result_files(m1, d1, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T2: Tamper B0 pinned target det_3x3 (X3)
    d2 = tmp_path / "t2"
    m2 = _resign(d2, "results/g1_universal_tau41.json", lambda doc: doc["baseline_b0_replay"].__setitem__("det_3x3", "20215/125"))
    assert vg.evaluate_from_result_files(m2, d2, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T3: Tamper upstream pin SHA in G1
    d3 = tmp_path / "t3"
    m3 = _resign(d3, "results/g1_universal_tau41.json", lambda doc: doc["upstream_pins_verified"]["c1_p4_results"].__setitem__("sha256", "0" * 64))
    assert vg.evaluate_from_result_files(m3, d3, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T4: Inject synthetic control_classification into raw G4
    d4 = tmp_path / "t4"
    m4 = _resign(d4, "results/g4_quantization_tadpole.json", lambda doc: doc.__setitem__("control_classification", "synthetic"))
    assert vg.evaluate_from_result_files(m4, d4, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T5: Mismatched base_id join between G2 and G4
    d5 = tmp_path / "t5"
    m5 = _resign(d5, "results/g4_quantization_tadpole.json", lambda doc: doc["quantization_audits"][0].__setitem__("base_id", "B_FAKE"))
    assert vg.evaluate_from_result_files(m5, d5, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T6: Inject Classical.choice into a Lean theorem axiom list in raw G5
    d6 = tmp_path / "t6"
    m6 = _resign(d6, "results/g5_lean_status.json", lambda doc: doc["theorems"][0].__setitem__("axioms", ["Classical.choice"]))
    assert vg.evaluate_from_result_files(m6, d6, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T7: Missing obstruction witness file on OBSTRUCTED_SCOPED
    d7 = tmp_path / "t7"
    m7 = _write_raw_fixture(d7, quantized_mask=[False] * 5)
    (d7 / "results/obstruction_witness.json").unlink()
    assert vg.evaluate_from_result_files(m7, d7, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T8: Flip Erratum-25 dim5 flag in raw G6
    d8 = tmp_path / "t8"
    m8 = _resign(d8, "results/g6_packaging_status.json", lambda doc: doc.__setitem__("dim5_proton_decay_protected_by_z2", True))
    assert vg.evaluate_from_result_files(m8, d8, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T9: Non-finite NaN in raw JSON rejected
    d9 = tmp_path / "t9"
    m9 = _write_raw_fixture(d9)
    raw_bad = b'{"control_classification": "physical", "x": NaN}'
    (d9 / "results/g6_packaging_status.json").write_bytes(raw_bad)
    m9["results/g6_packaging_status.json"] = _sha256_bytes(raw_bad)
    assert vg.evaluate_from_result_files(m9, d9, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # T10: Contradictory G3 rank_obstructed=True when rank >= 3 exists
    d10 = tmp_path / "t10"
    m10 = _write_raw_fixture(d10, ranks=[2, 3, 4, 4, 5], quantized_mask=[False] * 5, g3_obstructed=True)
    assert vg.evaluate_from_result_files(m10, d10, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"
