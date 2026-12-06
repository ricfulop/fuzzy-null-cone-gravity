"""Amendment-02 tests closing cipher #9401 Y1-Y4, cipher #9458 Z1-Z2, krypton #9417/#9459/#9477."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import verdict as v0
import verdict_guarded_v2 as vg2

LANE_DIR = Path(__file__).resolve().parent


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _write_v2_fixture(
    tmp_path: Path,
    *,
    num_bases: int = 5,
    ranks: list[int] | None = None,
    quantized_mask: list[bool] | None = None,
    g2_obstructed: bool = False,
    g3_obstructed: bool = False,
) -> dict[str, str]:
    gate0 = v0.strict_load_file(LANE_DIR / "design_gate.json")
    amend1 = v0.strict_load_file(LANE_DIR / "design_gate_amendment_01.json")
    amend2 = v0.strict_load_file(LANE_DIR / "design_gate_amendment_02.json")

    res_dir = tmp_path / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    if ranks is None:
        ranks = [2, 2, 2, 2, 2][:num_bases]
    if quantized_mask is None:
        quantized_mask = [False] * num_bases

    h11s = [3, 4, 4, 5, 5][:num_bases]
    bids = [f"B{i}" for i in range(num_bases)]

    bi_spec = amend2["basis_independent_b0_targets"]
    g1_doc: dict[str, Any] = {
        "control_classification": "physical",
        "upstream_pins_verified": {
            k: {"sha256": spec["sha256"], "bytes": spec["bytes"], "verified": True}
            for k, spec in gate0["upstream_pinned_inputs"].items()
        },
        "baseline_b0_replay": {
            k: spec["value"] for k, spec in amend1["baseline_b0_expected_targets"].items()
        },
        "basis_independent_b0_invariants": {
            k: bi_spec[k]
            for k in (
                "C_H_M2inv_CH_T",
                "det_C_H_M2inv_CH_T",
                "C3_M3inv_C3_T",
                "det_C3_M3inv_C3_T",
                "basis_free_G4_squared_at_3_0_0",
                "signed_det_3x3_in_ordered_c1_basis",
            )
        },
        "conditional_scope_note": None,
    }

    g2_doc: dict[str, Any] = {
        "control_classification": "physical",
        "construction_obstructed": g2_obstructed,
        "bases": [
            {
                "base_id": bids[i],
                "h11_B": h11s[i],
                "fixed_base_component_count": 0 if i == 1 else 1,
                "c_perp_pic_B": True,
                "b2_meets_S": False,
                "gamma4_nonzero": True,
                "smooth_nontoric_verified": True,
            }
            for i in range(num_bases)
        ],
    }
    if g2_obstructed:
        w2 = {
            "control_classification": "physical",
            "statement": "Explicit G2 construction obstruction witness",
            "attempted_bases": [{"base_id": b} for b in bids],
        }
        raw2 = json.dumps(w2, indent=2, allow_nan=False).encode("utf-8")
        (res_dir / "w_g2.json").write_bytes(raw2)
        g2_doc["obstruction_witness_file"] = "results/w_g2.json"
        g2_doc["obstruction_witness_sha256"] = _sha256_bytes(raw2)

    g3_doc: dict[str, Any] = {
        "control_classification": "physical",
        "rank_obstructed": g3_obstructed,
        "fourfold_bases": [
            {
                "base_id": bids[i],
                "allowed_vertical_flux_rank": ranks[i],
                "c1_Y4_zero_verified": True,
                "chi_over_24": "2" if quantized_mask[i] else "549/4",
            }
            for i in range(num_bases)
        ],
    }
    if g3_obstructed:
        w3 = {
            "control_classification": "physical",
            "statement": "Universal rank <= 2 witness",
            "explicit_base_rank_table": [
                {"base_id": bids[i], "allowed_vertical_flux_rank": ranks[i]}
                for i in range(num_bases)
            ],
        }
        raw3 = json.dumps(w3, indent=2, allow_nan=False).encode("utf-8")
        (res_dir / "w_g3.json").write_bytes(raw3)
        g3_doc["obstruction_witness_file"] = "results/w_g3.json"
        g3_doc["obstruction_witness_sha256"] = _sha256_bytes(raw3)

    q_rows = []
    for i in range(num_bases):
        if quantized_mask[i]:
            # Certified unimodular hyperbolic-plane shifted-lattice witness (krypton #9523 / helix #9529):
            # M = [[0,1],[1,0]], c2 = (2,4) characteristic (c^2=16), G = (1,1) -> G^2 = 2, n_D3 = 2 - 1 = 1, G + c2/2 = (2,3) in Z^2
            q_rows.append(
                {
                    "base_id": bids[i],
                    "chi_10": 3,
                    "chi_5bar_M": 3,
                    "chi_H_C1": 0,
                    "chi_H_C2": 0,
                    "smooth_fourfold_verified": True,
                    "smooth_cy4_premise": True,
                    "G4_squared_algebraic": "2",
                    "n_D3_without_hypercharge": "1",
                    "n_D3_denominators_over_hypercharge_scan": [1, 5],
                    "witten_shifted_quantization_integral": True,
                    "n_D3_integral": True,
                    "n_D3_nonnegative": True,
                    "shifted_lattice_witness": {
                        "gram_matrix": [[0, 1], [1, 0]],
                        "c2_coords": [2, 4],
                        "G4_coords": ["1", "1"],
                    },
                }
            )
        else:
            q_rows.append(
                {
                    "base_id": bids[i],
                    "chi_10": 3,
                    "chi_5bar_M": 3,
                    "chi_H_C1": 0,
                    "chi_H_C2": 0,
                    "smooth_fourfold_verified": True,
                    "smooth_cy4_premise": True,
                    "G4_squared_algebraic": "2340/1123",
                    "n_D3_without_hypercharge": "611847/4492",
                    "n_D3_denominators_over_hypercharge_scan": [4492, 22460],
                    "witten_shifted_quantization_integral": False,
                    "n_D3_integral": False,
                    "n_D3_nonnegative": True,
                    "failing_check": "n_D3_nonintegral_prime_1123",
                    "horizontal_orthogonal_flux_coset": {
                        "prime_p": 1123,
                        "required_h_half_norm_mod_Zp": "-47/1123",
                    },
                }
            )

    g4_doc: dict[str, Any] = {
        "control_classification": "physical",
        "quantization_audits": q_rows,
    }
    if not any(quantized_mask):
        w4 = {
            "control_classification": "physical",
            "statement": "Exhaustive algebraic quantization obstruction witness",
            "explicit_8_base_summary": [
                {
                    "base_id": bids[i],
                    "G4_squared_algebraic": q_rows[i]["G4_squared_algebraic"],
                    "n_D3_without_hypercharge": q_rows[i]["n_D3_without_hypercharge"],
                }
                for i in range(num_bases)
            ],
        }
        raw4 = json.dumps(w4, indent=2, allow_nan=False).encode("utf-8")
        (res_dir / "w_g4.json").write_bytes(raw4)
        g4_doc["obstruction_witness_file"] = "results/w_g4.json"
        g4_doc["obstruction_witness_sha256"] = _sha256_bytes(raw4)

    g5_doc: dict[str, Any] = {
        "control_classification": "physical",
        "lean_version": "4.36.0",
        "zero_imports": True,
        "zero_forbidden_tokens": True,
        "theorems": [{"name": f"thm_{i:02d}", "axioms": []} for i in range(1, 25)],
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
        (tmp_path / rel).write_bytes(raw)
        manifest[rel] = _sha256_bytes(raw)
    return manifest


def _resign(root: Path, manifest: dict[str, str], rel: str, mutator: Any) -> dict[str, str]:
    p = root / rel
    doc = json.loads(p.read_text("utf-8"))
    mutator(doc)
    raw = json.dumps(doc, indent=2, allow_nan=False).encode("utf-8")
    p.write_bytes(raw)
    manifest[rel] = _sha256_bytes(raw)
    return manifest


def test_y4_all_6_frozen_d00_d01_files_pinned_and_verified() -> None:
    gate0, amend1, amend2, errors = vg2.verify_frozen_d00_d01_custody(LANE_DIR)
    assert errors == []
    assert len(amend2["frozen_d00_d01_file_sha256"]) == 6
    assert "verdict_guarded.py" in amend2["frozen_d00_d01_file_sha256"]
    assert "test_amendment_01.py" in amend2["frozen_d00_d01_file_sha256"]
    assert gate0["lane_id"] == "C1b-NonToric-Z2-Escape"
    assert amend1["amendment_id"] == "AMEND-01"


def test_valid_full_obstruction_and_candidate_paths(tmp_path: Path) -> None:
    # Full >=5 bases, >=3 Picard ranks, rank<=2 -> CONSTRUCTION_OR_RANK
    d1 = tmp_path / "ok_rank2"
    m1 = _write_v2_fixture(d1, num_bases=5, ranks=[2, 2, 2, 2, 2], g3_obstructed=True)
    r1 = vg2.evaluate_from_result_files_v2(m1, d1, gate_dir=LANE_DIR)
    assert r1["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"
    assert r1["gate_ok"] is True

    # Full >=5 bases, >=3 Picard ranks, rank>=3 present, 0 quantized -> ALGEBRAIC_QUANTIZATION
    d2 = tmp_path / "ok_alg"
    m2 = _write_v2_fixture(d2, num_bases=5, ranks=[2, 3, 3, 4, 4], g3_obstructed=False)
    r2 = vg2.evaluate_from_result_files_v2(m2, d2, gate_dir=LANE_DIR)
    assert r2["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION"
    assert r2["gate_ok"] is True

    # Quantized clear-base candidate -> CANDIDATE_FOUND
    d3 = tmp_path / "ok_cand"
    m3 = _write_v2_fixture(d3, num_bases=5, ranks=[2, 2, 2, 2, 2], quantized_mask=[False, True, False, False, False])
    r3 = vg2.evaluate_from_result_files_v2(m3, d3, gate_dir=LANE_DIR)
    assert r3["overall_verdict"] == "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND"
    assert r3["gate_ok"] is True


def test_y1_y2_y3_z1_closed_against_cipher_and_krypton_attacks(tmp_path: Path) -> None:
    # Y1a (cipher #9401): deleting chi_10..chi_H_C2 MUST NOT yield OBSTRUCTED_*; fails closed to GATE_ERROR!
    d1 = tmp_path / "y1a"
    m1 = _write_v2_fixture(d1, num_bases=5, ranks=[2, 3, 3, 4, 4])
    def _del_chis(doc: dict[str, Any]) -> None:
        for row in doc["quantization_audits"]:
            for k in ("chi_10", "chi_5bar_M", "chi_H_C1", "chi_H_C2"):
                del row[k]
    m1 = _resign(d1, m1, "results/g4_quantization_tadpole.json", _del_chis)
    assert vg2.evaluate_from_result_files_v2(m1, d1, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # Y1b (krypton #9417): claiming witten_shifted_quantization_integral=True with fractional n_D3 fails closed!
    d2 = tmp_path / "y1b"
    m2 = _write_v2_fixture(d2, num_bases=5, ranks=[2, 2, 2, 2, 2])
    m2 = _resign(
        d2, m2, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][0].__setitem__("witten_shifted_quantization_integral", True),
    )
    assert vg2.evaluate_from_result_files_v2(m2, d2, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # Y1c (krypton #9417): inconsistent chi/24 - G4^2/2 != n_D3 fails closed!
    d3 = tmp_path / "y1c"
    m3 = _write_v2_fixture(d3, num_bases=5, ranks=[2, 2, 2, 2, 2])
    m3 = _resign(
        d3, m3, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][0].__setitem__("n_D3_without_hypercharge", "611848/4492"),
    )
    assert vg2.evaluate_from_result_files_v2(m3, d3, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # Y1d: missing failing_check on non-quantized base fails closed!
    d4 = tmp_path / "y1d"
    m4 = _write_v2_fixture(d4, num_bases=5, ranks=[2, 2, 2, 2, 2])
    m4 = _resign(
        d4, m4, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][0].pop("failing_check"),
    )
    assert vg2.evaluate_from_result_files_v2(m4, d4, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # Y1e (cipher #9471 / krypton #9459): wrong p-local coset residue (-46/1123 instead of -47/1123) fails closed!
    d5 = tmp_path / "y1e"
    m5 = _write_v2_fixture(d5, num_bases=5, ranks=[2, 2, 2, 2, 2])
    m5 = _resign(
        d5, m5, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][0]["horizontal_orthogonal_flux_coset"].__setitem__(
            "required_h_half_norm_mod_Zp", "-46/1123"
        ),
    )
    assert vg2.evaluate_from_result_files_v2(m5, d5, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # Y2 (cipher #9401): raw junk bytes in obstruction witness file (even SHA-matched) fails closed!
    d6 = tmp_path / "y2"
    m6 = _write_v2_fixture(d6, num_bases=5, ranks=[2, 2, 2, 2, 2], g3_obstructed=True)
    junk = b"junk"
    (d6 / "results/w_g3.json").write_bytes(junk)
    m6 = _resign(
        d6, m6, "results/g3_fourfold_flux_rank.json",
        lambda doc: doc.__setitem__("obstruction_witness_sha256", _sha256_bytes(junk)),
    )
    assert vg2.evaluate_from_result_files_v2(m6, d6, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # Y3 (cipher #9401): B0 alone (1 base, g2_obstructed=False) MUST downgrade to INCOMPLETE, NEVER OBSTRUCTED_*!
    d7 = tmp_path / "y3_b0_only"
    m7 = _write_v2_fixture(d7, num_bases=1, ranks=[2], g2_obstructed=False, g3_obstructed=True)
    r7 = vg2.evaluate_from_result_files_v2(m7, d7, gate_dir=LANE_DIR)
    assert r7["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert r7["gate_ok"] is True

    # Y3 companion: explicit witnessed G2 construction_obstructed=True with 4 bases still routes to CONSTRUCTION_OR_RANK!
    d8 = tmp_path / "y3_g2_obs"
    m8 = _write_v2_fixture(d8, num_bases=4, ranks=[2, 2, 2, 2], g2_obstructed=True, g3_obstructed=True)
    r8 = vg2.evaluate_from_result_files_v2(m8, d8, gate_dir=LANE_DIR)
    assert r8["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"

    # Z1 (krypton #9477 / cipher #9458): tampering basis-independent C3_M3inv_C3_T fails closed!
    d9 = tmp_path / "z1"
    m9 = _write_v2_fixture(d9, num_bases=5, ranks=[2, 2, 2, 2, 2], g3_obstructed=True)
    m9 = _resign(
        d9, m9, "results/g1_universal_tau41.json",
        lambda doc: doc["basis_independent_b0_invariants"].__setitem__("det_C_H_M2inv_CH_T", "1522/3550"),
    )
    assert vg2.evaluate_from_result_files_v2(m9, d9, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"


def test_w1_rank2_escape_and_krypton9523_hyperbolic_controls(tmp_path: Path) -> None:
    # W1a (cipher #9515): rank-2 vertical flux (g3_obstructed=True) + genuinely quantized clear base B1 -> CANDIDATE_FOUND!
    d1 = tmp_path / "w1_clear"
    m1 = _write_v2_fixture(
        d1, num_bases=5, ranks=[2, 2, 2, 2, 2], quantized_mask=[False, True, False, False, False], g3_obstructed=True
    )
    r1 = vg2.evaluate_from_result_files_v2(m1, d1, gate_dir=LANE_DIR)
    assert r1["overall_verdict"] == "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND"
    assert r1["gate_ok"] is True

    # W1b (cipher #9515): rank-2 vertical flux (g3_obstructed=True) + genuinely quantized fixed-locus base B0 -> CONDITIONAL!
    d2 = tmp_path / "w1_cond"
    m2 = _write_v2_fixture(
        d2, num_bases=5, ranks=[2, 2, 2, 2, 2], quantized_mask=[True, False, False, False, False], g3_obstructed=True
    )
    r2 = vg2.evaluate_from_result_files_v2(m2, d2, gate_dir=LANE_DIR)
    assert r2["overall_verdict"] == "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS"
    assert r2["gate_ok"] is True

    # krypton #9523 Control A: integral n_D3=1 WITHOUT shifted_lattice_witness & witten=False -> INCOMPLETE_OR_OPEN!
    d3 = tmp_path / "k9523_unwitnessed_open"
    m3 = _write_v2_fixture(
        d3, num_bases=5, ranks=[2, 2, 2, 2, 2], quantized_mask=[False, True, False, False, False], g3_obstructed=True
    )
    def _strip_witness_false(doc: dict[str, Any]) -> None:
        row = doc["quantization_audits"][1]
        row.pop("shifted_lattice_witness")
        row["witten_shifted_quantization_integral"] = False
    m3 = _resign(d3, m3, "results/g4_quantization_tadpole.json", _strip_witness_false)
    r3 = vg2.evaluate_from_result_files_v2(m3, d3, gate_dir=LANE_DIR)
    assert r3["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert r3["gate_ok"] is True

    # krypton #9523 Control B: integral n_D3=1 WITHOUT shifted_lattice_witness claiming witten=True -> GATE_ERROR!
    d4 = tmp_path / "k9523_unwitnessed_true"
    m4 = _write_v2_fixture(
        d4, num_bases=5, ranks=[2, 2, 2, 2, 2], quantized_mask=[False, True, False, False, False], g3_obstructed=True
    )
    m4 = _resign(
        d4, m4, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][1].pop("shifted_lattice_witness"),
    )
    assert vg2.evaluate_from_result_files_v2(m4, d4, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # krypton #9523 / helix #9529 Control C: hyperbolic-plane false positive G=(1/2, 2) (G^2=2, n_D3=1, G+c/2=(3/2,4) NOT integral!)
    # Claiming witten=True MUST fail closed to GATE_ERROR!
    d5 = tmp_path / "k9523_hyperbolic_false_pos"
    m5 = _write_v2_fixture(
        d5, num_bases=5, ranks=[2, 2, 2, 2, 2], quantized_mask=[False, True, False, False, False], g3_obstructed=True
    )
    m5 = _resign(
        d5, m5, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][1]["shifted_lattice_witness"].__setitem__("G4_coords", ["1/2", "2"]),
    )
    assert vg2.evaluate_from_result_files_v2(m5, d5, gate_dir=LANE_DIR)["overall_verdict"] == "GATE_ERROR"

    # helix #9502: smooth_cy4_premise=False on fractional n_D3 cannot infer obstruction -> INCOMPLETE_OR_OPEN!
    d6 = tmp_path / "h9502_no_smooth_premise"
    m6 = _write_v2_fixture(d6, num_bases=5, ranks=[2, 2, 2, 2, 2], g3_obstructed=True)
    m6 = _resign(
        d6, m6, "results/g4_quantization_tadpole.json",
        lambda doc: doc["quantization_audits"][0].__setitem__("smooth_cy4_premise", False),
    )
    r6 = vg2.evaluate_from_result_files_v2(m6, d6, gate_dir=LANE_DIR)
    assert r6["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert r6["gate_ok"] is True
