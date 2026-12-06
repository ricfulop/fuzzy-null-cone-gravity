"""Amendment-03 tests closing cipher #9802/#9822/#9831, helix #9810/#9834, nickel #9821, krypton #9819/#9830/#9842."""
from __future__ import annotations

from fractions import Fraction as Fr
import hashlib
import json
from pathlib import Path
import shutil
from typing import Any

import verdict as v0
import verdict_guarded_v3 as vg3

LANE_DIR = Path(__file__).resolve().parent


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _copy_real_results(tmp_path: Path) -> tuple[Path, dict[str, str]]:
    """Copy the real lane results/ into tmp_path and build a valid manifest."""
    dst = tmp_path / "real_copy"
    res_dst = dst / "results"
    res_dst.mkdir(parents=True, exist_ok=True)
    for p in (LANE_DIR / "results").glob("*.json"):
        shutil.copy2(p, res_dst / p.name)
    manifest = {rel: _sha256_file(dst / rel) for rel in vg3.RAW_RESULT_KEYS}
    return dst, manifest


def _resign(root: Path, manifest: dict[str, str], rel: str, mutator: Any) -> dict[str, str]:
    p = root / rel
    doc = json.loads(p.read_text("utf-8"))
    mutator(doc)
    raw = (json.dumps(doc, indent=2, allow_nan=False) + "\n").encode("utf-8")
    p.write_bytes(raw)
    manifest[rel] = _sha256_bytes(raw)
    return manifest


def _build_krypton9819_u3_i8_witness() -> dict[str, Any]:
    """Exact 14D unimodular U^3 + I_8 synthetic control (krypton #9819, swift-cobalt #9841, swift-voxel #9845).

    Primitive-embeds even vertical Gram A = [[4, 2], [2, 6]] via a0 = e1 + 2*f1 + 2*f2, a1 = e2 + 3*f2;
    characteristic c2 = 4*f1 + 2*f2 + (19, 9, 7, 1^5) satisfies E^T M c2 = [4, 2] and HRR c2^2 = 496 = 48/3 + 480;
    G_alg = a0 has G_alg^2 = 4, E^T M G_alg = [4, 2]; G_orth = e3 - f3 + (1/2)^8 has E^T M G_orth = [0, 0],
    G_alg.G_orth = 0, G_orth^2 = 0; and G_alg + G_orth + c2/2 = (1,4,0,3,1,-1,10,5,4,1,1,1,1,1) in Z^14!
    """
    M = [[0] * 14 for _ in range(14)]
    for u in range(3):
        M[2 * u][2 * u + 1] = 1
        M[2 * u + 1][2 * u] = 1
    for k in range(6, 14):
        M[k][k] = 1

    # Columns a0 = e1 + 2 f1 + 2 f2, a1 = e2 + 3 f2
    E = [[0, 0] for _ in range(14)]
    E[0][0] = 1
    E[1][0] = 2
    E[3][0] = 2
    E[2][1] = 1
    E[3][1] = 3

    c2 = [0, 4, 0, 2, 0, 0, 19, 9, 7, 1, 1, 1, 1, 1]
    g_alg = ["1", "2", "0", "2", "0", "0"] + ["0"] * 8
    g_orth = ["0", "0", "0", "0", "1", "-1"] + ["1/2"] * 8
    g_tot = ["1", "2", "0", "2", "1", "-1"] + ["1/2"] * 8
    return {
        "chi_O_Y": 2,
        "gram_matrix": M,
        "c2_coords": c2,
        "vertical_embedding_E": E,
        "G4_alg_coords": g_alg,
        "G4_orth_coords": g_orth,
        "G4_coords": g_tot,
    }


def _write_synthetic_v3_fixture(
    tmp_path: Path,
    *,
    num_bases: int = 5,
    ranks: list[int] | None = None,
    unmarked_witness_mask: list[bool] | None = None,
    g3_obstructed: bool = True,
) -> dict[str, str]:
    """Synthetic v3 fixture with exact 3x3 chirality Gram M and krypton #9819 U^3 + I_8 unmarked witness controls."""
    gate0 = v0.strict_load_file(LANE_DIR / "design_gate.json")
    amend1 = v0.strict_load_file(LANE_DIR / "design_gate_amendment_01.json")
    amend2 = v0.strict_load_file(LANE_DIR / "design_gate_amendment_02.json")

    res_dir = tmp_path / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    if ranks is None:
        ranks = [2] * num_bases
    if unmarked_witness_mask is None:
        unmarked_witness_mask = [False] * num_bases

    h11s = [3, 4, 4, 5, 5][:num_bases]
    bids = [f"S{i}_ControlBase" for i in range(num_bases)]
    bi_spec = amend2["basis_independent_b0_targets"]

    g1_doc: dict[str, Any] = {
        "control_classification": "physical",
        "upstream_pins_verified": {
            k: {"sha256": spec["sha256"], "bytes": spec["bytes"], "verified": True}
            for k, spec in gate0["upstream_pinned_inputs"].items()
        },
        "baseline_b0_replay": {k: spec["value"] for k, spec in amend1["baseline_b0_expected_targets"].items()},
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
        "construction_obstructed": False,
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

    # On unmarked_witness rows: M = diag(1, 9/4, 1) -> M*(0,4/3,0)=(0,3,0) -> G4^2 = 4, chi_Y4 = 48 (chi/24 = 2), n_D3 = 0.
    # On obstructed rows: B0's 3x3 chirality Gram M -> G4^2 = 2340/1123, chi_Y4 = 3294, n_D3 = 611847/4492.
    M_ctl_ok = [["1", "0", "0"], ["0", "9/4", "0"], ["0", "0", "1"]]
    M_ctl_obs = [["26/5", "24/5", "0"], ["24/5", "44/5", "3/5"], ["0", "3/5", "36/5"]]

    g3_rows = []
    for i in range(num_bases):
        if unmarked_witness_mask[i]:
            g3_rows.append(
                {
                    "base_id": bids[i],
                    "h22_vert_rank": 2,
                    "allowed_vertical_flux_rank": ranks[i],
                    "c1_Y4_zero_verified": True,
                    "chi_Y4": "48",
                    "chi_over_24": "2",
                    "chirality_basis_order": ["A(C_H)", "A(M_5)", "A(C_1)"],
                    "chirality_target": ["0", "3", "0"],
                    "chirality_gram_3x3": M_ctl_ok,
                    "vertical_product_gram_basis": [[4, 2], [2, 6]],
                    "vertical_product_c2_pairings": [4, 2],
                    "algebraic_flux_vertical_pairings": ["4", "2"],
                }
            )
        else:
            g3_rows.append(
                {
                    "base_id": bids[i],
                    "h22_vert_rank": 2,
                    "allowed_vertical_flux_rank": ranks[i],
                    "c1_Y4_zero_verified": True,
                    "chi_Y4": "3294",
                    "chi_over_24": "549/4",
                    "chirality_basis_order": ["A(C_H)", "A(M_5)", "A(C_1)"],
                    "chirality_target": ["0", "3", "0"],
                    "chirality_gram_3x3": M_ctl_obs,
                    "vertical_product_gram_basis": [[0, 2], [2, 0]],
                    "vertical_product_c2_pairings": [4, 4],
                    "algebraic_flux_vertical_pairings": ["0", "3"],
                }
            )

    g3_doc: dict[str, Any] = {
        "control_classification": "physical",
        "rank_obstructed": g3_obstructed,
        "fourfold_bases": g3_rows,
    }
    if g3_obstructed:
        w3 = {
            "control_classification": "physical",
            "statement": "Universal rank <= 2 witness",
            "explicit_base_rank_table": [{"base_id": bids[i], "allowed_vertical_flux_rank": ranks[i]} for i in range(num_bases)],
        }
        raw3 = json.dumps(w3, indent=2, allow_nan=False).encode("utf-8")
        (res_dir / "w_g3.json").write_bytes(raw3)
        g3_doc["obstruction_witness_file"] = "results/w_g3.json"
        g3_doc["obstruction_witness_sha256"] = _sha256_bytes(raw3)

    q_rows = []
    for i in range(num_bases):
        if unmarked_witness_mask[i]:
            q_rows.append(
                {
                    "base_id": bids[i],
                    "chi_10": 3,
                    "chi_5bar_M": 3,
                    "chi_H_C1": 0,
                    "chi_H_C2": 0,
                    "smooth_fourfold_verified": True,
                    "smooth_cy4_premise": True,
                    "G4_squared_algebraic": "4",
                    "n_D3_without_hypercharge": "0",
                    "n_D3_denominators_over_hypercharge_scan": [1, 5],
                    "witten_shifted_quantization_integral": True,
                    "n_D3_integral": True,
                    "n_D3_nonnegative": True,
                    "shifted_lattice_witness": _build_krypton9819_u3_i8_witness(),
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
                    "bounded_coset_residue": "935/4492",
                    "bounded_coset_m_max": 136,
                    "n_D3_denominators_over_hypercharge_scan": [4492, 22460],
                    "witten_shifted_quantization_integral": False,
                    "n_D3_integral": False,
                    "n_D3_nonnegative": True,
                    "failing_check": "wu_hrr_nonintegral_n_D3_prime_1123",
                    "horizontal_orthogonal_flux_coset": {"prime_p": 1123, "required_h_half_norm_mod_Zp": "-47/1123"},
                }
            )

    g4_doc: dict[str, Any] = {"control_classification": "physical", "quantization_audits": q_rows}
    if not any(unmarked_witness_mask):
        w4 = {
            "control_classification": "physical",
            "statement": "Exhaustive algebraic obstruction witness",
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

    g5_doc = {
        "control_classification": "physical",
        "lean_version": "4.36.0",
        "zero_imports": True,
        "zero_forbidden_tokens": True,
        "theorems": [{"name": f"thm_{i:02d}", "axioms": []} for i in range(1, 25)],
        "mutations": [{"name": f"mut_{i:02d}", "rejected": True} for i in range(1, 11)],
    }
    g6_doc = {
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


def test_amend03_9_frozen_d00_d01_d04_custody_and_hypercharge_families(tmp_path: Path) -> None:
    _, _, _, amend3, errs = vg3.verify_frozen_d00_d01_d04_custody(LANE_DIR)
    assert errs == []
    assert len(amend3["frozen_d00_d01_d04_file_sha256"]) == 9
    assert len(vg3.PINNED_FOURFOLD_COHOMOLOGY_MARKINGS) == 0

    # Mutating frozen D04 file verdict_guarded_v2.py fails custody check
    gcopy = tmp_path / "gate_mut"
    gcopy.mkdir()
    for fname in list(amend3["frozen_d00_d01_d04_file_sha256"].keys()) + ["design_gate_amendment_03.json"]:
        shutil.copy2(LANE_DIR / fname, gcopy / fname)
    vg2_p = gcopy / "verdict_guarded_v2.py"
    vg2_p.write_text(vg2_p.read_text("utf-8") + "\n", encoding="utf-8")
    _, _, _, _, errs_mut = vg3.verify_frozen_d00_d01_d04_custody(gcopy)
    assert any("verdict_guarded_v2.py" in e for e in errs_mut)

    # Valid hypercharge family members
    assert vg3.is_valid_hypercharge_flux_squared(Fr(0)) is True
    assert vg3.is_valid_hypercharge_flux_squared(Fr(12, 5)) is True
    assert vg3.is_valid_hypercharge_flux_squared(Fr(48, 5)) is True
    assert vg3.is_valid_hypercharge_flux_squared(Fr(60, 1)) is True
    assert vg3.is_valid_hypercharge_flux_squared(Fr(240, 1)) is True
    # Cipher #9802 forged & negative values MUST fail
    assert vg3.is_valid_hypercharge_flux_squared(Fr(5427, 2246)) is False
    assert vg3.is_valid_hypercharge_flux_squared(Fr(-3557, 2246)) is False
    assert vg3.is_valid_hypercharge_flux_squared(Fr(24, 5)) is False
    assert vg3.is_valid_hypercharge_flux_squared(Fr(-12, 5)) is False


def test_all_peer_forgeries_rejected_on_real_b0_and_b4(tmp_path: Path) -> None:
    """Reject cipher #9802 (I2 pos/neg), helix #9810 (I10), nickel #9821 (B0 rk-16), krypton #9830 (B4 rk-18), & I18."""
    # Real unmodified baseline passes as OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK
    dst0, m0 = _copy_real_results(tmp_path / "base")
    r0 = vg3.evaluate_from_result_files_v3(m0, dst0, gate_dir=LANE_DIR)
    assert r0["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_CONSTRUCTION_OR_RANK"
    assert r0["gate_ok"] is True

    # Forgery 1 (cipher #9802): positive h = 5427/2246 + I_2 witness on REAL B0 -> GATE_ERROR
    dst1, m1 = _copy_real_results(tmp_path / "f1_i2_pos")
    def _forge_i2_pos(doc: dict[str, Any]) -> None:
        row = doc["quantization_audits"][0]
        row["hypercharge_flux_squared"] = "5427/2246"
        row["witten_shifted_quantization_integral"] = True
        row["n_D3_integral"] = True
        row["n_D3_nonnegative"] = True
        row["shifted_lattice_witness"] = {
            "chi_O_Y": 2,
            "gram_matrix": [[1, 0], [0, 1]],
            "c2_coords": [1, 1],
            "G4_coords": ["3/2", "3/2"],
        }
    m1 = _resign(dst1, m1, "results/g4_quantization_tadpole.json", _forge_i2_pos)
    r1 = vg3.evaluate_from_result_files_v3(m1, dst1, gate_dir=LANE_DIR)
    assert r1["overall_verdict"] == "GATE_ERROR"
    assert any("hypercharge_flux_squared" in e for e in r1["errors"])
    assert any("rank m=2 < h22_vert_rank=16" in e for e in r1["errors"])

    # Forgery 2 (cipher #9802): negative h = -3557/2246 + I_2 witness on REAL B0 -> GATE_ERROR
    dst2, m2 = _copy_real_results(tmp_path / "f2_i2_neg")
    def _forge_i2_neg(doc: dict[str, Any]) -> None:
        row = doc["quantization_audits"][0]
        row["hypercharge_flux_squared"] = "-3557/2246"
        row["witten_shifted_quantization_integral"] = True
        row["n_D3_integral"] = True
        row["n_D3_nonnegative"] = True
        row["shifted_lattice_witness"] = {
            "chi_O_Y": 2,
            "gram_matrix": [[1, 0], [0, 1]],
            "c2_coords": [1, 1],
            "G4_coords": ["1/2", "1/2"],
        }
    m2 = _resign(dst2, m2, "results/g4_quantization_tadpole.json", _forge_i2_neg)
    r2 = vg3.evaluate_from_result_files_v3(m2, dst2, gate_dir=LANE_DIR)
    assert r2["overall_verdict"] == "GATE_ERROR"
    assert any("hypercharge_flux_squared" in e for e in r2["errors"])

    # Forgery 3 (helix #9810): HRR-matching I_10 (c2=(39,7,1^8), c2^2=1578) -> GATE_ERROR
    dst3, m3 = _copy_real_results(tmp_path / "f3_i10_hrr")
    def _forge_i10_hrr(doc: dict[str, Any]) -> None:
        row = doc["quantization_audits"][0]
        row["horizontal_orthogonal_flux_squared"] = "5427/2246"
        row["witten_shifted_quantization_integral"] = True
        row["n_D3_integral"] = True
        row["n_D3_nonnegative"] = True
        row["shifted_lattice_witness"] = {
            "chi_O_Y": 2,
            "gram_matrix": [[1 if i == j else 0 for j in range(10)] for i in range(10)],
            "c2_coords": [39, 7, 1, 1, 1, 1, 1, 1, 1, 1],
            "G4_coords": ["3/2"] + ["1/2"] * 9,
        }
    m3 = _resign(dst3, m3, "results/g4_quantization_tadpole.json", _forge_i10_hrr)
    r3 = vg3.evaluate_from_result_files_v3(m3, dst3, gate_dir=LANE_DIR)
    assert r3["overall_verdict"] == "GATE_ERROR"
    assert any("rank m=10 < h22_vert_rank=16" in e for e in r3["errors"])

    # Forgery 4 (nickel #9821): B0 rank-16 diag(+1^9,-1^7), G4^2=9/2, n_D3=135, h=0, removing coset -> GATE_ERROR
    dst4, m4 = _copy_real_results(tmp_path / "f4_nickel9821_b0_rk16")
    def _forge_nickel_b0(doc: dict[str, Any]) -> None:
        row = doc["quantization_audits"][0]
        row["G4_squared_algebraic"] = "9/2"
        row["n_D3_without_hypercharge"] = "135"
        row["bounded_coset_residue"] = "0"
        row["bounded_coset_m_max"] = 135
        row["witten_shifted_quantization_integral"] = True
        row["n_D3_integral"] = True
        row["n_D3_nonnegative"] = True
        row.pop("horizontal_orthogonal_flux_coset", None)
        diag16 = [1] * 9 + [-1] * 7
        row["shifted_lattice_witness"] = {
            "chi_O_Y": 2,
            "gram_matrix": [[diag16[i] if i == j else 0 for j in range(16)] for i in range(16)],
            "c2_coords": [39, 7, 3] + [1] * 13,
            "G4_coords": ["3/2", "3/2"] + ["1/2"] * 14,
        }
    m4 = _resign(dst4, m4, "results/g4_quantization_tadpole.json", _forge_nickel_b0)
    r4 = vg3.evaluate_from_result_files_v3(m4, dst4, gate_dir=LANE_DIR)
    assert r4["overall_verdict"] == "GATE_ERROR"
    assert any("3x3 chirality Gram M solve 2340/1123" in e for e in r4["errors"])
    assert any("g4 witness values mismatch g4 on B0_BlGamma_Blp_P3_dP2" in e for e in r4["errors"])

    # Forgery 5 (krypton #9830): B4 rank-18 diag(+1^10,-1^8), G4^2=9/2, n_D3=87, h=0 -> GATE_ERROR
    # Even if attacker ALSO removes obstruction_witness_file AND edits G3 chirality_gram_3x3 to give 9/2!
    dst5, m5 = _copy_real_results(tmp_path / "f5_krypton9830_b4_rk18")
    def _forge_krypton_b4_g3(doc: dict[str, Any]) -> None:
        # Attempt to fake B4's 3x3 Gram M so M g = (0,3,0) yields G4^2 = 9/2 -> blocked by PINNED_BASE_GEOMETRY_TARGETS
        doc["fourfold_bases"][4]["chirality_gram_3x3"] = [["1", "0", "0"], ["0", "2", "0"], ["0", "0", "1"]]
    def _forge_krypton_b4_g4(doc: dict[str, Any]) -> None:
        doc.pop("obstruction_witness_file", None)
        doc.pop("obstruction_witness_sha256", None)
        row = doc["quantization_audits"][4]
        row["G4_squared_algebraic"] = "9/2"
        row["n_D3_without_hypercharge"] = "87"
        row["bounded_coset_residue"] = "0"
        row["bounded_coset_m_max"] = 87
        row["witten_shifted_quantization_integral"] = True
        row["n_D3_integral"] = True
        row["n_D3_nonnegative"] = True
        row.pop("horizontal_orthogonal_flux_coset", None)
        diag18 = [1] * 10 + [-1] * 8
        row["shifted_lattice_witness"] = {
            "chi_O_Y": 2,
            "gram_matrix": [[diag18[i] if i == j else 0 for j in range(18)] for i in range(18)],
            "c2_coords": [31, 15, 3] + [1] * 15,
            "G4_coords": ["3/2", "3/2"] + ["1/2"] * 16,
        }
    m5 = _resign(dst5, m5, "results/g3_fourfold_flux_rank.json", _forge_krypton_b4_g3)
    m5 = _resign(dst5, m5, "results/g4_quantization_tadpole.json", _forge_krypton_b4_g4)
    r5 = vg3.evaluate_from_result_files_v3(m5, dst5, gate_dir=LANE_DIR)
    assert r5["overall_verdict"] == "GATE_ERROR"
    assert any("5*M upper triangle" in e and "geometry-pinned" in e for e in r5["errors"])

    # Forgery 6: rank-18 positive-definite I_18 matching HRR c2^2=1578 on real B0 -> GATE_ERROR on E^T M E
    dst6, m6 = _copy_real_results(tmp_path / "f6_i18_wrong_gram")
    def _forge_i18_wrong_gram(doc: dict[str, Any]) -> None:
        row = doc["quantization_audits"][0]
        row["horizontal_orthogonal_flux_squared"] = "5427/2246"
        row["witten_shifted_quantization_integral"] = True
        row["n_D3_integral"] = True
        row["n_D3_nonnegative"] = True
        row["shifted_lattice_witness"] = {
            "chi_O_Y": 2,
            "gram_matrix": [[1 if i == j else 0 for j in range(18)] for i in range(18)],
            "c2_coords": [39, 5, 3, 3] + [1] * 14,
            "vertical_embedding_E": [[1 if i == j else 0 for j in range(16)] for i in range(18)],
            "G4_alg_coords": ["3/2"] + ["0"] * 17,
            "G4_orth_coords": ["0"] + ["1/2"] * 9 + ["0"] * 8,
            "G4_coords": ["3/2"] + ["1/2"] * 9 + ["0"] * 8,
        }
    m6 = _resign(dst6, m6, "results/g4_quantization_tadpole.json", _forge_i18_wrong_gram)
    r6 = vg3.evaluate_from_result_files_v3(m6, dst6, gate_dir=LANE_DIR)
    assert r6["overall_verdict"] == "GATE_ERROR"
    assert any("E^T M E" in e for e in r6["errors"])


def test_krypton9819_abstract_u3_i8_witness_capped_at_incomplete_or_open(tmp_path: Path) -> None:
    """Exact krypton #9819 primitive-embedded U^3+I_8 witness passes algebraic checks yet caps at INCOMPLETE_OR_OPEN."""
    # Even on a clear-fixed-component base S1 with exact matching Gram, Chern pairings, HRR, & G+c2/2 in Z^14,
    # empty PINNED_FOURFOLD_COHOMOLOGY_MARKINGS caps verdict strictly at C1B_INCOMPLETE_OR_OPEN (cipher #9831 item 3)!
    d1 = tmp_path / "krypton9819_clear"
    m1 = _write_synthetic_v3_fixture(d1, unmarked_witness_mask=[False, True, False, False, False], g3_obstructed=True)
    r1 = vg3.evaluate_from_result_files_v3(m1, d1, gate_dir=LANE_DIR)
    assert r1["gate_ok"] is True
    assert r1["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert r1["derived_summary"]["probe_grades"]["G4_algebraic_g4_quantization_and_tadpole_audit"] == "OPEN"
    assert r1["derived_summary"]["bases_with_quantized_integral_g4_and_positive_tadpole"] == 0

    # Same on a fixed-component base S0 -> STILL C1B_INCOMPLETE_OR_OPEN (never CONDITIONAL!)
    d2 = tmp_path / "krypton9819_fixed"
    m2 = _write_synthetic_v3_fixture(d2, unmarked_witness_mask=[True, False, False, False, False], g3_obstructed=True)
    r2 = vg3.evaluate_from_result_files_v3(m2, d2, gate_dir=LANE_DIR)
    assert r2["gate_ok"] is True
    assert r2["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert r2["derived_summary"]["bases_with_quantized_integral_g4_and_positive_tadpole"] == 0

    # Claiming a forged cohomology_marking_id on S1 -> GATE_ERROR!
    d3 = tmp_path / "forged_marking"
    m3 = _write_synthetic_v3_fixture(d3, unmarked_witness_mask=[False, True, False, False, False], g3_obstructed=True)
    def _forge_marking(doc: dict[str, Any]) -> None:
        w = doc["quantization_audits"][1]["shifted_lattice_witness"]
        w["cohomology_marking_id"] = "FAKE_Y4_MARKING"
        w["cohomology_marking_sha256"] = "0" * 64
        w["hodge_22_verified"] = True
        w["kahler_primitivity_verified"] = True
    m3 = _resign(d3, m3, "results/g4_quantization_tadpole.json", _forge_marking)
    r3 = vg3.evaluate_from_result_files_v3(m3, d3, gate_dir=LANE_DIR)
    assert r3["overall_verdict"] == "GATE_ERROR"
    assert any("unrecognized or unverified cohomology_marking_id" in e for e in r3["errors"])

    # Breaking shifted integrality (G_orth = 0 so G + c2/2 has 1/2 entries in I_8) while claiming witten=True -> GATE_ERROR!
    d4 = tmp_path / "nonint_u3_i8"
    m4 = _write_synthetic_v3_fixture(d4, unmarked_witness_mask=[False, True, False, False, False], g3_obstructed=True)
    def _break_int(doc: dict[str, Any]) -> None:
        w = doc["quantization_audits"][1]["shifted_lattice_witness"]
        w["G4_orth_coords"] = ["0"] * 14
        w["G4_coords"] = list(w["G4_alg_coords"])
    m4 = _resign(d4, m4, "results/g4_quantization_tadpole.json", _break_int)
    r4 = vg3.evaluate_from_result_files_v3(m4, d4, gate_dir=LANE_DIR)
    assert r4["overall_verdict"] == "GATE_ERROR"
    assert any("contradicts witness=False" in e for e in r4["errors"])
