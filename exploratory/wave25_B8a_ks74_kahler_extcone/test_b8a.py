"""Comprehensive end-to-end verification suite for Wave 25 Lane B8a-KS74-Kahler-ExtCone.

Covers:
  - Frozen Task-0 immutability (design_gate.json, verdict.py) and 6/6 direct frozen-pin custody
  - K1 geometry invariants (S=P^2 decoupling, det=+-6, SNF=(1,1,1,6) & [comp,S]=(1,1,1,2),
    Hodge-index (1, h11-2) inertia, chi>0 => xi_BBHL<0 LVS no-go, basis-independent R11!=R13)
  - K2a all-11/11 exact-Fraction dual characters + @krypton #3610 exact primal R11 witness
  - K2b stretched tips & globally concave Khovanskii-Teissier KKT certificates
  - K3 zero-LP independent exact-Fraction verification of exported contracted-bulk Farkas duals
    + certified K_ext bistellar flop walk invariants
  - K4 B8a->B8b export contract schema & finite strict-JSON verification
  - K5 live Pure-Init Lean 4.36.0 certification (26 thms, 0 Classical.choice, 12/12 muts)
  - K6 every-leaf handoff tamper rejection, .git-less mirror tamper rejection, Arial-only PDF check,
    hygiene (zero banned tokens, zero control bytes, zero secrets), and reproduce.py --check
"""

from __future__ import annotations

import copy
import re
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import lean_verify as lv
import pin_loader as pl
import reproduce as rep
import verdict as vmod

BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _load_results() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any]]:
    gate = pl.load_frozen_gate(LANE_DIR)
    k2a = pl.strict_json_loads((LANE_DIR / "results" / "k2a_lin_equiv_all11.json").read_text(encoding="utf-8"))
    k14 = pl.strict_json_loads((LANE_DIR / "results" / "b8a_k1_k4_results.json").read_text(encoding="utf-8"))
    b8b = pl.strict_json_loads((LANE_DIR / "results" / "b8a_chambers_for_b8b.json").read_text(encoding="utf-8"))
    handoff = pl.strict_json_loads((LANE_DIR / "wave25_handoff.json").read_text(encoding="utf-8"))
    return gate, k2a, k14, b8b, handoff


def test_k1_geometry_decoupling_inertia_lvs_nogo_and_snf() -> None:
    _, _, k14, _, _ = _load_results()
    k1 = k14["K1_geometry"]
    assert k1["all_h11_74_lvs_obstructed_by_chi_gt_0"] is True
    assert k1["all_chambers_s_diagonal_decoupled"] is True
    assert k1["all_chambers_hodge_index_verified"] is True

    ch = k1["chambers"]
    assert set(ch.keys()) == {
        "KS_74_4_04_R11_canonical",
        "KS_74_4_04_R13_canonical",
        "KS_74_4_28_R69_canonical",
        "KS_59_3_02_R7_positive_control",
    }
    for cid, rec in ch.items():
        assert abs(rec["basis_complementary_det"]) == 6, cid
        assert rec["basis_complementary_snf"] == [1, 1, 1, 6], cid
        assert rec["basis_complementary_plus_S_snf"] == [1, 1, 1, 2], cid
        assert rec["s_cube"] == 9 and rec["s_c2"] == -6 and rec["s_mixed_nonzero_count"] == 0, cid
        assert rec["smooth_o3_o7"] is True and rec["o5_curves_count"] == 0 and rec["o7_intersections_count"] == 0
        assert rec["chi"] > 0 and rec["xi_bbhl"] < 0.0 and rec["lvs_standard_xi_gt_0_obstructed"] is True

    # Verify basis-independent R11 vs R13 2-face flop distinction
    diff = k1["r11_vs_r13_basis_independent_comparison"]
    assert diff["distinct_ray_cy3_triples_sym_diff"] == 90
    assert diff["D_r_cubed_diffs_across_78_active"] == 34
    assert diff["D_i2_D_j_diffs_across_78x77"] == 224
    assert diff["D11_cube_R11_vs_R13"] == [9, 7]
    assert diff["D13_cube_R11_vs_R13"] == [6, 9]
    assert diff["separate_bulk_tensors_required"] is True


def test_k1_exact_bbhl_xi_values_match_b8c_precision() -> None:
    _, _, k14, _, _ = _load_results()
    ch = k14["K1_geometry"]["chambers"]
    for cid in ("KS_74_4_04_R11_canonical", "KS_74_4_04_R13_canonical", "KS_74_4_28_R69_canonical"):
        assert ch[cid]["chi"] == 140
        assert abs(ch[cid]["xi_bbhl"] - (-0.3392215715)) < 1e-9
    assert ch["KS_59_3_02_R7_positive_control"]["chi"] == 112
    assert abs(ch["KS_59_3_02_R7_positive_control"]["xi_bbhl"] - (-0.2713772572)) < 1e-9


def test_k2b_r11_mask10_deltaS_worsens_alignment_ratio() -> None:
    _, _, k14, _, _ = _load_results()
    r11_t = k14["K2_alignment"]["K2b_chambers"]["KS_74_4_04_R11_canonical"]["concave_alignment_by_target"]
    r_unif = r11_t["uniform_so8_6_e3_1"]["ambient_KV"]["ratio_max"]
    r_m10_w8 = r11_t["r11_mask10_w8_deltaS_shifted"]["ambient_KV"]["ratio_max"]
    r_m10_w49 = r11_t["r11_mask10_w49_deltaS_shifted"]["ambient_KV"]["ratio_max"]
    assert r_m10_w8 > r_m10_w49 > r_unif > 7.0


def test_k3_r69_all_four_fluxless_so8_missing_e3s_farkas_obstructed() -> None:
    _, _, k14, _, _ = _load_results()
    f69 = k14["K3_extcone_and_farkas"]["chambers"]["KS_74_4_28_R69_canonical"]["exact_fraction_farkas_presolve"]
    expected = {
        "ray_2": (Fraction(1197, 1), Fraction(87, 1)),
        "ray_11": (Fraction(3358, 3), Fraction(81, 1)),
        "ray_62": (Fraction(355, 2), Fraction(18, 1)),
        "ray_79": (Fraction(332, 11), Fraction(9, 1)),
    }
    assert set(f69.keys()) == set(expected.keys())
    for rk, (exp_kv, exp_ce) in expected.items():
        assert Fraction(f69[rk]["contracted_bulk_KV"]["exact_lower_bound"]) == exp_kv
        assert Fraction(f69[rk]["contracted_bulk_CY3"]["exact_lower_bound"]) == exp_ce


def test_k3_ks59_positive_control_secondary_nonlinear_obstruction() -> None:
    _, k2a, k14, _, _ = _load_results()
    r7_lin = next(r for r in k2a["records"] if r["mark_id"] == "KS_59_3_02_CASE1_R7_c6d57df3")
    assert r7_lin["exact_min_kklt_spread"] == "1"
    assert r7_lin["forced_comp_volumes_uniform_6_1_tauS0"] == ["3", "3", "3", "120"]
    k2b_59 = k14["K2_alignment"]["K2b_chambers"]["KS_59_3_02_R7_positive_control"]["concave_alignment_by_target"]["uniform_so8_6_e3_1"]
    assert k2b_59["ambient_KV"]["active_walls_count"] == 68
    assert k2b_59["ambient_KV"]["kkt_certified"] is True
    assert k2b_59["cy3_W_ce"]["active_walls_count"] == 27
    assert k2b_59["cy3_W_ce"]["kkt_certified"] is True


def test_k2a_primal_witness_replay_krypton_3610() -> None:
    """Zero-LP exact-Fraction check of @krypton #3610's compact R11 primal witness attaining R*=101/3."""
    import probe_k2a_lin_equiv as k2a_mod

    _, blobs, _ = pl.verify_and_load_pinned_inputs(LANE_DIR)
    m11 = next(m for m in blobs["B1b_case1_marks"]["case1_marks"] if m["id"] == "KS_74_4_04_CASE1_R11_782c8242")
    pts, active = k2a_mod.enumerate_active_rays_from_dual(m11["dual_vertices_M"])
    rS = int(m11["target_ray"])
    star = set(int(x) for x in m11["star_verts"])
    pt = [int(x) for x in m11["parity_t"]]
    k3 = 99
    o7 = {r for r in active if all((pts[r][k] - pt[k]) % 2 == 0 for k in range(4))}
    so8 = [r for r in o7 if r != rS and r != k3]
    e3 = [r for r in active if r not in o7 and r not in star and r != k3]
    m_star = [1, 1, 0, 0]
    R_star = Fraction(101, 3)

    tau: dict[int, Fraction] = {r: Fraction(0) for r in active}
    for r in so8:
        w = sum(m_star[k] * pts[r][k] for k in range(4))
        tau[r] = Fraction(6) * (R_star if w > 0 else Fraction(1))
    for r in e3:
        w = sum(m_star[k] * pts[r][k] for k in range(4))
        tau[r] = R_star if w > 0 else Fraction(1)
    additions = {
        65: Fraction(137, 6),
        73: Fraction(71, 6),
        74: Fraction(98, 3),
        76: Fraction(98, 3),
        95: Fraction(98, 3),
        96: Fraction(98, 3),
        99: Fraction(1198, 3),
    }
    for r, delta in additions.items():
        tau[r] += delta

    # Verify exact sum_{r in active} v_r * tau_r == 0 over Q!
    for coord in range(4):
        assert sum(Fraction(pts[r][coord]) * tau[r] for r in active) == 0
    assert all(tau[r] >= 0 for r in active)
    assert tau[rS] == 0
    ratios = [tau[r] / Fraction(6) for r in so8] + [tau[r] for r in e3]
    assert min(ratios) == Fraction(1)
    assert max(ratios) == R_star


def test_k2a_all11_exact_fraction_strong_duality_primal_and_dual() -> None:
    """Zero-LP exact-Fraction strong-duality replay (R_primal == R_dual == R*) across ALL 11/11 B1b Case I marks."""
    import probe_k2a_lin_equiv as k2a_mod

    _, k2a, _, _, _ = _load_results()
    _, blobs, _ = pl.verify_and_load_pinned_inputs(LANE_DIR)
    marks_by_id = {m["id"]: m for m in blobs["B1b_case1_marks"]["case1_marks"]}
    assert len(k2a["records"]) == 11

    for rec in k2a["records"]:
        mid = rec["mark_id"]
        mark = marks_by_id[mid]
        pts, active = k2a_mod.enumerate_active_rays_from_dual(mark["dual_vertices_M"])
        rS = int(rec["target_ray"])
        star = [int(x) for x in rec["star_verts"]]
        k3 = int(rec["k3_ray"])
        pt = [int(x) for x in rec["parity_t"]]
        o7 = {r for r in active if all((pts[r][k] - pt[k]) % 2 == 0 for k in range(4))}
        so8 = [r for r in o7 if r != rS and r != k3]
        e3 = [r for r in active if r not in o7 and r not in star and r != k3]
        comp = list(star) + [k3]
        non_bulk = [rS] + comp

        R_star = Fraction(rec["exact_min_kklt_spread"])
        pw = rec["exact_primal_witness"]
        assert pw["exact_strong_duality_certified"] is True, mid
        tau = {int(k): Fraction(v) for k, v in pw["tau_by_ray"].items()}
        assert set(tau.keys()) == set(active), mid
        assert tau[rS] == 0, mid
        assert all(tau[r] >= 0 for r in comp), mid
        for coord in range(4):
            assert sum(Fraction(pts[r][coord]) * tau[r] for r in active) == 0, (mid, coord)
        ratios = [tau[r] / Fraction(6) for r in so8] + [tau[r] for r in e3]
        assert min(ratios) == Fraction(1), mid
        assert max(ratios) == R_star, mid

        if R_star > 1:
            dc = rec["exact_dual_certificate"]
            m = [int(x) for x in dc["m"]]
            recheck = k2a_mod.certify_dual_character(pts, m, so8, e3, non_bulk)
            assert recheck["admissible_non_bulk_le_0"] is True, mid
            assert Fraction(recheck["certified_ratio_exact"]) == R_star, mid
        else:
            assert rec["exact_dual_certificate"] is None, mid
            assert R_star == Fraction(1), mid


def test_k2b_stretched_tips_and_concave_kkt_certificates() -> None:
    gate, _, k14, _, _ = _load_results()
    k2b = k14["K2_alignment"]["K2b_chambers"]
    # Verify all 5 pre-registered targets exist on R11 and all targets are KKT-certified
    r11 = k2b["KS_74_4_04_R11_canonical"]
    assert set(r11["concave_alignment_by_target"].keys()) == set(
        gate["b8a_to_b8b_export_contract"]["target_vectors_tested"]
    )
    assert r11["stretched_ambient_tip"]["feasible"] is True
    assert r11["stretched_ambient_tip"]["V_tip"] > 1e8
    assert r11["stretched_cy3_tip"]["feasible"] is True

    for spec in gate["target_champions_and_fans"]:
        cid = spec["chamber_id"]
        rec = k2b[cid]
        for tname, pair in rec["concave_alignment_by_target"].items():
            amb = pair["ambient_KV"]
            assert amb["kkt_certified"] is True, f"{cid} {tname}"
            assert amb["aligned_interior_achieved"] is False, f"{cid} {tname}"
            assert amb["active_walls_count"] > 0, f"{cid} {tname}"


def test_k3_exact_farkas_duals_and_extcone_flop_walk() -> None:
    gate, _, k14, _, _ = _load_results()
    k3 = k14["K3_extcone_and_farkas"]["chambers"]

    # Check R11 exact Farkas lower bounds match @swift-photon #3392 / @krypton #3332 exact values
    f_r11 = k3["KS_74_4_04_R11_canonical"]["exact_fraction_farkas_presolve"]
    for rkey, rec in f_r11.items():
        kv = rec["contracted_bulk_KV"]
        cy = rec["contracted_bulk_CY3"]
        assert kv["certified"] is True, rkey
        assert cy["certified"] is True, rkey
        assert Fraction(kv["exact_lower_bound"]) > 0
        assert Fraction(cy["exact_lower_bound"]) > 0
        # Verify witness weights sum exactly to exact_lower_bound
        assert sum(Fraction(w["weight"]) for w in kv["dual_witness"]) == Fraction(kv["exact_lower_bound"])
        assert sum(Fraction(w["weight"]) for w in cy["dual_witness"]) == Fraction(cy["exact_lower_bound"])
        assert all(Fraction(w["weight"]) > 0 for w in kv["dual_witness"])
        assert all(Fraction(w["weight"]) > 0 for w in cy["dual_witness"])

    # Check K_ext bistellar flop walk invariants across all audited champions
    for spec in gate["target_champions_and_fans"]:
        cid = spec["chamber_id"]
        walk = k3[cid]["extcone_flop_walk"]
        assert walk["chambers_evaluated"] >= 2, cid
        assert walk["any_aligned_interior_found"] is False, cid
        for ch in walk["chambers"]:
            assert ch["smooth_o3_o7"] is True
            assert ch["s_diagonal_decoupled"] is True


def test_k4_b8b_export_contract_complete_and_finite() -> None:
    gate, _, _, b8b, handoff = _load_results()
    _, blobs, _ = pl.verify_and_load_pinned_inputs(LANE_DIR)
    req_fields = set(gate["b8a_to_b8b_export_contract"]["required_chamber_fields"])
    b8b_req_fields = set(blobs["B8b_gate"]["b8_interface_contract"]["expects_from_B8a"])
    assert len(b8b_req_fields) == 13
    assert b8b["frozen_b8a_design_gate_sha256"] == pl.FROZEN_DESIGN_GATE_SHA256
    assert b8b["frozen_b8b_design_gate_sha256"] == gate["pinned_upstream_blobs"]["B8b_gate"]["sha256"]
    assert b8b["kahler_frame"] == "string_frame"
    assert b8b["b8b_13field_contract_verified"] is True
    assert len(b8b["chambers"]) == 4

    w8 = b8b["b6b_physical_scales"]["w[8]"]
    assert w8["tau_target_approx_frame"] == "einstein_frame"
    assert abs(w8["tau_E3_target_string_approx"] - w8["g_s"] * w8["tau_E3_target_einstein_approx"]) < 1e-12

    for cid, payload in b8b["chambers"].items():
        assert req_fields.issubset(set(payload.keys())), cid
        assert b8b_req_fields.issubset(set(payload.keys())), cid
        assert payload["ray_id"] == payload["target_ray"], cid
        assert payload["fan_sha256"] == payload["primal_fan_sha256"], cid
        assert payload["c2_dot_73"] == payload["c2_bulk_73"], cid
        assert payload["kahler_frame"] == "string_frame", cid
        assert payload["stretched_amb_tip_volume_frame"] == "string_frame", cid
        assert payload["alpha_prime_curve_scale_frame"] == "string_frame_matched_to_tau_s_eq_gs_tau_E", cid
        assert payload["stretched_feasible"] is True, cid
        assert payload["stretched_aligned_feasible"] is False, cid
        assert len(payload["primal_fan_sha256"]) == 64
        assert len(payload["kappa_sparse_73"]) > 100
        assert len(payload["c2_bulk_73"]) == len(payload["bulk_rays_73"])
        assert len(payload["t_align_seed_73"]) == len(payload["bulk_rays_73"])
        assert len(payload["stretched_amb_tip_t_73"]) == len(payload["bulk_rays_73"])
        assert len(payload["stretched_cy3_tip_t_73"]) == len(payload["bulk_rays_73"])
        assert len(payload["mori_amb_walls"]) == payload["mori_amb_walls_count"], cid
        assert len(payload["mori_cy3_walls"]) == payload["mori_cy3_walls_count"], cid
        assert (
            payload["mori_cy3_walls_count"]
            == payload["mori_cy3_cx_walls_count"] + payload["mori_cy3_eff_curves_count"]
        ), cid
    assert handoff["b8b_export_sha256"] == pl.sha256_file(LANE_DIR / "results" / "b8a_chambers_for_b8b.json")[0]

    # Verify @krypton #4242 same-frame string-unit R11 w[8] curve-scale values (< 1.0!)
    r11 = b8b["chambers"]["KS_74_4_04_R11_canonical"]
    assert r11["alpha_prime_curve_scale_at_w8_min_e3"] < 1.0
    assert abs(r11["alpha_prime_curve_scale_at_w8_min_e3"] - 0.45791485) < 2e-6
    assert abs(r11["alpha_prime_curve_scale_at_w8_max_e3"] - 0.00078614512) < 1e-8
    assert abs(r11["stretched_amb_tip_volume_einstein_at_w8"] - r11["stretched_amb_tip_volume"] / (w8["g_s"] ** 1.5)) < 1e-3


def test_k4_zero_lp_zero_fan_rebuild_farkas_replay_from_exported_walls() -> None:
    """Independently verify ALL exported exact-Fraction Farkas duals directly against b8a_chambers_for_b8b.json walls (zero LP, zero fan rebuild)."""
    _, _, k14, b8b, _ = _load_results()
    k3 = k14["K3_extcone_and_farkas"]["chambers"]
    checked_total = 0
    for cid, k3_rec in k3.items():
        ch_export = b8b["chambers"][cid]
        n_cols = len(ch_export["bulk_rays_73"])
        w_amb = ch_export["mori_amb_walls"]
        w_cy3 = ch_export["mori_cy3_walls"]
        for rkey, frec in k3_rec["exact_fraction_farkas_presolve"].items():
            col_target = int(frec["bulk_col_idx"])
            assert ch_export["bulk_rays_73"][col_target] == int(frec["ray"]), (cid, rkey)
            for cone_key, wall_rows in (("contracted_bulk_KV", w_amb), ("contracted_bulk_CY3", w_cy3)):
                cert = frec[cone_key]
                assert cert["certified"] is True, (cid, rkey, cone_key)
                acc = [Fraction(0)] * n_cols
                wsum = Fraction(0)
                for item in cert["dual_witness"]:
                    ridx = int(item["wall_idx"])
                    lam = Fraction(item["weight"])
                    assert lam > 0, (cid, rkey, cone_key, ridx)
                    assert 0 <= ridx < len(wall_rows), (cid, rkey, cone_key, ridx)
                    wsum += lam
                    for cidx, val in wall_rows[ridx]:
                        acc[int(cidx)] += lam * Fraction(val)
                assert wsum == Fraction(cert["exact_lower_bound"]), (cid, rkey, cone_key)
                for j in range(n_cols):
                    expected = Fraction(1) if j == col_target else Fraction(0)
                    assert acc[j] == expected, (cid, rkey, cone_key, j, acc[j], expected)
                checked_total += 1
    assert checked_total == 36


def test_k4_exported_walls_verify_stretched_tips_and_seed_inequalities() -> None:
    """Verify stretched tips satisfy W t >= 1 and concave alignment seed lies on W t >= 0 boundary using ONLY exported walls."""
    _, _, _, b8b, _ = _load_results()
    for cid, ch in b8b["chambers"].items():
        t_amb = ch["stretched_amb_tip_t_73"]
        t_cy3 = ch["stretched_cy3_tip_t_73"]
        t_seed = ch["t_align_seed_73"]

        def _min_dot(rows: list[list[list[Any]]], vec: list[float]) -> float:
            return min(sum(float(Fraction(val)) * vec[int(col)] for col, val in row) for row in rows)

        assert _min_dot(ch["mori_amb_walls"], t_amb) >= 1.0 - 1e-6, cid
        assert _min_dot(ch["mori_cy3_walls"], t_cy3) >= 1.0 - 1e-6, cid
        min_seed = _min_dot(ch["mori_amb_walls"], t_seed)
        assert -1e-6 <= min_seed <= 1e-4, (cid, min_seed)


def test_k5_lean_certification_live_and_zero_choice() -> None:
    lean_res = lv.verify_lean(LANE_DIR, write_output=False)
    assert lean_res["grade"] == "VERIFIED_PASS"
    assert lean_res["pure_init_zero_imports"] is True
    assert lean_res["zero_warnings"] is True
    assert lean_res["zero_forbidden_tokens"] is True
    assert lean_res["theorems_count"] == 26
    assert lean_res["uses_classical_choice"] is False
    assert set(lean_res["used_axioms"]).issubset({"propext", "Quot.sound"})
    assert lean_res["mutations_total"] == 12
    assert lean_res["mutations_rejected"] == 12
    assert lean_res["all_mutations_rejected"] is True


def test_k6_figure_exists_and_pdf_uses_arial_only() -> None:
    png = LANE_DIR / "figures" / "b8a_kahler_extcone_summary.png"
    pdf = LANE_DIR / "figures" / "b8a_kahler_extcone_summary.pdf"
    assert png.is_file() and png.stat().st_size > 40_000
    assert pdf.is_file() and pdf.stat().st_size > 20_000
    pdffonts = shutil.which("pdffonts")
    if pdffonts:
        out = subprocess.check_output([pdffonts, str(pdf)], text=True)
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            fname = ln.split()[0]
            assert "Arial" in fname, f"Non-Arial font embedded in PDF: {fname}"


def test_k6_every_leaf_handoff_tamper_rejected(tmp_path: Path) -> None:
    """Mutate EVERY single leaf value of wave25_handoff.json and verify verify_handoff_integrity rejects 100%."""
    copy_dir = tmp_path / "lane_copy"
    shutil.copytree(LANE_DIR, copy_dir, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    # Clean copy passes in .git-less directory
    orig = rep.verify_handoff_integrity(copy_dir)

    # Enumerate every leaf path in orig
    leaf_paths: list[list[Any]] = []

    def _collect(obj: Any, path: list[Any]) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                _collect(v, path + [k])
        elif isinstance(obj, list):
            for idx, v in enumerate(obj):
                _collect(v, path + [idx])
        else:
            leaf_paths.append(path)

    _collect(orig, [])
    assert len(leaf_paths) >= 80

    handoff_path = copy_dir / "wave25_handoff.json"
    for lp in leaf_paths:
        mutated = copy.deepcopy(orig)
        cur = mutated
        for step in lp[:-1]:
            cur = cur[step]
        last = lp[-1]
        val = cur[last]
        if isinstance(val, bool):
            cur[last] = not val
        elif isinstance(val, int):
            cur[last] = val + 1
        elif isinstance(val, float):
            cur[last] = val + 1.0 if val != 0.0 else 0.123
        elif isinstance(val, str):
            cur[last] = val + "_tampered"
        else:
            cur[last] = "tampered_none"
        handoff_path.write_text(pl.strict_json_dumps(mutated), encoding="utf-8")
        with pytest.raises((ValueError, TypeError)):
            rep.verify_handoff_integrity(copy_dir)


def test_k6_reproduce_check_and_full_hygiene() -> None:
    assert rep.main(["--check"]) == 0

    # Verify report.md exists and ends with ## Honest Open Limits
    report_path = LANE_DIR / "report.md"
    assert report_path.is_file()
    report_txt = report_path.read_text(encoding="utf-8")
    headings = re.findall(r"^##\s+(.+)$", report_txt, flags=re.MULTILINE)
    assert headings and headings[-1].strip() == "Honest Open Limits"

    # Hygiene scan across every authored file in lane (no banned tokens, no control bytes, no secrets)
    secret_re = re.compile(
        "(" + "laun" + r"ch\.json" + "|" + "BEGIN RSA" + r" PRIVATE KEY|api_key\s*=\s*['\"][A-Za-z0-9])",
        re.IGNORECASE,
    )
    for p in sorted(LANE_DIR.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        if p.suffix in (".png", ".pdf"):
            continue
        raw = p.read_bytes()
        bad_ctrl = [b for b in raw if b < 32 and b not in (9, 10, 13)]
        assert not bad_ctrl, f"Control bytes in {p}"
        txt = raw.decode("utf-8")
        if "inputs" not in p.parts:
            assert BANNED_TOKEN not in txt.lower(), f"Banned token in {p}"
            assert not secret_re.search(txt), f"Secret/metadata hit in {p}"
        if p.suffix == ".json":
            pl.strict_json_loads(txt)
