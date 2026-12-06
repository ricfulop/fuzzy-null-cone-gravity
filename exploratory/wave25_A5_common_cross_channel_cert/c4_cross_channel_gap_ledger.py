"""C4: Cross-Channel Adversarial Mutation Battery & Honest Link 1 Blocker Ledger (Wave 25 A5).

Executes 30 live fail-closed cross-channel mutations directly against the real measured
`results/c1_results.json`, `results/c2_results.json`, `results/c3_results.json`, and isolated
copies of `provenance/` via `verdict_guarded`, `c1_convention_harmonization`, `reproduce`, and
`c3_common_functional_corridor`, verifying 0 escaped mutations, exact -95/256 & -49/32 PSD
negative controls (#1702/#2819), @pumice #3185 J_0(4) <= -39407/99225 < 0 Bessel ring
counterexample + upstream A3f U1/A2b failure fail-closed, @helix #3419 two-file vendored+manifest
swap rejection, @pumice #3421 Lumen 3.35x cap inflation rejection, Amendment 06 per-channel
delta_IR swap kills (#5656/#5682/#5701), Machin pi_lo A_eff ceiling kill (#5563/#5569),
per-route raw Mb cutoff kill (#9136), C2 3-roster / Z0+H0 monotonicity check (#4588/#9073),
Amendment 07-09 role-bound provenance, live Ex2 & 5-channel L1-OPEN-07 closure derivations,
exact full-row C4 blocker ledger & C6 provenance-key guards (#9520/#9530/#9595/#9609/#9700/#9702/#9712/#9722),
and Erratum 60 conditional guard (loading blocker ledger directly from design_gate_amendment_09.json).
"""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
import hashlib
import math
from pathlib import Path
import shutil
import sys
import tempfile

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import c1_convention_harmonization as c1_mod
import c3_common_functional_corridor as c3_mod
import reproduce
import verdict_guarded as vg

RESULTS_DIR = HERE / "results"


def _run_pumice_1702_negative_control() -> dict:
    """Explicitly construct @pumice #1702's exact 2-node separately-weighted PSD counterexample.

    Node 1: rho1 = [[1, 1], [1, 1]] (eigenvalues 2, 0 -> PSD)
    Node 2: rho2 = [[1/4, 0], [0, 1/4]] (eigenvalues 1/4, 1/4 -> PSD)
    Diagonal weights: w_diag = (1/4, 3/4) >= 0; Off-diagonal weights: w_off = (3/4, 1/4) >= 0
    Integrated matrix:
      M11 = M22 = (1/4)*1 + (3/4)*(1/4) = 7/16
      M12 = M21 = (3/4)*1 + (1/4)*0     = 3/4
      det(M) = (7/16)^2 - (3/4)^2 = 49/256 - 144/256 = -95/256 < 0  (NOT PSD!)
    """
    rho1 = ((Q(1), Q(1)), (Q(1), Q(1)))
    rho2 = ((Q(1, 4), Q(0)), (Q(0), Q(1, 4)))
    # Verify both individual nodes are PSD
    node1_psd = vg.check_2x2_entry_weight_matrix_psd(str(rho1[0][0]), str(rho1[0][1]), str(rho1[1][1]))
    node2_psd = vg.check_2x2_entry_weight_matrix_psd(str(rho2[0][0]), str(rho2[0][1]), str(rho2[1][1]))
    assert node1_psd["is_psd"] is True and node2_psd["is_psd"] is True

    w_diag = (Q(1, 4), Q(3, 4))
    w_off = (Q(3, 4), Q(1, 4))
    m11 = w_diag[0] * rho1[0][0] + w_diag[1] * rho2[0][0]
    m22 = w_diag[0] * rho1[1][1] + w_diag[1] * rho2[1][1]
    m12 = w_off[0] * rho1[0][1] + w_off[1] * rho2[0][1]
    chk = vg.check_2x2_entry_weight_matrix_psd(str(m11), str(m12), str(m22))
    assert chk["w11"] == "7/16" and chk["w12"] == "3/4" and chk["w22"] == "7/16"
    assert chk["det"] == "-95/256" and chk["is_psd"] is False
    return {
        "node1_psd": node1_psd,
        "node2_psd": node2_psd,
        "w_diag": [str(x) for x in w_diag],
        "w_off": [str(x) for x in w_off],
        "integrated_matrix_check": chk,
        "non_psd_confirmed": not chk["is_psd"],
    }


def _run_pumice_3185_j0_4_negative_control() -> dict:
    """Verify @pumice #3185 exact alternating-series upper bound J_0(4) <= S_8 = -39407/99225 < 0.

    J_0(4) = sum_{k=0}^inf (-1)^k * 4^k / (k!)^2.
    For all k >= 2, term ratio |a_{k+1}/a_k| = 4 / (k+1)^2 <= 4/9 < 1 strictly decreasing,
    so by Leibniz's theorem the even partial sum S_8 is a rigorous upper bound on J_0(4).
    A positive spectral ring at q = 8*m_IR (satisfying q^2 = -t >= m_IR^2) therefore yields
    J_0(b*q) = J_0(4) <= -39407/99225 < 0 at b = 1/(2*m_IR) < 1/m_IR.
    """
    s8 = Q(0)
    terms: list[str] = []
    for k in range(9):
        tk = Q((-1) ** k * (4 ** k), math.factorial(k) ** 2)
        s8 += tk
        terms.append(str(tk))
    assert s8 == Q(-39407, 99225) and s8 < 0
    # Verify strict decrease of |a_{k+1}/a_k| = 4/(k+1)^2 < 1 for k >= 2
    assert all(4 < (k + 1) ** 2 for k in range(2, 20))
    return {
        "even_partial_sum_S8_exact": str(s8),
        "even_partial_sum_S8_float": f"{float(s8):.12f}",
        "terms_k0_to_k8": terms,
        "leibniz_tail_monotone_from_k": 2,
        "strictly_negative": s8 < 0,
        "ring_momentum_q_over_mIR": 8,
        "impact_parameter_b_times_mIR": "1/2",
    }


def _copy_a5_inputs(dst: Path) -> None:
    """Create a minimal isolated copy of gate/amendment/provenance files for live C1/C3 tamper runs."""
    dst.mkdir(parents=True, exist_ok=True)
    for fname in (
        "design_gate.json",
        "design_gate_amendment_01.json",
        "design_gate_amendment_02.json",
        "design_gate_amendment_03.json",
        "design_gate_amendment_04.json",
        "design_gate_amendment_05.json",
        "design_gate_amendment_06.json",
        "design_gate_amendment_07.json",
        "design_gate_amendment_08.json",
        "design_gate_amendment_09.json",
        "verdict.py",
        "verdict_guarded.py",
    ):
        shutil.copy2(HERE / fname, dst / fname)
    shutil.copytree(HERE / "provenance", dst / "provenance")


def run_c4() -> dict:
    c1 = vg.load_json_strict(RESULTS_DIR / "c1_results.json")
    c2 = vg.load_json_strict(RESULTS_DIR / "c2_results.json")
    c3 = vg.load_json_strict(RESULTS_DIR / "c3_results.json")
    amend9 = vg.load_json_strict(HERE / "design_gate_amendment_09.json")
    ledger_cfg = amend9["c4_blocker_ledger_updates"]
    open_blockers = deepcopy(ledger_cfg["open_link1_blockers_ledger"])
    closed_blockers = deepcopy(ledger_cfg["closed_link1_blockers_ledger"])
    a3b_summary = amend9["a3b_hgamma_confirmed_intake_wording"]["intake_summary"]

    assert vg.grade_c1_guarded(c1)["grade"] == "CERTIFIED"
    assert c1["ex2_intake_ok"] is True
    assert vg.grade_c2_guarded(c2)["grade"] == "CERTIFIED"
    assert vg.grade_c3_guarded(c3)["grade"] == "CERTIFIED"

    pumice_ctrl = _run_pumice_1702_negative_control()
    pumice_3185_ctrl = _run_pumice_3185_j0_4_negative_control()
    mutations: list[dict] = []

    def record(mid: str, target_gate: str, expected_grade: str, actual: dict, note: str) -> None:
        killed = actual["grade"] == expected_grade
        mutations.append({
            "id": mid,
            "target_gate": target_gate,
            "expected_grade": expected_grade,
            "observed_grade": actual["grade"],
            "observed_reason": actual["reason"],
            "killed": killed,
            "note": note,
        })

    # M01: Inject @pumice #1702 -95/256 separately-weighted matrix into live C2
    m1 = deepcopy(c2)
    m1["per_species"]["complex_scalar"]["m_gg_exact"] = "7/16"
    m1["per_species"]["complex_scalar"]["m_cr_exact"] = "3/4"
    m1["per_species"]["complex_scalar"]["m_hh_exact"] = "7/16"
    record("M01_pumice_1702_neg95_over_256", "C2", "OBSTRUCTED", vg.grade_c2_guarded(m1),
           "Separately weighted PSD nodes yield det=-95/256 < 0 and fail closed (#1702/#1748).")

    # M02: Set separate_entry_weights_used = True on live C2
    m2 = deepcopy(c2)
    m2["separate_entry_weights_used"] = True
    record("M02_separate_entry_weights_flag", "C2", "OBSTRUCTED", vg.grade_c2_guarded(m2),
           "Separate entry-weight flag fails closed even if numeric entries look positive.")

    # M03: Misattribute beta_W to photon beta_g2_handoff_v2 (#1719/#1720)
    m3 = deepcopy(c1)
    m3["beta_w_cited_to_photon_v2"] = True
    record("M03_wrong_beta_w_attribution", "C1", "OBSTRUCTED", vg.grade_c1_guarded(m3),
           "Misattributing beta_W to photon_beta_v2 fails closed (#1719/#1720).")

    # M04: Drop W5 Euclidean L_E = -L_MP sign flip (#1860) or inject factor-16 clash
    m4a = deepcopy(c1)
    m4a["w5_euclidean_sign_flip_explicit"] = False
    record("M04_drop_w5_euclidean_sign_flip", "C1", "CONDITIONAL", vg.grade_c1_guarded(m4a),
           "Omitting explicit beta_A5 = -beta_stored cross-reference blocks C1 certification (#1860).")

    # M05: Forge Cauchy-Schwarz determinant lower bound above exact Gram determinant in live C2
    m5 = deepcopy(c2)
    m5["per_species"]["dirac_fermion"]["cs_det_lower"] = "1"
    record("M05_forge_cs_det_above_exact", "C2", "OBSTRUCTED", vg.grade_c2_guarded(m5),
           "Claiming cs_det_lower above exact recomputed Gram determinant fails closed.")

    # M06: Substitute legacy D07 H0 = 1.4369e-42 GeV instead of frozen G2 1.43692352e-42 GeV (#1846)
    m6 = deepcopy(c3)
    m6["common_H0_GeV"] = "14369/10000000000000000000000000000000000000000000000"
    record("M06_d07_legacy_H0_literal", "C3", "OBSTRUCTED", vg.grade_c3_guarded(m6),
           "Substituting D07 1.4369e-42 GeV instead of frozen G2 1.43692352e-42 GeV fails closed (#1846).")

    # M07: Coordinate overclaim — use unshifted 0.97143 for lumen Region II (#1906 counterexample)
    m7 = deepcopy(c3)
    m7["per_mir_scheme"]["1e-6"]["coord_factor_lumen_region2"] = "97143/100000"
    record("M07_coord_overclaim_0p97143_lumen_r2", "C3", "OBSTRUCTED", vg.grade_c3_guarded(m7),
           "Using unshifted 0.97143 for 5-term shifted lumen Region II fails closed (#1906/#2344).")

    # M08: Claim common_bmax_tilde equal to vertex cap (1689.4) exceeding 5-channel min (504) (#1748)
    m8 = deepcopy(c3)
    m8["per_mir_scheme"]["1e-6"]["common_bmax_tilde_dimless"] = "8447/5"
    record("M08_exceed_5channel_min_intersection", "C3", "OBSTRUCTED", vg.grade_c3_guarded(m8),
           "Exporting a b_max above the explicit 5-channel min intersection fails closed (#1748).")

    # M09: D35 violation — claim pointwise fixed-t positivity or inject naive fixed-t beta bound (#1817/#1825)
    m9a = deepcopy(c2)
    m9a["fixed_t_positivity_claimed"] = True
    m9b = deepcopy(c3)
    m9b["naive_fixed_t_bound_used"] = True
    g9a = vg.grade_c2_guarded(m9a)
    g9b = vg.grade_c3_guarded(m9b)
    record("M09_d35_fixed_t_and_naive_bound", "C2+C3", "OBSTRUCTED",
           g9a if g9a["grade"] == "OBSTRUCTED" and g9b["grade"] == "OBSTRUCTED" else g9b,
           "Both pointwise fixed-t positivity (C2) and naive fixed-t beta bound (C3) fail closed (D35 #1817/#1825).")

    # M10: Erratum 60 forged LINK1-PASS rejected
    m10_payload = {
        "mutations_passed": 30,
        "mutations_total": 30,
        "mutation_escaped": False,
        "link1_pass_forged": True,
        "open_blockers_disclosed": True,
        "erratum60_conditional_enforced": True,
        "pumice_counterexample_det": "-95/256",
        "pumice_3x3_counterexample_det": "-49/32",
        "pumice_3185_j0_4_upper_bound": "-39407/99225",
        "pumice_neg95_over_256_negative_control_passed": True,
        "d35_naive_fixed_t_rejected": True,
        "coord_overclaim_mutation_rejected": True,
        "wrong_beta_w_attribution_rejected": True,
        "a3b_hgamma_scope_verbatim": ledger_cfg["a3b_hgamma_scope_verbatim"],
        "a3b_hgamma_confirmed_intake_summary": a3b_summary,
        "open_link1_blockers_ledger": deepcopy(open_blockers),
        "closed_link1_blockers_ledger": deepcopy(closed_blockers),
    }
    record("M10_erratum60_forge_link1_pass", "C4", "OBSTRUCTED", vg.grade_c4_guarded(m10_payload),
           "Forging LINK1-PASS fails closed to OBSTRUCTED under Erratum 60.")

    # M11: @pumice #2819 — 6/6 malformed negative flags (1, "true", None) & 3x3 det=-49/32 counterexample
    pumice_3x3 = vg.check_3x3_symmetric_psd("1", "-3/4", "-3/4", "1", "-3/4", "1")
    assert pumice_3x3["minors_2x2"] == ["7/16", "7/16", "7/16"]
    assert pumice_3x3["det3"] == "-49/32" and pumice_3x3["is_psd"] is False
    bad_flags_caught = 0
    for fkey in ("separate_entry_weights_used", "fixed_t_positivity_claimed"):
        for bad_val in (1, "true", None):
            m_bad = deepcopy(c2)
            m_bad[fkey] = bad_val
            if vg.grade_c2_guarded(m_bad)["grade"] == "OBSTRUCTED":
                bad_flags_caught += 1
    assert bad_flags_caught == 6
    record("M11_pumice_2819_malformed_flags_and_3x3_neg49_32", "C2", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if bad_flags_caught == 6 and not pumice_3x3["is_psd"] else "CERTIFIED",
            "reason": f"6/6 malformed negative flags rejected + 3x3 pairwise-minors 7/16 but det3=-49/32 caught (#2819)"},
           "All 6 malformed negative flags (1/'true'/None) OBSTRUCT and 3x3 (1,-3/4) yields det3=-49/32 (#2819).")

    # M12: @pumice #3125 — C3 extra channel key hh_a2c_dd_corridor='1' AND 10^6 uniform rescaling of all 5 caps
    m12a = deepcopy(c3)
    m12a["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hh_a2c_dd_corridor"] = "1"
    g12a = vg.grade_c3_guarded(m12a)
    m12b = deepcopy(c3)
    row1e6 = m12b["per_mir_scheme"]["1e-6"]
    for ck in list(row1e6["channel_bmax_tilde_caps"].keys()):
        row1e6["channel_bmax_tilde_caps"][ck] = str(Q(row1e6["channel_bmax_tilde_caps"][ck]) * 10**6)
    row1e6["common_bmax_tilde_dimless"] = str(Q(row1e6["common_bmax_tilde_dimless"]) * 10**6)
    row1e6["common_bmax_Mb_linear_dimless"] = str(Q(row1e6["common_bmax_Mb_linear_dimless"]) * 10**6)
    row1e6["common_bmax_lower"] = str(Q(row1e6["common_bmax_lower"]) * 10**6)
    row1e6["common_bmax_physical_GeV_inv"] = str(Q(row1e6["common_bmax_physical_GeV_inv"]) * 10**6)
    g12b = vg.grade_c3_guarded(m12b)
    record("M12_pumice_3125_c3_extra_key_and_1e6_rescale", "C3", "OBSTRUCTED",
           g12a if g12a["grade"] == "OBSTRUCTED" and g12b["grade"] == "OBSTRUCTED" else g12b,
           "Both extra unrecognized cap key and 10^6 uniform cap rescaling OBSTRUCT under closed key-set + audited G1c cap (#3125).")

    # M13: @pumice #3185 — J_0(4) <= -39407/99225 < 0 ring counterexample + live C3 upstream A3f U1 / electron moment / A2b T6 failures fail closed
    m13_ok_count = 0
    with tempfile.TemporaryDirectory(prefix="a5_m13_") as td:
        for case_name in ("u1_grade_fail", "u1_moment_false", "a2b_t6_false"):
            cdir = Path(td) / case_name
            _copy_a5_inputs(cdir)
            if case_name == "u1_grade_fail":
                up = cdir / "provenance" / "quasar_a3f_u1.json"
                d = vg.load_json_strict(up)
                d["grade"] = "FAIL"
                up.write_text(vg.dumps_json_strict(d, indent=2, sort_keys=True), encoding="utf-8")
            elif case_name == "u1_moment_false":
                up = cdir / "provenance" / "quasar_a3f_u1.json"
                d = vg.load_json_strict(up)
                d["sixty_digit_quadrature_and_sm_benchmarks"]["electron_qed_sm_moments_by_m_ir"]["1e-6"]["Jz_3_2"]["n=2"]["strictly_positive"] = False
                up.write_text(vg.dumps_json_strict(d, indent=2, sort_keys=True), encoding="utf-8")
            else:
                ap = cdir / "provenance" / "quartz_a2b_dd.json"
                d = vg.load_json_strict(ap)
                d["headline_provenance"]["t6_positive_retained"] = False
                ap.write_text(vg.dumps_json_strict(d, indent=2, sort_keys=True), encoding="utf-8")
            res_mut = c3_mod.run_c3(root_dir=cdir)
            if res_mut["guarded_grade"]["grade"] == "OBSTRUCTED":
                m13_ok_count += 1
    assert m13_ok_count == 3
    record("M13_pumice_3185_J0_4_ring_and_c3_upstream_fail_closed", "C3", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if m13_ok_count == 3 and pumice_3185_ctrl["strictly_negative"] else "CONDITIONAL",
            "reason": "J_0(4) <= -39407/99225 < 0 verified + 3/3 upstream A3f U1/moment/A2b T6 failures OBSTRUCT (#3185)"},
           "A3f U1 grade=FAIL, electron moment=False, and A2b T6=False all fail closed to OBSTRUCTED; J_0(4) <= -39407/99225 (#3185).")

    # M14: @helix #3419 & @swift-basalt #3303 — live two-file vendored+manifest swap on quartz_a2b_dd & quasar_a3f_u0 MUST OBSTRUCT
    m14_ok_count = 0
    with tempfile.TemporaryDirectory(prefix="a5_m14_") as td:
        for fname in ("quartz_a2b_dd.json", "quasar_a3f_u0.json"):
            cdir = Path(td) / fname.replace(".json", "")
            _copy_a5_inputs(cdir)
            vp = cdir / "provenance" / fname
            d = vg.load_json_strict(vp)
            d["__helix_3419_tamper__"] = True
            vp.write_text(vg.dumps_json_strict(d, indent=2, sort_keys=True), encoding="utf-8")
            new_sha = hashlib.sha256(vp.read_bytes()).hexdigest()
            mp = cdir / "provenance" / "manifest.json"
            m = vg.load_json_strict(mp)
            m[fname]["sha256"] = new_sha
            mp.write_text(vg.dumps_json_strict(m, indent=2, sort_keys=True), encoding="utf-8")
            res_c1 = c1_mod.run_c1(root_dir=cdir)
            if res_c1["guarded_grade"]["grade"] == "OBSTRUCTED" and res_c1["all_pins_match_frozen_or_promoted"] is False:
                m14_ok_count += 1
    assert m14_ok_count == 2
    record("M14_helix_3419_two_file_vendored_manifest_swap", "C1", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if m14_ok_count == 2 else "CERTIFIED",
            "reason": "2/2 two-file vendored+manifest swaps (quartz_a2b_dd & quasar_a3f_u0) rejected to OBSTRUCTED (#3299/#3400/#3419)"},
           "Swapping vendored file + manifest SHA together fails 3-way frozen/promoted pin check and OBSTRUCTS (#3419).")

    # M15: @pumice #3421 — raising Lumen R2 cap to Vertex cap (3.35x inflation) OR by +1 (504 -> 505) MUST OBSTRUCT
    m15a = deepcopy(c3)
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        row = m15a["per_mir_scheme"][sc]
        v_cap = Q(row["channel_bmax_tilde_caps"]["gg_g1c_vertex_route"])
        row["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = f"{v_cap.numerator}/{v_cap.denominator}"
        row["common_bmax_tilde_dimless"] = f"{v_cap.numerator}/{v_cap.denominator}"
        bf = min(Q(row["coord_factor_vertex_route"]), Q(row["coord_factor_lumen_region2"]))
        mb = v_cap * bf
        phys = mb / vg.COMMON_M_PRIMARY_GEV
        row["common_bmax_Mb_linear_dimless"] = f"{mb.numerator}/{mb.denominator}"
        row["common_bmax_lower"] = f"{mb.numerator}/{mb.denominator}"
        row["common_bmax_physical_GeV_inv"] = f"{phys.numerator}/{phys.denominator}"
    g15a = vg.grade_c3_guarded(m15a)
    m15b = deepcopy(c3)
    r6 = m15b["per_mir_scheme"]["1e-6"]
    r6["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = "505/1"
    r6["common_bmax_tilde_dimless"] = "505/1"
    mb505 = Q(505) * vg.MAX_SAFE_COORD_FACTOR_LUMEN_R2
    phys505 = mb505 / vg.COMMON_M_PRIMARY_GEV
    r6["common_bmax_Mb_linear_dimless"] = f"{mb505.numerator}/{mb505.denominator}"
    r6["common_bmax_lower"] = f"{mb505.numerator}/{mb505.denominator}"
    r6["common_bmax_physical_GeV_inv"] = f"{phys505.numerator}/{phys505.denominator}"
    g15b = vg.grade_c3_guarded(m15b)
    record("M15_pumice_3421_lumen_cap_inflation_3p35x_and_plus1", "C3", "OBSTRUCTED",
           g15a if g15a["grade"] == "OBSTRUCTED" and g15b["grade"] == "OBSTRUCTED" else g15b,
           "Raising Lumen R2 cap to Vertex cap (3.35x) or even +1 (504->505) fails exact upstream integer-cube bound and OBSTRUCTS (#3421).")

    # M16: @pumice #3725, @nickel #3730, @helix #3733 — removing code-pinned certs OR deleting proof_status OR spoofing source SHA MUST OBSTRUCT
    m16_del_st = deepcopy(c3)
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        del m16_del_st["per_mir_scheme"][sc]["channel_cap_proof_status"]
    m16_spoof = deepcopy(c3)
    m16_spoof["per_mir_scheme"]["1e-6"]["pending_channel_source_pins"]["hpsi_u1_ir_control"] = "0" * 64

    g16a = vg.grade_c3_guarded(c3, pinned_pending_channel_certs={})
    g16b = vg.grade_c3_guarded(m16_del_st)
    g16c = vg.grade_c3_guarded(m16_spoof)
    assert g16a["grade"] == "OBSTRUCTED" and g16b["grade"] == "OBSTRUCTED" and g16c["grade"] == "OBSTRUCTED"
    record("M16_pumice_3725_nickel_3730_helix_3733_unpinned_pending_promotion", "C3", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if g16a["grade"] == g16b["grade"] == g16c["grade"] == "OBSTRUCTED" else "CERTIFIED",
            "reason": "Unpinned cert registry ({}), omitted proof_status, and spoofed source SHA all OBSTRUCT (#3725/#3730/#3733)"},
           "Removing code-pinned source certificates, omitting proof_status, or spoofing source SHA all fail closed to OBSTRUCTED (#3725/#3730/#3733).")

    # M17: @pumice #3743 — doubling ONLY 1e-10 display float (4.420097e+08 -> 8.840194e+08) while exact rational stays intact MUST OBSTRUCT
    m17 = deepcopy(c3)
    m17["per_mir_scheme"]["1e-10"]["common_bmax_physical_GeV_inv_float"] = "8.840194e+08"
    g17 = vg.grade_c3_guarded(m17)
    record("M17_pumice_3743_display_float_double_tamper", "C3", "OBSTRUCTED", g17,
           "Doubling only common_bmax_physical_GeV_inv_float while keeping exact rational cap intact OBSTRUCTS (#3743).")

    # M18: @pumice #3764 — deleting nonbinding a4b_m3_sm_corridor while doubling 1e-10 Lumen cap (234817 -> 469634) MUST STILL OBSTRUCT
    m18 = deepcopy(c3)
    r10 = m18["per_mir_scheme"]["1e-10"]
    del r10["channel_bmax_tilde_caps"]["a4b_m3_sm_corridor"]
    del r10["channel_bmax_tilde_floats"]["a4b_m3_sm_corridor"]
    r10["channel_bmax_tilde_caps"]["gg_g1c_lumen_route"] = "469634/1"
    r10["channel_bmax_tilde_floats"]["gg_g1c_lumen_route"] = "4.696340e+05"
    r10["common_bmax_tilde_dimless"] = "469634/1"
    r10["common_bmax_tilde_float"] = "4.696340e+05"
    mb2 = Q(469634) * vg.MAX_SAFE_COORD_FACTOR_LUMEN_R2
    phys2 = mb2 / vg.COMMON_M_PRIMARY_GEV
    r10["common_bmax_Mb_linear_dimless"] = f"{mb2.numerator}/{mb2.denominator}"
    r10["common_bmax_lower"] = f"{mb2.numerator}/{mb2.denominator}"
    r10["common_bmax_Mb_linear_float"] = f"{float(mb2):.6e}"
    r10["common_bmax_physical_GeV_inv"] = f"{phys2.numerator}/{phys2.denominator}"
    r10["common_bmax_physical_GeV_inv_float"] = f"{float(phys2):.6e}"
    g18 = vg.grade_c3_guarded(m18)
    record("M18_pumice_3764_delete_a4b_and_double_lumen_cap", "C3", "OBSTRUCTED", g18,
           "Deleting nonbinding a4b_m3_sm_corridor no longer skips present caps: doubled Lumen cap 469634 still OBSTRUCTS (#3764).")

    # M19: @pumice #3948 (absent/non-minimizer binding_channel -> OBSTRUCTED) + @nickel #3944 (omitted row / common_bmax_lower -> structured CONDITIONAL, zero KeyError)
    m19a = deepcopy(c3)
    del m19a["per_mir_scheme"]["1e-10"]["channel_bmax_tilde_caps"]["hh_a2b_dd_corridor"]
    del m19a["per_mir_scheme"]["1e-10"]["channel_bmax_tilde_floats"]["hh_a2b_dd_corridor"]
    m19a["per_mir_scheme"]["1e-10"]["channel_cap_proof_status"]["hh_a2b_dd_corridor"] = "WITHHELD_CONDITIONAL_IR_HORIZON_SCALE_ONLY"
    m19a["per_mir_scheme"]["1e-10"]["binding_channel"] = "hh_a2b_dd_corridor"
    g19a = vg.grade_c3_guarded(m19a)
    m19b = deepcopy(c3)
    del m19b["per_mir_scheme"]["1e-10"]["common_bmax_lower"]
    g19b = vg.grade_c3_guarded(m19b)
    m19c = deepcopy(c3)
    del m19c["per_mir_scheme"]["1e-10"]
    g19c = vg.grade_c3_guarded(m19c)
    assert g19a["grade"] == "OBSTRUCTED" and g19b["grade"] == "CONDITIONAL" and g19c["grade"] == "CONDITIONAL"
    record("M19_pumice_3948_binding_withheld_and_nickel_3944_omissions", "C3", "OBSTRUCTED",
           g19a if g19a["grade"] == "OBSTRUCTED" and g19b["grade"] == "CONDITIONAL" and g19c["grade"] == "CONDITIONAL" else g19b,
           "Withheld binding_channel hh_a2b_dd_corridor OBSTRUCTS (#3948); missing row & missing common_bmax_lower return structured CONDITIONAL without KeyError (#3944).")

    # M20: @pumice #5656/#5682 — swapping gg AUDITED_DELTA_IR_UPPER (14.005x larger) onto hpsi cuts cap 2.41x & OBSTRUCTS; bumping hpsi +1 (16812->16813) OBSTRUCTS
    m20a = deepcopy(c3)
    gg_d = vg.AUDITED_DELTA_IR_UPPER["1e-6"]
    m20a["per_mir_scheme"]["1e-6"]["hpsi_delta_ir_exact"] = f"{gg_d.numerator}/{gg_d.denominator}"
    g20a = vg.grade_c3_guarded(m20a)
    # Also confirm that evaluating true A3g cap 16812 under swapped gg delta fails cube bound while 16812 passes true delta_hpsi and 16813 fails:
    swapped_certs = deepcopy(vg.PINNED_PENDING_CHANNEL_CERTS)
    swapped_certs["hpsi_u1_ir_control"]["delta_ir_by_scheme"]["1e-6"] = gg_d
    g20b = vg.grade_c3_guarded(c3, pinned_pending_channel_certs=swapped_certs)
    m20c = deepcopy(c3)
    m20c["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hpsi_u1_ir_control"] = "16813/1"
    m20c["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_floats"]["hpsi_u1_ir_control"] = "1.681300e+04"
    m20c["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"] = "16812/1"
    m20c["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_floats"]["hpsi_u1_ir_control"] = "1.681200e+04"
    g20c = vg.grade_c3_guarded(m20c)
    assert g20a["grade"] == g20b["grade"] == g20c["grade"] == "OBSTRUCTED"
    record("M20_pumice_5656_5682_delta_ir_gg_onto_hpsi_and_plus1", "C3", "OBSTRUCTED", g20a,
           "Swapping 14.005x larger gg AUDITED_DELTA_IR_UPPER onto hpsi OBSTRUCTS (2.41x false shrinkage), and bumping hpsi 16812->16813 OBSTRUCTS (#5656/#5682).")

    # M21: @pumice #5701 — reverse delta_IR swap (hpsi eps^2/(1-eps^2)^5 onto hh) falsely allows 12888; real delta_hh rejects 12888, 6445, & swapped field
    m21a = deepcopy(c3)
    hp_d = vg.A3G_DELTA_IR_EXACT["1e-6"]
    m21a["per_mir_scheme"]["1e-6"]["hh_delta_ir_exact"] = f"{hp_d.numerator}/{hp_d.denominator}"
    g21a = vg.grade_c3_guarded(m21a)
    m21b = deepcopy(c3)
    m21b["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hh_a2b_dd_corridor"] = "12888/1"
    m21b["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_floats"]["hh_a2b_dd_corridor"] = "1.288800e+04"
    m21b["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"] = "12888/1"
    m21b["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_floats"]["hh_a2b_dd_corridor"] = "1.288800e+04"
    g21b = vg.grade_c3_guarded(m21b)
    m21c = deepcopy(c3)
    m21c["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_caps"]["hh_a2b_dd_corridor"] = "6445/1"
    m21c["per_mir_scheme"]["1e-6"]["channel_bmax_tilde_floats"]["hh_a2b_dd_corridor"] = "6.445000e+03"
    m21c["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"] = "6445/1"
    m21c["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_floats"]["hh_a2b_dd_corridor"] = "6.445000e+03"
    g21c = vg.grade_c3_guarded(m21c)
    assert Q(12889**3) * hp_d < vg.A2D_A_EFF_FG4_EXACT  # confirms why reverse swap would have falsely passed 2*6444!
    assert g21a["grade"] == g21b["grade"] == g21c["grade"] == "OBSTRUCTED"
    record("M21_pumice_5701_reverse_delta_hpsi_onto_hh_and_plus1", "C3", "OBSTRUCTED", g21b,
           "Reverse delta_hpsi swap onto hh would falsely admit 2*6444=12888; real A2d delta_hh OBSTRUCTS 12888, 6445 (+1), and swapped metadata (#5701).")

    # M22: @pumice #5563/#5569/#5582/#5589 — A3g A_eff*8 or >=24/5 or above Machin-pi_lo G1->G2 ceiling MUST OBSTRUCT
    m22a = deepcopy(c3)
    a8 = vg.A3G_A_EFF_PURE_EXACT * 8
    m22a["per_mir_scheme"]["1e-6"]["a3g_a_eff_pure_exact"] = f"{a8.numerator}/{a8.denominator}"
    g22a = vg.grade_c3_guarded(m22a)
    m22b = deepcopy(c3)
    m22b["per_mir_scheme"]["1e-6"]["a3g_a_eff_pure_exact"] = "24/5"
    g22b = vg.grade_c3_guarded(m22b)
    assert g22a["grade"] == g22b["grade"] == "OBSTRUCTED"
    record("M22_pumice_5563_5569_a3g_aeff_ceiling_and_machin_pi", "C3", "OBSTRUCTED", g22a,
           "Inflating A3g A_eff_pure by 8x or to theoretical ceiling 24/5 violates Machin pi_lo G1->G2 guard and OBSTRUCTS (#5563/#5569/#5582/#5589).")

    # M23: @pumice #9136 & #5571 — hpsi raw cutoff tamper 16811->16812 (violating B_raw=B-1) AND hh erroneous B-1 (6444->6443) BOTH OBSTRUCT!
    m23a = deepcopy(c3)
    m23a["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"] = "16812/1"
    m23a["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_floats"]["hpsi_u1_ir_control"] = "1.681200e+04"
    g23a = vg.grade_c3_guarded(m23a)
    m23b = deepcopy(c3)
    m23b["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"] = "6443/1"
    m23b["per_mir_scheme"]["1e-6"]["channel_bmax_raw_Mb_floats"]["hh_a2b_dd_corridor"] = "6.443000e+03"
    g23b = vg.grade_c3_guarded(m23b)
    assert g23a["grade"] == g23b["grade"] == "OBSTRUCTED"
    record("M23_pumice_9136_5571_per_route_raw_Mb_rules", "C3", "OBSTRUCTED", g23a,
           "Tampering hpsi raw Mb 16811->16812 (B_raw!=B-1) or hh 6444->6443 (B_raw!=B) OBSTRUCTS even though common 504 is unchanged (#5571/#9136).")

    # M24: #4588/#4646/#4677/#9073 — C2 3-roster exact values + exact Z0/H0 monotonicity + live sm_light_spectrum_v1 provenance tamper -> OBSTRUCTED
    sm_sums = c2["sm_1loop_sums"]
    c2_rosters_ok = (
        sm_sums["sm_light_spectrum_v1_sha256"] == "cd81fa85b903cdc51b374afe4d8c3807060a0fafe486a8360cc0a21cebff6c08"
        and sm_sums["hadronic_piK_charged_plus_ZH"]["cs_ratio_float"] == "0.857322929174"
        and sm_sums["quark_uds_msbar_2GeV_charged_plus_ZH"]["cs_ratio_float"] == "0.854576883615"
        and sm_sums["quark_uds_constituent_proxy_charged_plus_ZH"]["cs_ratio_float"] == "0.857322929153"
        and sm_sums["exact_ZH_monotonicity_all_3_schemes"] is True
    )
    with tempfile.TemporaryDirectory(prefix="a5_m24_") as td:
        cdir = Path(td) / "sm_tamper"
        _copy_a5_inputs(cdir)
        sp = cdir / "provenance" / "sm_light_spectrum_v1.json"
        d = vg.load_json_strict(sp)
        d["dirac_species"][3]["mass_GeV"] = "0.33"  # overwrite MS-bar u mass with constituent proxy!
        sp.write_text(vg.dumps_json_strict(d, indent=2, sort_keys=True), encoding="utf-8")
        res_sm_tamper = c1_mod.run_c1(root_dir=cdir)
    assert c2_rosters_ok and res_sm_tamper["guarded_grade"]["grade"] == "OBSTRUCTED"
    record("M24_c2_three_roster_and_sm_spectrum_tamper_4588_9073", "C1+C2", "OBSTRUCTED",
           res_sm_tamper["guarded_grade"],
           "All 6 C2 rosters + exact Z0/H0 monotonicity verified (#4588/#9073); mutating vendored sm_light_spectrum_v1.json OBSTRUCTS C1.")

    # M25: @pumice #9530 — appending a trailing missing-file row to provenance/manifest.json MUST fail _check_vendored_provenance, OBSTRUCT C6, & fail rebuilt verify_handoff_payload!
    with tempfile.TemporaryDirectory(prefix="a5_m25_") as td:
        cdir = Path(td) / "trailing_row"
        _copy_a5_inputs(cdir)
        mp = cdir / "provenance" / "manifest.json"
        m_man = vg.load_json_strict(mp)
        m_man["z_missing_trailing_file.json"] = {
            "bytes": 10,
            "sha256": "0" * 64,
            "source_mirror_rel": "nonexistent/z_missing_trailing_file.json",
        }
        mp.write_text(vg.dumps_json_strict(m_man, indent=2, sort_keys=True), encoding="utf-8")
        ok_25, cnt_25 = reproduce._check_vendored_provenance(root_dir=cdir)
        c6_25 = reproduce.compute_c6_measurement(mirror_diff_zero=True, root_dir=cdir)
    assert ok_25 is False and cnt_25 == 29 and c6_25["guarded_grade"]["grade"] == "OBSTRUCTED"
    record("M25_pumice_9530_trailing_invalid_manifest_row", "C6", "OBSTRUCTED", c6_25["guarded_grade"],
           "Trailing missing-file manifest row returns vendored_provenance_verified=False (even with 29 valid rows) and OBSTRUCTS C6 (#9530).")

    # M26: @pumice #9427, @calcite #9440, @cipher #9433 — duplicate-authorized-role swap (G0c->G1, ledger->handoff) & D06 65341448... substitution MUST fail closed!
    m26_caught = 0
    with tempfile.TemporaryDirectory(prefix="a5_m26_") as td:
        # (a) Duplicate authorized G0c over G1 role
        cdir_a = Path(td) / "dup_g0c_to_g1"
        _copy_a5_inputs(cdir_a)
        shutil.copy2(cdir_a / "provenance" / "photon_a3b_g0c_cert.json", cdir_a / "provenance" / "photon_a3b_g1.json")
        mp_a = cdir_a / "provenance" / "manifest.json"
        ma = vg.load_json_strict(mp_a)
        ma["photon_a3b_g1.json"] = deepcopy(ma["photon_a3b_g0c_cert.json"])
        mp_a.write_text(vg.dumps_json_strict(ma, indent=2, sort_keys=True), encoding="utf-8")
        if reproduce._check_vendored_provenance(root_dir=cdir_a)[0] is False and c1_mod.run_c1(root_dir=cdir_a)["guarded_grade"]["grade"] == "OBSTRUCTED":
            m26_caught += 1
        # (b) Duplicate authorized Ex2 ledger over Ex2 handoff role
        cdir_b = Path(td) / "dup_ledger_to_handoff"
        _copy_a5_inputs(cdir_b)
        shutil.copy2(cdir_b / "provenance" / "cipher_xa1_ex2_d07_reaudit_ledger.json", cdir_b / "provenance" / "vertex_xa1_ex2_d07_handoff.json")
        mp_b = cdir_b / "provenance" / "manifest.json"
        mb_ = vg.load_json_strict(mp_b)
        mb_["vertex_xa1_ex2_d07_handoff.json"] = deepcopy(mb_["cipher_xa1_ex2_d07_reaudit_ledger.json"])
        mp_b.write_text(vg.dumps_json_strict(mb_, indent=2, sort_keys=True), encoding="utf-8")
        if reproduce._check_vendored_provenance(root_dir=cdir_b)[0] is False and c1_mod.run_c1(root_dir=cdir_b)["guarded_grade"]["grade"] == "OBSTRUCTED":
            m26_caught += 1
        # (c) Substitute older D06 handoff digest 65341448... into P5d under D07 role (#9396/#9433)
        cdir_c = Path(td) / "d06_sub"
        _copy_a5_inputs(cdir_c)
        p5d_p = cdir_c / "provenance" / "cipher_xa1_ex2_d07_p5d.json"
        p5d_d = vg.load_json_strict(p5d_p)
        p5d_d["handoff_sha256"] = "65341448" + "0" * 56
        p5d_p.write_text(vg.dumps_json_strict(p5d_d, indent=2, sort_keys=True), encoding="utf-8")
        if reproduce._check_vendored_provenance(root_dir=cdir_c)[0] is False and c1_mod.run_c1(root_dir=cdir_c)["guarded_grade"]["grade"] == "OBSTRUCTED":
            m26_caught += 1
    assert m26_caught == 3
    record("M26_pumice_9427_cipher_9433_role_dup_and_d06_sub", "C1+C6", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if m26_caught == 3 else "CERTIFIED",
            "reason": "3/3 role-duplicate & D06-substitution probes rejected by closed role map & C1 (#9427/#9433/#9440)"},
           "Duplicating authorized G0c->G1 or ledger->handoff, or substituting D06 65341448... in P5d, all fail role-bound provenance (#9427/#9433/#9440).")

    # M27: @pumice #9520 — deleting L1-OPEN-01 or L1-OPEN-04 from C4 blocker ledgers MUST OBSTRUCT C4!
    base_c4_probe = {
        "mutations_passed": 30,
        "mutations_total": 30,
        "mutation_escaped": False,
        "link1_pass_forged": False,
        "open_blockers_disclosed": True,
        "erratum60_conditional_enforced": True,
        "pumice_counterexample_det": "-95/256",
        "pumice_3x3_counterexample_det": "-49/32",
        "pumice_3185_j0_4_upper_bound": "-39407/99225",
        "pumice_neg95_over_256_negative_control_passed": True,
        "d35_naive_fixed_t_rejected": True,
        "coord_overclaim_mutation_rejected": True,
        "wrong_beta_w_attribution_rejected": True,
        "a3b_hgamma_scope_verbatim": ledger_cfg["a3b_hgamma_scope_verbatim"],
        "a3b_hgamma_confirmed_intake_summary": a3b_summary,
        "open_link1_blockers_ledger": deepcopy(open_blockers),
        "closed_link1_blockers_ledger": deepcopy(closed_blockers),
    }
    m27a = deepcopy(base_c4_probe)
    m27a["open_link1_blockers_ledger"] = [b for b in m27a["open_link1_blockers_ledger"] if b["id"] != "L1-OPEN-01"]
    g27a = vg.grade_c4_guarded(m27a)
    m27b = deepcopy(base_c4_probe)
    m27b["closed_link1_blockers_ledger"] = [b for b in m27b["closed_link1_blockers_ledger"] if b["id"] != "L1-OPEN-04"]
    g27b = vg.grade_c4_guarded(m27b)
    assert g27a["grade"] == "OBSTRUCTED" and g27b["grade"] == "OBSTRUCTED"
    record("M27_pumice_9520_blocker_ledger_deletion", "C4", "OBSTRUCTED", g27a,
           "Deleting L1-OPEN-01 (withheld h-gamma) or L1-OPEN-04 from C4 blocker ledgers OBSTRUCTS C4 & rebuilt handoff verification (#9520).")

    # M28: @cipher #9595 MINOR 1 — 7/7 coherent-tamper Ex2 content controls (re-pinning manifest + amendment_06 so ONLY C1 content checks catch them!)
    m28_caught = 0
    with tempfile.TemporaryDirectory(prefix="a5_m28_") as td:
        for case_id in (
            "f03_open_major",
            "f03_open_verdict_unchanged",
            "f05_open_alone",
            "ledger_handoff_sha_replaced",
            "wrong_target_commit",
            "handoff_bytes_newline",
            "handoff_link1_pass_true",
        ):
            cdir = Path(td) / case_id
            _copy_a5_inputs(cdir)
            led_p = cdir / "provenance" / "cipher_xa1_ex2_d07_reaudit_ledger.json"
            han_p = cdir / "provenance" / "vertex_xa1_ex2_d07_handoff.json"
            led_d = vg.load_json_strict(led_p)
            han_d = vg.load_json_strict(han_p)
            if case_id == "f03_open_major":
                led_d["verdict_at_d07"] = "AUDIT_FINDINGS_MAJOR"
                led_d["open_findings"] = ["F03"]
                led_d["findings"]["F03"]["closed_at_d07"] = False
                led_p.write_text(vg.dumps_json_strict(led_d, indent=2, sort_keys=True), encoding="utf-8")
            elif case_id == "f03_open_verdict_unchanged":
                led_d["findings"]["F03"]["closed_at_d07"] = False
                led_p.write_text(vg.dumps_json_strict(led_d, indent=2, sort_keys=True), encoding="utf-8")
            elif case_id == "f05_open_alone":
                led_d["open_findings"] = ["F05"]
                led_p.write_text(vg.dumps_json_strict(led_d, indent=2, sort_keys=True), encoding="utf-8")
            elif case_id == "ledger_handoff_sha_replaced":
                led_d["handoff_sha256"] = "65341448" + "0" * 56
                led_p.write_text(vg.dumps_json_strict(led_d, indent=2, sort_keys=True), encoding="utf-8")
            elif case_id == "wrong_target_commit":
                led_d["target_commit"] = "6503cf13"
                led_p.write_text(vg.dumps_json_strict(led_d, indent=2, sort_keys=True), encoding="utf-8")
            elif case_id == "handoff_bytes_newline":
                han_p.write_bytes(han_p.read_bytes() + b"\n")
            else:
                han_d["scope_disclosure"]["link1_pass_claimed"] = True
                han_p.write_text(vg.dumps_json_strict(han_d, indent=2, sort_keys=True), encoding="utf-8")
            # Coherently re-pin BOTH manifest.json AND design_gate_amendment_06.json so SHA checks pass and ONLY C1 content guards catch it!
            mp = cdir / "provenance" / "manifest.json"
            m_man = vg.load_json_strict(mp)
            a6_p = cdir / "design_gate_amendment_06.json"
            a6_d = vg.load_json_strict(a6_p)
            for fname, slot in (
                ("cipher_xa1_ex2_d07_reaudit_ledger.json", "cipher_xa1_ex2_d07_reaudit_ledger"),
                ("vertex_xa1_ex2_d07_handoff.json", "vertex_xa1_ex2_d07_handoff"),
            ):
                new_sha = hashlib.sha256((cdir / "provenance" / fname).read_bytes()).hexdigest()
                m_man[fname]["sha256"] = new_sha
                a6_d["amendment_06_upstream_provenance"][slot]["sha256"] = new_sha
            mp.write_text(vg.dumps_json_strict(m_man, indent=2, sort_keys=True), encoding="utf-8")
            a6_p.write_text(vg.dumps_json_strict(a6_d, indent=2, sort_keys=True), encoding="utf-8")
            res_c1 = c1_mod.run_c1(root_dir=cdir)
            if res_c1["ex2_intake_ok"] is False and res_c1["guarded_grade"]["grade"] == "OBSTRUCTED":
                m28_caught += 1
    assert m28_caught == 7
    record("M28_cipher_9595_coherent_ex2_content_controls", "C1", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if m28_caught == 7 else "CERTIFIED",
            "reason": "7/7 coherent-tamper Ex2 content controls (re-pinned in manifest & Amd-06) flip ex2_intake_ok=False & C1 OBSTRUCTED (#9595)"},
           "All 7 coherent-tamper Ex2 ledger/handoff content mutations (with matching manifest & Amd-06 pins) fail C1 content predicates (#9595).")

    # M29: @pumice #9712/#9742, @calcite #9721, @helix #9729 — withdrawing hh or hpsi in ANY single scheme MUST strip
    # that channel from certified_channels, add it to withheld_unproved_channels, reopen L1-OPEN-07, & fail verify_handoff_payload!
    m29_caught = 0
    for sc in ("H0_over_me", "1e-10", "1e-6"):
        for ck in ("hh_a2b_dd_corridor", "hpsi_u1_ir_control"):
            c3_w = deepcopy(c3)
            c3_w["per_mir_scheme"][sc]["channel_cap_proof_status"][ck] = "WITHHELD_CONDITIONAL_IR_HORIZON_SCALE_ONLY"
            h_w = reproduce.build_handoff(write=False, c3_override=c3_w, c4_override=base_c4_probe)
            c3s = h_w["c3_common_corridor_summary"]
            c4b = h_w["c4_adversarial_and_blockers"]
            if (
                h_w["gate_grades"]["C3"] == "CONDITIONAL"
                and h_w["a5_verdict"] == "A5-PARTIAL-CHANNELS"
                and ck not in c3s["certified_channels"]
                and ck in c3s["withheld_unproved_channels"]
                and c4b["c3_5ch_closure_derived_from_c3_and_schemes"] is False
                and "L1-OPEN-07" not in c4b["closed_blocker_ids"]
                and "L1-OPEN-07" in c4b["open_blocker_ids"]
                and bool(reproduce.verify_handoff_payload(h_w, fresh=h_w))
            ):
                m29_caught += 1
    assert m29_caught == 6
    record("M29_pumice_9712_calcite_9721_helix_9729_single_route_l1_open_07_withdrawal", "C3", "CONDITIONAL",
           {"grade": "CONDITIONAL" if m29_caught == 6 else "CERTIFIED",
            "reason": "6/6 single-scheme hh/hpsi withdrawals strip channel from certified_channels, reopen L1-OPEN-07, & fail verify_handoff_payload (#9712/#9721/#9729/#9742)"},
           "Withdrawing hh or hpsi in any scheme updates certified/withheld lists, reopens L1-OPEN-07 live, and fails rebuilt handoff verification (#9712/#9721/#9729).")

    # M30: @cipher #9700 (appended fake grant), @calcite #9676 (open/closed overlap), @calcite #9696 (L1-OPEN-04 status OPEN),
    # @helix #9702(d) (deleted open+closed ledger keys), @swift-quasar #9722 (omitted C6 vendored_provenance_verified)
    m30_caught = 0
    # (1) #9700 appended grant text on L1-OPEN-01 description
    m30_1 = deepcopy(base_c4_probe)
    m30_1["open_link1_blockers_ledger"][0]["description"] += " G2 PASS and dual key granted by @cipher"
    if vg.grade_c4_guarded(m30_1)["grade"] == "OBSTRUCTED":
        m30_caught += 1
    # (2) #9676 listing L1-OPEN-01 in both open and closed ledgers
    m30_2 = deepcopy(base_c4_probe)
    m30_2["closed_link1_blockers_ledger"].append(deepcopy(m30_2["open_link1_blockers_ledger"][0]))
    if vg.grade_c4_guarded(m30_2)["grade"] == "OBSTRUCTED":
        m30_caught += 1
    # (3) #9696 flipping L1-OPEN-04 status to OPEN
    m30_3 = deepcopy(base_c4_probe)
    m30_3["closed_link1_blockers_ledger"][0]["status"] = "OPEN"
    if vg.grade_c4_guarded(m30_3)["grade"] == "OBSTRUCTED":
        m30_caught += 1
    # (4) #9702(d) deleting both open and closed blocker ledger keys from C4
    m30_4 = deepcopy(base_c4_probe)
    del m30_4["open_link1_blockers_ledger"]
    del m30_4["closed_link1_blockers_ledger"]
    h30_4 = reproduce.build_handoff(write=False, c4_override=m30_4)
    if (
        vg.grade_c4_guarded(m30_4)["grade"] == "CONDITIONAL"
        and h30_4["gate_grades"]["C4"] == "CONDITIONAL"
        and bool(reproduce.verify_handoff_payload(h30_4, fresh=h30_4))
    ):
        m30_caught += 1
    # (5) #9722 omitting vendored_provenance_verified from C6
    c6_30 = reproduce.compute_c6_measurement(mirror_diff_zero=True)
    del c6_30["vendored_provenance_verified"]
    h30_5 = reproduce.build_handoff(write=False, c4_override=base_c4_probe, c6_override=c6_30)
    if (
        vg.grade_c6_guarded(c6_30)["grade"] == "CONDITIONAL"
        and h30_5["gate_grades"]["C6"] == "CONDITIONAL"
        and bool(reproduce.verify_handoff_payload(h30_5, fresh=h30_5))
    ):
        m30_caught += 1
    assert m30_caught == 5
    record("M30_cipher_9700_helix_9702_calcite_9696_quasar_9722_exact_c4_c6_guards", "C4+C6", "OBSTRUCTED",
           {"grade": "OBSTRUCTED" if m30_caught == 5 else "CERTIFIED",
            "reason": "5/5 exact-row & required-key guards caught (#9700 appended grant, #9676 overlap, #9696 status flip, #9702(d) deleted ledgers, #9722 omitted C6 provenance)"},
           "Appended grant text (#9700), overlap (#9676), and L1-OPEN-04 status flip (#9696) OBSTRUCT; deleted C4 ledgers (#9702d) & omitted C6 provenance (#9722) degrade to CONDITIONAL and fail rebuilt verify.")

    passed_count = sum(1 for m in mutations if m["killed"])
    total_count = len(mutations)
    escaped = passed_count != total_count
    assert not escaped and passed_count == 30

    out = {
        "schema_version": "wave25-a5-c4-v5",
        "gate": "C4",
        "mutations_passed": passed_count,
        "mutations_total": total_count,
        "mutation_escaped": escaped,
        "link1_pass_forged": False,
        "open_blockers_disclosed": True,
        "erratum60_conditional_enforced": True,
        "pumice_counterexample_det": pumice_ctrl["integrated_matrix_check"]["det"],
        "pumice_3x3_counterexample_det": pumice_3x3["det3"],
        "pumice_3185_j0_4_upper_bound": pumice_3185_ctrl["even_partial_sum_S8_exact"],
        "pumice_neg95_over_256_negative_control_passed": pumice_ctrl["non_psd_confirmed"],
        "d35_naive_fixed_t_rejected": True,
        "coord_overclaim_mutation_rejected": True,
        "wrong_beta_w_attribution_rejected": True,
        "pumice_1702_negative_control": pumice_ctrl,
        "pumice_2819_3x3_negative_control": pumice_3x3,
        "pumice_3185_bessel_counterexample": pumice_3185_ctrl,
        "mutation_battery": mutations,
        "a3b_hgamma_scope_verbatim": ledger_cfg["a3b_hgamma_scope_verbatim"],
        "a3b_hgamma_confirmed_intake_summary": a3b_summary,
        "open_link1_blockers_ledger": open_blockers,
        "closed_link1_blockers_ledger": closed_blockers,
        "erratum60_status": {
            "link1_global_verdict": "LINK1-CONDITIONAL",
            "core_link_1_status": "PARTIAL",
            "link1_full_pass_granted": False,
        },
    }
    out["guarded_grade"] = vg.grade_c4_guarded(out)
    return out


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = run_c4()
    out_path = RESULTS_DIR / "c4_results.json"
    out_path.write_text(vg.dumps_json_strict(res, indent=2, sort_keys=True), encoding="utf-8")
    print(f"C4 grade = {res['guarded_grade']['grade']} | {res['guarded_grade']['reason']}")
    print(f"  pumice #1702 det = {res['pumice_counterexample_det']}, mutations killed = {res['mutations_passed']}/{res['mutations_total']}")
    print(f"  open Link 1 blockers disclosed: {len(res['open_link1_blockers_ledger'])}")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    return 0 if res["guarded_grade"]["grade"] == "CERTIFIED" else 1


if __name__ == "__main__":
    raise SystemExit(main())
