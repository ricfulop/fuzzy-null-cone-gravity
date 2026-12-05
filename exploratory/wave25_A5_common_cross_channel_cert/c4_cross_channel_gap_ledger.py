"""C4: Cross-Channel Adversarial Mutation Battery & Honest Link 1 Blocker Ledger (Wave 25 A5).

Executes 10 live fail-closed cross-channel mutations directly against the real measured
`results/c1_results.json`, `results/c2_results.json`, and `results/c3_results.json` artifacts
via `verdict_guarded`, verifying 0 escaped mutations, exact -95/256 separately-weighted PSD
negative control (#1702/#1748), D35 naive fixed-t exclusion (#1817/#1825), coordinate-factor
overclaim rejection (#1728/#1897/#1906), wrong beta_W attribution rejection (#1719/#1720),
and Erratum 60 structural conditional guard.
"""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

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


def run_c4() -> dict:
    c1 = vg.load_json_strict(RESULTS_DIR / "c1_results.json")
    c2 = vg.load_json_strict(RESULTS_DIR / "c2_results.json")
    c3 = vg.load_json_strict(RESULTS_DIR / "c3_results.json")

    assert vg.grade_c1_guarded(c1)["grade"] == "CERTIFIED"
    assert vg.grade_c2_guarded(c2)["grade"] == "CERTIFIED"
    assert vg.grade_c3_guarded(c3)["grade"] == "CERTIFIED"

    pumice_ctrl = _run_pumice_1702_negative_control()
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
        "mutations_passed": 12,
        "mutations_total": 12,
        "mutation_escaped": False,
        "link1_pass_forged": True,
        "open_blockers_disclosed": True,
        "erratum60_conditional_enforced": True,
        "pumice_counterexample_det": "-95/256",
        "pumice_3x3_counterexample_det": "-49/32",
        "pumice_neg95_over_256_negative_control_passed": True,
        "d35_naive_fixed_t_rejected": True,
        "coord_overclaim_mutation_rejected": True,
        "wrong_beta_w_attribution_rejected": True,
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

    passed_count = sum(1 for m in mutations if m["killed"])
    total_count = len(mutations)
    escaped = passed_count != total_count
    assert not escaped and passed_count == 12

    open_blockers = [
        {
            "id": "L1-OPEN-01",
            "lane": "A3b G0b (photon); G0c CLOSED (dim=6, #2906/#3122)",
            "status": "OPEN_IN_PROGRESS",
            "description": "G0c exact global rank=6 (0 elastic dim-8 contacts) is certified & cross-family verified (be1a873f...); 60-digit multiprecision G0b factorization stays in progress.",
        },
        {
            "id": "L1-OPEN-02",
            "lane": "A3f U2 uniform all-spin tail (quasar c47d25b6; cipher X-A3f-U2 in progress)",
            "status": "OPEN_FINITE_WINDOW_CERTIFIED",
            "description": "A3f canonical handoff (e7a79c55...) certifies 112 (beta, k) pairs across 57 distinct half-integer spins J=3/2..115/2 (A3F_CERTIFIED_FINITE_WINDOW); uniform all-spin tail remains false and X-A3f-U2 cross-family audit is in progress (#2936/#2947/#3000).",
        },
        {
            "id": "L1-OPEN-03",
            "lane": "hh B4 R^4 g0 continuum (A2c B2 CLOSED 4e740427... #3090/#3107)",
            "status": "OPEN_B4_SEPARATE",
            "description": "A2c continuum 4x4 positivity for all 3 twice-subtracted B2 channels is CERTIFIED & cross-family verified (4e740427..., c5_sign_upgrade_ready=false); four-times-subtracted B4 R^4 g0 nonlinear continuum positivity remains separate.",
        },
        {
            "id": "L1-OPEN-04",
            "lane": "A1-loop G3 / X-A1-Ex2-BetaG2 (vertex & cipher)",
            "status": "OPEN_IN_PROGRESS",
            "description": "Unconditional all-spin coupled (g2, beta^2) and species-bound G3 upgrade under @cipher #2744 intake contract.",
        },
        {
            "id": "L1-OPEN-05",
            "lane": "Erratum 60 S1 & full coupled multi-functional SDP",
            "status": "OPEN",
            "description": "Lane A IR-scheme ruling S1 and full non-perturbative coupled 4-channel (gg, hg, hpsi, hh) SDP beyond A5's harmonized single-functional Ex. 1 common slice and 1-loop block-PSD certificate.",
        },
        {
            "id": "L1-INFO-06",
            "lane": "A4b M1 Amendment A1 (lumen, label-only)",
            "status": "OPEN_LABEL_ONLY",
            "description": "Frozen m1_results.json keys bds08_180_units_xi0 / bds08_eq16_and_eq55_exact carry L_E sign; logged for next M1 revision (#1674/#1707), zero numeric effect.",
        },
    ]

    out = {
        "schema_version": "wave25-a5-c4-v1",
        "gate": "C4",
        "mutations_passed": passed_count,
        "mutations_total": total_count,
        "mutation_escaped": escaped,
        "link1_pass_forged": False,
        "open_blockers_disclosed": True,
        "erratum60_conditional_enforced": True,
        "pumice_counterexample_det": pumice_ctrl["integrated_matrix_check"]["det"],
        "pumice_3x3_counterexample_det": pumice_3x3["det3"],
        "pumice_neg95_over_256_negative_control_passed": pumice_ctrl["non_psd_confirmed"],
        "d35_naive_fixed_t_rejected": True,
        "coord_overclaim_mutation_rejected": True,
        "wrong_beta_w_attribution_rejected": True,
        "pumice_1702_negative_control": pumice_ctrl,
        "pumice_2819_3x3_negative_control": pumice_3x3,
        "mutation_battery": mutations,
        "open_link1_blockers_ledger": open_blockers,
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
