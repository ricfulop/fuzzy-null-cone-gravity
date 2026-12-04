"""Assemble audit_results.json from this folder's probe outputs (no hand-typed recomputed numbers).

Usage: python3 build_ledger.py
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDITED_COMMIT = "4d63c022111e30aba61ed7f966c549e4509c4330"


def load(name):
    return json.loads((HERE / name).read_text())


def main():
    coh, sdp, rge = load("cohomology_results.json"), load("sdp_results.json"), load("rge_results.json")
    nsc, lean, ss = load("noscale_results.json"), load("lean_results.json"), load("string_scale_results.json")
    b34, geo, e8, tw = coh["branch_34"], coh["geometry"], coh["e8"], coh["twist_sign_tests"]
    det = tw["determinant_from_sequences"]
    grids = sdp["grids"]
    tree = ("het_gate4", "het_with_dilaton", "typeII")
    rel_corr = [grids[g]["variants"][v]["closed_cone_exact"]["max_rel_correction"] for g in grids for v in tree]
    farkas_tree = [grids[g]["variants"][v]["farkas_bhat_dot_y"] for g in grids for v in tree]
    taus = [grids[g]["variants"][v]["margin_tau"] for g in grids for v in tree]
    vdil = [grids[g]["v_dil_norm_over_b_norm"] for g in grids]
    ctrl = {g: grids[g]["variants"]["g0_50"]["farkas_exact"]["b_dot_y"] for g in grids}
    F = []

    def add(fid, probe, sev, claim, audited, recomputed, evidence, notes):
        F.append({"id": fid, "probe": probe, "severity": sev, "claim": claim, "audited_value": audited,
                  "recomputed_value": recomputed, "evidence_file": evidence, "notes": notes})

    add("A15-01", "P1 wedge-square / Higgs count", "CRITICAL",
        "H^1(wedge^2 V*) = (0,1) on (3,4,4): one visible Higgs pair, no colour triplets (report headline; G4-01 'verified')",
        {"wedge2_Vdual_characters": b34["wedge2_dual_paper_rule"], "higgs_pairs": b34["k4_paper_rule_higgs_doublets"],
         "triplet_pairs": b34["k4_paper_rule_triplets"]},
        {"raw_kernel": coh["cech_kernels"]["3,4"]["kernel_characters"],
         "twist_on_wedge2_Vdual": "-2 ntilde", "wedge2_Vdual_characters": b34["wedge2_dual_consistent_rule"],
         "higgs_pairs": b34["k4_consistent_rule_higgs_doublets"], "triplet_pairs": b34["k4_consistent_rule_triplets"],
         "full_five_sector_k4": b34["k4_full_five_sector_consistent_rule"],
         "table3_models_under_consistent_rule": len(coh["table3_dual_consistent_rule"])},
        "cohomology_results.json; Gate4AuditTwist.lean; lean_results.json (M2)",
        "One convention end to end: det V_u = n1+n2 from the defining sequences on all branches, so V = V_u (x) chi_ntilde "
        "and wedge^2 V* = wedge^2 V_u* (x) chi_(-2 ntilde); BCDD Eq. (4.16) applies +2. Serre test on the 10 sector: "
        f"minus twist reproduces = {tw['minus_twist_reproduces_serre']}, plus = {tw['plus_twist_reproduces_serre']}. "
        "Agrees with Track 15C, read only after this computation was fingerprinted.")
    add("A15-02", "P1 evidence quality", "MAJOR",
        "Higgs count 'verified' (G4-01) by spectrum.py and Lean doublet_triplet_splitting",
        "published kernel [10, 11] and +2(n1+n2) shift hard-coded in both",
        "Lean theorem decides the arithmetic of its inputs; mutation M2 (the -2 rule) makes it false",
        "lean_results.json; probe_lean.py",
        "The Gate 4 report discloses the imported character-10 kernel but not that the twist sign is inherited unchecked; "
        "the evidence certifies the input choice, not the Higgs count.")
    add("A15-03", "P1 characters / Table 2", "VERIFIED_PASS",
        "Z12 characters, H^0(F), H^1(V) extras and Table 2 of BCDD for (3,4,4)",
        {"h1V_extras": coh["audited_comparison"]["h1V_extras_equal"]},
        {"table2_matches_paper": coh["tens"]["table2_matches_paper"], "h1V_extra_34": coh["tens"]["h1V_extra_34"],
         "table3_paper_rule_matches_paper": coh["table3_paper_rule_matches_paper"]},
        "cohomology_results.json", "Recomputed from the deck permutation (2.6) and the Q' relations; matches transcription.")
    add("A15-04", "P1 18->21 map raw kernel", "VERIFIED_PASS",
        "raw kernel of the 18->21 map is {10, 11} (imported from BCDD Sec. 4.4)",
        coh["audited_comparison"]["wedge_target_equal"], {"kernel_matches_paper": b34["kernel_matches_paper"],
                                                          "target_matches_paper": b34["target_matches_paper_H1K2"]},
        "cohomology_results.json",
        "Map derived as c_ij -> lambda_ij l_i l_j and evaluated exactly in Z[zeta_12]; the dispute is only the twist sign.")
    add("A15-05", "P1 Smith form / torsion", "VERIFIED_PASS",
        "Smith form of g - I on the toric H_2 lattice is (1^7, 0): coinvariants Z, torsion-free; H^4 = Z",
        {"smith": coh["audited_comparison"]["smith_equal"]},
        {"smith_g_minus_I": geo["smith_g_minus_I"], "action_equal_up_to_transpose":
         coh["audited_comparison"]["action_equal_up_to_transpose"]},
        "cohomology_results.json", "Gate 4's matrix is the transpose of this script's (column vs row images).")
    add("A15-06", "P1 hidden E8' -> D8", "VERIFIED_PASS",
        "order-2 shift (0^7,1): 112 surviving roots (D8), 128 projected; 480 / 992 helicities; Kac census 270/262/236/7",
        {"surviving": 112, "projected": 128},
        {"surviving": e8["surviving_roots_shift_00000001"], "projected": e8["projected_roots"],
         "d8": e8["surviving_are_D8_roots"], "classes": e8["kac_label_classes"], "with_u1": e8["classes_with_u1"],
         "faithful": e8["faithful_order_12"], "semisimple": e8["nontrivial_semisimple_classes"],
         "lambda_over_M_D8": e8["lambda_over_M_D8_alpha_1_25"]},
        "cohomology_results.json", "All 240 roots enumerated; Kac labels with marks (1,2,3,4,6,5,4,3,2).")
    add("A15-07", "P1 two-loop running", "VERIFIED_PASS",
        "alpha_s(MZ) = 0.120748, alpha1-alpha2 crossing 1.5613e16 GeV, a3^-1 - a1^-1 = 0.19457",
        rge["audited"], {k: rge["recomputed"][k] for k in ("alpha_s_MZ", "sin2w_MZ", "crossing_GeV", "a3_minus_a1_at_crossing")},
        "rge_results.json; probe_rge.py",
        f"Own coefficients (b re-derived from field content) and own RK4; |d alpha_s| = {rge['abs_diff_alpha_s']:.1e}. "
        f"Assumption-driven control: alpha_s spans {rge['sensitivity_span'][0]:.4f}-{rge['sensitivity_span'][1]:.4f} over "
        "M_SUSY, tan beta, Yukawas, loop order; the Z12 vacuum fixes none of the inputs.")
    add("A15-08", "P1 no-scale algebra", "VERIFIED_PASS",
        "V = F(S,U)/(2t)^3, stationary only at F = 0 with zero t-curvature; dilaton runaway -(4a^2s^2+1)/[s(2as+1)]",
        "posited V = u/(2t)^3", {k: nsc[k] for k in ("t_block_equals_3WWb", "V_times_(T+Tb)^3_T_independent",
                                                       "F_matches_sum_of_squares", "stationary_forces_F_zero",
                                                       "log_derivative_matches_gate4")},
        "noscale_results.json; probe_noscale.py", nsc["scope"])
    add("A15-09", "P1 no-scale evidence", "MINOR",
        "'exact T derivatives' (G4-04)", "hidden_moduli.py posits potential = u/(2t)^3",
        "cancellation derived from K and W in probe_noscale.py", "noscale_results.json",
        "Conclusion stands; Gate 4's own code assumed the form it reports as derived.")
    add("A15-10", "P2 finite-cone near-feasibility", "VERIFIED_PASS",
        "heterotic tree point numerically near-feasible at R=6 (Solved) and R=8 (AlmostSolved); g0=50 exactly outside",
        sdp["gate4_claims"],
        {"max_phase1_relative_tree": sdp["verdict"]["max_phase1_relative_distance_tree"],
         "g0_50_exact_b_dot_y": ctrl},
        "sdp_results.json; probe_sdp.py; sdp_exact.py",
        "Gate 4 itself says these are not exact witnesses; that hedge is correct.")
    add("A15-11", "P2 right-hand side", "MINOR",
        "Gate 4's 'heterotic point' is v_pole + g0 v_g0 with g0 = 2 zeta(3) + 1",
        "no massless-dilaton term", {"v_dil_over_b": vdil},
        "sdp_results.json; sdp_build_cache.py",
        "main's build_heterotic_uv_mp adds v_dil (c1 += int p^2/2, c5 += 1); both RHS are equally near-feasible, so no "
        "verdict changes, but the tested point is mislabelled.")
    add("A15-12", "P2 inside vs outside", "OPEN",
        "(question of this audit; Gate 4 makes no inside/outside claim)", None,
        {"call": sdp["verdict"]["call"], "max_margin_tau_tree": max(taus), "strict_farkas_min_bhat_dot_y": min(farkas_tree),
         "exact_correction_rel_size_min": min(rel_corr)},
        "sdp_results.json",
        "No exact Farkas separator (strict LP optimum b_hat.y > 0), no uniform interior margin (tau* < 0), and exact "
        "rational correction of the phase-1 point fails (corrections exceed weights): boundary-degenerate at 1e-8.")
    add("A15-13", "P3 Lean mechanics", "VERIFIED_PASS",
        "Gate4.lean: nine theorems, pure Init, clean axioms",
        "nine checked declarations", {"returncode": lean["original"]["returncode"], "warnings": lean["original"]["warnings"],
                                      "axioms_clean": lean["original"]["all_axioms_clean"],
                                      "mutations_killed": f"{lean['mutations_killed']}/{lean['mutations_total']}"},
        "lean_results.json; probe_lean.py", "Offline v4.36.0; every theorem is live under a targeted mutation.")
    add("A15-14", "P3 integral_chern_anomaly scope", "MINOR",
        "Lean checks the integral Chern anomaly", "hypotheses 12*x = 0 over Int", "premise encodes x = 0",
        "lean_results.json", lean["content_review"]["integral_chern_anomaly"] + "; H_2 = Z is supported by A15-05.")
    add("A15-15", "P1 string scale side check", "MINOR",
        "illustrative M_string = 1.73e18 GeV and v < 6.25 from G_N = alpha' g^2/(8 pi)",
        ss["gate4_claims"], {"M_s_GeV": ss["standard_32pi"]["M_s_GeV"], "v_upper": ss["standard_32pi"]["v_upper_if_g_s_below_one"],
                             "standard_reproduces_kaplunovsky_5.27e17": ss["standard_reproduces_kaplunovsky"]},
        "string_scale_results.json; probe_string_scale.py", ss["reading"])
    out = {"audited_commit": AUDITED_COMMIT, "audited_folder": "exploratory/wave14_gate4_heterotic_z12_ftheory",
           "severity_counts": {s: sum(f["severity"] == s for f in F) for s in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")},
           "twist_sign": {"agree_with": "-2 ntilde", "paper_eq_4_16": "+2", "convention": tw["convention"],
                          "det_sign_character": det["sign_character"], "det_euler_sum_mod_12": det["sum_of_euler_characters_mod_12"],
                          "track15c_read_after_own_computation": True},
           "recommendation": "HOLD the (3,4,4) visible-sector branch; KILL is the user's decision",
           "findings": F}
    (HERE / "audit_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out["severity_counts"]))


if __name__ == "__main__":
    main()
