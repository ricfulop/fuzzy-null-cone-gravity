"""Audit judgments (severity labels are judgments; every number they cite is computed in results.json).

GRADES_24C: this audit's label for each of 24C's 17 findings.  AUDIT: new audit findings.
"""
from __future__ import annotations

GRADES_24C = [
    # (24C label, 24C name, audit label, basis, note)
    ("VERIFIED_PASS", "design_control_reachability", "VERIFIED_PASS", "replayed",
     "Positive and negative controls present at fdb499e; synthetic all-PASS reachable."),
    ("VERIFIED_PASS", "historical_rge_and_gut_controls", "VERIFIED_PASS", "numerical",
     "Own 2-loop tan beta = 1 root 9.42e10 GeV vs control 9.46e10; offsets agree within 0.01."),
    ("VERIFIED_PASS", "primitive_level_one_hypercharge", "VERIFIED_PASS", "certified",
     "Spin(10) adjoint T sums (8,8,8) universal; broken part (8,6,5) over 32 generators."),
    ("VERIFIED_PASS", "marked_operator_charge_arithmetic", "VERIFIED_PASS", "certified",
     "Own perturbative counts equal 24C's for all six 22B sheets; BHOP operator charges equal 22A."),
    ("VERIFIED_PASS", "superk_limits_and_lattice", "MINOR", "certified",
     "Values correct, but the continuum W0 table is Table VIII of arXiv:2111.01608v1, not Table IV."),
    ("VERIFIED_PASS", "synthetic_negative_controls", "VERIFIED_PASS", "replayed",
     "Fitted-threshold and unsuppressed-RPV controls fail as pre-registered."),
    ("MAJOR", "bhop_no_massless_Dflat_singlet_direction", "MAJOR", "certified",
     "Only N (x = +3) among charged singlets, h1(V*) = 0, Tr x = Tr x^3 = 0: no SM-preserving D-flat VEV."),
    ("MAJOR", "m8_remnant_forbids_both_quark_yukawas", "MAJOR", "certified",
     "Own perturbative screen: m8 Yu and Yd forbidden at every VEV order (C3, outside M02)."),
    ("MAJOR", "M12_residual_is_not_the_string_scale_threshold", "MAJOR", "numerical",
     "M12 = 4.82e13 GeV and delta_3(M12) = -3.80 reproduced."),
    ("MINOR", "historical_top_derivative_is_a_regression_slope", "MINOR", "numerical",
     "Own finite difference -1.76 decades/GeV vs 24C -1.64."),
    ("MINOR", "preliminary_365_kt_SK_kaon_update_separate", "MINOR", "certified",
     "8.2e33 yr (proceedings) sets 24C's single_LEFT_C6_max for nu K; 15 % in amplitude, no grade moves."),
    ("OPEN", "broken_phase_and_complete_spectra", "OPEN", "judgment", "Confirmed."),
    ("OPEN", "vacuum_higgs_boundary", "OPEN", "numerical",
     "All-heavy band reproduced: M_S <= 1.41e11 GeV, tan beta in [1, 1.33] at central inputs."),
    ("OPEN", "two_loop_matching_with_physical_thresholds", "MAJOR", "certified",
     "For m2, m4, m5, m7, m8, BCL-V0 the gate is certified infeasible in scope: recommend FAIL (scoped)."),
    ("OPEN", "matched_operator_tensors", "OPEN", "certified",
     "m7 renormalizable RPV is exactly zero (type-1 vanishing); D5 KK-triplet tensors remain open."),
    ("OPEN", "both_physical_lifetime_envelopes", "OPEN", "judgment", "Confirmed."),
    ("OPEN", "derived_falsifier", "OPEN", "judgment", "Confirmed; this audit adds no falsifier slot."),
]

AUDIT = [
    ("A01", "MAJOR", "certified",
     "22B gauge gate INFEASIBLE IN THESE VACUA: exact Farkas certificates. Without splits no ell >= 0 "
     "works (y = (1,2)); with every superpartner anywhere in [1e10, 1e12] GeV, ell_XY >= 5.97 for any "
     "Higgs-triplet threshold (y = (-1, 2/5)), against <= 3.86 suppliable (g_s <= 1, c <= 2)."),
    ("A02", "MINOR", "certified",
     "24C reproduce.py fixes gauge_grade('incomplete', None, None), higgs_grade(None, ...) and appends a "
     "literal OPEN to operator evidence; its classifier has no bound-based FAIL class, so the 22B "
     "infeasibility cannot be expressed. Verdict code itself is unchanged since fdb499e."),
    ("A03", "OPEN", "numerical",
     "BHOP gauge gate: needs ell >= 3.17 (envelope minimum; 3.39 central) in XY, U3 and W_R classes "
     "at once; uniform-scaling supply 2.07 (g_s <= 1). Feasible only if anisotropic log coefficients "
     "reach c >= 1.53 (fixed-point bound allows up to 7/3). Decidable."),
    ("A04", "VERIFIED_PASS", "numerical",
     "Offsets (-7.289, 2.011), (-7.916, 1.965), (-8.542, 1.916); string-loop units (-99.5, 24.7); "
     "g_str scan 0.5-1.2 moves (rel1, rel3) from (-7.62, 1.75) to (-8.39, 2.31)."),
    ("A05", "VERIFIED_PASS", "certified",
     "Kinetic mixing changes nothing (massless generator is Y; breaking VEVs are Y-neutral); the "
     "linear-in-volume term is universal (flat Wilson lines); frozen light spectra are complete "
     "families plus one Higgs pair (exact) with no intermediate charged states."),
    ("A06", "OPEN", "certified",
     "BHOP C2 is possible only through SUSY breaking: m_N^2 < 0 at M_S, M_Z' = sqrt(2)|m_N|, stability "
     "needs m_L^2 > |m_N^2| and m_u^2, m_d^2 > |m_N^2|/3; the Z3 remnant is the colour centre."),
    ("A07", "VERIFIED_PASS", "certified",
     "m7's only renormalizable RPV classes (QLd x2, udd, LLe on 10_2 5b_03 5b_14) and the m5/m7 L Hu S "
     "trilinears are all type 1 and vanish (1512.05322); no other perturbative order exists. m7 OPEN "
     "is defensible; no target has a surviving low-order perturbative trilinear."),
    ("A08", "MINOR", "certified",
     "24C's m7 'QLd 18/18, LLe 9/9, udd 9/9 at VEV order 0' counts the axion/instanton charge lattice; "
     "perturbatively only 2/27 QLd sector classes are allowed and they vanish."),
    ("A09", "OPEN", "numerical",
     "D5 with M_T = M_str allows c5 (M_str/M_T) <= 0.070 / 0.76 / 8.2 (e pi, lattice max) at "
     "1e10 / 1e11 / 1e12 GeV. With the Higgs cap M_S <= 1.41e11, D5 is a likely killer unless the "
     "triplet vertices carry light-Yukawa suppression; 24C's string cutoff as M_T is not conservative."),
    ("A10", "VERIFIED_PASS", "numerical",
     "Amplitude bounds 9.854e-33 / 2.691e-32 / 2.283e-32; C6 max 7.17e-32, 2.103e-31, 1.784e-31; "
     "lambda'lambda'' 3.38e-12, 3.24e-10, 3.10e-8 (e pi); D5 c5 = 3 point 1.54e33 yr vs 24C 1.57e33."),
    ("A11", "VERIFIED_PASS", "numerical",
     "Higgs: tan beta = 1 root 1.408e11 GeV (3-loop) vs 24C 1.410e11; 9.42e10 (2-loop) vs 9.44e10; "
     "tan beta(1e10) = 1.329; 1e12 unreachable at central inputs."),
    ("A12", "VERIFIED_PASS", "certified",
     "Design gate holds every Task 0 item; design_gate.json, verdict.py, test_verdict.py and the "
     "sheets are byte-identical from 80df7b1 to a52a69b; the primary (BHOP) received all five gates."),
    ("A13", "MINOR", "certified",
     "24C Lean theorem dimensional_reduction_shift restates its own definition and certifies nothing."),
    ("A14", "VERIFIED_PASS", "replayed",
     "24C replay: 11 passed, 294 handoff mutations rejected, Lean 8 theorems with 3 live mutations, "
     "Arial-only figure, only its own figure PDF committed."),
    ("A15", "OPEN", "inference",
     "Inference: with x = 3(B-L) and no x = -6 field, two N stay without Majorana mass after sneutrino "
     "breaking, so Dirac masses y_nu v_u need y_nu < ~1e-12 or another Majorana source. Outside the "
     "five M02 gates; it lowers the value of the BHOP soft B-L route."),
]

NEXT_STEP_RANKING = [
    {"candidate": "gauge-threshold feasibility (22B)", "kill_probability": "decided",
     "cost": "0 (done here)", "status": "certified infeasible in scope -> FAIL (scoped)"},
    {"candidate": "gauge-threshold feasibility (BHOP)", "kill_probability": "about 0.6",
     "cost": "<= 2 local core-hours plus analysis (equivariant fixed-point data per character)",
     "status": "needs c >= 1.53 in XY, U3, W_R at g_s <= 1"},
    {"candidate": "BHOP D5 c5", "kill_probability": "about 0.5 for M_S <= 1.4e11",
     "cost": "selection-rule screen <= 1 core-hour; magnitudes need a CY metric (GPU-scale)",
     "status": "allowed c5(M_str/M_T) <= 0.76 at 1e11"},
    {"candidate": "BHOP soft B-L phase", "kill_probability": "about 0.3 (plus the A15 neutrino issue)",
     "cost": "needs a soft spectrum not yet derivable", "status": "conditions stated"},
    {"candidate": "BHOP LH_uN bilinear", "kill_probability": "< 0.1 for proton decay",
     "cost": "<= 2 core-hours after the marked extension is supplied",
     "status": "lambda'lambda'' ~ 7e-14 vs 3.2e-10 at 1e11"},
    {"candidate": "m7 trilinear kill", "kill_probability": "0 (vanishes perturbatively)", "cost": "0",
     "status": "m7 already gauge-FAIL"},
]
