"""Task 0: write the frozen design gate (design_gate.json). Run once, before any computation.

Everything here is fixed before Stage A. Numbers quoted as "predicted" are pencil estimates made
while freezing; the verdict uses only quantities measured by the committed Stage A/B code.
"""
import common

K_TWIST = 2
CANDIDATE_FLUX = {"f1": 12, "f2": -20, "f3": 20, "e0": 400}

PAIRS = [
    {"id": "P1", "origin": "X24L 965e8da (binding Iwasawa paragraph): the calibrated cover pair",
     "pair": ["a", "b"],
     "stacks": {
         "a": {"N": 2, "w": [[1, 0], [1, 0], [1, 0]], "plane": "(E1, E2, E3)", "role": "chiral pair"},
         "b": {"N": 2, "w": [[0, 1], [1, 1], [-1, 1]], "plane": "(E6, E2+E4, -E3+E5)", "role": "chiral pair"},
         "c": {"N": 2, "w": [[1, -1], [1, 1], [1, 0]], "plane": "(E1-E6, E2+E4, E3)", "role": "tadpole + eater"},
         "d": {"N": 2, "w": [[1, 1], [1, 1], [0, 1]], "plane": "(E1+E6, E2+E4, E5)", "role": "tadpole + eater"},
         "e": {"N": 2, "w": [[1, 0], [0, 1], [0, 1]], "plane": "(E1, E4, E5)", "role": "tadpole filler"}},
     "predicted": {"Q_per_species": 4, "f1": 12, "I_ab": 1, "I_ab_prime": -1, "eater_rank": 3}},
    {"id": "P2", "origin": "cover three-family pair (index 3), O6-parallel fillers",
     "pair": ["a", "b"],
     "stacks": {
         "a": {"N": 2, "w": [[1, 0], [1, 1], [1, 1]], "plane": "(E1, E2+E4, E3+E5)", "role": "chiral pair"},
         "b": {"N": 2, "w": [[0, 1], [1, 2], [-2, 1]], "plane": "(E6, E2+2E4, -2E3+E5)", "role": "chiral pair"},
         "f0": {"N": 6, "w": [[1, 0], [1, 0], [1, 0]], "plane": "(E1, E2, E3)", "role": "tadpole filler"},
         "f1": {"N": 6, "w": [[1, 0], [0, 1], [0, 1]], "plane": "(E1, E4, E5)", "role": "tadpole filler"},
         "f2": {"N": 6, "w": [[0, 1], [1, 0], [0, 1]], "plane": "(E6, E2, E5)", "role": "tadpole filler"}},
     "predicted": {"Q_per_species": 8, "f1": 8, "I_ab": 3, "eater_rank": 2}},
    {"id": "P3", "origin": "Pi1 with a mixed-species closed cycle, one filler",
     "pair": ["a", "b"],
     "stacks": {
         "a": {"N": 2, "w": [[1, 0], [1, 0], [1, 0]], "plane": "(E1, E2, E3)", "role": "chiral pair"},
         "b": {"N": 2, "w": [[1, -1], [0, 1], [1, 1]], "plane": "(E1-E6, E4, E3+E5)", "role": "chiral pair"},
         "f2": {"N": 2, "w": [[0, 1], [1, 0], [0, 1]], "plane": "(E6, E2, E5)", "role": "tadpole filler"}},
     "predicted": {"Q_per_species": 4, "f1": 12, "I_ab": -1, "eater_rank": 1}},
]

THRESHOLDS = {"dps": 100, "fterm_abs_max": 1e-40, "dterm_abs_max": 1e-40, "spectrum_dev_max": 1e-20,
              "massless_tol": 1e-20, "bf_bound": -2.25, "kk_threshold": 100, "g_s_max": 0.3,
              "volume_min_string_units": 1.0, "cfi_spin2_bound": 4,
              "budget_core_hours": {"stage_A": 0.75, "stage_B": 0.75, "total": 1.5, "per_job": 0.5},
              "load_limit_1min": 16.0}

GATE = {
    "track": "24N", "frozen_before_any_computation": True,
    "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
    "task_file_sha256": "980c41aedfd6df36ed78756aa73a80947627fb5c6088a14ffa4621c75a1a46c6",
    "conventions": {
        "units": "l_s = 2 pi sqrt(alpha') = 1; lengths L_T, L_2, L_3, L_H in units of l_s; flux quanta are integrals "
                 "of F2 over closed 2-tori and of F6 over the nilmanifold in these units",
        "algebra": "de1 = -k (e23 + e45), de6 = -k (e34 + e25), i.e. [E2,E3] = [E4,E5] = k E1, [E3,E4] = [E2,E5] = k E6; "
                   "2107.00019 eq. (3.20) is the k = 1 normalisation (structure constants -1, relabelled 1 <-> 6)",
        "lattice": "y-coordinates with Gamma = Z^6 acting on the left by y1' = y1 + a1 + k a2 y3 + k a4 y5, "
                   "y6' = y6 + a6 - k a5 y2 + k a3 y4, base coordinates adding; e1 = dy1 - k y2 dy3 - k y4 dy5, "
                   "e6 = dy6 + k y5 dy2 - k y3 dy4, e_i = dy_i (i = 2..5); vol(Gamma\\N) = 1",
        "metric": "2107.00019 (3.19)/(3.21): ds^2 = L_T^2 (e1^2 + e6^2) + L_2^2 (e2^2 + e4^2) + L_3^2 (e3^2 + e5^2)",
        "su3_structure": "J = -L_T^2 e16 - L_2^2 e24 + L_3^2 e35; Re Omega = L_T L_2 L_3 (e456 + e236 - e134 - e125); "
                         "Im Omega = L_T L_2 L_3 (e123 + e145 + e256 + e346); W2 = (8 mt/3) i (-2 L_T^2 e16 + L_2^2 e24 - "
                         "L_3^2 e35); mt = k L_T / (2 L_2 L_3); m = 0 (eqs. 3.21-3.24 at k = 1)",
        "fluxes": "H = F0 = F4 = 0; F2 = f1 e16 + f2 e24 + f3 e35; F6 = e0 dy1...dy6; 10D values (3.1)-(3.5): "
                  "f1 = (5k/2) L_T^3/(g_s L_2 L_3), f2 = -(3k/2) L_T L_2/(g_s L_3), f3 = (3k/2) L_T L_3/(g_s L_2), "
                  "e0 = (3k/2) L_T^3 L_2 L_3/g_s",
        "page_vs_maxwell": "B = 0 at the SUSY point (B-axions fixed at zero by the F-terms) and F0 = H = 0, so the Page "
                           "and Maxwell charges of F2 and F6 coincide on the background; f2, f3, e0 are quantised on the "
                           "closed tori {y3 = y5 = 0}, {y2 = y4 = 0} and on Gamma\\N; f1 (along the closed central fibre "
                           "2-torus) is fixed by the RR tadpole, as in 2107.00019 where it does not scale with n",
        "orientifold": "sigma = diag(+,+,+,-,-,-) on y; orbifold theta = (-,-,+,-,+,-), theta' = (+,-,-,-,-,+), no "
                       "discrete torsion (Cvetic-Shiu-Uranga convention); O6 species: sigma -> e123 (0), sigma theta' "
                       "-> e145 (1), sigma theta theta' -> e256 (2), sigma theta -> e346 (3)",
        "charges": "cover units: each D6 and each sigma-image counts 1, each O6 fixed component -4 (CSU hep-th/0107166; "
                   "Villadoro-Zwirner mu_O6/mu_D6 = -4); stacks N even with gauge group U(N/2)",
        "tadpole": "dF2 = j3 in the left-invariant complex: per species K, 2 Q_K - 4 n_O6(K) = -k f1 with "
                   "Q_K = sum_s N_s q_{s,K}; n_O6(K) is measured by counting fixed points over a generic point "
                   "of the O6-parallel 3-torus",
        "eft": "K = -sum log(Z + Zbar) over T1, T2, T3, Phi0..Phi3 (saxion = Re Z); "
               "W = e0 - f1 T2 T3 - f2 T1 T3 + f3 T1 T2 - k T1 (Phi0 + Phi1 + Phi2 + Phi3); the relative signs are "
               "fixed by requiring that the 10D point (t_i = L_i^2, Re Phi_K = L_T L_2 L_3/g_s, axions 0) is a "
               "supersymmetric point (checked in I1.P2_iwasawa_eft); masses in AdS units via the copied 24L engine",
        "stueckelberg": "U(1)_s gauges the C3-axion direction chi_s,K = eps_K odd_s,K with eps = (+,+,-,-) and odd the "
                        "periods over (e456, e236, e134, e125); gauge invariance of W <=> sum_K chi_K = 0 <=> "
                        "int_Pi d omega_1 = 0 (closure)",
        "cycles": "factorisable w = ((n1,m1),(n2,m2),(n3,m3)) on the torus pairs (E1,E6), (E2,E4), (E3,E5); "
                  "q = (n1 n2 n3, n1 m2 m3, m1 n2 m3, -m1 m2 n3); odd = (m1 m2 m3, m1 n2 n3, -n1 m2 n3, n1 n2 m3); "
                  "sigma: (n,m) -> (n,-m)",
    },
    "candidate": {
        "k": K_TWIST, "flux": CANDIDATE_FLUX,
        "family": "(f2, f3, e0) = (-20 p, 20 p, 400 p^4), n = p^4 (a = 1, b = c = 1/4 in eq. 3.26); f1 fixed by the "
                  "tadpole of the tested configuration (12 for P1); the candidate is p = 1; the n-table uses p = 1..8",
        "k1_sensitivity": "k = 1 is reported as a sensitivity only (predicted n_O6 = 6 per species from merging fixed "
                          "components, not the 8 of 2107.00019 footnote 11)",
        "predicted": {"L_T": 1.638, "L_2 = L_3": 2.730, "g_s": 0.246, "L_H": 4.55, "spin2_m2L2": 109.7},
    },
    "pairs_in_test_order": PAIRS,
    "pair_rule": "Run I2 on P1, P2, P3 in this order; the first pair whose I2 items all PASS is the Stage B "
                 "configuration; untested pairs are recorded NOT_RUN. Worldvolume flux F = 0 and B = 0 on every "
                 "stack; base positions at the leaf through the identity coset; images are the sigma-images "
                 "(w -> conj w); Z2 x Z2 maps every factorisable plane to itself.",
    "unknown_count": {
        "closed_untwisted": {"complex": ["T1", "T2", "T3", "Phi0", "Phi1", "Phi2", "Phi3"], "real": 14,
                             "fixed_by_F_terms": "7 saxions, 3 B-axions and the C3 combination sum_K xi_K (11 real)",
                             "flat_after_F_terms": "3 C3-axion directions orthogonal to (1,1,1,1) (14-field model of "
                                                   "Caviezel et al. 0806.3458 Table 2)",
                             "stabilising_terms": ["RR flux superpotential (e0, f1, f2, f3)",
                                                   "metric flux k T1 sum Phi", "Stueckelberg couplings and D-terms of "
                                                   "the D6 U(1)s (chi vectors)"],
                             "full_LO_stabilisation_possible": "yes, iff the configuration's chi vectors have rank 3; "
                                                               "P1 is chosen with rank 3 (predicted)"},
        "closed_twisted": {"origin": "blow-up modes of the theta, theta', theta theta' fixed 2-tori (predicted 16 each "
                                     "on the k = 2 cover, counted in Stage A)",
                           "stabilising_terms": "none in the left-invariant effective theory; the DGKT blow-up "
                                                "mechanism a ~ (f/m0)^(1/4) needs F0 != 0, and F0 = 0 here",
                           "full_LO_stabilisation_possible": "not established (OPEN)"},
        "open_per_stack": {"certified_flat_real": "1 central-isometry translation (dim z - dim (z cap h) = 1) + "
                                                  "b1(h) = 2 harmonic Wilson lines = 3",
                           "other": "base translations are discrete (compact leaves need k y4, k y5 integral); their "
                                    "Wilson-line partners and the torsion Wilson line are not computed",
                           "stabilising_terms": "none identified at leading order: the D6 superpotential vanishes on "
                                                "isometric deformations and Wilson lines on harmonic 1-forms enter no "
                                                "leading-order term (Marchesano hep-th/0603210 lifts only torsion "
                                                "directions)",
                           "full_LO_stabilisation_possible": "no"},
        "charged_matter": "intersection scalars: m^2 L^2 = -2 at leading order (no quadratic W term; generic K = Z|C|^2), "
                          "BF-stable, not moduli",
        "statement_before_computing": "Full leading-order stabilisation is NOT possible for any configuration in the "
                                      "frozen class: the closed untwisted sector can be fully stabilised (P1, eater rank 3), "
                                      "but every factorisable bulk stack keeps 3 real certified-flat open-string "
                                      "directions, and the twisted sector has no leading-order term. I3 is therefore "
                                      "predicted to FAIL on the massless count (15 real for P1), with the twisted sector "
                                      "OPEN. The pilot's value is I1, I2 and the closed-sector result.",
    },
    "gates": {
        "I1": {"kind_on_failure": "data", "items": {
            "P1_iwasawa_10d": "exact sympy residuals vanish: Jacobi; dJ = 2 mt Re Omega; dOmega = -(4/3) i mt J^J + W2^J; "
                              "W2 primitive and J^Omega = 0; (i/8) Omega^Omegabar = J^3/6; g_s dF2 = -10 mt^2 Re Omega "
                              "(3.25); (3.9) at m = 0 equals (3.25)",
            "P2_iwasawa_eft": "F-terms <= fterm_abs_max at the 10D point; m^2 L^2 = {-2 x3, 0 x3, 10 x3, 18 x3, 70, 88} "
                              "within spectrum_dev_max (Caviezel et al. 5.2.3)",
            "P3_scaling": "exact exponents from the inverse flux map reproduce (3.26) for symbolic (a, b, c) and "
                          "L_KK^2/L_H^2 ~ n^(-b) (3.27); the integral family gives b = 1/4",
            "P4_laplacian": "exact: base Fourier modes and the lowest Landau level of the central character (1,0) "
                            "are eigenfunctions with (2 pi)^2 (k2^2 + k4^2)/L_2^2 + ... and 4 pi^2/L_T^2 + 4 pi k/(L_2 L_3) "
                            "(App. C, C.11-C.12); lambda_1 = min(4 pi^2/max(L_2,L_3)^2, >= 4 pi^2/L_T^2)",
            "P5_dgkt": "24L DGKT control (T6/Z3^2) through the copied engine: {70, 88, 10, 18 x3} within spectrum_dev_max, "
                       "BF-stable",
            "N1_closure_rejects": "the non-subalgebra plane (E6, E2, E3) fails closure and has a nonzero FW vector",
            "N2a_jacobi_rejects": "a structure-constant set violating Jacobi is rejected by the Jacobi check",
            "N2b_tadpole_rejects": "P1 with f1 = 13 is rejected by the species-resolved tadpole check",
            "N3_cfi_spin2_below_4": "the copied 24L code at h = 8 gives m2^2 L^2 < 4 by both routes (V_R/V0 and "
                                    "60 lam/(16 lam + lam0 - 1)), with mu1^2/R6 = 3/10 recomputed"}},
        "I2": {"kind_on_failure": "structural", "per_pair_items": {
            "closure": "every stack's plane is a rational Lie subalgebra (exact bracket check)",
            "calibration": "J| = 0, Re Omega| = 0 and Im Omega| > 0 on every stack at the vacuum metric",
            "freed_witten": "off-shell FW vector (int H, int d omega_1, int d omega_2, int d omega_3) = 0 on every stack "
                            "(A c' = 0 in the 24L sense)",
            "chiral_index": "I_ab and I_ab' from the cohomological pairing are integers, agree with the torus-product "
                            "formula, and are not both zero",
            "tadpole": "the smeared Bianchi dF2 - F0 H - j3 vanishes as an invariant 3-form; Q_K equal for all K; f1 "
                       "integral and equal to the configuration's frozen value; 2Q < 4 n_O6 (net O6-like charge)",
            "h_bianchi": "dH = 0, H|Pi = 0, dF4 = H^F2, dF6 = H^F4 (all exact)",
            "flux_integrality": "f1, f2, f3, e0 integers"},
            "family_report": "cover |I_ab|, |I_ab'| and the CSU quotient count, as counts only (no C2 credit)"},
        "I3": {"kind_on_failure": "structural", "items": {
            "susy_fd": "max |F| <= fterm_abs_max, max |D_s| <= dterm_abs_max, all saxions > 0",
            "stueckelberg": "eater rank equals the number of W-flat axion directions and every chi is W-compatible "
                            "(mechanism: Stueckelberg coupling of the D6 U(1)s)",
            "massless_zero": "FAIL if (closed massless after removing eaten directions) + (certified-flat open "
                             "directions) > 0; else OPEN if a twisted sector with uncomputed masses exists; else PASS",
            "bf_stable": "every computed physical m^2 L^2 >= bf_bound"},
            "reported_separately": "strict positive-Hessian status of the physical closed spectrum"},
        "I4": {"kind_on_failure": "structural", "items": {
            "kk_lower_bound": "PASS only with a demonstrated all-field lower bound >= kk_threshold; FAIL if the exact "
                              "spin-2 value (an upper bound on the gap) is below kk_threshold; otherwise OPEN",
            "g_s": "g_s <= g_s_max at the candidate",
            "volumes": "t_i = L_i^2 and every calibrated 3-cycle volume (stacks and O6) >= volume_min_string_units",
            "n_dependence": "measured exponents of g_s, L_T, L_2, L_H and L_KK^2/L_H^2 over p = 1..8 equal the "
                            "predicted -1/8, 1/8, 1/4, 3/8, -1/4"}},
    },
    "stop_rule": "Stop at the first failed gate. Stage B (I3, I4) runs only on a Stage A (I1 and I2) PASS. If I3 is "
                 "not PASS, I4 is NOT_RUN as a gate; its diagnostics (g_s, volumes, spin-2 ratio against n) are still "
                 "reported because Task 2 requires them.",
    "verdict_rule": ["I1 FAIL -> PREREQ-FAIL [I1:data]", "I1 not PASS -> INCOMPLETE [I1]",
                     "I2 FAIL -> PREREQ-FAIL [I2:structural]", "I2 not PASS -> INCOMPLETE [I2]",
                     "I3 FAIL -> SEED-PARTIAL [I3:<failed items>]", "I3 not PASS -> INCOMPLETE [I3]",
                     "I4 FAIL -> SEED-PARTIAL [I4:<failed items>]", "I4 not PASS -> INCOMPLETE [I4]",
                     "else IWASAWA-SEED-FOUND"],
    "reachability": "Every class is emitted by verdict.py on a named synthetic input (tests). IWASAWA-SEED-FOUND is "
                    "code-reachable only with a synthetic all-field KK lower bound: no code in this pilot supplies one, "
                    "so with real inputs I4.kk_lower_bound is at best OPEN and IWASAWA-SEED-FOUND is unreachable here "
                    "(erratum 33: mathematics not supplied).",
    "thresholds": THRESHOLDS,
    "controls": {"positive": ["I1.P1-P5"], "negative": ["I1.N1", "I1.N2a", "I1.N2b", "I1.N3"]},
    "hazards_recorded_not_solved": [
        "smeared O6 sources; Junghans 2003.06274 controls backreaction for the massive DGKT branch only",
        "Page vs Maxwell quantisation (coincide on this background; differ off the B = 0 point)",
        "nonzero cover index vs three families on a quotient (CSU rule assumed for the Iwasawa orbifold)",
        "lighter tensor, form or brane modes not seen by the spin-2 / scalar Laplacian",
        "torsion part of the RR tadpole class in H_3(M, Z) (Marchesano): only de Rham and the divisibility of the "
        "source class by k are checked",
        "CFI take flux quanta even to avoid exotic O-planes: reported, not gated",
        "the AdS vacuum is not Minkowski or de Sitter: uplift OPEN"],
    "budget": "1.5 CPU core-hours hard cap (Stage A <= 0.75, Stage B <= 0.75), local CPU, $0 remote; one process, "
              "<= 2 threads, <= 30 core-minutes per job, in-process load guard at 16",
}

if __name__ == "__main__":
    common.dump_json("design_gate.json", GATE)
    print("design_gate.json", common.sha256_file("design_gate.json"))
