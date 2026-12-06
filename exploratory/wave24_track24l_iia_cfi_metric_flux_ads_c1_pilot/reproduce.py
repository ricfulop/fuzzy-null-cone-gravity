"""Reproduce every number of Track 24L.

Runs the jobs one at a time in this single process (at most 2 BLAS threads), checks the
1-minute load average before each job and backs off while it is above 16, and logs wall
and CPU seconds per job to compute.tsv. Writes minimum.json, spectrum.json, control.json,
results.json and wave24_handoff.json. Figures: figures.py.

Usage: python3 reproduce.py
"""
import os
import time
import common
import mpmath as mp
import sympy as sp
import cfi_model as cm
import vacuum
import geometry
import controls
import checks
import verdict as vd

TRACK = "24L"
BRANCH = "research/wave24-track24l-iia-cfi-metric-flux-ads-c1-pilot-2026-12-04"
JOB_CAP_CPU_S = 30 * 60


def run_job(name, fn, log):
    g = common.load_guard(name)
    w0, c0 = time.time(), time.process_time()
    out = fn()
    g["wall_s"] = round(time.time() - w0, 2)
    g["cpu_s"] = round(time.process_time() - c0, 2)
    assert g["cpu_s"] < JOB_CAP_CPU_S, "job over 30 core-minutes"
    common.append_compute(g)
    log.append(g)
    return out


def s(x, n=40):
    return mp.nstr(x, n)


def sh(x, n):
    """Round a stored number string to n significant digits (never slice: slicing drops exponents)."""
    return mp.nstr(mp.mpf(x), n)


def job_literal():
    return checks.literal_record(fast=False)


def job_geometry():
    return {"kk_geometry": geometry.kk_geometry(jmax2=4), "calibration": geometry.calibration_check(40),
            "P3_round_S3_flat_T6": geometry.round_s3_control()}


def control_record_closed(r, n_exact_zero, has_metric_flux=False):
    """Closed-sector record of a control vacuum, graded by the same frozen closed_grade."""
    tol = mp.mpf(10) ** -60
    agree = r["route_agreement"]
    C = {"G01": {"status": "PASS", "note": "no metric flux: Jacobi trivially satisfied"},
         "G03": {"status": "PASS", "note": "no metric flux: dH = 0 trivially"},
         "G07": {"status": "PASS" if r["fterm_max_abs"] < tol else "FAIL"},
         "G08": {"status": "PASS"},
         "G13": {"status": "PASS" if agree <= checks.TH["cross_check_tolerance"] else "FAIL"},
         "G15": {"status": "FAIL" if n_exact_zero else "PASS", "count": n_exact_zero},
         "G16": {"status": "PASS" if min(r["m2L2_direct"]) >= -mp.mpf(9) / 4 else "FAIL"},
         "G17": {"status": "FAIL" if n_exact_zero else "PASS", "unlifted": n_exact_zero}}
    return C


def job_controls():
    out = {}
    p1 = controls.p1_dgkt_rigid(dps=checks.DPS)
    C1 = control_record_closed(p1, 0)
    out["P1"] = {"m2L2": [s(x, 30) for x in p1["m2L2_direct"]], "expected": p1["expected"],
                 "max_dev": s(p1["max_dev_from_expected"], 5), "route_agreement": s(p1["route_agreement"], 5),
                 "n_massless": p1["n_massless"], "vol_exponent": s(p1["vol_exponent"], 10),
                 "e_minus_phi_exponent": s(p1["e_minus_phi_exponent"], 10),
                 "closed_grade": vd.closed_grade(C1),
                 "pass": vd.closed_grade(C1) == "PASS" and p1["max_dev_from_expected"] < mp.mpf(10) ** -30}
    p2 = controls.p2_fhi_isotropic(dps=checks.DPS)
    full = vacuum.spectrum_lambda0_one(dps=checks.DPS)
    sing = full["m2L2_singlet"]
    dev_full = max(abs(x - y) for x, y in zip(sing, p2["expected"]))
    out["P2"] = {"m2L2": [s(x, 30) for x in p2["m2L2_direct"]], "expected": [s(x, 30) for x in p2["expected"]],
                 "max_dev": s(p2["max_dev_from_expected"], 5), "route_agreement": s(p2["route_agreement"], 5),
                 "cubic_residual": s(p2["cubic_residual"], 5),
                 "full_7field_singlet_m2L2": [s(x, 30) for x in sing],
                 "full_7field_doublet_m2L2": [s(x, 30) for x in full["m2L2_doublet"]],
                 "full_7field_singlet_vs_fhi_max_dev": s(dev_full, 5),
                 "pass": p2["max_dev_from_expected"] < mp.mpf(10) ** -30 and dev_full < mp.mpf(10) ** -30}
    n3 = controls.n3_dgkt_nonrigid(dps=checks.DPS)
    C3 = control_record_closed(n3, n3["n_exact_shift_symmetries"])
    ev3 = vd.evaluate(C3, kk_flux_independent=False)
    out["N3"] = {"m2L2": [s(x, 30) for x in n3["m2L2_direct"]], "max_dev": s(n3["max_dev_from_expected"], 5),
                 "n_massless_numerical": n3["n_massless"], "n_exact_shift_symmetries": n3["n_exact_shift_symmetries"],
                 "verdict": ev3["primary_verdict"], "grades": ev3["grades"],
                 "pass": ev3["primary_verdict"] == "AXION-UNLIFTED"}
    for kind in ("N1", "N2"):
        rec = checks.negative_record(kind)
        ev = vd.evaluate(rec["checks"], kk_flux_independent=False)
        key = "G01" if kind == "N1" else "G04"
        out[kind] = {"statuses": {k: v["status"] for k, v in rec["checks"].items()},
                     "required_fail": key, "required_fail_status": rec["checks"][key]["status"],
                     "verdict": ev["primary_verdict"], "verdict_classes": ev["verdict_classes"], "grades": ev["grades"],
                     "detail": rec["checks"][key].get("cfi_constraints") if kind == "N1" else rec["checks"]["G04"]["per_h"][0]["residuals"],
                     "pass": rec["checks"][key]["status"] == "FAIL" and ev["primary_verdict"] == "CONSISTENCY-FAIL"}
    return out


def primary_matrix():
    fl0, lam0, adm, allr = vacuum.admissible_roots(checks.H_PRIMARY, dps=checks.DPS)
    r = vacuum.spectrum_at(checks.H_PRIMARY, adm[0], dps=checks.DPS)
    M = r["canonical_mass_matrix"]
    return [[s(M[i, j], 25) for j in range(M.cols)] for i in range(M.rows)]


FINDINGS = [
    ("F01", "CRITICAL", "The X24A axion is exactly massless at leading order: W(S + i e, U_k - 4 i e) = W and K is axion-independent, so z0 = (Im S, Im U1, Im U2, Im U3) ~ (1, -4, -4, -4) = ker A is flat for every h; no named leading-order term lifts it (G15 count 1, G17 FAIL).", "certified"),
    ("F02", "CRITICAL", "No KK/AdS separation on the whole family: m_KK^2 L^2 = 60 lam/(16 lam + lam0 - 1) <= 4 (supremum, not attained); 3.936 at h = 8 (m_KK L = 1.984). Flux-independent (G18 FAIL).", "certified formula; numerical grid"),
    ("F03", "CRITICAL", "Stacks a, h1, h2 (and mirrors) are not closed on the S3 x S3 group manifold and violate the off-shell Freed-Witten/Villadoro-Zwirner condition (A c' != 0); CFI's on-shell check (G10) passes, so the failure is invisible in CFI's reading (G11 FAIL).", "certified"),
    ("F04", "MAJOR", "CFI's 'only 12 Im S + sum Im U_k is fixed' holds only in the isotropic truncation: in the 7-field model three of the four (S, U) axions get flux masses, and only z0 is flat.", "certified (rank A = 3)"),
    ("F05", "MAJOR", "Even accepting the CFI on-shell gaugings, z0 is not in the span of the Stueckelberg shift vectors of a, h1, h2 (rank 2, zero Im S component), so it is not eaten under either reading.", "certified"),
    ("F06", "MAJOR", "H is exact (H = dB, B = -(h/4) sum omega_i); T_i -> T_i - i h/4 maps the h-family to H = 0, q' = -2, e_i' = h(h-4)/4, e0' = h^2(h-3)/8. The algebra is so(4), the cover is S3 x S3 (NK metric, tau^2 = 12).", "certified"),
    ("F07", "MAJOR", "Chirality: closed left-invariant 3-cycles on S3 x S3 have classes +-(1,0), +-(0,1), +-(1,1), so |I| <= 1 and three families cannot come from one intersection (scoped to left-invariant cycles). The toroidal Table spec numbers do not carry over.", "certified (lemma + exhaustive scan |n|,|m| <= 3)"),
    ("F08", "MINOR", "Quantization: section 6.2 obeys Q-even but not Q-8 (m = 4, b_ij = 4); X24A's 'units of 8' applies to section 6.1, not 6.2.", "certified"),
    ("F09", "MINOR", "g_s and curvature pass the frozen thresholds only for h >= 96 (g_s ~ h^-1/2, alpha' R6 ~ 1/h); at the primary h = 8, g_s = 0.528 and alpha' R6/6 = 0.615.", "numerical"),
    ("F10", "MINOR", "Table spec's b-c Higgs is a non-chiral (I = 0) entry; every chiral entry is reproduced by the toroidal formula.", "certified"),
    ("F11", "VERIFIED_PASS", "Jacobi (12 CFI constraints and the full identity), unimodularity, dH = 0, all four tadpoles at every grid h, the smeared 3-form Bianchi identity, D-term calibration of every stack, all 14 real F-terms exactly (symbolic h), V0 = CFI cosmo2, BF (min m^2 L^2 = -2), two-route mass agreement, curvature calibration V_omega = -(1/16) e^{2 phi4} R6.", "certified / numerical"),
    ("F12", "VERIFIED_PASS", "Controls: P1 DGKT {88,70},{18,10}x3 with vol ~ n^(3/2), e^-phi ~ n^(3/4); P2 FHI {(47+-sqrt159)/3, 4+-sqrt6, -2, 0} (also as the S3-singlet sector of the full 7-field model); P3 round S3 and flat T6; N1 and N2 rejected (CONSISTENCY-FAIL); N3 detected (AXION-UNLIFTED).", "numerical (100+ digits) and certified"),
    ("F13", "OPEN", "Lifting mechanisms M1 (Stueckelberg via a calibrated D6 stack on S3_1 + image), M2 (E2 on S3_1/S3_2, S_E2 = 4 pi^3 r^3/g_s), M3 (gaugino condensation); uplift (G21); non-left-invariant cycles; quotients beyond the Z2 x Z2 rotations; C2-C5 and M02.", "open"),
]


def tally(findings):
    t = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for _, sev, _, _ in findings:
        t[sev] += 1
    return t


NEXT = {"computation": "Exact C1 screen of the same CFI Z2xZ2 metric-flux ansatz on its nilpotent and solvable Jacobi branches "
                       "(including the Iwasawa class of 2107.00019, the double T-dual of DGKT with L_KK^2/L_H^2 ~ n^-b): "
                       "F-term solution, the kernel of A (massless axions), BF, and m_KK L scaling, with this folder's calibrated code.",
        "cost": "<= 1 CPU core-hour, $0 remote",
        "why": "On S3 x S3 the KK bound 4 is flux-independent, so no flux choice on this background can pass C1; only a branch with R6 <= 0 "
               "or a nilpotent algebra can evade it, and 2107.00019 shows such branches can be scale-separated."}


def build_outputs(rec, geo, ctr, matrix, log):
    C = rec["checks"]
    ev = vd.evaluate(C)
    rows = rec["vacuum_rows"]
    prim = [r for r in rows if r["h"] == checks.H_PRIMARY][0]
    ctrl_prim = [c for c in rec["control_rows"] if c["h"] == checks.H_PRIMARY][0]
    minimum = {
        "track": TRACK, "model": "CFI section 6.2 (hep-th/0506066v3), K = -log(S+Sbar) - sum log(U+Ubar) - sum log(T+Tbar), W = eq. (wa)",
        "fluxes_primary": cm.cfi_fluxes(checks.H_PRIMARY), "flux_family": "m = 4, a_i = 16, b_ij = 4 (i != j), b_ii = -4, h_i = h, q_i = h - 2, h0 = -12 h, e0 = e_i = 0",
        "exact_certificate": C["G07"]["exact"], "n_real_fterms_zero_mod_ideal": C["G07"]["n_residues_zero"],
        "field_redefinition_H_to_zero": C["G06"]["field_redefinition"],
        "primary_h": checks.H_PRIMARY,
        "primary": {k: prim[k] for k in ("lam", "lam0", "t", "v", "s", "sigma", "u", "mu", "V0", "V0_cosmo2", "fterm_max_abs", "g_s", "e_phi4", "vol_t1t2t3", "cubic_roots")},
        "per_h": [{k: r[k] for k in ("h", "lam", "lam0", "t", "v", "s", "sigma", "u", "V0", "V0_vs_cosmo2", "fterm_max_abs", "g_s", "vol_t1t2t3", "n_admissible_roots")} for r in rows],
        "lambda0_to_1_limit": {"lam": "80^(-1/3) = " + s(mp.mpf(80) ** (-mp.mpf(1) / 3), 30),
                               "note": "lam0 = 1 - 2/h -> 1 as h -> infinity; CFI eq. stum value (10)^(2/3)/20 equals 80^(-1/3)"},
    }
    spectrum = {
        "track": TRACK, "primary_h": checks.H_PRIMARY, "units": "m^2 L^2, L^2 = 3/|V0|, canonical normalisation",
        "real_field_order": ["Re S", "Im S", "Re U1", "Im U1", "Re U2", "Im U2", "Re U3", "Im U3", "Re T1", "Im T1", "Re T2", "Im T2", "Re T3", "Im T3"],
        "canonical_mass_matrix_primary": matrix,
        "m2L2_direct_primary": prim["m2L2_direct"], "m2L2_fermion_primary": prim["m2L2_fermion"],
        "mus_primary": prim["mus"], "mus_singlet_primary": prim["mus_singlet"], "mus_doublet_primary": prim["mus_doublet"],
        "multiplet_rule": "m^2 L^2 = mu^2 + mu - 2 and mu^2 - mu - 2 (Delta = 2 + mu, 1 + mu)",
        "zero_mode": {"direction_ImS_ImU": prim["zero_mode_direction_ImS_ImU"], "exact_vector": C["G14"]["z0"],
                      "exact_certificate": "W(S + i e, U_k - 4 i e, T) - W = 0 identically", "partner_m2L2": "-2 (mu = 1)"},
        "bf": {"bound": -2.25, "min_over_grid": C["G16"]["min_m2L2_over_grid"]},
        "route_agreement_max": C["G13"]["max_route_disagreement"],
        "per_h": [{"h": r["h"], "m2L2": [sh(x, 22) for x in r["m2L2_direct"]], "n_zero": r["n_zero_modes_numerical"],
                   "min": sh(r["min_m2L2"], 22), "route_agreement": r["route_agreement"]} for r in rows],
        "stueckelberg": C["G14"], "closed_plus_open": "Literal gaugings (a, h1, h2) are inconsistent (A c' != 0) and their shift vectors "
                                                       "do not contain z0; b, c, o have c = 0 (no Stueckelberg); closed stacks wrap rigid S3 (b1 = 0, no Wilson-line or deformation moduli).",
        "lambda0_one_full_model": {k: ctr["P2"][k] for k in ("full_7field_singlet_m2L2", "full_7field_doublet_m2L2", "full_7field_singlet_vs_fhi_max_dev")},
    }
    control = {
        "track": TRACK, "G18": C["G18"], "G19": C["G19"], "per_h": rec["control_rows"],
        "geometry": geo["kk_geometry"], "curvature_calibration": geo["calibration"], "P3": geo["P3_round_S3_flat_T6"],
        "kk_formula": "m_KK^2 L^2 = 6 (mu1^2/R6)(|V_R|/|V0|); mu1^2/R6 = 3/10 exactly; V_R/V0 = (100/3) lam/(16 lam + lam0 - 1)",
        "dgkt_type_family": {"exists_for_gs_and_volume": True, "exists_for_scale_separation": False,
                             "statement": "h is a parametric family (g_s ~ h^-1/2, t ~ h, alpha' R6 ~ 1/h) but m_KK L stays below 2 for every flux: no DGKT-type scale separation."},
        "lifting_mechanisms": C["G17"]["lifting_mechanisms"],
    }
    results = {
        "track": TRACK, "branch": BRANCH, "base_commit": checks.GATE["base_commit"],
        "check_status": {k: v["status"] for k, v in C.items()},
        "checks": C, "grades": ev["grades"], "primary_verdict": ev["primary_verdict"],
        "verdict_classes": ev["verdict_classes"], "recommendation": ev["recommendation"], "recommendation_scope": ev["scope"],
        "controls": ctr, "controls_all_pass": all(v["pass"] for v in ctr.values()),
        "findings": [{"id": i, "severity": sv, "text": tx, "basis": b} for i, sv, tx, b in FINDINGS],
        "severity_tally": tally(FINDINGS),
        "task_verdicts": {
            "task1": "VERIFIED_PASS: exact SUSY AdS point (14 real F-terms vanish mod the cubic, symbolic h); 14 masses in AdS units, one exact zero mode z0; BF-stable; D6 sector fails closure/off-shell FW for a, h1, h2.",
            "task2": "X24A axion CONFIRMED massless at leading order (exact shift symmetry, A rank 3); lifting OPEN (M1-M3); m_KK L = 1.984 at h = 8, sup 2; g_s ~ h^-1/2; no scale-separated DGKT-type family.",
            "task3": "%s (classes %s); chirality %s (scoped); %s." % (ev["primary_verdict"], ", ".join(ev["verdict_classes"]), ev["grades"]["chirality"], ev["recommendation"]),
        },
        "headline": {"lam_primary": sh(prim["lam"], 30), "lam0_primary": sh(prim["lam0"], 10), "m2L2_primary": [sh(x, 16) for x in prim["m2L2_direct"]],
                     "n_massless": C["G15"]["count"], "z0": C["G14"]["z0"], "mKK2L2_primary": sh(ctrl_prim["m_KK2_L2"], 20),
                     "mKK2L2_sup": 4, "g_s_primary": sh(ctrl_prim["g_s"], 16), "curv_primary": sh(ctrl_prim["alphaprime_R6_over_6"], 16),
                     "first_control_h": C["G19"]["first_passing_h"], "E2_action_primary": sh(ctrl_prim["E2_action_S3"], 16),
                     "max_abs_intersection_cover": C["G20"]["cover_scan"]["max_abs_intersection"]},
        "next_computation": NEXT,
        "core_link": {"link": "Core Link 3, C1 (Blocker 1)",
                      "movement": "scoped negative: route c (literal CFI 6.2 and its whole flux family on S3 x S3) is not a C1 witness at leading order",
                      "mechanism": "exact shift symmetry along ker A (unlifted axion), flux-independent KK bound m_KK^2 L^2 <= 4, non-closed D6 stacks"},
        "open": ["uplift (G21)", "C2", "C3", "C4", "C5", "M02", "M1-M3 lifting", "non-left-invariant chirality", "general quotients"],
        "budget": {"cap_core_hours": 3.0, "remote_usd": 0, "jobs": log},
    }
    handoff = {
        "track": TRACK, "branch": BRANCH, "primary_verdict": ev["primary_verdict"], "verdict_classes": ev["verdict_classes"],
        "grades": ev["grades"], "recommendation": ev["recommendation"],
        "c1_witness": False, "axion_massless_leading_order": C["G15"]["count"] > 0, "axion_direction_ImS_ImU": C["G14"]["z0"],
        "n_massless_physical": C["G15"]["count"], "lam_primary": sh(prim["lam"], 30),
        "m2L2_primary_min": sh(prim["min_m2L2"], 16), "mKK2L2_primary": sh(ctrl_prim["m_KK2_L2"], 20), "mKK2L2_supremum": 4,
        "mu1sq_over_R6": geo["kk_geometry"]["mu1sq_over_R6"], "VR_over_V0_formula": "(100/3) lam/(16 lam + lam0 - 1)",
        "g_s_primary": sh(ctrl_prim["g_s"], 16), "first_control_h": C["G19"]["first_passing_h"],
        "failing_stacks_G11": C["G11"]["failing"], "algebra": C["G02"]["algebra"],
        "chirality_max_abs_intersection_cover": C["G20"]["cover_scan"]["max_abs_intersection"],
        "controls_all_pass": all(v["pass"] for v in ctr.values()),
        "severity_tally": tally(FINDINGS), "next_computation_cost": NEXT["cost"],
        "C2_C5_M02": "OPEN", "uplift": "OPEN", "remote_usd": 0, "push_or_pr": False,
    }
    return minimum, spectrum, control, results, handoff


def main():
    p = common.path("compute.tsv")
    if os.path.exists(p):
        os.remove(p)
    log = []
    rec = run_job("literal_record_grid", job_literal, log)
    geo = run_job("geometry_kk_calibration", job_geometry, log)
    ctr = run_job("controls_P1_P2_N1_N2_N3", job_controls, log)
    mat = run_job("primary_mass_matrix", primary_matrix, log)
    outs = build_outputs(rec, geo, ctr, mat, log)
    for name, obj in zip(("minimum.json", "spectrum.json", "control.json", "results.json", "wave24_handoff.json"), outs):
        common.dump_json(name, obj)
    tot = sum(j["cpu_s"] for j in log)
    print("verdict:", outs[3]["primary_verdict"], outs[3]["verdict_classes"], outs[3]["recommendation"])
    print("controls pass:", {k: v["pass"] for k, v in ctr.items()})
    print("cpu seconds:", round(tot, 1))


if __name__ == "__main__":
    main()
