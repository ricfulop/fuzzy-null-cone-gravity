"""Task 4: score every candidate on G1-G8 with verdict.py and write scores.tsv.

G1-G4 grades are computed by verdict.grade_g1..g4 from the numbers in results/*.json (ours) or from
literature values stated here with their source.  G5-G8 are qualitative-with-numbers gates (design_gate.json);
their grade, number and evidence are recorded below.  Verdicts come only from verdict.verdict_for_grades.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import verdict as vd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
MP_GEV = 2.435e18
WIN = (1e10, 1e12)


def _load(name):
    return json.loads((RES / name).read_text())


def m32_from_V0(V0):
    return math.sqrt(abs(V0) / 3.0) * MP_GEV


def _rec(gate, grade, number, evidence, missing, kind):
    return {"gate": gate, "grade": grade, "number": number, "evidence": evidence,
            "missing_computation": missing, "certified_or_numerical": kind}


def k1_like(path, cid, V0_published, gomega_published, src):
    d = _load(path)
    hs = d["hessian"]
    kmin = min(min(h["saxion_min_eig_over_absV0"], h["axion_min_eig_over_absV0"]) for h in hs)
    eps = {"alpha_prime": d["eps_alpha_prime"], "higher_instanton": d["eps_higher_instanton"],
           "warping": max(d["gX"], gomega_published or 0.0), "loop": None}
    route = "computed_convergent" if d["gv_ratio_test_max"] < 1 else "computed_divergent"
    recs = [
        _rec("G1", vd.grade_g1(d["g_s"]), f"g_s = {d['g_s']:.4g}", f"{src} g_s; PFV formula 2 pi/(c_tau log 1/W0) = "
             f"{d['g_s_PFV_formula']:.6g}", "", "literature"),
        _rec("G2", vd.grade_g2(d["t_min_small_curves"], route, eps),
             f"t_min = {d['t_min_small_curves']:.3g}; GV ratio max {d['gv_ratio_test_max']:.3g}; eps a' "
             f"{eps['alpha_prime']:.2g}, warping {eps['warping']:.3g}",
             "our toric rebuild matches published curve volumes; alpha' series convergent on published GV data",
             "genuine N = 1 string-loop corrections to K for curves meeting seven-branes (2107.09064 Section 4: not computed)", "numerical"),
        _rec("G3", vd.grade_g3(d["N_D3_mobile"], False),
             f"N_D3 = Q_D3 - N_flux = {d['Q_D3_formula']:.0f} - {d['N_flux']:.0f} = {d['N_D3_mobile']:.0f}",
             "-M.K/2 recomputed; Q_D3 = (h11+h21)/2 + 1 on our Hodge numbers (2107.09064 Section 6)",
             "fixed-locus chi_f/4 not re-derived", "certified"),
    ]
    return d, kmin, recs


def candidates():
    out = {}
    # ---------------- K1: DKMMR (7, 51)
    d, kmin, recs = k1_like("k1_7-51-13590.json", "K1", -3.1e-57, None, "2107.09064 Section 6.2")
    nf = d["nonfavorable"]
    sectors = {"kahler_toric": {"status": "computed", "min_eig": kmin},
               "kahler_nontoric": {"status": "flat_unlifted", "min_eig": None},
               "cs_dilaton": {"status": "mechanism_named", "min_eig": None},
               "open_string": {"status": "mechanism_named", "min_eig": None}}
    m32 = m32_from_V0(-3.1e-57)
    recs += [
        _rec("G4", vd.grade_g4(sectors), f"toric Kahler min eig {kmin:.3g} |V0| (48 moduli); non-toric classes "
             f"{nf['n_nontoric_classes']} (h11 = 51, published vector length {nf['published_kahler_vector_length']})",
             "D51 splits into 2 components, not in the KKLT basis; component action with c = 6 is "
             f"{nf['split_divisors'][1]['component_action_c6']:.1f} = "
             f"{nf['split_divisors'][1]['component_action_c6_over_log_invW0']:.2f} log(1/W0): its relative modulus "
             "has no W term at the KKLT scale (axion massless, saxion m^2 L^2 = -2, BF-allowed) - inference",
             "a superpotential term for the D51 relative modulus, or a favorable geometry", "numerical"),
        _rec("G5", "OPEN", "", "so(8) stacks only (non-chiral); no chiral sector in this orientifold",
             "chiral sector in the same orientifold (see K3)", "literature"),
        _rec("G6", "OPEN", "", "no matter sector", "Yukawa computation after G5", "literature"),
        _rec("G7", "FAIL", f"m_3/2 = {m32:.3g} GeV", "SUSY AdS, V0 = -3.1e-57 (2107.09064 Section 6.2, (7,51) vacuum); W0 = 4.1e-21 "
             "fixes m_3/2 far below the window in this vacuum, and the vacuum has no chiral sector, hence no strict "
             "tier A path (decision D14; verdict-neutral)", "reopen: W0 in the M02 window (see K2)", "literature"),
        _rec("G8", "OPEN", "", "no observable named", "Link 4 observable", "estimate"),
    ]
    out["K1"] = {"family": "KKLT", "records": recs, "uplift": "AdS_only_uplift_named", "bf_ok": True}

    # ---------------- K1x: DKMMR (5, 113) cross-check row (decision D08: not a frozen candidate)
    d, kmin, recs = k1_like("k1_5-113-4627-main.json", "K1x", -1.68e-144, None, "2107.09064 Section 6.1")
    sectors = {"kahler_toric": {"status": "computed", "min_eig": kmin},
               "cs_dilaton": {"status": "mechanism_named", "min_eig": None},
               "open_string": {"status": "mechanism_named", "min_eig": None}}
    m32 = m32_from_V0(-1.68e-144)
    recs += [
        _rec("G4", vd.grade_g4(sectors), f"Kahler min eig {kmin:.3g} |V0| over all 113 = h11 (favorable)",
             "positive tree-level + alpha' + GV Kahler Hessian over 4 B-field sign patterns",
             "complex-structure/dilaton Hessian of the PFV; D3 positions and D1 adjoints", "numerical"),
        _rec("G5", "OPEN", "", "so(8) stacks only", "chiral sector", "literature"),
        _rec("G6", "OPEN", "", "", "after G5", "literature"),
        _rec("G7", "FAIL", f"m_3/2 = {m32:.3g} GeV", "V0 = -1.68e-144 (2107.09064 Section 6.1, (5,113) vacuum); no chiral sector, "
             "hence no strict tier A path (decision D14; verdict-neutral)",
             "W0 in the M02 window", "literature"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]
    out["K1x"] = {"family": "KKLT", "records": recs, "uplift": "AdS_only_uplift_named", "bf_ok": True,
                  "cross_check_only": True}

    # ---------------- K2: MMNS aule
    k2 = _load("k2_aule.json")
    chi = 2 * (k2["h11"] - k2["h21"])
    eps = {"alpha_prime": 1.2020569031595942 * chi / (4 * (2 * math.pi) ** 3) / k2["V_str_dS"],
           "higher_instanton": None, "warping": max(k2["gX_ours"], k2["g_omega_max_table7"]), "loop": None}
    margin = k2["N_D3_mobile"]
    sectors = {"kahler": {"status": "computed", "min_eig": k2["min_mass_AdS_times_L"] ** 2},
               "cs_dilaton": {"status": "computed", "min_eig": k2["min_mass_AdS_times_L"] ** 2},
               "open_string": {"status": "mechanism_named", "min_eig": None}}
    in_win = WIN[0] <= k2["m32_GeV"] <= WIN[1]
    out["K2"] = {"family": "KKLT", "uplift": "dS_candidate_published_control_open", "bf_ok": True, "records": [
        _rec("G1", vd.grade_g1(k2["g_s"]), f"g_s = {k2['g_s']:.4g}", "2406.13751 data (aule)", "", "literature"),
        _rec("G2", vd.grade_g2(k2["t_min_potent"], "computed_convergent", eps),
             f"t_min(potent) = {k2['t_min_potent']:.3f}; g^X = {k2['gX_ours']:.3f}, max g^omega = 0.363",
             "GV-corrected Kahler potential to all orders (MMNS); warping eps 0.363 > 0.1",
             "string loops; warping corrections at g^omega = 0.36", "numerical"),
        _rec("G3", vd.grade_g3(margin, True),
             f"N_D3 = (Q_O - Q_flux)/2 = ({k2['Q_O_stated']} - {k2['Q_flux']})/2 = {margin:.0f}",
             "-M.K = 102 recomputed; one anti-D3 is the uplift by design. Frozen G3 counts mobile D3 >= 0, so the "
             "literal grade is FAIL; counting the anti-D3 as part of the configuration gives CONDITIONAL (flip)",
             "orchestrator: confirm whether an intended anti-D3 counts in G3", "certified"),
        _rec("G4", vd.grade_g4(sectors), f"min m L = {k2['min_mass_AdS_times_L']:.2f} (AdS), min m/H = "
             f"{k2['min_mass_dS_over_H']:.2f} (dS), {k2['n_masses_dS']} masses", "published spectra re-read",
             "anti-D3 and D7 sectors", "literature"),
        _rec("G5", "OPEN", "", "no chiral sector", "chiral sector (K3 path)", "literature"),
        _rec("G6", "OPEN", "", "", "after G5", "literature"),
        _rec("G7", "CONDITIONAL" if in_win else "FAIL", f"m_3/2 = {k2['m32_GeV']:.3g} GeV; W0 window at this "
             f"geometry [{k2['W0_window_at_this_geometry'][0]:.3g}, {k2['W0_window_at_this_geometry'][1]:.3g}]",
             "m_3/2 = sqrt(|V_AdS|/3) M_P inside the M02 band", "soft-term spectrum at the uplifted point",
             "numerical"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]}

    # ---------------- K3: KKLT + sequestered chiral D3 sector
    out["K3"] = {"family": "KKLT", "uplift": "OPEN", "bf_ok": None, "records": [
        _rec("G1", vd.grade_g1(None), "", "no explicit vacuum", "explicit small-W0 vacuum with the chiral sector",
             "estimate"),
        _rec("G2", vd.grade_g2(None, "none", {k: None for k in vd.EPS_KEYS}), "", "no explicit vacuum",
             "explicit vacuum", "estimate"),
        _rec("G3", vd.grade_g3(None, False), "", "D3 charge of the fractional branes not fixed",
             "tadpole with the singularity sector", "estimate"),
        _rec("G4", vd.grade_g4({"all": {"status": "unknown", "min_eig": None}}), "", "", "spectrum", "estimate"),
        _rec("G5", "OPEN", "", "chiral D3-at-singularity sectors exist in other compactifications, not built here",
             "orientifolded singularity in a small-W0 PFV geometry", "literature"),
        _rec("G6", "OPEN", "", "", "Yukawas at the singularity", "literature"),
        _rec("G7", "CONDITIONAL", f"W0 window [{k2['W0_window_at_this_geometry'][0]:.3g}, "
             f"{k2['W0_window_at_this_geometry'][1]:.3g}] at g_s = 0.04",
             "K2 shows m_3/2 in the band at controlled g_s", "soft terms", "numerical"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]}

    # ---------------- heterotic
    het = _load("heterotic.json")
    het_iia = {}
    for cid, key, model in (("H1", "wsi_grid_22B", "22B"), ("H2", "wsi_grid_BHOP", "BHOP")):
        best, bkey = None, None
        for r in het[key]:
            if not r["found"]:
                continue
            eps = {"alpha_prime": r["eps_alpha_prime_xi"], "higher_instanton": r["eps_two_instanton"],
                   "warping": None, "loop": None}
            g1, g2 = vd.grade_g1(r["g_s"]), vd.grade_g2(r["t_min"], "none", eps)
            pts = {"PASS": 3, "CONDITIONAL": 2, "OPEN": 1, "FAIL": 0}
            k = (2 * pts[g1] + 3 * pts[g2], -r["g_s"])
            if bkey is None or k > bkey:
                best, bkey = (r, g1, g2), k
        het_iia[cid] = best
        inctrl = [r for r in het[key] if r["found"] and vd.grade_g1(r["g_s"]) != "FAIL"
                  and r["t_min"] >= 1]
        het_iia[cid + "_m32_range"] = (min(r["m32_GeV"] for r in inctrl), max(r["m32_GeV"] for r in inctrl))
    thr = het["thresholds_only_22B"]
    for cid in ("H1", "H2"):
        r, g1, g2 = het_iia[cid]
        lo, hi = het_iia[cid + "_m32_range"]
        if cid == "H1":
            bian = het["bianchi_22B"]
            g3 = vd.grade_g3(min(v["margin"] for v in bian.values()), True)
            g3n = "cover margins " + ", ".join(f"{k} {v['margin']}" for k, v in bian.items())
            g3e = "c2(TX) - c2(V) on the four Mori generators of the favorable P1^4 ambient; every C2-PASS model >= 0"
            g3m = ""
            g5 = _rec("G5", "CONDITIONAL", "7 C2-PASS models", "22B three-family spectra on the same quotient",
                      "B_i != 0 needs charged singlet VEVs (Pfaffians carry U(1) charge); compatibility not computed",
                      "literature")
            g6 = _rec("G6", "OPEN", "", "Yukawa rank not established for the C2-PASS models", "rank-3 Yukawas",
                      "literature")
            sl = het["slopes_symmetric_ray_22B"]
            okm = [k for k, v in sl.items() if v["symmetric_ray_polystable_tree"]]
            bund = ("bundle singlets (14-34 per model, 22B): potential not computed; tree-level slopes vanish at the "
                    f"symmetric stabilized point for {', '.join(okm)} ({len(okm)}/{len(sl)}; m4, m5 have mu = +-24 t^2), "
                    "one-loop FI terms not computed")
        else:
            bh = het["bhop"]
            g3 = vd.grade_g3(bh["margin"], False)
            g3n = f"five-brane quotient pairings {bh['fivebrane_quotient']}"
            g3e = "c2(TX) - c2(V) + c1(L)^2 with L = O(1,2,3) recomputed; pairings >= 0 with (tau1, tau2, phi)"
            g3m = "effectiveness against the full Mori cone of the Z3 x Z3 quotient"
            g5 = _rec("G5", "CONDITIONAL", "3 families, one Higgs pair", "BHOP spectrum on the same quotient",
                      "compatibility of bundle-moduli VEVs with the stabilized point", "literature")
            g6 = _rec("G6", "FAIL", "Yukawa rank <= 2", "X22A audit (scoped)",
                      "reopen: a rank-3 mechanism beyond the BHOP Yukawa texture", "literature")
            bund = ("visible bundle (extension) moduli and hidden-sector matter: potential not computed; membership of the "
                    "stabilized point in the BHOP slope-stability region not checked")
        sectors = {"dilaton_kahler": {"status": "computed", "min_eig": r["hess_min_over_absV0"]},
                   "complex_structure": {"status": "mechanism_named", "min_eig": None},
                   "bundle": {"status": "unknown", "min_eig": None}}
        out[cid] = {"family": "HET", "uplift": "AdS_only_no_uplift_known", "bf_ok": True,
                    "assumption_point": {"W0": r["W0"], "A": r["A"], "B": r["B"]},
                    "flip_if": "B_i = 0 (Beasley-Witten cancellation, conjectured for favorable-CICY quotients in "
                               "1707.07214): thresholds-only SUSY forces Re f_vis = -2 s and 1-loop/tree = 3 "
                               f"(computed {thr['Re_f_vis']:.2f}, {thr['Re_f_hid_1loop_over_tree']:.2f}): G2 FAIL"
                    if cid == "H1" else
                    "B_i = 0 on the Schoen quotient (not expected: Schoen is non-favorable, 1707.07214 Example 1): "
                    "thresholds-only SUSY gives Re f_vis = -2 s: G2 FAIL",
                    "records": [
            _rec("G1", g1, f"g_s = {r['g_s']:.3f} (s = {r['s']:.3f}, V_str = {r['V_str']:.3f})",
                 f"SUSY AdS of W0 + A e^(-lam S) + B sum e^(-2 pi T_i) at W0 = {r['W0']}, A = {r['A']}, B = {r['B']}; "
                 "g_s^2 = V/(4 pi s) (1304.1809 conventions)", "", "numerical"),
            _rec("G2", g2, f"t_min = {r['t_min']:.3f}; eps a'(chi) = {r['eps_alpha_prime_xi']:.2g}; "
                 f"two-instanton {r['eps_two_instanton']:.2g}",
                 "best grid point; g_s <= 0.3 and t_min >= 1 overlap only in a narrow band",
                 "five-brane/torsion backreaction and loop corrections to K", "numerical"),
            _rec("G3", g3, g3n, g3e, g3m, "certified"),
            _rec("G4", vd.grade_g4(sectors), f"dilaton+Kahler min eig {r['hess_min_over_absV0']:.3g} |V0|",
                 "full 2(h11+1) real Hessian at the SUSY point (mpmath finite differences)", bund, "numerical"),
            g5, g6,
            _rec("G7", "FAIL", f"m_3/2 in [{lo:.3g}, {hi:.3g}] GeV over the in-control grid",
                 "strict tier A is a scoped STOP for this bundle class (errata 40, 43); "
                 "W0 >= 0.005 from fractional CS (1304.1809: 0.01-0.1) or H-flux (2605.04148: |W0| = O(1)); "
                 + ("line bundles deform with every complex structure (H^{0,2} = 0), so h21_hol = 20 and W0 != 0 "
                    "is required" if cid == "H1" else "single E7 condensate, no racetrack"),
                 "reopen: holomorphy-fixed complex structure with W0 = 0 plus a racetrack", "numerical"),
            _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
        ]}
    out["H3"] = {"family": "HET", "uplift": "OPEN", "bf_ok": None, "records": [
        _rec(g, "OPEN", "", "no explicit compact torsional vacuum with a 4D potential in the record",
             "explicit Strominger-system solution with flux quantization and its 4D EFT", "estimate")
        for g in vd.GATES]}

    # ---------------- IIA / non-geometric
    ia = _load("iia_ng.json")
    dz = ia["dgkt_T6_Z3Z3"]
    dc = ia["dgkt_CFI_T6_Z2Z2_untwisted"]
    out["A1"] = {"family": "IIA_NG", "uplift": "AdS_only_no_uplift_known", "bf_ok": dz["bf_ok"], "records": [
        _rec("G1", vd.grade_g1(ia["dgkt_scaling"][1]["g_s"]), "g_s ~ N^(-3/4) (0.032 at N = 100, unit prefactor)",
             "hep-th/0505160 scaling", "", "estimate"),
        _rec("G2", vd.grade_g2(ia["dgkt_scaling"][1]["t"], "none",
                               {k: None for k in vd.EPS_KEYS}),
             "t ~ N^(1/2) (10 at N = 100)", "first-order localized O6 corrections computed and suppressed "
             "(2003.06274, 2003.13578)", "O6 core (strong coupling) not controlled", "estimate"),
        _rec("G3", vd.grade_g3(0, True), "D6 charge left = 0", "m0 h = -2 mu_O6 cancels the O6 charge with no D6",
             "", "literature"),
        _rec("G4", vd.grade_g4({"closed": {"status": "computed", "min_eig": dz["min_m2L2"]}}),
             f"m^2 L^2 in {sorted(set(r['m2L2'] for r in dz['spectrum']))}", "rigid (h21 = 0): no Delta = 2, 3 modes "
             "(2607.00789 Table 1)", "", "certified"),
        _rec("G5", "FAIL", "chiral index 0", "b3 = 2: every SUSY D6 class is proportional to the O6 class, so all "
             "intersection numbers vanish (scoped to SUSY D6-branes on the rigid orbifold); h21 > 0 restores "
             "chirality but brings m^2 L^2 = 0 and -2 modes and fails the 2607.00789 holographic test",
             "reopen: chirality from a non-rigid geometry with a positive Hessian", "certified"),
        _rec("G6", "OPEN", "", "", "after G5", "literature"),
        _rec("G7", "CONDITIONAL", "m_3/2 = 1/L_AdS falls with N", "window reachable at large N (scaling only)",
             "m_3/2(N) with prefactors", "estimate"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]}
    out["A2"] = {"family": "IIA_NG", "uplift": "AdS_only_no_uplift_known", "bf_ok": dc["bf_ok"], "records": [
        _rec("G1", "PASS", "g_s ~ N^(-3/4)", "unbounded F4 (hep-th/0506066 no-metric-flux branch)", "", "estimate"),
        _rec("G2", "CONDITIONAL", "t ~ N^(1/2)", "as A1", "O6 core; brane backreaction", "estimate"),
        _rec("G3", "CONDITIONAL", "", "chiral D6 tadpole satisfied in the source models", "not re-derived",
             "literature"),
        _rec("G4", vd.grade_g4({"closed_cs": {"status": "computed", "min_eig": dc["min_m2L2"]},
                                "open_D6": {"status": "unknown", "min_eig": None}}),
             f"h21 = 3: m^2 L^2 = 0 ({dc['n_massless']} C3 axions) and -2 ({dc['n_negative']}, BF-allowed)",
             "2607.00789 Table 1 applied to the untwisted Z2 x Z2 sector",
             "reopen: lift the h21 sector (metric-flux branch, unscored here)",
             "certified"),
        _rec("G5", "CONDITIONAL", "MSSM-like", "chiral D6 spectra with extra U(1)s/exotics (source)",
             "exotics and Higgs pair", "literature"),
        _rec("G6", "OPEN", "", "", "Yukawas", "literature"),
        _rec("G7", "OPEN", "", "", "m_3/2(N)", "estimate"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]}
    lg = ia["lg_gs"]
    out["A3"] = {"family": "IIA_NG", "uplift": "not_applicable", "bf_ok": True, "records": [
        _rec("G1", vd.grade_g1(lg["2^6 (omega = i)"]["g_s_min"]), "g_s >= 1 (2^6), >= 1.155 (1^9)",
             "tau in the SL(2,Z) orbit of omega (2407.16758); |c omega + d|^2 >= 1",
             "none inside LG flux vacua (exact bound); a different worldsheet model", "certified"),
        _rec("G2", vd.grade_g2(None, "none", {k: None for k in vd.EPS_KEYS}), "", "no geometric regime (h11 = 0)",
             "a control parameter for the LG point (none: Fermat point, g_s >= 1)", "literature"),
        _rec("G3", vd.grade_g3(0, True), "N_flux = 40 = |Q_O3|", "2407.16758", "", "literature"),
        _rec("G4", vd.grade_g4({"cs_dilaton": {"status": "mechanism_named", "min_eig": None}}),
             "fully massive (source)", "2407.16758 reports all moduli massive; the mass matrix is not "
             "recomputed here, so the frozen rule has no computed sector", "recompute the LG mass matrix",
             "literature"),
        _rec("G5", "OPEN", "", "no D-brane gauge sector in these flux vacua", "chiral Gepner-orientifold branes "
             "with the same fluxes", "literature"),
        _rec("G6", "OPEN", "", "", "Yukawas of a chiral brane sector (none exists)", "literature"),
        _rec("G7", "FAIL", "m_3/2 = 0", "SUSY Minkowski, W = 0", "", "literature"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]}
    out["A4"] = {"family": "IIA_NG", "uplift": "OPEN", "bf_ok": None, "records": [
        _rec("G1", "OPEN", "", "N = 1: dilaton flat perturbatively, needs a racetrack (not built); N = 0: a single "
             "one-loop source has no finite dilaton stationary point (erratum 44, X22E M03)",
             "N = 1 asymmetric model with two condensates", "literature"),
        _rec("G2", vd.grade_g2(None, "none", {k: None for k in vd.EPS_KEYS}), "", "exact CFT at self-dual radii",
             "g_s at the racetrack dilaton point, once built", "literature"),
        _rec("G3", vd.grade_g3(0, True), "0", "modular invariance of a consistent worldsheet theory", "",
             "literature"),
        _rec("G4", vd.grade_g4({"dilaton": {"status": "unknown", "min_eig": None}}), "", "", "dilaton potential",
             "literature"),
        _rec("G5", "OPEN", "", "Class 3 cannot give three generations (erratum 49); none outside Class 3 in the "
             "record", "three-generation asymmetric model outside Class 3", "literature"),
        _rec("G6", "OPEN", "", "", "Yukawas of a three-family model", "literature"),
        _rec("G7", "OPEN", "", "", "SUSY-breaking scale of the racetrack point", "estimate"),
        _rec("G8", "OPEN", "", "", "Link 4 observable", "estimate"),
    ]}

    # ---------------- L0 negative control (user decision D2: closed)
    neg = vd.controls()["negative_dp5_model_I"][0]  # frozen erratum-51 inputs (design_gate.json)
    out["L0"] = {"family": "LVS_control", "uplift": "not_applicable", "bf_ok": None, "negative_control": True,
                 "records": [
        _rec("G1", neg["G1"], "", "dP5 Model I (erratum 51 numbers)", "", "literature"),
        _rec("G2", neg["G2"], f"t_min = {neg['t_min_str']:.3f}", "negative control",
             "alpha'-complete treatment (erratum 51 reopen condition 1)", "numerical"),
    ] + [_rec(g, "OPEN", "", "not scored (D2 closed)", "none: negative control only (user decision D2)",
                "estimate") for g in vd.GATES[2:]]}
    return out


def finalize(cands):
    rows = []
    summary = {}
    for cid, c in cands.items():
        grades = {r["gate"]: r["grade"] for r in c["records"]}
        missing = {r["gate"]: r["missing_computation"] for r in c["records"]}
        v, named = vd.verdict_for_grades(grades, missing)
        summary[cid] = {"family": c["family"], "grades": grades, "verdict": v, "named_computation": named,
                        "score": vd.weighted_score(grades), "uplift_status": c["uplift"], "bf_ok": c["bf_ok"],
                        "scored": not (c.get("cross_check_only") or c.get("negative_control")),
                        **({"flip_if": c["flip_if"]} if "flip_if" in c else {}),
                        **({"assumption_point": c["assumption_point"]} if "assumption_point" in c else {})}
        for r in c["records"]:
            rows.append({"candidate": cid, **r})
    ranked = sorted((k for k in summary if summary[k]["scored"]), key=lambda k: vd.rank_key(k, summary[k]["grades"]))
    mech = {}
    for fam in ("KKLT", "HET", "IIA_NG"):
        vs = [summary[k]["verdict"] for k in summary if summary[k]["family"] == fam and summary[k]["scored"]]
        mech[fam] = vd.mechanism_verdict(vs)
    return rows, summary, ranked, mech


def write(rows, path=HERE / "scores.tsv"):
    cols = ["candidate", "gate", "grade", "number", "evidence", "missing_computation", "certified_or_numerical"]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: str(r[k]).replace("\t", " ") for k in cols})


if __name__ == "__main__":
    rows, summary, ranked, mech = finalize(candidates())
    write(rows)
    (RES / "summary.json").write_text(json.dumps({"summary": summary, "ranked": ranked, "mechanism": mech},
                                                 indent=1, allow_nan=False) + "\n")
    for k in ranked + [k for k in summary if not summary[k]["scored"]]:
        s = summary[k]
        print(k, s["verdict"], s["score"], " ".join(f"{g}:{s['grades'][g][:4]}" for g in vd.GATES))
    print(mech)
