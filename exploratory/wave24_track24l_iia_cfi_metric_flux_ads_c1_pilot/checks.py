"""Measured record of the frozen checks G01-G21 for the literal CFI 6.2 model and the negative controls.

Every status is computed from code in this folder; verdict.py grades the record with the frozen
thresholds of design_gate.json.
"""
from fractions import Fraction
import common
import mpmath as mp
import sympy as sp
import cfi_model as cm
import vacuum
import geometry
import chirality
import verdict as vd

GATE = common.load_json("design_gate.json")
TH = GATE["thresholds"]
H_GRID = GATE["conventions"]["flux_grid"]["h_values"]
H_PRIMARY = GATE["conventions"]["flux_grid"]["primary_h"]
DPS = 130


def s(x, n=40):
    return mp.nstr(x, n)


def f(x):
    return float(x)


# ------------------------------------------------------------- algebraic checks

def g01(fl):
    w = cm.structure_constants(fl["a"], fl["b"])
    jc = cm.jacobi_cfi(fl["a"], fl["b"])
    worst, viol = cm.jacobi_full(w)
    uni = cm.unimodular(w)
    ok = all(x == 0 for x in jc) and worst == 0 and all(x == 0 for x in uni)
    return {"status": "PASS" if ok else "FAIL", "cfi_constraints": jc, "full_jacobi_worst": worst,
            "n_full_violations": len(viol), "unimodular": uni}


def g02(fl):
    w = cm.structure_constants(fl["a"], fl["b"])
    K = cm.killing_form(w)
    diag = [K[i][i] for i in range(6)]
    offdiag = max(abs(K[i][j]) for i in range(6) for j in range(6) if i != j)
    neg_def = offdiag == 0 and all(x < 0 for x in diag)
    out = {"status": "RECORDED", "killing_diag": diag, "killing_offdiag_max": offdiag,
           "negative_definite": neg_def, "algebra": "so(4) = su(2)+su(2)" if neg_def else "not compact semisimple"}
    if neg_def and fl["a"][0] == 16:
        out["su2_su2_basis"] = "X_i = Z_i/8 + Z_(i+3)/16, Y_i = Z_i/8 - Z_(i+3)/16 (Z_i = 4(X_i+Y_i), Z_(i+3) = 8(X_i-Y_i))"
        out["basis_bracket_failures"] = geometry.verify_basis(16, 4, w)
        out["cover"] = "S3 x S3 (b2 = b4 = 0, b3 = 2)"
    return out


def g03(fl):
    w = cm.structure_constants(fl["a"], fl["b"])
    dH = cm.d(w, cm.h_form(fl))
    out = {"status": "PASS" if not dH else "FAIL", "dH_nonzero_terms": len(dH)}
    h = fl["h"][0]
    if fl["h0"] == -12 * h:
        out.update(geometry.h_exactness(h))
    return out


def source_current(fl, stacks=cm.STACKS):
    """Orientifold-even smeared source 3-form coefficients on (beta0, beta1, beta2, beta3)."""
    br = cm.tadpoles(fl, stacks)["brane_sums"]
    return [Fraction(br[0]) - 16] + [Fraction(x) for x in br[1:]]


def g04(fl_of_h, grid):
    rows = []
    ok_all = True
    for h in grid:
        fl = fl_of_h(h)
        tp = cm.tadpoles(fl)
        w = cm.structure_constants(fl["a"], fl["b"])
        flux = cm.rr_bianchi_flux(w, fl)
        coeffs, rem = cm.coords_in(flux, cm.BETA)
        J = source_current(fl)
        # 3-form Bianchi identity, smeared: (dF2 + m H)/2 + J = 0 component by component
        bi = [Fraction(coeffs[k]) / 2 + J[k] for k in range(4)]
        Jform = cm.add(*cm.BETA, scale=J)
        dJ = cm.d(w, Jform)
        ok = tp["zero"] and not rem and all(x == 0 for x in bi) and not dJ
        ok_all &= ok
        rows.append({"h": h, "residuals": tp["residuals"], "brane_sums": tp["brane_sums"],
                     "bianchi_3form_residual": [str(x) for x in bi], "flux_remainder_terms": len(rem),
                     "source_current_closed": not dJ, "ok": ok})
    return {"status": "PASS" if ok_all else "FAIL", "per_h": rows}


def g05(fl_of_h, grid):
    rows = []
    for h in grid:
        fl = fl_of_h(h)
        vals = [fl["m"], fl["h0"], fl["e0"]] + fl["a"] + [x for r in fl["b"] for x in r] + fl["h"] + fl["q"] + fl["e"]
        rows.append({"h": h, "Q_even": all(v % 2 == 0 for v in vals), "Q_8": all(v % 8 == 0 for v in vals)})
    prim = [r for r in rows if r["h"] == H_PRIMARY][0]
    fl = fl_of_h(H_PRIMARY)
    w = cm.structure_constants(fl["a"], fl["b"])
    periods = {name: cm.eval_form(cm.h_form(fl), cm.plane(wr))
               for name, wr in (("S3_1 (2,1)^3", ((2, 1),) * 3), ("S3_2 (2,-1)^3", ((2, -1),) * 3),
                                ("diagonal (1,0)^3", ((1, 0),) * 3))}
    return {"status": "PASS" if prim["Q_even"] else "FAIL", "per_h": rows,
            "Q_8_primary": prim["Q_8"], "H_periods_on_closed_S3_orbits_eta_units": periods}


def g06(fl):
    fr = geometry.field_redefinition()
    return {"status": "RECORDED", "H_class": "[H] = 0: H = dB with B = -(h/4) sum omega_i (left-invariant)",
            "field_redefinition": fr,
            "topological_fluxes": "b2 = b4 = 0 on S3 x S3, so F2 and F4 carry no cohomological quanta and [H] = 0; "
                                  "in the H = 0 frame the family is m = 4, q' = -2, e_i' = h(h-4)/4, e0' = h^2(h-3)/8: "
                                  "large h is large F4/F6, of which only F6 (and F0) is topological."}


# ------------------------------------------------------------- vacuum and spectrum

def vacuum_rows(fl_of_h, grid, cert):
    rows = []
    for h in grid:
        fl0, lam0, adm, allr = vacuum.admissible_roots(h, dps=DPS)
        if not adm:
            rows.append({"h": h, "admissible": False})
            continue
        lam = adm[0]
        r = vacuum.spectrum_at(h, lam, dps=DPS, with_hessian=True)
        P = r["point"]
        gs, e4, vol = vacuum.gs_and_volume(P)
        ms = r["m2L2_direct"]
        n_zero = sum(1 for x in ms if abs(x) < mp.mpf(10) ** -40)
        rows.append({
            "h": h, "admissible": True, "n_admissible_roots": len(adm), "cubic_roots": allr,
            "lam": s(lam), "lam0": s(P["lam0"]), "t": s(P["t"]), "v": s(P["v"]), "s": s(P["s"]),
            "sigma": s(P["sigma"]), "u": s(P["u"]), "mu": "0",
            "fterm_max_abs": s(r["fterm_max_abs"], 5), "V0": s(r["V0"]), "V0_cosmo2": s(r["V0_cosmo2"]),
            "V0_vs_cosmo2": s(abs(r["V0"] - r["V0_cosmo2"]), 5),
            "mus": [s(x) for x in r["mus"]],
            "mus_singlet": [s(x) for x in r["mus_singlet"]], "mus_doublet": [s(x) for x in r["mus_doublet"]],
            "s3_offblock_max": s(r["s3_offblock_max"], 5),
            "m2L2_direct": [s(x, 60) for x in ms], "m2L2_fermion": [s(x, 60) for x in r["m2L2_fermion_route"]],
            "route_agreement": s(r["route_agreement"], 5),
            "n_zero_modes_numerical": n_zero, "min_m2L2": s(min(ms)),
            "bf_margin": s(min(ms) + mp.mpf(9) / 4),
            "zero_mode_direction_ImS_ImU": [s(r["zero_mode_coordinate_direction"][k], 10) for k in (1, 3, 5, 7)],
            "zero_mode_eigenvalue": s(r["zero_mode_eigenvalue"], 5),
            "g_s": s(gs), "e_phi4": s(e4), "vol_t1t2t3": s(vol),
            "positive_saxions": bool(P["s"] > 0 and P["u"] > 0 and P["t"] > 0),
            "_raw": r,
        })
    return rows


def kk_and_control(rows):
    """G18/G19 at each grid point: m_KK^2 L^2 = 6 (mu1^2/R6) (|V_R|/|V0|) with V_R the omega^2 part."""
    mp.mp.dps = 50
    tau = 2 * mp.sqrt(3)
    out = []
    for row in rows:
        if not row.get("admissible"):
            continue
        r = row["_raw"]
        P = r["point"]
        fl = cm.cfi_fluxes(row["h"])
        t = P["t"]
        VR = geometry.v_omega_real(fl, P["s"], [P["u"]] * 3, [t] * 3)
        V0 = r["V0"]
        R6hat = mp.mpf(640) / (t * tau)
        mu1 = mp.mpf(192) / (t * tau)
        m2 = 6 * (mu1 / R6hat) * abs(VR) / abs(V0)
        analytic = 60 * P["lam"] / (16 * P["lam"] + P["lam0"] - 1)
        ratio_VR = VR / V0
        ratio_pred = mp.mpf(100) / 3 * P["lam"] / (16 * P["lam"] + P["lam0"] - 1)
        curv = R6hat / (4 * mp.pi ** 2) / 6
        r_l = mp.sqrt(t * (1 / tau + tau / 4)) / 4
        gs = mp.mpf(row["g_s"])
        out.append({"h": row["h"], "VR_over_V0": s(ratio_VR, 30), "VR_over_V0_formula": s(ratio_pred, 30),
                    "m_KK2_L2": s(m2, 30), "m_KK2_L2_formula_60lam": s(analytic, 30), "m_KK_L": s(mp.sqrt(m2), 20),
                    "R6_hat": s(R6hat, 20), "alphaprime_R6_over_6": s(curv, 20), "g_s": s(gs, 20),
                    "S3_radius_l_units": s(r_l, 20), "S3_radius_sqrt_alphaprime": s(2 * mp.pi * r_l, 20),
                    "E2_action_S3": s(4 * mp.pi ** 3 * r_l ** 3 / gs, 20),
                    "gs_pass": bool(gs <= TH["threshold_gs_pass"]), "curv_pass": bool(curv <= TH["threshold_curv_pass"]),
                    "gs_fail": bool(gs >= TH["threshold_gs_fail"]), "curv_fail": bool(curv >= TH["threshold_curv_fail"])})
    return out


def kk_supremum():
    """Supremum of 60 lam/(16 lam + lam0 - 1) over the allowed domain: lam (lam + lam0 - 1) > 0, s > 0.
    For lam > 0 and lam0 < 1: decreasing in lam on lam > 1 - lam0, sup 60/15 = 4 at the boundary t -> 0.
    For lam > 0 and lam0 >= 1: increasing, sup 60/16. For lam < 0 (h0 m > 0): same bound 4 by lam -> -lam."""
    lam, d = sp.symbols("lam delta", positive=True)
    f1 = 60 * lam / (16 * lam - d)            # lam0 = 1 - delta < 1, lam > delta
    sup1 = sp.limit(f1, lam, d, "+")
    deriv1 = sp.simplify(sp.diff(f1, lam))
    f2 = 60 * lam / (16 * lam + d)            # lam0 = 1 + delta, lam > 0
    sup2 = sp.limit(f2, lam, sp.oo)
    deriv2 = sp.simplify(sp.diff(f2, lam))
    # dense numerical scan over (lam0, kappa) through the cubic, as an independent check
    mp.mp.dps = 30
    best = mp.mpf(0)
    nscan = 0
    for i in range(1, 120):
        lam0 = mp.mpf(i) / 40
        for j in range(-60, 61):
            kappa = mp.mpf(j) / 4
            co = [160, 186 * (lam0 - 1), 27 * (lam0 - 1) ** 2, lam0 ** 2 * (lam0 - 3) + kappa]
            for rt in mp.polyroots(co, maxsteps=200, extraprec=60):
                if abs(mp.im(rt)) > mp.mpf(10) ** -20:
                    continue
                lr = mp.re(rt)
                if lr * (lr + lam0 - 1) <= 0:
                    continue
                nscan += 1
                best = max(best, 60 * lr / (16 * lr + lam0 - 1))
    return {"sup_branch_lam0_below_1": str(sup1), "dfdlam_branch1": str(deriv1),
            "sup_branch_lam0_above_1": str(sup2), "dfdlam_branch2": str(deriv2),
            "supremum": "4", "attained": False, "numeric_scan_points": nscan, "numeric_scan_max": s(best, 20),
            "flux_independent": True}


# ------------------------------------------------------------- D6 sector

def d6_checks(fl, tau):
    w = cm.structure_constants(fl["a"], fl["b"])
    out = {}
    for name in list(cm.STACKS) + [k + "'" for k in cm.STACKS]:
        wr = chirality.wrapping(name)
        sc = cm.stack_checks(w, fl, wr)
        th = sum(mp.atan2(tau * m, n) for (n, m) in wr)
        z = mp.mpc(1)
        for (n, m) in wr:
            z *= mp.mpc(n, tau * m)
        k = mp.nint(th / (2 * mp.pi))
        calibrated = abs(th - 2 * mp.pi * k) < mp.mpf(10) ** -30 and mp.re(z) > 0
        out[name] = {"N": cm.STACKS[name.rstrip("'")][0], "wrapping": [list(x) for x in wr],
                     "theta_sum": s(th, 20), "calibrated": bool(calibrated),
                     "closed": sc["closed"], "closure_violations": sc["closure_violations"],
                     "c": sc["c"], "c_shift": sc["c_shift"], "A_c_shift": sc["A_c_shift"],
                     "vz_offshell_ok": sc["vz_offshell_ok"], "cfi_onshell_ok": sc["cfi_onshell_ok"]}
    return out


def stueckelberg(fl, stacks):
    A = cm.a_matrix(fl)
    M = sp.Matrix(A)
    ker = M.nullspace()
    gauged = {k: v["c_shift"] for k, v in stacks.items() if any(v["c_shift"]) and not k.endswith("'")}
    rank = sp.Matrix(list(gauged.values())).rank() if gauged else 0
    in_ker = {k: all(x == 0 for x in cm.matvec(A, c)) for k, c in gauged.items()}
    z0 = [int(x) for x in (ker[0] / ker[0][0])] if len(ker) == 1 else None
    probe = {}
    for name, wr in (("S3_1 (2,1)^3", ((2, 1),) * 3), ("S3_2 (2,-1)^3", ((2, -1),) * 3)):
        c = cm.c_vector(wr)
        cp = [c[0], -c[1], -c[2], -c[3]]
        probe[name] = {"c_shift": cp, "A_c_shift": cm.matvec(A, cp)}
    # even under the CFI on-shell reading (gaugings accepted), z0 is eaten only if it lies in their span
    z0_in_span = None
    if gauged and z0 is not None:
        G = sp.Matrix(list(gauged.values()))
        z0_in_span = G.col_join(sp.Matrix([z0])).rank() == G.rank()
    return {"rank_A": M.rank(), "ker_A": [[str(x) for x in v] for v in ker], "z0": z0,
            "z0_in_span_of_gauged": z0_in_span,
            "gauged_shift_vectors": gauged, "rank_gauged": rank, "gauged_in_ker_A": in_ker,
            "status": "PASS" if all(in_ker.values()) else "FAIL", "closed_S3_probe_stacks": probe}


# ------------------------------------------------------------- the record

def literal_record(fast=False):
    grid = [H_PRIMARY] if fast else H_GRID
    flh = lambda h: cm.cfi_fluxes(h)
    fl = flh(H_PRIMARY)
    rec = {"config": "CFI section 6.2 literal (hep-th/0506066v3 eq. canflux)", "h_grid": grid, "checks": {}}
    C = rec["checks"]
    C["G01"] = g01(fl)
    C["G02"] = g02(fl)
    C["G03"] = g03(fl)
    C["G04"] = g04(flh, grid)
    C["G05"] = g05(flh, grid)
    C["G06"] = g06(fl)
    cert = vacuum.exact_certificate()
    rows = vacuum_rows(flh, grid, cert)
    prim = [r for r in rows if r["h"] == H_PRIMARY][0]
    num_ok = all(r.get("admissible") and mp.mpf(r["fterm_max_abs"]) < mp.mpf(10) ** -60 for r in rows)
    C["G07"] = {"status": "PASS" if cert["fterms_vanish_identically"] and num_ok else "FAIL",
                "exact": {k: v for k, v in cert.items() if k != "fterm_residues_mod_ideal"},
                "n_residues_zero": sum(1 for x in cert["fterm_residues_mod_ideal"] if x == "0"),
                "numeric_max_fterm": max(f(mp.mpf(r["fterm_max_abs"])) for r in rows), "digits": DPS}
    C["G08"] = {"status": "PASS" if all(r["positive_saxions"] for r in rows) else "FAIL",
                "per_h": [{"h": r["h"], "s": s(mp.mpf(r["s"]), 12), "u": s(mp.mpf(r["u"]), 12), "t": s(mp.mpf(r["t"]), 12)} for r in rows]}
    tau = 2 * mp.sqrt(3)
    stacks = d6_checks(fl, tau)
    C["G09"] = {"status": "PASS" if all(v["calibrated"] for v in stacks.values()) else "FAIL",
                "tau": s(tau, 20), "per_stack": {k: {"theta_sum": v["theta_sum"], "calibrated": v["calibrated"]}
                                                  for k, v in stacks.items()}}
    probes = {}
    for name, wr in (("S3_1 (2,1)^3", ((2, 1),) * 3), ("S3_2 (2,-1)^3", ((2, -1),) * 3)):
        th = sum(mp.atan2(tau * m, n) for (n, m) in wr)
        probes[name] = {"theta_sum_over_pi": s(th / mp.pi, 20),
                        "calibrated_reversed_orientation": bool(abs(abs(th) - mp.pi) < mp.mpf(10) ** -30)}
    C["G09"]["closed_S3_probes_for_M1_M2"] = probes
    C["G10"] = {"status": "PASS" if all(v["cfi_onshell_ok"] for v in stacks.values()) else "FAIL",
                "grades": False, "per_stack": {k: v["cfi_onshell_ok"] for k, v in stacks.items()}}
    g11_ok = all(v["vz_offshell_ok"] and v["closed"] for v in stacks.values())
    C["G11"] = {"status": "PASS" if g11_ok else "FAIL",
                "per_stack": {k: {"closed": v["closed"], "vz_offshell_ok": v["vz_offshell_ok"],
                                  "A_c_shift": v["A_c_shift"], "closure_violations": v["closure_violations"]}
                              for k, v in stacks.items()},
                "failing": sorted(k for k, v in stacks.items() if not (v["vz_offshell_ok"] and v["closed"]))}
    C["G12"] = {"status": "COMPUTED", "primary_h": H_PRIMARY, "m2L2": prim["m2L2_direct"],
                "digits": DPS, "fd_step": "10^-%d" % (DPS // 4)}
    agree = max(f(mp.mpf(r["route_agreement"])) for r in rows)
    C["G13"] = {"status": "PASS" if agree <= TH["cross_check_tolerance"] else "FAIL", "max_route_disagreement": agree}
    stk = stueckelberg(fl, stacks)
    C["G14"] = stk
    zero_counts = sorted(set(r["n_zero_modes_numerical"] for r in rows))
    exact_zero = 1 if cert["shift_symmetry_exact"] else 0
    # a zero mode is eaten only by a consistent gauging: a nonzero shift vector of a literal stack lying in ker A
    eaten = 1 if any(stk["gauged_in_ker_A"].values()) else 0
    C["G15"] = {"status": "FAIL" if exact_zero - eaten > 0 else "PASS", "count": exact_zero - eaten,
                "numerical_zero_modes_per_h": zero_counts, "exact_zero_modes": exact_zero,
                "eaten_by_consistent_gauging": eaten,
                "eaten_if_cfi_onshell_gaugings_accepted": 1 if stk["z0_in_span_of_gauged"] else 0,
                "direction_ImS_ImU": prim["zero_mode_direction_ImS_ImU"],
                "zero_mode_eigenvalue_primary": prim["zero_mode_eigenvalue"]}
    minm = min(mp.mpf(r["min_m2L2"]) for r in rows)
    C["G16"] = {"status": "PASS" if minm + mp.mpf(9) / 4 > mp.mpf(10) ** -30 else "FAIL",
                "min_m2L2_over_grid": s(minm, 30), "bound": TH["bf_bound"]}
    ctrl = kk_and_control(rows)
    prim_ctrl = [c for c in ctrl if c["h"] == H_PRIMARY][0]
    mech = [
        {"id": "M1", "mechanism": "Stueckelberg gauging by a calibrated D6 stack on the closed orbit S3_1 = (2,1)^3 with its image "
                                  "S3_2 = (2,-1)^3: c' = +-(1,-4,-4,-4) lies in ker A, so the gauging is consistent and eats z0",
         "in_literal_configuration": False, "scale": "U(1) Stueckelberg mass ~ g_YM f_axion (not computed)",
         "cost": "adds N(8,2,2,2) per stack to the brane sums; the tadpoles of eq. tadodhhh then need new fluxes", "status": "OPEN"},
        {"id": "M2", "mechanism": "E2/D2 instanton on S3_1 or S3_2 (calibrated, theta = pi orientation reversed)",
         "in_literal_configuration": False,
         "scale": "exp(-S_E2), S_E2 = 4 pi^3 r^3 / g_s = %s at h = %d" % (s(mp.mpf(prim_ctrl["E2_action_S3"]), 6), H_PRIMARY),
         "status": "OPEN"},
        {"id": "M3", "mechanism": "gaugino condensation on a hidden closed stack (none in the literal configuration)",
         "in_literal_configuration": False, "scale": "exp(-8 pi^2 / (N g^2)) (not computed)", "status": "OPEN"},
    ]
    C["G17"] = {"status": "FAIL" if C["G15"]["count"] > 0 else "PASS", "unlifted": C["G15"]["count"],
                "named_leading_order_terms_checked": ["closed N=1 F-term potential (exact shift symmetry: no)",
                                                       "D-terms of the literal stacks (b, c, o have c = 0; a, h1, h2 gaugings inconsistent, G14)",
                                                       "Stueckelberg couplings of the literal stacks (shift vectors not in ker A)"],
                "lifting_mechanisms": mech}
    sup = kk_supremum()
    m2max = max(mp.mpf(c["m_KK2_L2"]) for c in ctrl)
    sup_upper = float(sp.Rational(sup["supremum"]))
    C["G18"] = {"status": vd.g18_status(sup_upper, None), "sup_upper_spin2": sup_upper, "certified_lower": None,
                "threshold": TH["threshold_kk"], "per_h": [{k: c[k] for k in ("h", "m_KK2_L2", "m_KK_L", "VR_over_V0", "VR_over_V0_formula", "m_KK2_L2_formula_60lam")} for c in ctrl],
                "grid_max": s(m2max, 20), "supremum_over_domain": sup, "flux_independent_bound": True,
                "geometry": "cover S3 x S3 (primary); lowest mode tr(g1 g2^-1) survives sigma and the Z2 x Z2 rotations (sensitivity)",
                "formula": "m_KK^2 L^2 = 6 (mu1^2/R6)(|V_R|/|V0|) = 6 (3/10)(100/3) lam/(16 lam + lam0 - 1) = 60 lam/(16 lam + lam0 - 1)"}
    C["G19"] = {"status": vd.g19_status([(float(c["g_s"]), float(c["alphaprime_R6_over_6"])) for c in ctrl]),
                "per_h": [{k: c[k] for k in ("h", "g_s", "alphaprime_R6_over_6", "S3_radius_sqrt_alphaprime", "E2_action_S3", "gs_pass", "curv_pass")} for c in ctrl],
                "first_passing_h": min([c["h"] for c in ctrl if c["gs_pass"] and c["curv_pass"]] or [None], key=lambda x: x or 10 ** 9),
                "scaling": "g_s ~ h^(-1/2), t ~ h, alpha' R6 ~ 1/h"}
    ch = chirality.run()
    C["G20"] = {"status": "FAIL" if ch["grade_input_three_families_impossible_left_invariant"] else "OPEN",
                "toroidal_reproduces_table_spec": ch["toroidal_reproduces_table_spec"],
                "toroidal_table": ch["toroidal_table"], "cover_scan": {k: v for k, v in ch["closed_cycle_scan_nmax3"].items() if k != "example_wrapping"},
                "literal_stacks_on_cover": ch["literal_stacks_on_cover"], "lemma": ch["lemma"],
                "three_families_impossible_left_invariant": ch["grade_input_three_families_impossible_left_invariant"]}
    C["G21"] = {"status": "OPEN", "note": "AdS is not de Sitter; uplift OPEN by rule"}
    for r in rows:
        r.pop("_raw", None)
    rec["vacuum_rows"] = rows
    rec["control_rows"] = ctrl
    rec["stacks"] = stacks
    return rec


def negative_record(kind):
    """N1 (b12 = 8) and N2 (q = h - 4) through the same check code."""
    if kind == "N1":
        flh = lambda h: cm.cfi_fluxes(h, b12_override=8)
    elif kind == "N2":
        flh = lambda h: cm.cfi_fluxes(h, q_shift=-4)
    else:
        raise ValueError(kind)
    fl = flh(H_PRIMARY)
    rec = {"config": kind, "checks": {}}
    C = rec["checks"]
    C["G01"] = g01(fl)
    C["G03"] = g03(fl)
    C["G04"] = g04(flh, [H_PRIMARY])
    w = cm.structure_constants(fl["a"], fl["b"])
    stacks = {}
    for name in cm.STACKS:
        sc = cm.stack_checks(w, fl, cm.STACKS[name][1])
        stacks[name] = sc["closed"] and sc["vz_offshell_ok"]
    C["G11"] = {"status": "PASS" if all(stacks.values()) else "FAIL", "per_stack": stacks}
    if kind == "N2":
        # the vacuum exists (lam0 changes) and the shift symmetry persists, so the axion stays massless
        hh = H_PRIMARY
        lam0 = mp.mpf(3) * (4 - hh) * 16 / (4 * (-12 * hh))
        C["G07"] = {"status": "OPEN", "note": "vacuum not re-solved for N2; lam0 = %s" % s(lam0, 10)}
    else:
        C["G07"] = {"status": "OPEN", "note": "isotropic ansatz not applicable when b12 != b13"}
    return rec


if __name__ == "__main__":
    import json, time
    t0 = time.time()
    rec = literal_record(fast=True)
    print(time.time() - t0)
    print(json.dumps({k: v.get("status") for k, v in rec["checks"].items()}))
    print(json.dumps(rec["checks"]["G18"]["per_h"], indent=0))
    print(json.dumps(rec["checks"]["G19"], indent=0)[:1500])
    print(json.dumps(rec["checks"]["G14"], indent=0)[:1500])
