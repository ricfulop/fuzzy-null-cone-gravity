"""K1: independent reproduction of the DKMMR (7, 51) SUSY AdS vacuum (arXiv:2107.09064 Section 6.2).

Our own toric code (toric.py) rebuilds the geometry from the published points
and heights; the control quantities and the Kahler-sector SUSY AdS Hessian are
re-derived and compared with the published files.
"""
from __future__ import annotations

import itertools
import math

import mpmath as mp
import numpy as np

import data_sources as ds
import toric

EX = "7-51-13590"
ZETA3 = 1.2020569031595942
# Section 6 of 2107.09064: every example has h11_- = h21_+ = 0, so the D3 tadpole chi_f/4 equals
# (h11 + h21)/2 + 1 (stated there, not re-derived from the fixed locus here).  We evaluate it on our own
# Batyrev Hodge numbers: 30 for (7,51), 60 for (5,113), 44 for (5,81), 110 for (4,214).
V_E_PRINTED = {"7-51-13590": 2.4e5, "5-113-4627-main": 8.1e5, "5-81-3213": 1.7e5, "4-214-647": 5.4e6}
G_X_PRINTED = {"7-51-13590": 0.045, "5-81-3213": 0.0065, "4-214-647": 0.0036}


def volume_check():
    """V_E = V^[0] g_s^(-3/2) (2107.09064 definition of V_st) against the printed Einstein-frame volume, for
    every DKMMR example; V^[0] = corrected_cy_vol.dat (ancillary readme), g_s = g_s.dat."""
    out = {}
    for ex, printed in V_E_PRINTED.items():
        g_s = ds.dkmmr_vec(ex, "g_s")[0]
        v0 = ds.dkmmr_vec(ex, "corrected_cy_vol")[0]
        ve = v0 * g_s ** -1.5
        out[ex] = {"g_s": g_s, "V0_string": v0, "V_E_from_definition": ve, "V_E_printed": printed,
                   "printed_over_definition": printed / ve}
    return out


def chirality_tension(example=EX):
    """Task 1 C2: a magnetized D7 stack on a prime toric divisor D gets charged zero modes on every condensing
    (KKLT-basis) divisor D' it meets, which removes or dresses that term in W and adds an FI term.  D.D' is a
    nonzero curve class iff kappa(D, D', E) != 0 for some divisor E.  Reports, over all prime toric divisors D,
    how many KKLT-basis divisors other than D itself D meets (exact integer triple intersections)."""
    d = load(example)
    g = geometry(d)
    pos = {x: i for i, x in enumerate(g["idx"])}
    K = np.asarray(g["kappa"])
    nz = np.abs(K).sum(axis=2) > 1e-9  # nz[a, b]: D_a . D_b != 0 as a curve class
    kb = [pos[i] for i in d["kklt_basis"] if i in pos]
    counts = {}
    for i, a in pos.items():
        counts[i] = int(sum(1 for b in kb if b != a and nz[a, b]))
    vals = sorted(counts.values())
    return {"example": example, "n_prime_toric": len(counts), "n_kklt_basis": len(kb),
            "min_basis_divisors_met": vals[0], "median_basis_divisors_met": vals[len(vals) // 2],
            "max_basis_divisors_met": vals[-1],
            "n_divisors_meeting_no_basis_divisor": sum(1 for v in vals if v == 0),
            "divisors_meeting_no_basis_divisor": [i for i, v in counts.items() if v == 0]}


def q_d3_tadpole(h11, h21):
    """chi_f/4 = (h11 + h21)/2 + 1 for h11_- = h21_+ = 0 (2107.09064 Section 6), as an exact Fraction."""
    from fractions import Fraction
    return Fraction(h11 + h21, 2) + 1


def load(example=EX):
    r = lambda n, c=float: ds.dkmmr_rows(example, n, c)  # noqa: E731
    v = lambda n, c=float: ds.dkmmr_vec(example, n, c)  # noqa: E731
    return {
        "points": [tuple(p) for p in r("points", int)],
        "dual_points": [tuple(p) for p in r("dual_points", int)],
        "heights": v("heights"),
        "corrected_heights": v("corrected_heights"),
        "kahler_param": v("kahler_param"),
        "corrected_kahler_param": v("corrected_kahler_param"),
        "basis": v("basis", int),
        "kklt_basis": v("kklt_basis", int),
        "c": v("target_volumes", int),
        "corrected_target_volumes": v("corrected_target_volumes"),
        "g_s": v("g_s")[0],
        "W0": v("W_0")[0],
        "c_tau": v("c_tau")[0],
        "cy_vol": v("cy_vol")[0],
        "corrected_cy_vol": v("corrected_cy_vol")[0],
        "M": v("M_vec", int),
        "K": v("K_vec", int),
        "small_curves": r("small_curves", int),
        "small_curves_vols": v("small_curves_vols"),
        "small_curves_gv": v("small_curves_gv", int),
        "potent_rays": r("potent_rays", int),
        "potent_rays_vols": v("potent_rays_vols"),
        "potent_rays_gv": r("potent_rays_gv", int),
    }


def geometry(d, heights_key="corrected_heights"):
    P = d["points"]
    h11, h21 = toric.hodge_numbers(P, d["dual_points"])
    fi = set(toric.facet_interior_points(P))
    used = [i for i, p in enumerate(P) if tuple(p) not in fi]  # includes origin (index 0)
    if used != list(range(len(used))):
        raise ValueError("facet-interior points are not last")
    pts = [P[i] for i in used]
    hts = d[heights_key]
    if len(hts) != len(pts):
        raise ValueError(f"{len(hts)} heights for {len(pts)} points")
    cones = toric.star_triangulation(pts, hts)
    rays = {i: pts[i] for i in range(1, len(pts))}
    T = toric.ToricIntersections(rays, cones)
    idx = sorted(rays)
    kap, exact = T.kappa_tensor(idx)
    return {"h11": h11, "h21": h21, "n_facet_interior": len(fi), "n_rays": len(rays),
            "cones": cones, "T": T, "idx": idx, "kappa": kap, "kappa_exact": exact, "rays": rays}


def c2_dot(g):
    """c2(X).D_a = sum_{i<j} kappa_aij over rays (c(TX) = prod(1 + D_i) / (1 + sum D_i))."""
    K = g["kappa"]
    n = K.shape[0]
    iu = np.triu_indices(n, 1)
    return np.array([K[a][iu].sum() for a in range(n)])


def class_in_basis(g, coeffs, basis):
    """Coordinates t (basis divisors) with sum_I coeffs_I D_I = sum_a t_a D_basis(a) mod linear relations."""
    idx = g["idx"]
    R = np.array([g["rays"][i] for i in idx], dtype=float)  # n x 4, relations sum_i (m.v_i) D_i = 0
    B = np.zeros((len(idx), len(basis)))
    for a, b in enumerate(basis):
        B[idx.index(b), a] = 1.0
    A = np.c_[B, R]
    sol, res, rk, _ = np.linalg.lstsq(A, np.array(coeffs, dtype=float), rcond=None)
    resid = float(np.abs(A @ sol - np.array(coeffs)).max())
    return sol[: len(basis)], resid, int(rk)


def volumes_from_class(g, J):
    """V = J^3/6 and tau_I = J^2 D_I / 2 for all rays, J as coefficients on all rays."""
    K = g["kappa"]
    tau = 0.5 * np.einsum("ijk,j,k->i", K, J, J)
    return float(np.einsum("i,i->", tau, J) / 3.0), tau


def wall_curve_volumes(g, J):
    """Volumes of the toric curves V(tau) for 3-cones tau (wall relations), all of them;
    returns list of (tau, volume, lies_in_two_face) using D_i.V(tau) from the quadruple numbers."""
    T = g["T"]
    idx = g["idx"]
    pos = {d: k for k, d in enumerate(idx)}
    out = []
    for tau in sorted(T.nbr3):
        # D_i . V(tau) = mult-normalized quadruple number Q(tau + i) * vol(tau) on the ambient curve;
        # we report J.C for the curve class C with D_i.C = Q(tau, i) * |det| scaled to integrality.
        q = {}
        for i in idx:
            val = T.Q(tuple(sorted(tau + (i,))))
            if val != 0:
                q[i] = val
        den = math.lcm(*[x.denominator for x in q.values()])
        vol = sum(float(x * den) * J[pos[i]] for i, x in q.items())
        out.append((tau, vol, den))
    return out


def li2(z):
    return float(mp.polylog(2, z))


def li3(z):
    return float(mp.polylog(3, z))


def run(example=EX, n_sign_patterns=8, seed=20261204):
    d = load(example)
    g = geometry(d)
    idx = g["idx"]
    pos = {dd: k for k, dd in enumerate(idx)}
    basis, kb, c = d["basis"], d["kklt_basis"], np.array(d["c"], dtype=float)
    out = {"example": example, "h11": g["h11"], "h21": g["h21"], "n_rays": g["n_rays"],
           "n_facet_interior": g["n_facet_interior"], "n_cones": len(g["cones"])}
    out["chi"] = 2 * (g["h11"] - g["h21"])
    # Kahler class from corrected heights: J = sum_I (h_I - h_0) D_I
    h = d["corrected_heights"]
    J = np.array([h[i] - h[0] for i in idx])
    t_basis, resid, rk = class_in_basis(g, J, basis)
    out["basis_resid"] = resid
    out["basis_rank"] = rk
    out["t_basis_maxdiff_vs_corrected_kahler_param"] = float(np.abs(t_basis - np.array(d["corrected_kahler_param"])).max())
    V_st, tau_all = volumes_from_class(g, J)
    out["V_classical_ours"] = V_st
    tau_kb = np.array([tau_all[pos[i]] for i in kb])
    out["tau_kklt_basis_maxreldiff_vs_published"] = float(
        np.abs(tau_kb / np.array(d["corrected_target_volumes"]) - 1).max())
    # same at the approximate point (heights.dat) vs cy_vol
    g0 = geometry(d, "heights")
    h0 = d["heights"]
    J0 = np.array([h0[i] - h0[0] for i in g0["idx"]])
    V0_ours, _ = volumes_from_class(g0, J0)
    out["V_classical_approx_ours"] = V0_ours
    out["cy_vol_published"] = d["cy_vol"]
    out["corrected_cy_vol_published"] = d["corrected_cy_vol"]
    # curve volumes: published charges (h11+5 vectors [K.C, D_1.C, ...])
    sc = np.array(d["small_curves"], dtype=float)
    vol_sc = sc[:, 1:] @ J
    out["small_curve_vol_maxdiff"] = float(np.abs(vol_sc - np.array(d["small_curves_vols"])).max())
    pr = np.array(d["potent_rays"], dtype=float)
    vol_pr = pr[:, 1:] @ J
    out["potent_ray_vol_maxdiff"] = float(np.abs(vol_pr - np.array(d["potent_rays_vols"])).max())
    pos_sc = vol_sc[vol_sc > 0]
    out["t_min_small_curves"] = float(pos_sc.min())
    out["n_small_curves"] = len(vol_sc)
    out["n_small_curves_negative_volume"] = int((vol_sc < 0).sum())
    out["t_min_potent_rays"] = float(vol_pr.min())
    walls = wall_curve_volumes(g, J)
    out["n_walls"] = len(walls)
    out["min_wall_curve_volume"] = float(min(v for _, v, _ in walls))
    # tadpole
    mk = -0.5 * sum(a * b for a, b in zip(d["M"], d["K"]))
    out["favorable"] = g["n_rays"] == g["h11"] + 4
    out["N_flux"] = mk
    Q_D3 = q_d3_tadpole(g["h11"], g["h21"])
    out["Q_D3_formula"] = float(Q_D3)
    out["N_D3_mobile"] = float(Q_D3) - mk
    # couplings and control parameters
    g_s, W0 = d["g_s"], d["W0"]
    out["g_s"], out["W0"], out["c_tau"] = g_s, W0, d["c_tau"]
    out["g_s_PFV_formula"] = 2 * math.pi / (d["c_tau"] * math.log(1 / W0))
    out["V_E_from_eq"] = d["corrected_cy_vol"] * g_s ** -1.5
    out["V_E_printed"] = V_E_PRINTED.get(example)
    out["V_E_printed_over_eq"] = (out["V_E_printed"] / out["V_E_from_eq"]) if out["V_E_printed"] else None
    out["gX"] = g_s * float(Q_D3) / d["corrected_cy_vol"] ** (2 / 3)
    out["gX_printed"] = G_X_PRINTED.get(example)
    out["alpha_prime_shift"] = -ZETA3 * out["chi"] / (4 * (2 * math.pi) ** 3)
    out["eps_alpha_prime"] = abs(d["corrected_cy_vol"] - V_st) / V_st
    # chi(D) and F-term check: a_I Re T_I vs log(1/W0)
    c2 = c2_dot(g)
    K = g["kappa"]
    chiD = np.array([K[pos[i], pos[i], pos[i]] + c2[pos[i]] for i in kb])
    ReT = (tau_kb - chiD / 24.0) / g_s
    aT = 2 * math.pi / c * ReT
    out["aT_over_log_invW0_min"] = float((aT / math.log(1 / W0)).min())
    out["aT_over_log_invW0_max"] = float((aT / math.log(1 / W0)).max())
    out["chiD_values"] = sorted(set(int(round(x)) for x in chiD))
    # higher instantons: rays not in the KKLT basis
    extra = [i for i in idx if i not in kb]
    chiE = np.array([K[pos[i], pos[i], pos[i]] + c2[pos[i]] for i in extra])
    tauE = np.array([tau_all[pos[i]] for i in extra])
    ReTE = (tauE - chiE / 24.0) / g_s
    out["extra_divisors"] = extra
    out["eps_higher_instanton"] = float(np.exp(-2 * math.pi * ReTE).max() / W0)
    out["eps_two_instanton"] = float(W0)
    # GV ratio test along potent rays (published GV of first 10 multiples)
    ratios = []
    for gv, v in zip(d["potent_rays_gv"], vol_pr):
        a, b = abs(gv[-2]), abs(gv[-1])
        if a > 0:
            ratios.append(b / a * math.exp(-2 * math.pi * v))
    out["gv_ratio_test_max"] = float(max(ratios))
    # Kahler-sector SUSY AdS Hessian (tree-level metric + alpha' constant + published-GV Li2/Li3
    # terms with B-field signs scanned)
    out["nonfavorable"] = nonfavorable_sector(d, g, tau_all)
    out["hessian"] = kahler_hessian(d, g, t_basis, c, kb, chiD, n_sign_patterns, seed)
    return out


def nonfavorable_sector(d, g, tau_all):
    """Prime toric divisors that split on X (points interior to a 1-face of the polar polytope whose dual
    2-face has interior points): each contributes (components - 1) non-toric Kahler classes.  For each split
    divisor we report its string-frame volume, chi(D), whether it is in the KKLT basis, and the KKLT action
    a*Re T of one component with the most favourable dual Coxeter number c = 6 (so(8)), compared with
    log(1/W0).  A component action far above log(1/W0) means the relative (E1 - E2) modulus gets no term
    in W at the KKLT scale (an inference: effective divisors carrying E1 - E2 charge are assumed to contain
    a component, whose volume is the smallest such volume)."""
    P = d["points"]
    vd = toric.facet_normals(P)
    idx = g["idx"]
    pos = {x: i for i, x in enumerate(idx)}
    K = g["kappa"]
    c2 = c2_dot(g)
    g_s, L = d["g_s"], math.log(1 / d["W0"])
    rows = []
    for i, p in enumerate(P):
        if not any(p) or i not in pos:
            continue
        T = [j for j, u in enumerate(vd) if sum(a * b for a, b in zip(u, p)) == -1]
        if len(T) != 2:
            continue
        q1, q2 = vd[T[0]], vd[T[1]]
        ncomp = 0
        for a, b in zip(q1, q2):
            ncomp = math.gcd(ncomp, abs(a - b))
        if ncomp < 2:
            continue
        k = pos[i]
        chi = float(K[k, k, k] + c2[k])
        in_kb = i in d["kklt_basis"]
        c_here = d["c"][d["kklt_basis"].index(i)] if in_kb else None
        tau_c = float(tau_all[k]) / ncomp
        act6 = 2 * math.pi / 6 * (tau_c - chi / ncomp / 24) / g_s
        rows.append({"ray": i, "point": list(p), "components": ncomp, "tau_str": float(tau_all[k]),
                     "chi_D": chi, "in_kklt_basis": in_kb, "c_in_basis": c_here,
                     "component_tau_str": tau_c,
                     "component_action_c6": act6,
                     "component_action_c6_over_log_invW0": act6 / L})
    n_extra = sum(r["components"] - 1 for r in rows)
    return {"split_divisors": rows, "n_nontoric_classes": n_extra,
            "published_kahler_vector_length": len(d["kahler_param"]),
            "published_kklt_basis_length": len(d["kklt_basis"]),
            "h11_minus_toric_classes": g["h11"] - (g["n_rays"] - 4),
            "log_invW0": L,
            "unlifted_relative_moduli": [r["ray"] for r in rows
                                         if not r["in_kklt_basis"] and r["component_action_c6_over_log_invW0"] > 2]}


def kahler_hessian(d, g, t0, c, kb, chiD, n_sign_patterns, seed):
    g_s = d["g_s"]
    idx = g["idx"]
    pos = {dd: k for k, dd in enumerate(idx)}
    basis = d["basis"]
    K = g["kappa"]
    bi = [pos[b] for b in basis]
    Kbb = K[np.ix_(bi, bi, bi)]
    Kib = K[np.ix_([pos[i] for i in kb], bi, bi)]
    a = 2 * math.pi / c
    chi = 2 * (g["h11"] - g["h21"])
    sc = np.array(d["small_curves"], dtype=float)[:, 1:]
    # curves listed with negative volume are flopped in the vacuum's chamber (the corrected-heights
    # triangulation used for kappa); use the flopped class -C, which has positive volume there
    sgn = np.sign(sc[:, bi] @ t0)
    sc = sc * sgn[:, None]
    Qb = sc[:, bi]  # charges on basis divisors (curve volume = Qb @ t)
    Qk = sc[:, [pos[i] for i in kb]]
    Ngv = np.array(d["small_curves_gv"], dtype=float)
    rng = np.random.default_rng(seed)
    patterns = [np.ones(len(Ngv)), -np.ones(len(Ngv))] + [
        rng.choice([-1.0, 1.0], size=len(Ngv)) for _ in range(n_sign_patterns)]
    results = []
    for with_gv, s in [(False, None)] + [(True, p) for p in patterns]:
        def fields(t):
            V = np.einsum("abc,a,b,c->", Kbb, t, t, t) / 6.0 - ZETA3 * chi / (4 * (2 * math.pi) ** 3)
            dV = 0.5 * np.einsum("abc,b,c->a", Kbb, t, t)
            tau = 0.5 * np.einsum("iab,a,b->i", Kib, t, t)
            dtau = np.einsum("iab,b->ia", Kib, t)
            if with_gv:
                x = Qb @ t
                z = s * np.exp(-2 * math.pi * x)
                L2 = np.array([li2(zz) for zz in z])
                L3 = np.array([li3(zz) for zz in z])
                lg = np.log1p(-z)
                V = V + (Ngv * (L3 + 2 * math.pi * x * L2)).sum() / (2 * (2 * math.pi) ** 3)
                # d/dt [Li3(z) + 2 pi x Li2(z)] = 2 pi Qb (-Li2 + Li2 - 2 pi x ln(1-z) ) ... computed exactly:
                # dLi3/dx = -2 pi Li2(z); d(2 pi x Li2)/dx = 2 pi Li2 + 2 pi x (2 pi ln(1-z))
                dterm = (-2 * math.pi * L2) + 2 * math.pi * L2 + 2 * math.pi * x * (2 * math.pi * lg)
                dV = dV + (Qb * (Ngv * dterm)[:, None]).sum(0) / (2 * (2 * math.pi) ** 3)
                tau = tau + (Qk * (Ngv * L2)[:, None]).sum(0) / (2 * math.pi) ** 2
                # dLi2/dx = 2 pi ln(1 - z)
                dtau = dtau + np.einsum("ci,ca->ia", Qk * (Ngv * 2 * math.pi * lg)[:, None], Qb) / (2 * math.pi) ** 2
            return V, dV, tau, dtau

        def kgrad(t):
            V, dV, tau, dtau = fields(t)
            dK_dt = -2.0 * dV / V
            Jinv = np.linalg.inv(dtau / g_s)  # d ReT / dt
            return dK_dt @ Jinv, V, tau, dtau

        k1, V, tau, dtau = kgrad(t0)
        Jm = dtau / g_s
        eps = 1e-6
        dk = np.zeros((len(t0), len(kb)))
        for j in range(len(t0)):
            e = np.zeros(len(t0))
            e[j] = eps * max(1.0, abs(t0[j]))
            dk[j] = (kgrad(t0 + e)[0] - kgrad(t0 - e)[0]) / (2 * e[j])
        # dk[j, I] = d k_I / d t^j ;  d k_I / d x_J = sum_j dk[j, I] (Jm^-1)[j, J]
        k2 = dk.T @ np.linalg.inv(Jm)
        k2 = 0.5 * (k2 + k2.T)
        Ki = 0.5 * k1
        Kij = 0.25 * k2
        m = np.diag(a * Ki) + Kij - np.outer(Ki, Ki)
        Kinv = np.linalg.inv(Kij)
        Vhol = -m
        Vmix = m @ Kinv @ m - 2 * Kij
        Hs = 2 * (Vhol + Vmix)
        Ha = 2 * (Vmix - Vhol)
        # in units of |V0| = 3 e^K W^2
        es = np.linalg.eigvalsh(Hs / 3.0)
        ea = np.linalg.eigvalsh(Ha / 3.0)
        # canonical m^2 L^2 = eig((2 Kij)^-1 H) * 3/|V0|
        Z = 2 * Kij
        ms = np.sort(np.linalg.eigvals(np.linalg.solve(Z, Hs / 3.0)).real) * 3.0
        ma = np.sort(np.linalg.eigvals(np.linalg.solve(Z, Ha / 3.0)).real) * 3.0
        kin_min = float(np.linalg.eigvalsh(Kij).min())
        results.append({
            "with_gv": with_gv,
            "metric_min_eig": kin_min,
            "saxion_min_eig_over_absV0": float(es.min()),
            "axion_min_eig_over_absV0": float(ea.min()),
            "m2L2_min": float(min(ms.min(), ma.min())),
            "m2L2_max": float(max(ms.max(), ma.max())),
            "aK_scale": float(np.abs(a * Ki).min()),
        })
    return results


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
