"""Probes 5 and 7: aligned representative, S1, sign robustness, small-VEV control, F-term screen,
dressing orders, Yukawa (C3) upper patterns and the SM-charged spectrum list.

Numerical items (LP minimisation, VEV/M_str ratios) are labelled as such; lattice and MILP
statements are re-verified exactly.
"""
from fractions import Fraction as F
from math import pi, sqrt

import numpy as np
from scipy.optimize import linprog

import audit_core as A
import probe_masses as PM
import probe_vacuum as PV
import spec_engine as E


# ------------------------------------------------------------------ aligned representative / S1
def aligned_point():
    _, pts = A.load_witness()
    al = dict(pts)
    al["x4"] = (pts["x4"][0], (F(0), F(1), F(0)))
    al["x5"] = (pts["x5"][0], (F(0), F(0), F(1)))
    return al


def aligned_check():
    al = aligned_point()
    chk = A.dflat_check(al, +1)
    _, act = PV.active_invariants(al)
    _, act0 = PV.active_invariants(A.load_witness()[1])
    baryons = {"*".join(g): str(A.invariant_value_dirs(g, al)) for g in A.invariant_generators()
               if len(g) == 3 and A.block_of(g[0]) == ("x", 1)}
    st = PV.stabiliser(al)
    return {"cartan_residual_zero": not any(chk["cartan_residual"]),
            "hidden_offdiag_zero": not any(chk["offdiag_nonzero"].values()),
            "same_active_set": act == act0, "stabiliser_dim": st["dim"],
            "nonzero_baryons": sorted(k for k, v in baryons.items() if v != "0"),
            "x1x2x3": baryons.get("x1*x2*x3")}


# ------------------------------------------------------------------ support-level sign robustness
def support_sign_test():
    """Exact test of both FI signs on the witness support with the witness directions fixed:
    Cartan equation (16 rows) plus the x4/x5 SU(3)_h off-diagonal cancellation.  Returns an exact
    strictly positive rational solution for each sign if one exists."""
    import fi_sign as FS
    _, pts = A.load_witness()
    T = A.model()["T"]
    names = sorted(pts)
    W = []
    for n in names:
        _, d = pts[n]
        f = A.fields()[n]
        ws = [f["weights"][0]] if A.block_of(n) is None else list(A.axes(n))
        col = [sum(dd * dd * w[i] for dd, w in zip(d, ws)) for i in range(16)]
        col.append(d[1] * d[2] if n in ("x4", "x5") else F(0))
        W.append(col)
    res = {}
    for lab, s in (("minus_T", -1), ("plus_T", 1)):
        c, _ = FS.exact_positive_solution(W, [s * t for t in T] + [F(0)])
        res[lab] = None if c is None else {n: str(v) for n, v in zip(names, c)}
    return res


# ------------------------------------------------------------------ small-VEV control (LP)
def vev_lp():
    """Minimise the largest squared norm on the witness stratum (fixed directions, all fields
    kept nonzero, x4/x5 off-diagonal cancellation imposed).  Units of kappa."""
    _, pts = A.load_witness()
    T = A.model()["T"]
    names = sorted(pts)
    n = len(names)
    rows = []
    for i in range(16):
        row = []
        for nm in names:
            _, d = pts[nm]
            f = A.fields()[nm]
            ws = [f["weights"][0]] if A.block_of(nm) is None else list(A.axes(nm))
            row.append(float(sum(dd * dd * w[i] for dd, w in zip(d, ws))))
        rows.append(row)
    b = [-float(t) for t in T]
    # hidden off-diagonal (SU(3)_h entry 23) from x4, x5
    off = [0.0] * n
    for nm in ("x4", "x5"):
        _, d = pts[nm]
        off[names.index(nm)] = float(d[1] * d[2])
    rows.append(off)
    b.append(0.0)
    # variables: c (n), s ; minimise s with c_i <= s, c_i >= floor
    out = {}
    for floor in (1e-3, 0.25, 1.0):
        Aeq = np.hstack([np.array(rows), np.zeros((len(rows), 1))])
        Aub = np.hstack([np.eye(n), -np.ones((n, 1))])
        r = linprog(np.r_[np.zeros(n), 1.0], A_ub=Aub, b_ub=np.zeros(n), A_eq=Aeq, b_eq=b,
                    bounds=[(floor, None)] * n + [(0, None)], method="highs")
        if r.status == 0:
            c = r.x[:n]
            out[str(floor)] = {"max_norm2": float(r.x[-1]),
                               "argmax": names[int(np.argmax(c))],
                               "solution": {nm: round(float(v), 6) for nm, v in zip(names, c)}}
        else:
            out[str(floor)] = None
    w, _ = A.load_witness()
    out["witness_max_norm2"] = max(float(F(v)) for v in w["Dflat"]["norms_squared"].values())
    return out


def vev_ratio(norm2, c_fi=1.0, eta=0.2164):
    """<phi>/M_str with Sum p|v|^2 = -kappa T, kappa = c_fi g^2 M_P^2/(192 pi^2) and
    M_str = eta g M_P (reduced M_P); g cancels.  eta = 0.2164 is 5.27e17 GeV / 2.435e18 GeV."""
    return sqrt(norm2 * c_fi / (192 * pi ** 2)) / eta


def ratio_table(norm2s):
    out = {}
    for n2 in norm2s:
        out[str(n2)] = {"%s_%s" % (c, e): round(vev_ratio(n2, c, e), 4)
                        for c in (0.5, 1.0) for e in (0.2164, 0.3536, 0.5)}
    return out


# ------------------------------------------------------------------ F-term screen
def f_sources(pts):
    """Generators with zero value and nonzero gradient at the witness (linear F-term sources)."""
    gens = A.invariant_generators()
    srcs = []
    for g in gens:
        if A.invariant_value_dirs(g, pts) != 0:
            continue
        vev = [n in pts for n in g]
        if len(g) == 1:
            if not vev[0]:
                srcs.append((g, g[0]))
            continue
        if len(g) == 2:
            if any(vev):
                for n, v in zip(g, vev):
                    if not v and False:
                        pass
                # gradient wrt the non-VEV (or, if both VEV, either) entry is nonzero
                if not all(vev):
                    srcs.append((g, g[vev.index(False)]))
                else:
                    srcs.append((g, "vev-direction:" + g[0]))
            continue
        # determinant: d/da = b x c nonzero iff b, c both VEV and independent
        for i in range(3):
            others = [g[j] for j in range(3) if j != i]
            if all(o in pts for o in others):
                a, b = (pts[o][1] for o in others)
                cr = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
                if any(x != 0 for x in cr):
                    srcs.append((g, g[i] if g[i] not in pts else "vev-direction:" + g[i]))
    return srcs


def f_screen():
    act, chars, H, _, _ = PM.lattices()
    _, pts = A.load_witness()
    rows = []
    for g, who in f_sources(pts):
        n = PM.dressing(list(g), chars, max_pow=40)
        if n is not None:
            rows.append({"generator": "*".join(g), "F_of": who, "dressing_degree": sum(n)})
    vev_only = PM.dressing([], chars, max_pow=40)
    rows.sort(key=lambda r: r["dressing_degree"])
    return {"n_sources_tested": len(f_sources(pts)), "linear_terms": rows,
            "vev_only_W_degree": sum(vev_only) if vev_only else None,
            "n_obstructed_directions": len({r["F_of"] for r in rows})}


# ------------------------------------------------------------------ dressing orders
def field_degree(dress, act):
    return sum(p * len(act[k]) for k, p in enumerate(dress))


def dressing_orders():
    act, chars, H, Hnp, _ = PM.lattices()
    res = {}
    for r, c in [("hb4", "h4"), ("deltab1", "delta1"), ("deltab2", "delta2"), ("deltab3", "delta3"),
                 ("deltab2", "delta3"), ("hb3", "h2"), ("hb1", "h2"), ("hb2", "h1"), ("hb5", "h5"),
                 ("hb6", "h6"), ("hb5", "h1")]:
        n = PM.dressing([r, c], chars)
        res["%s/%s" % (r, c)] = {"invariant_degree": sum(n), "field_degree": field_degree(n, act),
                                 "factors": {"*".join(act[k]): p for k, p in enumerate(n) if p}}
    return res


def mass_scale(dress, act, pts, c_fi=1.0, eta=0.2164):
    """Leading mass / M_str = product of invariant values in M_str units (coefficient 1)."""
    m = 1.0
    for k, p in enumerate(dress):
        if not p:
            continue
        g = act[k]
        v = abs(float(A.invariant_value_dirs(g, pts)))
        for nm in g:
            v *= vev_ratio(float(pts[nm][0]), c_fi, eta)
        m *= v ** p
    return m


def mass_scales():
    act, chars, *_ = PM.lattices()
    _, pts = A.load_witness()
    out = {}
    for e in [("hb4", "h4"), ("deltab1", "delta1"), ("deltab2", "delta2"), ("deltab3", "delta3"),
              ("hb3", "h2"), ("hb1", "h2"), ("hb2", "h1"), ("hb5", "h5"), ("hb6", "h6")]:
        n = PM.dressing(list(e), chars)
        out["%s/%s" % e] = {k: m for k, m in (("eta0.216_c1", mass_scale(n, act, pts)),
                                               ("eta0.5_c0.5", mass_scale(n, act, pts, 0.5, 0.5)))}
    return out


# ------------------------------------------------------------------ Yukawa upper patterns (C3)
def yukawa():
    act, chars, H, Hnp, _ = PM.lattices()
    M = A.MATTER
    spec = {"up": (M["q"], M["ub"], ["hb1", "hb3"]),
            "down": (M["q"], M["db"], ["h1", "h3", "h5", "h6"]),
            "lepton": (M["l"], M["eb"], ["h1", "h3", "h5", "h6"])}
    out = {}
    for k, (rows, cols, hs) in spec.items():
        up, lo, deg = set(), set(), {}
        for r in rows:
            for c in cols:
                for h in hs:
                    if PM.allowed([r, c, h], H):
                        up.add((r, c))
                        n = PM.dressing([r, c, h], chars)
                        if n is not None:
                            lo.add((r, c))
                            key = "%s*%s" % (r, c)
                            deg[key] = min(deg.get(key, 99), sum(n))
        out[k] = {"upper_entries": len(up), "rank_upper": PM.max_matching(rows, cols, up),
                  "rank_lower": PM.max_matching(rows, cols, lo), "min_degree": deg}
    return out


# ------------------------------------------------------------------ SM-charged spectrum
def sm_spectrum():
    Y = A.model()["gens"]["q_Y"]
    sg = A.model()["sign"]
    out = {}
    for n, f in A.fields().items():
        y = -sg * E.dot(f["pab"], Y)   # standard hypercharge (printed Y is minus standard)
        if f["rep"][:2] != ["1", "1"] or y != 0:
            hid = f["rep"][2:] != ["1", "1", "1"]
            out[n] = {"rep": f["rep"][:2], "Y_std": str(y), "hidden_charged": hid}
    return out


def nelson_seiberg_count():
    """R-charge bookkeeping in the joint fixed space of (parity P, odd lift O).
    R0: SM-singlet, Y = 0, SU(2)_z-singlet components with phases (P, O) = (0, 0).
    R2: same with (0, 1/2): they enter W linearly, so their F-terms are the equations.
    Gauge orbit inside R0 and identities from generators mapping R0 -> R2 are computed from the
    adjoint phases (exact)."""
    import probe_phases as PP
    tP, eP = PP.element("parity")
    tO, eO = PP.element("odd")
    _, pts = A.load_witness()
    Y = A.model()["gens"]["q_Y"]
    R0, R2 = [], []
    for n, f in A.fields().items():
        if f["rep"][:2] != ["1", "1"] or E.dot(f["pab"], Y) != 0:
            continue
        b = A.block_of(n)
        if b and b[0] == "z":
            continue
        d = A.disc(n)
        ws = [f["weights"][0]] if b is None else list(A.axes(n))
        for i, w in enumerate(ws):
            p, o = A.weight_phase(tP, eP, w, d), A.weight_phase(tO, eO, w, d)
            if p == 0 and o == 0:
                R0.append((n, i))
            elif p == 0 and o == F(1, 2):
                R2.append((n, i))
    # adjoint phases of hidden roots (SU3h, SLOT5); Cartan and U(1) directions have phase 0
    fac = A.model()["factors"]
    keep, to_r2 = 0, 0
    for g in ("SU3h", "SLOT5"):
        for r in fac[g]:
            pp, oo = E.dot(tP, r) % 1, E.dot(tO, r) % 1
            if pp == 0 and oo == 0:
                keep += 1
            elif pp == 0 and oo == F(1, 2):
                to_r2 += 1
    # centraliser of (P, O) in the gauge algebra: 16 Cartan + SM roots (8) + SU2z roots (2) + kept
    cent = 16 + len(fac["SU3c"]) + len(fac["SU2L"]) + len(fac["SLOT4"]) + keep
    st = PV.stabiliser(pts)["dim"]
    orbit = cent - st
    return {"R0_components": len(R0), "R0_all_vev": all(c[0] in pts for c in R0),
            "R2_components": len(R2), "R2": ["%s[%d]" % c for c in R2],
            "centraliser_dim": cent, "stabiliser_dim": st, "orbit_dim_in_R0": orbit,
            "moduli_R0": len(R0) - orbit, "gauge_identities_R0_to_R2": to_r2,
            "equations": len(R2) - to_r2,
            "untwisted_moduli_T_U": 6,
            "overdetermined_without_moduli": len(R2) - to_r2 > len(R0) - orbit}


def dim5_np_estimate(m32=1.0e3, g=0.72, mp=2.435e18, bound=1.0e-7 / 2.435e18):
    """Order-of-magnitude coefficient of light QQQL from qqq h4 (allowed perturbatively at all
    orders) times the nonperturbative hb4-l mixing mu ~ m_3/2 over the h4 mass.  Coefficient-one
    dressings; two FI/M_str conventions.  Numerical estimate only."""
    act, chars, *_ = PM.lattices()
    _, pts = A.load_witness()
    out = {}
    for lab, cfi, eta in (("c1_eta0.216", 1.0, 0.2164), ("c0.5_eta0.5", 0.5, 0.5)):
        mstr = eta * g * mp
        lam = mass_scale(PM.dressing(["q1", "q2", "q3", "h4"], chars), act, pts, cfi, eta)
        lam_e = mass_scale(PM.dressing(["ub1", "ub2", "deltab1", "eb1"], chars), act, pts, cfi, eta)
        m44 = mass_scale(PM.dressing(["hb4", "h4"], chars), act, pts, cfi, eta) * mstr
        m11 = mass_scale(PM.dressing(["deltab1", "delta1"], chars), act, pts, cfi, eta) * mstr
        c5 = lam / mstr * m32 / m44
        c5e = lam_e / mstr * m32 / m11
        out[lab] = {"M_str_GeV": mstr, "M_h4_GeV": m44, "M_delta1_GeV": m11,
                    "qqqh4_dressing": lam, "C5_QQQL_per_GeV": c5, "C5_UUDE_per_GeV": c5e,
                    "bound_per_GeV": bound, "ratio_to_bound": max(c5, c5e) / bound}
    out["m32_GeV"] = m32
    return out


def run():
    al = aligned_check()
    return {"aligned": al, "support_sign": support_sign_test(), "vev_lp": vev_lp(),
            "ratios": ratio_table([1, 5, 20, 77]),
            "T_dot_Y": str(E.dot(A.model()["T"], A.model()["gens"]["q_Y"])),
            "kY": str(2 * E.dot(A.model()["gens"]["q_Y"], A.model()["gens"]["q_Y"])),
            "f_screen": f_screen(), "dressing_orders": dressing_orders(),
            "mass_scales": mass_scales(), "yukawa": yukawa(), "sm_spectrum": sm_spectrum()}


if __name__ == "__main__":
    import json
    out = run()
    print(json.dumps(out, indent=1, default=str)[:12000])
