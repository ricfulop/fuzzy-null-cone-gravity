"""Gauge-threshold feasibility bound for the M02 gate (X24C main probe A).

Model.  On a free quotient the local (heat-kernel) part of every one-loop threshold is the same for
all characters, so only the zero-mode content distinguishes SM factors.  The non-universal threshold
is then a sum over *missing partners*: the components of a GUT multiplet that have no zero mode, whose
lightest Wilson-line/KK states sit at M_c(chi) <= M_str.  Each class c contributes
    delta_i = b_{c,i} * ell_c / (2 pi),   ell_c = ln(M_str / M_c) + F_c,
with b = -3T for a missing N = 1 vector (the conservative, feasibility-favouring choice; a massive
vector multiplet has -2T) and b = +T for a missing chiral multiplet.  Superpartners split inside the
M02 window at m_s = M_S e^{x_s} shift the requirement by -b_s x_s / (2 pi).  Relative to SU(2):
    sum_c v_c ell_c - sum_s w_s x_s = t,   t = 2 pi (delta_1 - delta_2, delta_3 - delta_2),
v = (b1 - b2, b3 - b2).  t comes from rge.offsets (two-loop, this audit's own code).

Everything group-theoretic is exact (Fractions); the LP is HiGHS through scipy; 22B's infeasibility
is certified by explicit Farkas vectors evaluated in exact rationals with t rounded outward.
"""
from __future__ import annotations

import math
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog

import common as C
import rge

# ---------------------------------------------------------------- exact group theory
T3 = {1: Fr(0), 3: Fr(1, 2), 8: Fr(3)}
T2 = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}


def tvec(d3: int, d2: int, y: Fr) -> tuple[Fr, Fr, Fr]:
    """Dynkin indices (T1, T2, T3) of one complex SM irrep; U(1) GUT-normalised (3/5) Y^2 dim."""
    return (Fr(3, 5) * y * y * d3 * d2, T2[d2] * d3, T3[d3] * d2)


def rel(t: tuple[Fr, Fr, Fr]) -> tuple[Fr, Fr]:
    return (t[0] - t[1], t[2] - t[1])


def add(*vs):
    return tuple(sum(c) for c in zip(*vs))


def scale(k, v):
    return tuple(k * c for c in v)


COMPONENT = {  # (d3, d2, Y) of the 22B/SU(5) component labels
    "Q": (3, 2, Fr(1, 6)), "u": (3, 1, Fr(-2, 3)), "e": (1, 1, Fr(1)),
    "T": (3, 1, Fr(1, 3)), "D": (1, 2, Fr(-1, 2)), "S": (1, 1, Fr(0)),
}


def bhop_broken_classes(classes_24c):
    """Rebuild the 32 broken Spin(10)/(SM x U(1)_{B-L}) generators from 24C's (6Y, 3BL, char, mult)
    rows, pair each with its conjugate, and return exact T sums per conjugate pair."""
    rows = []
    for c in classes_24c:
        y = Fr(c["6Y"], 6)
        m = c["multiplicity"]
        d3, d2 = {6: (3, 2), 3: (3, 1), 1: (1, 1)}[m]
        rows.append({"Y": y, "BL3": c["3BL"], "char": tuple(c["wilson"]), "d3": d3,
                     "d2": d2, "mult": m, "T": tvec(d3, d2, y)})
    pairs = {}
    for r in rows:
        key = (abs(r["Y"]), r["d3"], r["d2"], abs(r["BL3"]))
        pairs.setdefault(key, []).append(r)
    out = {}
    names = {(Fr(5, 6), 3, 2): "XY", (Fr(1, 6), 3, 2): "XpYp", (Fr(2, 3), 3, 1): "U3", (Fr(1), 1, 1): "WR"}
    for key, rs in pairs.items():
        assert len(rs) == 2 and rs[0]["Y"] == -rs[1]["Y"], key
        name = names[key[:3]]
        out[name] = {"T": add(rs[0]["T"], rs[1]["T"]), "chars": sorted(r["char"] for r in rs),
                     "generators": rs[0]["mult"] + rs[1]["mult"]}
    return out


def species_vectors():
    """MSSM-minus-SM one-loop coefficients per splittable species, as w = (b1-b2, b3-b2)."""
    fam = {"Qt": ((3, 2, Fr(1, 6)), Fr(1)), "ut": ((3, 1, Fr(-2, 3)), Fr(1)), "dt": ((3, 1, Fr(1, 3)), Fr(1)),
           "Lt": ((1, 2, Fr(-1, 2)), Fr(1)), "et": ((1, 1, Fr(1)), Fr(1))}
    sp = {}
    # complex scalars count T/2 relative to a chiral multiplet's fermion+scalar T (Weyl 2T/3 + scalar T/3)
    # Using b-coefficients: Weyl fermion 2/3 T, complex scalar 1/3 T.
    for k, ((d3, d2, y), _) in fam.items():
        for g in (1, 2, 3):
            sp[f"{k}{g}"] = scale(Fr(1, 3), tvec(d3, d2, y))
    sp["gluino"] = (Fr(0), Fr(0), Fr(2))                       # Majorana adjoint: 2/3 * T(adj) = 2
    sp["wino"] = (Fr(0), Fr(4, 3), Fr(0))
    hd = tvec(1, 2, Fr(1, 2))
    sp["higgsinos"] = scale(Fr(2, 3) * 2, hd)                  # two Weyl doublets
    sp["heavyHiggs"] = scale(Fr(1, 3), hd)                     # one extra complex doublet
    return sp


def check_species_total(sp):
    tot = add(*sp.values())
    mssm_minus_sm = (Fr(33, 5) - Fr(41, 10), Fr(1) + Fr(19, 6), Fr(-3) + Fr(7))
    return tot, mssm_minus_sm, tot == mssm_minus_sm


def light_vector_22b(fields):
    """Non-universal part of the light 22B spectrum: sum mult * rel(T) over listed fields."""
    v = (Fr(0), Fr(0))
    comp = {}
    for f in fields:
        d3, d2, y = COMPONENT[f["component"]]
        tv = tvec(d3, d2, y)
        v = add(v, scale(f["mult"], rel(tv)))
        comp[f["component"] + "/" + f["kind"]] = comp.get(f["component"] + "/" + f["kind"], 0) + f["mult"]
    return v, comp


# ---------------------------------------------------------------- string-side bounds
KAPPA = 2 * math.exp((1 - 0.5772156649015329) / 2) * 3 ** -0.75 / math.sqrt(2 * math.pi)   # M_str sqrt(a')


def ell_max(theta, dim, gs_max=1.0, g4sq=C.G_STR ** 2, kappa=KAPPA):
    """Largest missing-partner log in a weakly coupled Kaehler-type limit.

    g_s^2 = g4^2 V6 / (2 (2 pi)^7 a'^3); 'dim' real dimensions are large with radius R_L, the rest at
    the string length: g_s^2 = g4^2 rho^(dim) / (4 pi) with rho = R_L/sqrt(a') (dim = 6, 2, 1).  The
    twisted tower on the large circle is calibrated exactly by its zeta determinant:
    ell = ln(M_str pi R_L / sin(pi theta)) (lowest mode theta/R_L plus the rest of the tower)."""
    rho = (4 * math.pi * gs_max ** 2 / g4sq) ** (1 / dim)
    return math.log(kappa * math.pi * rho / math.sin(math.pi * theta)), rho


def ell_max_table():
    rows = []
    for label, theta in (("Z3", 1 / 3), ("Z2", 1 / 2)):
        for dlabel, dim in (("isotropic_6D", 6), ("complex_1D", 2), ("real_1D_nonCY", 1)):
            for gs in (1.0, 2.0):
                for kap_label, kap in (("kappa_Kaplunovsky", KAPPA), ("kappa_generous_0.6", 0.6)):
                    e, rho = ell_max(theta, dim, gs, kappa=kap)
                    rows.append({"quotient": label, "limit": dlabel, "gs_max": gs, "kappa": kap_label,
                                 "rho_max": rho, "ell_max": e})
    return rows


# ---------------------------------------------------------------- LP
def target_t(ms, **kw):
    o = rge.offsets(ms, **kw)
    return np.array([2 * math.pi * o["relative_SU2"][0], 2 * math.pi * o["relative_SU2"][2]]), o


def solve(classes, t, species, window, objective="minmax", caps=None, focus=None, floor=0.0, fixed=None):
    """classes: {name: v (2-vector)}; species: {name: w}; window: (lo, hi) for every x_s.
    objective 'minmax' minimises L = max_c ell_c; 'focus' minimises ell_focus.  caps: {name: upper}."""
    cn, sn = list(classes), list(species)
    nc, ns = len(cn), len(sn)
    nv = nc + ns + 1
    A_eq = np.zeros((2, nv))
    for j, c in enumerate(cn):
        A_eq[:, j] = [float(classes[c][0]), float(classes[c][1])]
    for k, s in enumerate(sn):
        A_eq[:, nc + k] = [-float(species[s][0]), -float(species[s][1])]
    bounds = [(floor, None)] * nc + [window] * ns + [(None, None)]
    if caps:
        for c, u in caps.items():
            bounds[cn.index(c)] = (floor, u)
    if fixed:
        for c, u in fixed.items():
            bounds[cn.index(c)] = (u, u)
    cost = np.zeros(nv)
    A_ub, b_ub = [], []
    if objective == "minmax":
        cost[-1] = 1.0
        for j in range(nc):
            if fixed and cn[j] in fixed:
                continue
            row = np.zeros(nv)
            row[j], row[-1] = 1.0, -1.0
            A_ub.append(row)
            b_ub.append(0.0)
    else:
        cost[cn.index(focus)] = 1.0
    res = linprog(cost, A_ub=np.array(A_ub) if A_ub else None, b_ub=b_ub if b_ub else None,
                  A_eq=A_eq, b_eq=t, bounds=bounds, method="highs")
    if res.status == 2:
        return {"feasible": False}
    if res.status != 0:
        raise RuntimeError(res.message)
    sol = {"feasible": True, "objective": res.fun,
           "ell": {c: res.x[j] for j, c in enumerate(cn)},
           "x": {s: res.x[nc + k] for k, s in enumerate(sn)}}
    return sol


def dual_bound(classes, t, species, window, n_angles=7200):
    """Weak-duality lower bound on max_c ell_c, maximised over y on the unit circle:
    L >= (y.t + sum_s min_{x in window} (y.w_s) x) / sum_c max(y.v_c, 0)."""
    best = (-math.inf, None)
    lo, hi = window
    for k in range(n_angles):
        a = 2 * math.pi * k / n_angles
        y = (math.cos(a), math.sin(a))
        num = y[0] * t[0] + y[1] * t[1]
        for w in species.values():
            yw = y[0] * float(w[0]) + y[1] * float(w[1])
            num += min(yw * lo, yw * hi)
        den = sum(max(y[0] * float(v[0]) + y[1] * float(v[1]), 0.0) for v in classes.values())
        if den <= 0:
            if num > 0:
                return {"bound": math.inf, "y": y, "certificate": "infeasible"}
            continue
        if num / den > best[0]:
            best = (num / den, y)
    return {"bound": best[0], "y": best[1]}


def farkas_exact(y, classes, t_box, species, window):
    """Exact-rational check of a Farkas-type certificate.  t_box: per-component (lo, hi) rationals.
    Returns min over the box of y.t + sum_s min_x (y.w_s) x, and y.v_c for every class."""
    y = (Fr(y[0]), Fr(y[1]))
    yt_min = sum(min(y[i] * t_box[i][0], y[i] * t_box[i][1]) for i in range(2))
    lo, hi = window
    split = sum(min(y[0] * w[0] * lo + y[1] * w[1] * lo, y[0] * w[0] * hi + y[1] * w[1] * hi)
                for w in species.values())
    yv = {c: y[0] * v[0] + y[1] * v[1] for c, v in classes.items()}
    return {"y": [str(y[0]), str(y[1])], "y_dot_t_min": yt_min, "split_min": split, "y_dot_v": yv}


def frac_out(x: float, up: bool, den=1000) -> Fr:
    f = Fr(math.floor(x * den) if not up else math.ceil(x * den), den)
    return f


def probe():
    inp = C.load_inputs()
    classes_24c = inp["claims_24c"]["BHOP_broken_root_classes"]
    bh = bhop_broken_classes(classes_24c)
    tsum = add(*[v["T"] for v in bh.values()])
    gens = sum(v["generators"] for v in bh.values())
    sp = species_vectors()
    sp_tot, sp_ref, sp_ok = check_species_total(sp)
    wsp = {k: rel(v) for k, v in sp.items()}
    trip = rel(tvec(3, 1, Fr(1, 3)))                      # one missing colour triplet (+T, chiral)
    # missing-partner classes
    vec3 = {k: scale(-3, rel(v["T"])) for k, v in bh.items()}
    vec2 = {k: scale(-2, rel(v["T"])) for k, v in bh.items()}
    bhop3 = dict(vec3, TrHu=trip, TrHd=trip)
    bhop2 = dict(vec2, TrHu=trip, TrHd=trip)
    xy3 = scale(-3, rel(add(tvec(3, 2, Fr(-5, 6)), tvec(3, 2, Fr(5, 6)))))
    b22 = {"XY": xy3, "TrHu": trip, "TrHd": trip}
    b22_2 = {"XY": scale(Fr(2, 3), xy3), "TrHu": trip, "TrHd": trip}
    # 22B light spectra
    light = {}
    for name, s in inp["tetraquadric"].items():
        v, comp = light_vector_22b(s["fields"])
        light[name] = {"light_nonuniversal_v": [str(v[0]), str(v[1])],
                       "equals_one_Higgs_pair": v == scale(-2, trip),
                       "component_counts": comp}
    # BHOP light spectrum (complete families + one Higgs pair + 3 N)
    bl = inp["BHOP"]["light"]
    bh_light = add(scale(bl["Q"], rel(tvec(3, 2, Fr(1, 6)))), scale(bl["u"], rel(tvec(3, 1, Fr(-2, 3)))),
                   scale(bl["d"], rel(tvec(3, 1, Fr(1, 3)))), scale(bl["L"], rel(tvec(1, 2, Fr(-1, 2)))),
                   scale(bl["e"], rel(tvec(1, 1, Fr(1)))),
                   scale(bl["Hu"] + bl["Hd"], rel(tvec(1, 2, Fr(1, 2)))),
                   scale(bl["T"] + bl["Tbar"], rel(tvec(3, 1, Fr(1, 3)))))
    # requirement vectors
    rows = []
    lmax = ell_max_table()
    lmax_lookup = {(r["quotient"], r["limit"], r["gs_max"], r["kappa"]): r["ell_max"] for r in lmax}
    for ms in C.MS_POINTS:
        t, o = target_t(ms)
        lo, hi = math.log(1e10 / ms), math.log(1e12 / ms)
        row = {"MS_GeV": ms, "t": list(t), "window_x": [lo, hi]}
        for label, cls in (("BHOP_b-3T", bhop3), ("BHOP_b-2T", bhop2), ("22B_b-3T", b22), ("22B_b-2T", b22_2)):
            res = {}
            for split_label, spc, win in (("no_split", {}, (0.0, 0.0)), ("window_split", wsp, (lo, hi))):
                mm = solve(cls, t, spc, win)
                xyfocus = solve(cls, t, spc, win, objective="focus", focus="XY")
                db = dual_bound(cls, t, spc, win)
                res[split_label] = {"minmax": mm, "min_ell_XY": xyfocus, "dual_bound_minmax": db}
            row[label] = res
        rows.append(row)
    # g_str scan and input-variation envelope for the 1e11 requirement
    env = []
    for kw in ({}, {"route": "B"}, {"loops": 3}, {"alpha_s": C.ALPHA_S - C.ALPHA_S_SIGMA},
               {"alpha_s": C.ALPHA_S + C.ALPHA_S_SIGMA}, {"mt": C.MT - C.MT_SIGMA}, {"mt": C.MT + C.MT_SIGMA},
               {"tan_beta": 3.0}, {"g_str": 0.5}, {"g_str": 0.6}, {"g_str": 0.8}, {"g_str": 0.9}, {"g_str": 1.0},
               {"g_str": 1.2}):
        t, _ = target_t(1e11, **kw)
        win = (math.log(0.1), math.log(10.0))
        mm = solve(bhop3, t, wsp, win)
        xy = solve(b22, t, wsp, win, objective="focus", focus="XY")
        env.append({"variation": kw or {"central": True}, "t": list(t),
                    "BHOP_minmax_window": mm.get("objective") if mm["feasible"] else None,
                    "22B_min_ell_XY_window": xy.get("objective") if xy["feasible"] else None})
    # BHOP structure scans at the 1e11 reference with window splits
    t11, _ = target_t(1e11)
    win11 = (math.log(0.1), math.log(10.0))
    scans = {"triplet_ell_fixed": [], "floor": [], "D6_capped": None, "c_required": None}
    for lh in (0.0, 1.0, 2.0, 3.0, 4.0):
        r_ = solve(bhop3, t11, wsp, win11, fixed={"TrHu": lh, "TrHd": lh})
        scans["triplet_ell_fixed"].append({"ell_triplets": lh,
                                           "minmax_others": r_["objective"] if r_["feasible"] else None})
    for fl in (0.0, -0.5, -1.0, -2.0):
        r_ = solve(bhop3, t11, wsp, win11, floor=fl)
        r2 = solve(b22, t11, wsp, win11, objective="focus", focus="XY", floor=fl)
        scans["floor"].append({"floor": fl, "BHOP_minmax": r_["objective"] if r_["feasible"] else None,
                               "22B_min_ell_XY": r2["objective"] if r2["feasible"] else None})
    import proton as _p
    d6cap = _p.screen()["D6_XY"]["ell_XY_max_from_D6"]
    r_ = solve(bhop3, t11, wsp, win11, caps={"XY": d6cap, "XpYp": d6cap})
    scans["D6_capped"] = {"cap": d6cap, "BHOP_minmax": r_["objective"] if r_["feasible"] else None}
    # anisotropic ln-coefficient needed: ell_required / ell_max(c = 1)
    need_bhop = min(e["BHOP_minmax_window"] for e in env)
    need_22b = None
    scans["c_required"] = {"BHOP_minmax_min_over_envelope": need_bhop}
    # fixed-point bound on the ln R coefficient in a degeneration whose large curve carries a Z_N
    # action with n_fix fixed points: |fixed term| <= n_fix (N^2 - 1) / (12 N); c <= 1 + 2 |fixed|.
    def cmax(N, nfix):
        return 1 + 2 * Fr(nfix * (N * N - 1), 12 * N)
    scans["c_fixed_point_bounds"] = {"Z3_P1_2fix": str(cmax(3, 2)), "Z3_elliptic_3fix": str(cmax(3, 3)),
                                     "Z2_P1_2fix": str(cmax(2, 2)), "Z2_elliptic_4fix": str(cmax(2, 4))}
    # Farkas certificates for 22B (exact), t boxed by the envelope +-0.05 outward
    t_all = np.array([e["t"] for e in env])
    t_box = [(frac_out(t_all[:, i].min() - 0.05, False), frac_out(t_all[:, i].max() + 0.05, True))
             for i in range(2)]
    win_exact = (Fr(-2303, 1000), Fr(2303, 1000))     # |ln 10| < 2.303 rounded outward... see below
    win_exact = (Fr(-2303, 1000) - Fr(1, 1000), Fr(2303, 1000) + Fr(1, 1000))
    cert_nosplit = farkas_exact((1, 2), b22, t_box, {}, (Fr(0), Fr(0)))
    cert_split = farkas_exact((-1, Fr(2, 5)), b22, t_box, wsp, win_exact)
    # 22B: ell_XY >= (y'.t_min + split_min) / (y'.v_XY)
    yv = cert_split["y_dot_v"]["XY"]
    ell_xy_lb = (cert_split["y_dot_t_min"] + cert_split["split_min"]) / yv
    # D6 limit (from proton.py) -- imported lazily to keep modules independent
    import proton
    d6 = proton.screen()["D6_XY"]
    out = {
        "BHOP_classes": {k: {"T": [str(c) for c in v["T"]], "chars": v["chars"], "generators": v["generators"],
                             "v_b-3T": [str(c) for c in vec3[k]]} for k, v in bh.items()},
        "BHOP_T_sum": [str(c) for c in tsum], "BHOP_generators": gens,
        "BHOP_T_sum_ok": tsum == (Fr(8), Fr(6), Fr(5)) and gens == 32,
        "BHOP_light_nonuniversal_v": [str(c) for c in bh_light],
        "BHOP_light_is_one_Higgs_pair": bh_light == scale(-2, trip),
        "triplet_v": [str(c) for c in trip],
        "XY_v_b-3T": [str(c) for c in xy3],
        "species_w": {k: [str(c) for c in v] for k, v in wsp.items()},
        "species_total_T_check": {"sum": [str(c) for c in sp_tot], "MSSM_minus_SM": [str(c) for c in sp_ref],
                                  "ok": sp_ok},
        "light_22B": light,
        "ell_max_table": lmax,
        "ell_max_headline": {
            "Z3_complex1D_gs1": lmax_lookup[("Z3", "complex_1D", 1.0, "kappa_Kaplunovsky")],
            "Z2_complex1D_gs1": lmax_lookup[("Z2", "complex_1D", 1.0, "kappa_Kaplunovsky")],
            "Z3_real1D_gs1": lmax_lookup[("Z3", "real_1D_nonCY", 1.0, "kappa_Kaplunovsky")],
            "Z3_real1D_gs2_generous": lmax_lookup[("Z3", "real_1D_nonCY", 2.0, "kappa_generous_0.6")],
        },
        "rows": rows,
        "envelope_1e11": env,
        "farkas_22B": {
            "t_box": [[str(a), str(b)] for a, b in t_box],
            "no_split_y": cert_nosplit["y"],
            "no_split_y_dot_t_max": str(-farkas_exact((-1, -2), b22, t_box, {}, (Fr(0), Fr(0)))["y_dot_t_min"]),
            "no_split_y_dot_v": {k: str(v) for k, v in cert_nosplit["y_dot_v"].items()},
            "split_y": cert_split["y"], "split_window": [str(win_exact[0]), str(win_exact[1])],
            "split_y_dot_t_min": str(cert_split["y_dot_t_min"]), "split_min": str(cert_split["split_min"]),
            "split_y_dot_v": {k: str(v) for k, v in cert_split["y_dot_v"].items()},
            "ell_XY_lower_bound": str(ell_xy_lb), "ell_XY_lower_bound_float": float(ell_xy_lb),
        },
        "D6": d6,
        "kappa": KAPPA,
        "scans_1e11": scans,
    }
    return out


if __name__ == "__main__":
    import json
    r = probe()
    print(json.dumps(C.rnd({k: r[k] for k in ("BHOP_T_sum", "BHOP_T_sum_ok", "BHOP_light_is_one_Higgs_pair",
                                                 "species_total_T_check", "ell_max_headline", "farkas_22B",
                                                 "kappa")}, 5), indent=1))
    for k, v in r["light_22B"].items():
        print(k, v["light_nonuniversal_v"], v["equals_one_Higgs_pair"])
    for row in r["rows"]:
        print("MS", row["MS_GeV"], [round(x, 3) for x in row["t"]])
        for lab in ("BHOP_b-3T", "BHOP_b-2T", "22B_b-3T", "22B_b-2T"):
            for sl in ("no_split", "window_split"):
                q = row[lab][sl]
                mm = q["minmax"]
                fx = q["min_ell_XY"]
                print(f"  {lab:10s} {sl:12s} minmax={mm.get('objective', 'INF') if mm['feasible'] else 'INFEAS'}"
                      f" dual={q['dual_bound_minmax']['bound']:.4g}"
                      f" minXY={fx.get('objective') if fx['feasible'] else 'INFEAS'}")
                if mm["feasible"]:
                    print("     ell:", {k: round(v, 3) for k, v in mm["ell"].items()})
    for e in r["envelope_1e11"]:
        print(e["variation"], [round(x, 2) for x in e["t"]], e["BHOP_minmax_window"], e["22B_min_ell_XY_window"])
    print("D6", r["D6"])
    print(json.dumps(C.rnd(r["scans_1e11"], 4), indent=1))
