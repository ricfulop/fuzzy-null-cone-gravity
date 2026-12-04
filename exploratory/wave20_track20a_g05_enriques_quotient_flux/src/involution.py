"""Task 1 core: the fibre lift of beta3, its Calabi-Yau sign, the section
exchange, and its action on the I5 fibre components over S.

Everything here is exact.  The symbolic checks use fully generic skew data
(independent symbolic coefficients), so they hold for every G05 member,
including the special B2 of 1908.01110.
"""
from fractions import Fraction as Fr

import sympy as sp

from common import write_json
import model as M


# ---------------------------------------------------------------- symbolic
def symbolic_lift_checks():
    data, _ = M.generic_skew_symbols()
    z, a5, a4, a3, a2, a0 = (data[k] for k in ("z", "a5", "a4", "a3", "a2", "a0"))
    P = M.tate_P(z, a5, a4, a3, a2, a0)
    Rgen = sp.Symbol("r40") * M.n**4 + sp.Symbol("r22a") * M.n**2 * M.m1**2 \
        + sp.Symbol("r22b") * M.n**2 * M.m2**2 + sp.Symbol("r22c") * M.n**2 * M.m1 * M.m2 \
        + sum(sp.Symbol("r04_%d" % i) * M.m1**i * M.m2**(4 - i) for i in range(5))
    Q = M.s**2 - Rgen
    out = {}
    # skew data really is skew, invariant basis really invariant
    out["skew_sections_change_sign"] = all(
        sp.expand(M.apply_sigma(f) + f) == 0 for f in M.skew_basis())
    out["inv_sections_invariant"] = all(
        sp.expand(M.apply_sigma(f) - f) == 0 for f in M.inv_basis())
    out["Q_invariant"] = sp.expand(M.apply_sigma(Q) - Q) == 0
    img0 = M.phi0_images()
    img1 = M.phi1_images(a5, a3, z)
    out["P_invariant_phi0"] = sp.expand(M.pull_back(P, img0) - P) == 0
    out["P_invariant_phi1"] = sp.expand(M.pull_back(P, img1) - P) == 0
    # weighted homogeneity of the images (the maps commute with the torus)
    def degs(expr):
        polyd = sp.Poly(expr, *M.COORDS)
        ds = set()
        for mon in polyd.monoms():
            d = [0, 0, 0]
            for e, c in zip(mon, M.COORDS):
                for k in range(3):
                    d[k] += e * M.WEIGHTS[c][k]
            ds.add(tuple(d))
        return ds
    homog = True
    for img in (img0, img1):
        for c in M.COORDS:
            if degs(img[c]) != {M.WEIGHTS[c]}:
                homog = False
    out["images_weighted_homogeneous"] = homog
    # CY weight condition: sum of coordinate weights = deg P + deg Q
    tot = [sum(M.WEIGHTS[c][k] for c in M.COORDS) for k in range(3)]
    out["sum_weights"] = tot
    out["degP_plus_degQ"] = [M.DEG_P[k] + M.DEG_Q[k] for k in range(3)]
    out["calabi_yau_weights"] = tot == out["degP_plus_degQ"]
    # Jacobian determinants of the homogeneous maps
    dets = {}
    for name, img in (("phi0", img0), ("phi1", img1)):
        J = sp.Matrix([[sp.diff(img[c], d) for d in M.COORDS] for c in M.COORDS])
        dets[name] = sp.simplify(J.det())
    out["jacobian_det_phi0"] = str(dets["phi0"])
    out["jacobian_det_phi1"] = str(dets["phi1"])
    # Omega = Res Theta/(P Q); Phi^*Omega = det/(kappa_P kappa_Q) Omega with
    # kappa = 1 here (P and Q invariant), so the sign is the determinant.
    out["omega_sign_phi0"] = int(dets["phi0"])
    out["omega_sign_phi1"] = int(dets["phi1"])
    # Weierstrass relative form denominator dP/dy (w = 1): sign under each lift
    dPdy = sp.diff(P, M.y)
    out["dPdy_phi0_ratio"] = str(sp.simplify(M.pull_back(dPdy, img0) / dPdy))
    out["dPdy_phi1_ratio"] = str(sp.simplify(M.pull_back(dPdy, img1) / dPdy))
    # ---- node branches over S = {z = 0}: tangent cone y (y - a5 x) at x=y=0
    uloc = M.y
    vloc = sp.expand(M.y - a5 * M.x - a3 * z**2 * M.w)
    u_img1 = M.pull_back(uloc, img1).subs(M.w, 1)
    v_img1 = M.pull_back(vloc, img1).subs(M.w, 1)
    u_img0 = M.pull_back(uloc, img0).subs(M.w, 1)
    v_img0 = M.pull_back(vloc, img0).subs(M.w, 1)
    out["phi1_pulls_u_to_v"] = sp.expand(u_img1 - vloc.subs(M.w, 1)) == 0
    out["phi1_pulls_v_to_u"] = sp.expand(v_img1 - uloc) == 0
    out["phi0_pulls_u_to_minus_u"] = sp.expand(u_img0 + uloc) == 0
    out["phi0_pulls_v_to_minus_v"] = sp.expand(v_img0 + vloc.subs(M.w, 1)) == 0
    return out


# ------------------------------------------------------ local A4 resolution
def node_component_labels():
    """Which exceptional curve E_i of the A4 resolution u v = c z^5 a section
    meets, from (ord_z u, ord_z v) along the section with a's units."""
    zz, A5, A4, A3, A2 = sp.symbols("zz A5 A4 A3 A2")
    A0 = -(A5 + A4 + A3 + A2)
    def uv(xv, yv):
        return (sp.expand(yv), sp.expand(yv - A5 * xv - A3 * zz**2))
    def ordz(e):
        e = sp.together(sp.expand(e))
        num, den = sp.fraction(e)
        pn = sp.Poly(sp.expand(num), zz)
        pd = sp.Poly(sp.expand(den), zz)
        return min(m[0] for m in pn.monoms()) - min(m[0] for m in pd.monoms())
    # curve in Tate form y^2 + B1 x y + B3 y = x^3 + B2 x^2 + B4 x + B6
    B1, B3 = -A5, -A3 * zz**2
    B2, B4, B6 = A4 * zz, A2 * zz**3, A0 * zz**5
    def neg(P):
        if P is None:
            return None
        return (P[0], sp.simplify(-P[1] - B1 * P[0] - B3))
    def add(P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if sp.simplify(x1 - x2) == 0:
            if sp.simplify(y1 + y2 + B1 * x2 + B3) == 0:
                return None
            lam = (3 * x1**2 + 2 * B2 * x1 + B4 - B1 * y1) / (2 * y1 + B1 * x1 + B3)
        else:
            lam = (y2 - y1) / (x2 - x1)
        nu = y1 - lam * x1
        x3 = sp.simplify(lam**2 + B1 * lam - B2 - x1 - x2)
        y3 = sp.simplify(-(lam + B1) * x3 - nu - B3)
        return (x3, y3)
    tau = (zz**2, zz**3)
    on_curve = sp.simplify(tau[1]**2 + B1 * tau[0] * tau[1] + B3 * tau[1]
                           - (tau[0]**3 + B2 * tau[0]**2 + B4 * tau[0] + B6)) == 0
    ups = neg(tau)
    ups_paper = (zz**2, -(zz + (A4 + A2 + A0)) * zz**2)
    ups_is_minus_tau = all(sp.simplify(a - b) == 0 for a, b in zip(ups, ups_paper))
    two_tau = add(tau, tau)
    labels = {}
    for name, P in (("tau", tau), ("upsilon=-tau", ups), ("2tau", two_tau)):
        u, v = uv(*P)
        ou, ov = ordz(u), ordz(v)
        labels[name] = {"ord_u": ou, "ord_v": ov}
    return {"tau_on_curve": on_curve, "upsilon_equals_minus_tau": ups_is_minus_tau,
            "labels": labels}


# ------------------------------------------------------------ group law, Q
def _curve(zv, a5, a4, a3, a2):
    a0 = -(a5 + a4 + a3 + a2)
    return {"B1": -a5, "B2": a4 * zv, "B3": -a3 * zv**2, "B4": a2 * zv**3,
            "B6": a0 * zv**5}


def _on(C, P):
    if P is None:
        return True
    X, Y = P
    return Y * Y + C["B1"] * X * Y + C["B3"] * Y == X**3 + C["B2"] * X * X + C["B4"] * X + C["B6"]


def _neg(C, P):
    if P is None:
        return None
    return (P[0], -P[1] - C["B1"] * P[0] - C["B3"])


def _add(C, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 + y2 + C["B1"] * x2 + C["B3"] == 0:
            return None
        lam = (3 * x1 * x1 + 2 * C["B2"] * x1 + C["B4"] - C["B1"] * y1) / (2 * y1 + C["B1"] * x1 + C["B3"])
    else:
        lam = (y2 - y1) / (x2 - x1)
    nu = y1 - lam * x1
    x3 = lam * lam + C["B1"] * lam - C["B2"] - x1 - x2
    y3 = -(lam + C["B1"]) * x3 - nu - C["B3"]
    return (x3, y3)


def _mul(C, k, P):
    R = None
    Q = P if k >= 0 else _neg(C, P)
    for _ in range(abs(k)):
        R = _add(C, R, Q)
    return R


def group_law_checks():
    # values of (z, a5, a4, a3, a2) at b; at sigma(b) all change sign
    vb = tuple(Fr(v) for v in (2, 3, -1, 5, -4))
    vs = tuple(-v for v in vb)
    Cb, Cs = _curve(*vb), _curve(*vs)
    def tau(vals):
        return (vals[0] ** 2, vals[0] ** 3)
    def phi0(P):
        return None if P is None else (P[0], -P[1])
    def phi1(vals, P):
        if P is None:
            return None
        zv, a5, _, a3, _ = vals
        return (P[0], P[1] - a5 * P[0] - a3 * zv * zv)
    def beta4(vals, Ctarget, tau_target, P):
        return _add(Ctarget, phi1(vals, P), tau_target)
    def paper_literal(Ctarget, tau_target, P):
        return _add(Ctarget, phi0(P), tau_target)
    tb, ts = tau(vb), tau(vs)
    ub, us = _neg(Cb, tb), _neg(Cs, ts)
    out = {"tau_on_E_b": _on(Cb, tb), "tau_on_E_sb": _on(Cs, ts)}
    b4 = lambda P: beta4(vb, Cs, ts, P)
    b4back = lambda P: beta4(vs, Cb, tb, P)
    tests = {"zeta": None, "tau": tb, "upsilon": ub, "2tau": _mul(Cb, 2, tb),
             "3tau": _mul(Cb, 3, tb), "-2tau": _mul(Cb, -2, tb)}
    out["beta4_is_involution_on_tests"] = all(b4back(b4(P)) == P for P in tests.values())
    out["beta4_zeta_to_tau"] = b4(None) == ts
    out["beta4_tau_to_zeta"] = b4(tb) is None
    img_ups = b4(ub)
    out["beta4_upsilon_equals_2tau"] = img_ups == _mul(Cs, 2, ts)
    out["beta4_upsilon_equals_upsilon"] = img_ups == us
    out["three_tau_nonzero"] = _mul(Cb, 3, tb) is not None
    out["phi0_fixes_upsilon"] = phi0(ub) == us
    out["phi0_fixes_tau"] = phi0(tb) == ts
    out["phi1_tau_to_minus_tau"] = phi1(vb, tb) == _neg(Cs, ts)
    lit = lambda P: paper_literal(Cs, ts, P)
    litback = lambda P: paper_literal(Cb, tb, P)
    out["paper_literal_square_on_zeta_is_2tau"] = litback(lit(None)) == _mul(Cb, 2, tb)
    out["paper_literal_is_involution"] = litback(lit(None)) is None
    # torsion check: tau has infinite order at this point: no k <= 12 with k tau = 0
    out["tau_order_gt_12"] = all(_mul(Cb, k, tb) is not None for k in range(1, 13))
    out["values_b"] = [str(v) for v in vb]
    return out


def component_action():
    """Labels: E0 = strict transform of the nodal curve (meets zeta), E_i with
    (ord u, ord v) = (i, 5-i).  Phi1 swaps u and v, so E_i -> E_{5-i} (k -> -k);
    translation by tau adds tau's label; beta4 = t_tau o Phi1."""
    lab = node_component_labels()
    def label(d):
        # the smaller of (ord u, ord v) is unaffected by the coordinate change
        # to the normal form u'v' = c z^5 (corrections are O(z^3, u^2, v^2, zu, zv))
        ou, ov = d["ord_u"], d["ord_v"]
        return ou if ou < ov else (5 - ov) % 5
    k_tau = label(lab["labels"]["tau"])
    k_ups = label(lab["labels"]["upsilon=-tau"])
    k_2tau = label(lab["labels"]["2tau"])
    homomorphism_ok = (k_ups % 5 == (-k_tau) % 5) and (k_2tau == (2 * k_tau) % 5)
    perm = [(k_tau - k) % 5 for k in range(5)]
    fixed = [k for k in range(5) if perm[k] == k]
    orbits = []
    seen = set()
    for k in range(5):
        if k in seen:
            continue
        orb = sorted({k, perm[k]})
        seen.update(orb)
        orbits.append(orb)
    # adjacency of the affine A4 cycle preserved?
    adj = {frozenset((k, (k + 1) % 5)) for k in range(5)}
    preserves_adjacency = {frozenset((perm[a], perm[b])) for a, b in map(tuple, adj)} == adj
    inv_fibral_rank = len(orbits) - 1  # minus pi^* S = sum of all components
    return {"labels": lab, "k_tau": k_tau, "k_upsilon": k_ups % 5, "k_2tau": k_2tau,
            "label_map_is_homomorphism_on_tests": homomorphism_ok,
            "beta4_permutation_k_to": perm, "fixed_nodes": fixed, "orbits": orbits,
            "preserves_affine_A4_adjacency": preserves_adjacency,
            "is_identity": perm == list(range(5)),
            "invariant_cartan_rank": inv_fibral_rank,
            "upsilon_component": k_ups % 5, "beta4_image_of_upsilon_component": perm[k_ups % 5]}


def main():
    res = {"symbolic": symbolic_lift_checks(), "group_law_Q": group_law_checks(),
           "components": component_action()}
    write_json("t1_involution.json", res)
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(main(), indent=1, sort_keys=True))
