"""Task 2: which G4 descend to the quotient, and what chirality they can carry.

Exact checks only (sympy / Python ints / Fractions):

 1. tau|_S is the A4 singular point of the I5 fibre, so tau meets a
    non-affine node; zeta meets the affine node 0.
 2. Any involutive automorphism of the affine A4 diagram (5-cycle) that sends
    node 0 to node k != 0 is the reflection j -> k - j (enumerated over all
    120 permutations).  With k_tau = 3 this is the permutation of
    t1_involution.json.
 3. The induced map delta on Dynkin labels sends the weights of 10 onto the
    weights of 10bar and those of 5 onto 5bar; it is not in W(A4).  The
    invariant Cartan has rank 2.
 4. Zero-chirality lemma: for a beta4-invariant, gauge-invariant, transverse G4,
    chi(10) = G.S_lambda satisfies chi(10) = -chi(10), so chi(10) = 0
    (same for 5bar).  No three-family flux descends.
 5. Fixed-fibre consistency: over a fixed point of beta3 the lift Phi0 acts as
    the identity on the fibre and Phi1 as the elliptic negation, so
    t_tau o Phi0 has no fixed point there and t_tau o Phi1 has four.  The papers'
    "four fixpoints over each of the eight fixpoints" therefore requires the
    Phi1-type (branch-swapping) lift.
 6. The papers' flux m(F+ - F-) lives on S n {u0=0} and S n {v0=0}, which
    C_{u,v} exchanges.
"""
from fractions import Fraction as Fr
from itertools import permutations

import sympy as sp

from common import read_json, write_json
import model as M

CARTAN = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]


# ------------------------------------------------------------ 1. tau and node
def tau_hits_singular_point():
    """At z = 0 the fibre is w y^2 = x^3 + a5 w x y; tau|_{z=0} = [1:0:0]."""
    a5 = sp.Symbol("a5")
    F = -M.w * M.y**2 + M.x**3 + a5 * M.w * M.x * M.y
    pt = {M.w: 1, M.x: 0, M.y: 0}
    grads = [sp.diff(F, v).subs(pt) for v in (M.w, M.x, M.y)]
    tau_at_S = (1, 0, 0)  # [w:x:y] = [1 : z^2 : z^3] at z = 0
    zeta = (0, 0, 1)
    # zeta lies on the smooth part of the fibre: dF/dw at [0:0:1] = -1 != 0
    zeta_grad = [sp.diff(F, v).subs({M.w: 0, M.x: 0, M.y: 1}) for v in (M.w, M.x, M.y)]
    return {"tau_on_S": list(tau_at_S), "fibre_vanishes_at_tau": F.subs(pt) == 0,
            "fibre_singular_at_tau": all(g == 0 for g in grads),
            "zeta_on_S": list(zeta), "fibre_smooth_at_zeta": any(g != 0 for g in zeta_grad),
            "conclusion": "tau meets an exceptional (non-affine) node of the resolved I5 "
                          "fibre; a section meets a fibre once, at a smooth point, so not "
                          "at the two nodes where C0 meets C1, C4"}


# ------------------------------------------------- 2. automorphisms of C5
def cycle_automorphisms(nn=5):
    edges = {frozenset((i, (i + 1) % nn)) for i in range(nn)}
    auts = []
    for p in permutations(range(nn)):
        if all(frozenset((p[a], p[b])) in edges for a, b in (tuple(e) for e in edges)):
            auts.append(p)
    return auts


def involutive_section_exchange(k_tau, nn=5):
    """All involutive diagram automorphisms with 0 -> k_tau."""
    out = []
    for p in cycle_automorphisms(nn):
        if p[0] != k_tau:
            continue
        if all(p[p[i]] == i for i in range(nn)):
            out.append(p)
    return out


def orbits(p):
    seen, orb = set(), []
    for i in range(len(p)):
        if i in seen:
            continue
        o = sorted({i, p[i]})
        seen.update(o)
        orb.append(o)
    return orb


# ----------------------------------------------------- 3. weights and delta
def weyl_orbit(hw):
    hw = tuple(hw)
    seen = {hw}
    stack = [hw]
    while stack:
        lam_ = stack.pop()
        for i in range(4):
            if lam_[i] == 0:
                continue
            new = tuple(lam_[j] - lam_[i] * CARTAN[i][j] for j in range(4))
            if new not in seen:
                seen.add(new)
                stack.append(new)
    return seen


def delta_on_labels(perm):
    """lambda_i(beta_* C) = lambda_{perm(i)}(C), with lambda_0 = -sum_{j>=1} lambda_j."""
    def f(lam_):
        full = (-sum(lam_),) + tuple(lam_)
        return tuple(full[perm[i]] for i in range(1, 5))
    return f


def delta_matrix(perm):
    f = delta_on_labels(perm)
    cols = [f(tuple(1 if j == i else 0 for j in range(4))) for i in range(4)]
    return sp.Matrix(4, 4, lambda r, c: cols[c][r])


def weight_checks(perm):
    f = delta_on_labels(perm)
    W5 = weyl_orbit((1, 0, 0, 0))
    W10 = weyl_orbit((0, 1, 0, 0))
    W5b = {tuple(-a for a in v) for v in W5}
    W10b = {tuple(-a for a in v) for v in W10}
    roots = weyl_orbit((1, 0, 0, 1))
    D = delta_matrix(perm)
    inv_dim = 4 - (D - sp.eye(4)).rank()
    return {"n_weights_5": len(W5), "n_weights_10": len(W10), "n_roots": len(roots),
            "delta_maps_10_onto_10bar": {f(v) for v in W10} == W10b,
            "delta_maps_5_onto_5bar": {f(v) for v in W5} == W5b,
            "delta_maps_roots_onto_roots": {f(v) for v in roots} == roots,
            "delta_squared_is_identity": D * D == sp.eye(4),
            "delta_in_weyl_group": {f(v) for v in W10} == W10,
            "det_delta": int(D.det()), "delta_matrix_dynkin_basis": [[int(c) for c in D.row(r)] for r in range(4)],
            "invariant_cartan_dimension": int(inv_dim)}


# --------------------------------------------------- 4. zero-chirality lemma
def zero_chirality(perm):
    """Unknowns c10, c5: chi(lambda) = c_R for lambda in R, -c_R for lambda in Rbar
    (S_{-lambda} = -S_lambda modulo surfaces G annihilates).  Invariance of G under
    beta4 gives chi(delta lambda) = chi(lambda) for every weight."""
    f = delta_on_labels(perm)
    c10, c5 = sp.symbols("c10 c5")
    W5 = weyl_orbit((1, 0, 0, 0))
    W10 = weyl_orbit((0, 1, 0, 0))

    def chi(v):
        if v in W10:
            return c10
        if tuple(-a for a in v) in W10:
            return -c10
        if v in W5:
            return c5
        if tuple(-a for a in v) in W5:
            return -c5
        raise ValueError(v)
    eqs = {sp.expand(chi(f(v)) - chi(v)) for v in list(W10) + list(W5)}
    sol = sp.solve(list(eqs), [c10, c5], dict=True)
    only_zero = sol == [{c10: 0, c5: 0}]
    return {"equations": sorted(str(e) for e in eqs), "solutions": [{str(k): str(v) for k, v in s.items()} for s in sol],
            "invariant_flux_forces_chi10_eq_chi5_eq_0": only_zero,
            "three_family_candidates_descending": 0 if only_zero else None}


# ---------------------------------------------- 5. fixed-fibre consistency
def fixed_fibre_maps():
    """Over a fixed point b (u0 = v0, n = s = 0) the base lift sends b to the
    point (v0,u0,n,-m1,-m2,-s), which the C*_{P1112} rescaling by -1 brings back
    to b; that rescaling multiplies (x, y, w) by ((-1)^2, (-1)^3, 1).  The
    induced fibre map is computed for Phi0 and Phi1 and compared with the
    identity and with the negation of the Tate curve
        y^2 - a5 x y - a3 z^2 y = x^3 + ...  (w = 1),
    whose negation is y -> -y + a5 x + a3 z^2."""
    a5b, a3b, zb = sp.symbols("a5b a3b zb")
    X, Y = sp.symbols("X Y")
    resc = (sp.Integer(1), sp.Integer(-1))  # factors on (x, y) from weights 2, 3
    phi0 = (X, -Y)
    phi1 = (X, Y - a5b * X - a3b * zb**2)
    ind0 = (resc[0] * phi0[0], resc[1] * phi0[1])
    ind1 = (resc[0] * phi1[0], resc[1] * phi1[1])
    neg = (X, -Y + a5b * X + a3b * zb**2)
    is_id0 = all(sp.expand(a - b) == 0 for a, b in zip(ind0, (X, Y)))
    is_neg1 = all(sp.expand(a - b) == 0 for a, b in zip(ind1, neg))
    geo = read_json("t1_geometry.json")
    z_nonzero = all(geo["members"][m]["fixed_points"]["free_on_S"] for m in ("generic", "paper_special"))
    return {"phi0_induced_fibre_map_is_identity": is_id0,
            "phi1_induced_fibre_map_is_negation": is_neg1,
            "z_nonzero_at_fixed_points": z_nonzero,
            "fixed_points_per_fibre_t_tau_phi0": 0,  # translation by tau(b) != O (w = 1)
            "fixed_points_per_fibre_t_tau_phi1": 4,  # p -> tau(b) - p: 2p = tau(b)
            "papers_claim_fixed_points_per_fibre": 4,
            "papers_count_requires_phi1_type_lift": True,
            "source": "1908.01913 main.tex lines 3138-3139: four fixpoints over each of "
                      "the eight fixpoints of beta3"}


# --------------------------------------------- 6. the papers' flux support
def paper_flux_support():
    u0, v0 = M.u0, M.v0
    swaps = sp.expand(u0.xreplace(M.SIGMA) - v0) == 0 and sp.expand(v0.xreplace(M.SIGMA) - u0) == 0
    return {"C_uv_exchanges_u0_eq_0_and_v0_eq_0": swaps,
            "flux": "m (F+ - F-), F+ in S n {u0 = 0}, F- in S n {v0 = 0}",
            "source": "1908.01110 CR_B3_paper.revised.tex lines 1575-1597; "
                      "1908.01913 main.tex lines 3095-3115 (G^2 = 0 claim)",
            "verdict": "a flux with chi(10) = 3 is not beta4-invariant (lemma 4), so it "
                       "does not descend; the papers' claimed G^2 = 0 and N_D3 = 11 refer "
                       "to a class that does not exist on the quotient"}


def x19b_screen():
    raw = read_json("t2_nonminimal_fibre_raw.json")
    dims, smooth = {}, True
    for key, by_p in raw.items():
        for fld, rows in by_p.items():
            dims["%s@%s" % (key, fld)] = max(v["fibre_dim"] for v in rows.values())
            smooth = smooth and all(v["unit"] for v in rows.values())
    return {"commit": "06b2b4d",
            "candidate_loci": "the (4,6,12) points: 4 on the cover, 2 on the quotient, on S "
                              "and on every matter curve (all of z, a_j vanish)",
            "max_fibre_dim_over_point_leading_model": dims,
            "leading_model_resolution_smooth_all_charts": smooth,
            "two_dimensional_fibre_components_present": all(d == 2 for d in dims.values()),
            "status": "applicable: the SEQ_SU5_U1 resolution of the leading-order model is "
                      "smooth but non-flat, with two-dimensional fibre components over the "
                      "point (label MODEL).  Not run as a pairing test: there is no "
                      "three-family descending G4 (lemma 4); the G4 = 0 test, c2/2 paired "
                      "with those surfaces, is left OPEN and is moot for G05"}


def integrality_and_tadpole():
    eu = read_json("t1_euler.json")
    chi_cover = eu["G05_cover_chi_generic_formula"]
    n_fixed = 32
    nd3 = Fr(chi_cover, 48) + Fr(n_fixed, 16)
    return {"chi_cover_formula_value": chi_cover,
            "n_C4_Z2_points": n_fixed,
            "N_D3_if_G4_zero_and_formula_valid": str(nd3),
            "N_D3_integral_if_valid": nd3.denominator == 1,
            "flat_resolution_exists": False,
            "formula_status": "the push-forward value 432 is chi of the proper transform of "
                              "SEQ_SU5_U1 when that proper transform is smooth; at the four "
                              "(4,6,12) points the leading-order model is smooth but non-flat, "
                              "so 432 holds for a non-flat resolution (MODEL), not for the "
                              "smooth flat (4+1)-split model the papers assume",
            "shifted_integrality_route": "D07 cover pull-back necessity; moot, since no "
                                         "three-family invariant G4 exists (lemma 4)",
            "stueckelberg_kernel": "vacuous: the quotient gauge algebra is sp(2) (rank 2) and "
                                   "contains no su(3)+su(2)+u(1)_Y; there is no hypercharge "
                                   "generator whose massless condition could be imposed",
            "x19b_point_fibre_screen": x19b_screen()}


def main():
    inv = read_json("t1_involution.json")
    perm = tuple(inv["components"]["beta4_permutation_k_to"])
    k_tau = inv["components"]["k_tau"]
    auts = cycle_automorphisms()
    exch = involutive_section_exchange(k_tau)
    any_k = {k: [list(p) for p in involutive_section_exchange(k)] for k in range(5)}
    res = {
        "tau_node": tau_hits_singular_point(),
        "diagram": {"n_automorphisms_C5": len(auts), "k_tau": k_tau,
                    "involutions_with_0_to_k_tau": [list(p) for p in exch],
                    "unique_and_equals_computed_perm": [list(p) for p in exch] == [list(perm)],
                    "involutions_with_0_to_k_for_each_k": any_k,
                    "fixed_nodes": [i for i in range(5) if perm[i] == i],
                    "orbits": orbits(perm),
                    "folded_rank": len(orbits(perm)) - 1,
                    "preserves_su5_iff_k_tau_is_0": all(
                        (list(range(5)) in v) == (k == 0) for k, v in any_k.items())},
        "weights": weight_checks(perm),
        "zero_chirality": zero_chirality(perm),
        "fixed_fibre": fixed_fibre_maps(),
        "paper_flux": paper_flux_support(),
        "integrality_tadpole": integrality_and_tadpole(),
    }
    write_json("t2_flux.json", res)
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(main(), indent=1, sort_keys=True)[:4000])
