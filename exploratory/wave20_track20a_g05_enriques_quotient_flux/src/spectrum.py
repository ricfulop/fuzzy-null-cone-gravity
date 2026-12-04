"""Task 3: bulk zero modes on the Enriques surface, parity and Higgs sector.

Bulk modes of a 7-brane on S with gauge algebra g twisted by a flat Z2 bundle
(BHV 0802.3391 / DW 0802.2969 counting, CITED): split ad(g) = ad+ + ad- by
the twist; then
    vectors  = dim ad+ h^0(O)   + dim ad- h^0(eps)
    chirals  = dim ad+ (h^1(O) + h^0(K))  + dim ad- (h^1(eps) + h^0(K eps))
On an Enriques surface K = eps (the non-trivial 2-torsion line bundle), so
    h^i(O)   = (1, 0, 0),   h^i(eps) = (0, 0, 1),  h^0(K) = 0,  h^0(K eps) = 1,
and the K3 cover check h^{0,i}(K3) = (1, 0, 1) = h^i(O) + h^i(eps) holds.

Two twists are computed exactly on sl(5):
  outer: X -> -J X^T J with J symmetric (the twist the geometry forces,
         flux.py / t1_involution.json): ad+ = so(5) (dim 10), ad- dim 14;
  inner: X -> W X W, W = diag(1,1,1,-1,-1) (the hypercharge Wilson line of
         1206.6132): ad+ = su(3)+su(2)+u(1) (dim 12), ad- = (3,2)+(3bar,2).
"""
from fractions import Fraction as Fr

import sympy as sp

from common import read_json, write_json

N = 5


def sl_basis():
    B = []
    for i in range(N):
        for j in range(N):
            if i != j:
                E = sp.zeros(N, N)
                E[i, j] = 1
                B.append(E)
    for k in range(N - 1):
        H = sp.zeros(N, N)
        H[k, k] = 1
        H[k + 1, k + 1] = -1
        B.append(H)
    return B


def coords(X, B):
    """Coordinates of a traceless X in the basis B (solve exactly)."""
    c = sp.symbols("c0:%d" % len(B))
    eqs = sp.Matrix(sum((ci * Bi for ci, Bi in zip(c, B)), sp.zeros(N, N)) - X)
    sol = sp.solve(list(eqs), c, dict=True)[0]
    return [sol.get(ci, 0) for ci in c]


def twist_matrix(theta, B):
    cols = [coords(theta(Bi), B) for Bi in B]
    return sp.Matrix(len(B), len(B), lambda r, cc: cols[cc][r])


def eigen_split(T):
    n = T.shape[0]
    plus = n - (T - sp.eye(n)).rank()
    minus = n - (T + sp.eye(n)).rank()
    return int(plus), int(minus)


def rank_of_fixed_algebra(theta, B):
    """Rank = dim of the centralizer of a generic element of the fixed subalgebra
    inside the fixed subalgebra."""
    T = twist_matrix(theta, B)
    fixed = (T - sp.eye(T.shape[0])).nullspace()
    mats = [sum((v[i] * B[i] for i in range(len(B))), sp.zeros(N, N)) for v in fixed]
    # fixed "generic" element: integer combination with distinct small weights
    weights = [3, -7, 11, 2, -5, 13, 17, -19, 23, 29, -31, 37, 41, -43]
    G = sum((weights[i % len(weights)] * mats[i] for i in range(len(mats))), sp.zeros(N, N))
    a = sp.symbols("a0:%d" % len(mats))
    X = sum((ai * Mi for ai, Mi in zip(a, mats)), sp.zeros(N, N))
    comm = G * X - X * G
    A = sp.Matrix([[sp.diff(e, ai) for ai in a] for e in comm])
    return len(mats), len(mats) - A.rank()


def outer_theta():
    J = sp.Matrix(N, N, lambda i, j: 1 if i + j == N - 1 else 0)
    return (lambda X: -J * X.T * J), J


def inner_theta():
    W = sp.diag(1, 1, 1, -1, -1)
    return (lambda X: W * X * W), W


def hypercharge_split():
    """Charges of the off-diagonal E_ij under Y = diag(-1/3,-1/3,-1/3,1/2,1/2)
    for the W-odd generators."""
    Y = [Fr(-1, 3)] * 3 + [Fr(1, 2)] * 2
    odd = {}
    for i in range(N):
        for j in range(N):
            if i != j and ((i < 3) != (j < 3)):
                qq = Y[i] - Y[j]
                odd[str(qq)] = odd.get(str(qq), 0) + 1
    return odd


ENRIQUES = {"h_O": [1, 0, 0], "h_eps": [0, 0, 1], "h0_K": 0, "h0_K_eps": 1,
            "K3_cover_h0i": [1, 0, 1]}


def bulk_counts(plus, minus):
    hO, he = ENRIQUES["h_O"], ENRIQUES["h_eps"]
    vectors = plus * hO[0] + minus * he[0]
    chirals = plus * (hO[1] + ENRIQUES["h0_K"]) + minus * (he[1] + ENRIQUES["h0_K_eps"])
    return {"vectors": vectors, "chirals": chirals}


def main():
    B = sl_basis()
    th_o, J = outer_theta()
    th_i, W = inner_theta()
    To = twist_matrix(th_o, B)
    Ti = twist_matrix(th_i, B)
    po, mo = eigen_split(To)
    pi_, mi = eigen_split(Ti)
    dim_o, rk_o = rank_of_fixed_algebra(th_o, B)
    dim_i, rk_i = rank_of_fixed_algebra(th_i, B)
    # Cartan action of the outer twist: diag(h) -> -reverse(diag(h))
    h = sp.symbols("h0:5")
    Hd = sp.diag(*h)
    img = th_o(Hd)
    cartan_rev = all(sp.expand(img[k, k] + h[N - 1 - k]) == 0 for k in range(N))
    enr_ok = [a + b for a, b in zip(ENRIQUES["h_O"], ENRIQUES["h_eps"])] == ENRIQUES["K3_cover_h0i"]
    fl = read_json("t2_flux.json")
    res = {
        "outer_twist": {"J_symmetric": J == J.T, "theta_involution": To * To == sp.eye(24),
                        "ad_plus": po, "ad_minus": mo, "fixed_algebra_dim": dim_o,
                        "fixed_algebra_rank": rk_o, "cartan_action_reverses_and_negates": cartan_rev,
                        "bulk": bulk_counts(po, mo),
                        "interpretation": "so(5) = sp(2) vector multiplet plus 14 chiral "
                                          "multiplets in the 14 of so(5) (traceless symmetric)"},
        "inner_twist": {"theta_involution": Ti * Ti == sp.eye(24), "ad_plus": pi_, "ad_minus": mi,
                        "fixed_algebra_dim": dim_i, "fixed_algebra_rank": rk_i,
                        "odd_generator_hypercharges": hypercharge_split(),
                        "bulk": bulk_counts(pi_, mi),
                        "interpretation": "SU(3)xSU(2)xU(1) vectors plus one (3,2)_{-5/6} + "
                                          "(3bar,2)_{5/6} vector-like pair, as in 1206.6132"},
        "enriques_cohomology": ENRIQUES, "enriques_consistent_with_K3_cover": enr_ok,
        "geometry_forces_outer": not fl["weights"]["delta_in_weyl_group"],
        "two_section_translation_removes_exotics": False,
        "reason_exotics_persist": "h^0(S, K eps) = h^0(S, O) = 1 is topological on an Enriques "
                                  "surface and does not depend on the fibration's sections; "
                                  "the section exchange only turns the inner twist into the "
                                  "outer one, which also breaks SU(5) to sp(2)",
        "parity_and_higgs": {
            "u1_x_on_quotient": "projected out: beta4 sends the Mordell-Weil generator "
                                "tau - zeta to zeta - tau; at most a Z2 remnant of the "
                                "bisection survives (Morrison-Taylor 1404.1527, CITED)",
            "r_parity_z4r": "CITED only (1908.01913 lines 164-178: U(1)_X charges 10: +1, "
                            "5bar: -3, Higgs: +-2; Z4^R in the semi-stable limit); not derived "
                            "on the quotient because the quotient carries no SU(5) or SM multiplets",
            "lqd_lle_udd": "not applicable: no SM gauge group on the quotient",
            "dimension_5": "not applicable",
            "doublet_triplet_splitting": "not applicable: so(5) contains no su(3)+su(2)",
            "N_H": "not applicable", "mu_term": "not applicable"},
    }
    write_json("t3_spectrum.json", res)
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(main(), indent=1, sort_keys=True)[:3000])
