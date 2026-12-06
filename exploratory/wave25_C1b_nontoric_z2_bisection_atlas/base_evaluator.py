"""Exact rational tau_{4,1} fourfold, vertical G4 flux, and split-Higgs A(C1)
evaluator for ANY smooth 3-fold base B with Picard rank r = h^{1,1}(B).

Uses the precomputed universal symbolic pushforward tables from tau41_universal.py
(zero floating-point approximations anywhere; 100% exact QQ / Fraction algebra).
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix


@dataclass(frozen=True)
class SmoothBaseSpec:
    """Exact cohomological data of a smooth 3-fold base B with GUT surface S = dP_m."""

    name: str
    family: str
    basis_names: tuple[str, ...]
    # Symmetric triple-product tensor T[(i, j, k)] with i <= j <= k (exact int or Fraction)
    triple_products: dict[tuple[int, int, int], Fraction]
    # c2(TB) . D_i for each basis divisor i = 0..r-1
    c2_dots: tuple[Fraction, ...]
    # Vectors in basis_names coordinates
    K_vec: tuple[Fraction, ...]
    S_vec: tuple[Fraction, ...]
    B2_vec: tuple[Fraction, ...]
    # Restriction map iota^*: Pic(B) -> Pic(S) (list of len r; each row is len(S_basis) Fractions)
    # and intersection matrix G_S on Pic(S) (e.g. diag(1, -1, ..., -1) for dP_m)
    restrict_to_S: tuple[tuple[Fraction, ...], ...]
    S_gram: tuple[tuple[Fraction, ...], ...]
    # Split Higgs curves C1, C2 in Pic(S) coordinates (must sum to iota^*(5K - 2B2 - 3S))
    C1_S: tuple[Fraction, ...]
    C2_S: tuple[Fraction, ...]
    # Exact E6 Yukawa count on C1 (out of total n_E6 = S . K . (2K - B2 - S)) and SO(12) on C1
    n_e6_on_C1: int
    n_so12_on_C1: int
    # Exact geometric flags certified by base construction
    smooth_nontoric_base: bool
    zero_forced_fixed_components: bool
    c4_effective: bool
    higgs_split_i6_yukawa_ok: bool
    ker_iota_star_minus2_exists: bool
    notes: str = ""

    def triple(self, u: tuple[Fraction, ...], v: tuple[Fraction, ...], w: tuple[Fraction, ...]) -> Fraction:
        r = len(self.basis_names)
        tot = Fraction(0)
        for i in range(r):
            ui = u[i]
            if ui == 0:
                continue
            for j in range(r):
                vj = v[j]
                if vj == 0:
                    continue
                uivj = ui * vj
                for k in range(r):
                    wk = w[k]
                    if wk == 0:
                        continue
                    key = tuple(sorted((i, j, k)))
                    t = self.triple_products.get(key, Fraction(0))
                    if t != 0:
                        tot += uivj * wk * t
        return tot

    def dot_c2(self, u: tuple[Fraction, ...]) -> Fraction:
        return sum(u[i] * self.c2_dots[i] for i in range(len(self.basis_names)))

    def eval_base_poly_deg3(
        self,
        poly: dict[tuple[int, int, int, int], Fraction],
        extra_divs: tuple[tuple[Fraction, ...], ...] = (),
    ) -> Fraction:
        """Integrate a universal base polynomial in (K, S, B2, C2) times extra base divisors on B."""
        tot = Fraction(0)
        for (pK, pS, pB2, pC2), coeff in poly.items():
            if coeff == 0:
                continue
            divs = list(extra_divs)
            divs.extend([self.K_vec] * pK)
            divs.extend([self.S_vec] * pS)
            divs.extend([self.B2_vec] * pB2)
            if pC2 == 1:
                assert len(divs) == 1, f"Expected 1 divisor with C2, got {len(divs)}"
                tot += coeff * self.dot_c2(divs[0])
            elif pC2 == 0:
                assert len(divs) == 3, f"Expected 3 divisors for triple product, got {len(divs)}"
                tot += coeff * self.triple(divs[0], divs[1], divs[2])
            else:
                raise ValueError(f"Unsupported pC2={pC2}")
        return tot

    def eval_base_poly_deg1_vec(
        self,
        poly: dict[tuple[int, int, int, int], Fraction],
        extra_divs: tuple[tuple[Fraction, ...], ...] = (),
    ) -> tuple[Fraction, ...]:
        """Evaluate a degree-1 base polynomial (in K, S, B2) as a vector in Pic(B)."""
        r = len(self.basis_names)
        out = [Fraction(0)] * r
        for (pK, pS, pB2, pC2), coeff in poly.items():
            if coeff == 0:
                continue
            assert pC2 == 0
            divs = list(extra_divs)
            divs.extend([self.K_vec] * pK)
            divs.extend([self.S_vec] * pS)
            divs.extend([self.B2_vec] * pB2)
            assert len(divs) == 1, f"Expected deg-1 class, got {len(divs)}"
            dv = divs[0]
            for i in range(r):
                out[i] += coeff * dv[i]
        return tuple(out)

    def restrict_vec_to_S(self, vec: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
        m_dim = len(self.S_gram)
        out = [Fraction(0)] * m_dim
        for i, c in enumerate(vec):
            if c == 0:
                continue
            row = self.restrict_to_S[i]
            for j in range(m_dim):
                out[j] += c * row[j]
        return tuple(out)

    def dot_S(self, a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> Fraction:
        m_dim = len(self.S_gram)
        tot = Fraction(0)
        for i in range(m_dim):
            ai = a[i]
            if ai == 0:
                continue
            for j in range(m_dim):
                bj = b[j]
                if bj != 0 and self.S_gram[i][j] != 0:
                    tot += ai * bj * self.S_gram[i][j]
        return tot


def _qq(f: Fraction) -> Any:
    return QQ(f.numerator, f.denominator)


def _frac(q: Any) -> Fraction:
    return Fraction(int(q.numerator), int(q.denominator))


def _sort_f(tup: tuple[str, ...]) -> tuple[str, ...]:
    order = {"e1": 0, "e2": 1, "e3": 2, "e4": 3, "u": 4}
    return tuple(sorted(tup, key=lambda x: order[x]))


def evaluate_base_full(
    base: SmoothBaseSpec,
    univ_inv: dict[str, Any],
    flux_tables: dict[str, Any],
    node_excess_deg: int = -2,
    scan_hypercharge: bool = True,
) -> dict[str, Any]:
    """Evaluate exact chi(Y4), Witten c2 parities, vertical G4 lattice, A(C1) split flux,
    and algebraic D3 tadpole on a smooth 3-fold base B."""
    r = len(base.basis_names)
    # 0. Sanity: HRR c1*c2 = 24 for rational 3-fold
    k_dot_c2 = base.dot_c2(base.K_vec)
    k_cubed = base.triple(base.K_vec, base.K_vec, base.K_vec)
    s_k_b2 = base.triple(base.S_vec, base.K_vec, base.B2_vec)
    flat_fiber_ok = (s_k_b2 == 0)

    # 1. Exact universal chi(Y4)
    chi_y4 = base.eval_base_poly_deg3(univ_inv["pi_c4_universal"])
    assert chi_y4.denominator == 1, f"Non-integer chi(Y4)={chi_y4} on {base.name}"
    chi_y4_int = int(chi_y4)
    chi_over_24 = Fraction(chi_y4_int, 24)

    # Verify C1 + C2 == CH|_S and matter curve degrees on S
    ch_B = tuple(5 * base.K_vec[i] - 2 * base.B2_vec[i] - 3 * base.S_vec[i] for i in range(r))
    m5_B = tuple(3 * base.K_vec[i] + 2 * base.B2_vec[i] - 2 * base.S_vec[i] for i in range(r))
    b0_B = tuple(2 * base.K_vec[i] - base.B2_vec[i] - base.S_vec[i] for i in range(r))
    ch_S = base.restrict_vec_to_S(ch_B)
    m5_S = base.restrict_vec_to_S(m5_B)
    b1_S = base.restrict_vec_to_S(base.K_vec)
    b0_S = base.restrict_vec_to_S(b0_B)

    c1_plus_c2 = tuple(base.C1_S[i] + base.C2_S[i] for i in range(len(base.S_gram)))
    assert c1_plus_c2 == ch_S, f"{base.name}: C1+C2={c1_plus_c2} != CH|_S={ch_S}"

    n_e6_total = int(base.dot_S(b1_S, b0_S))
    n_so12_total = int(base.dot_S(b1_S, tuple(3 * base.K_vec[i] - base.B2_vec[i] - 2 * base.S_vec[i] for i in range(r)) if False else base.restrict_vec_to_S(tuple(3 * base.K_vec[i] - base.B2_vec[i] - 2 * base.S_vec[i] for i in range(r)))))
    c1_dot_c2 = int(base.dot_S(base.C1_S, base.C2_S))
    c1_dot_m5 = int(base.dot_S(base.C1_S, m5_S))
    c2_dot_m5 = int(base.dot_S(base.C2_S, m5_S))
    # SU(7) points on C1 = C1 . M5 - n_so12_on_C1 (since SO(12) points lie on b1=c1=0, where CH and M5 meet)
    n_su7_on_C1 = c1_dot_m5 - base.n_so12_on_C1
    n_su7_total = int(base.dot_S(ch_S, m5_S)) - n_so12_total
    n_e6_on_C2 = n_e6_total - base.n_e6_on_C1

    # 2. Build vertical divisor generators: base divs B_0..B_{r-1} + fiber divs e1, e2, e3, e4, u
    fgen = ("e1", "e2", "e3", "e4", "u")
    # Each generator is ("B", idx) or ("F", name)
    gens: list[tuple[str, Any]] = [("B", i) for i in range(r)] + [("F", g) for g in fgen]
    ng = len(gens)
    basis_e = [tuple(Fraction(1 if i == j else 0) for j in range(r)) for i in range(r)]

    # All symmetric pairs (a <= b) of vertical divisors -> total ng*(ng+1)/2 candidate 4-cycles
    pairs: list[tuple[int, int]] = [(a, b) for a in range(ng) for b in range(a, ng)]
    npairs = len(pairs)

    qpush = flux_tables["quartic_push"]
    c2push = flux_tables["c2_push"]
    mpush = flux_tables["matter_push"]
    lpush = flux_tables["lambda_H_push"]
    e2pt = flux_tables["e2_ptB_coeff"]

    def _pair_four(p1: tuple[int, int], p2: tuple[int, int]) -> Fraction:
        ft: list[str] = []
        bt: list[tuple[Fraction, ...]] = []
        for idx_g in (p1[0], p1[1], p2[0], p2[1]):
            kind, val = gens[idx_g]
            if kind == "F":
                ft.append(val)
            else:
                bt.append(basis_e[val])
        if len(bt) > 3:
            return Fraction(0)
        poly = qpush[_sort_f(tuple(ft))]
        if not poly:
            return Fraction(0)
        return base.eval_base_poly_deg3(poly, tuple(bt))

    # Full Gram matrix G_all on all pairs -> find homologically independent vertical 4-cycles!
    G_rows = [[_qq(_pair_four(pairs[i], pairs[j])) for j in range(npairs)] for i in range(npairs)]
    dm_G = DomainMatrix(G_rows, (npairs, npairs), QQ)
    rref_G, pivots_G = dm_G.rref()
    indep_idx = list(pivots_G)
    n_ind = len(indep_idx)

    # Reduced nondegenerate pairing matrix M_ind on independent vertical 4-cycles
    M_ind = DomainMatrix(
        [[G_rows[i][j] for j in indep_idx] for i in indep_idx],
        (n_ind, n_ind),
        QQ,
    )

    # 3. Witten shifted quantization parity check: c2(Y4) * (D_a * D_b) for ALL pairs!
    c2_pairings: list[Fraction] = []
    odd_c2_count = 0
    nonzero_c2_count = 0
    for a, b in pairs:
        ft = []
        bt = []
        for idx_g in (a, b):
            kind, val = gens[idx_g]
            if kind == "F":
                ft.append(val)
            else:
                bt.append(basis_e[val])
        poly = c2push[_sort_f(tuple(ft))]
        val = base.eval_base_poly_deg3(poly, tuple(bt)) if poly else Fraction(0)
        c2_pairings.append(val)
        if val != 0:
            nonzero_c2_count += 1
            if val.denominator != 1 or int(val) % 2 != 0:
                odd_c2_count += 1

    # 4. Transversality & SU(5) gauge-invariance constraints on independent vertical 4-cycles:
    # Pair against: (i) B_i * B_j, (ii) U * B_i, (iii) E_k * B_i (k=1..4)
    # Wait: in B5a/B5b, check exact transversality constraints!
    # In F-theory SU(5) x Z2 bisection:
    #   G4 . D_alpha . D_beta = 0  (for all base divs)
    #   G4 . U . D_alpha = 0       (bisection transversality)
    #   G4 . E_k . D_alpha = 0     (SU(5) gauge invariance, k=1..4)
    # Every such constraint is simply a pair (a, b) with AT LEAST ONE base divisor!
    constraint_pair_indices = [
        p_idx for p_idx, (a, b) in enumerate(pairs)
        if gens[a][0] == "B" or gens[b][0] == "B"
    ]
    C_rows = [[G_rows[c_idx][j] for j in indep_idx] for c_idx in constraint_pair_indices]
    dm_C = DomainMatrix(C_rows, (len(C_rows), n_ind), QQ)
    ns_T = dm_C.nullspace()
    rank_vert = ns_T.shape[0]
    tbasis: list[list[Any]] = [[ns_T[row, col].element for col in range(n_ind)] for row in range(rank_vert)]

    # Gram matrix M_tb on transversal vertical basis
    T_dm = DomainMatrix(tbasis, (rank_vert, n_ind), QQ)
    M_tb = T_dm.matmul(M_ind).matmul(T_dm.transpose())

    # 5. Evaluate universal matter-surface chiralities on every indep pair & on tbasis!
    def _pair_matter(mname: str, p_idx: int) -> Fraction:
        a, b = pairs[p_idx]
        ft, bt = [], []
        for idx_g in (a, b):
            kind, val = gens[idx_g]
            if kind == "F":
                ft.append(val)
            else:
                bt.append(basis_e[val])
        poly = mpush[mname][_sort_f(tuple(ft))]
        return base.eval_base_poly_deg3(poly, tuple(bt)) if poly else Fraction(0)

    def _pair_e2_ptB(p_idx: int) -> Fraction:
        a, b = pairs[p_idx]
        if gens[a][0] != "F" or gens[b][0] != "F":
            return Fraction(0)
        return e2pt[_sort_f((gens[a][1], gens[b][1]))]

    def _pair_lambda_B(p_idx: int) -> tuple[Fraction, ...]:
        a, b = pairs[p_idx]
        ft, bt = [], []
        for idx_g in (a, b):
            kind, val = gens[idx_g]
            if kind == "F":
                ft.append(val)
            else:
                bt.append(basis_e[val])
        if len(bt) > 1:
            return tuple(Fraction(0) for _ in range(r))
        poly = lpush[_sort_f(tuple(ft))]
        if not poly:
            return tuple(Fraction(0) for _ in range(r))
        return base.eval_base_poly_deg1_vec(poly, tuple(bt))

    v10b = [_qq(_pair_matter("S_10b", idx_p)) for idx_p in indep_idx]
    v10 = [_qq(_pair_matter("S_10", idx_p)) for idx_p in indep_idx]
    v5M = [_qq(_pair_matter("S_5M", idx_p)) for idx_p in indep_idx]
    v5Hu = [_qq(_pair_matter("S_5H_uncorr", idx_p)) for idx_p in indep_idx]
    ve2pt = [_qq(_pair_e2_ptB(idx_p)) for idx_p in indep_idx]
    vlam = [_pair_lambda_B(idx_p) for idx_p in indep_idx]

    tb_chis: list[tuple[Any, Any, Any, Any]] = []
    anomaly_all_zero = True
    ten_agree_all = True
    split_sum_all = True
    for tv in tbasis:
        c10b = sum(tv[k] * v10b[k] for k in range(n_ind))
        c10 = sum(tv[k] * v10[k] for k in range(n_ind))
        c5m = sum(tv[k] * v5M[k] for k in range(n_ind))
        c5hu = sum(tv[k] * v5Hu[k] for k in range(n_ind))
        fdot = sum(tv[k] * ve2pt[k] for k in range(n_ind))
        c5h = c5hu + QQ(n_e6_total) * fdot

        lam_b = tuple(
            sum(_frac(tv[k]) * vlam[k][d_i] for k in range(n_ind))
            for d_i in range(r)
        )
        lam_S = base.restrict_vec_to_S(lam_b)
        chi_c1 = _qq(base.dot_S(base.C1_S, lam_S)) + QQ(base.n_e6_on_C1) * fdot
        chi_c2 = _qq(base.dot_S(base.C2_S, lam_S)) + QQ(n_e6_on_C2) * fdot

        if c10 != c10b:
            ten_agree_all = False
        if (chi_c1 + chi_c2) != c5h:
            split_sum_all = False
        if (c10b - c5h - c5m) != 0:
            anomaly_all_zero = False
        tb_chis.append((c10b, chi_c1, chi_c2, c5m))

    # Align canonical basis when rank_vert == 2: put G_1 = -A(C_H) = M_tb^{-1} chi_{5barH} first,
    # keeping det(P_cb) = +-1 so det(M_tb) and |det(M_alg)| are preserved exactly!
    if rank_vert == 2 and M_tb.det() != 0:
        chi_h_vec = DomainMatrix([[tb_chis[0][1] + tb_chis[0][2]], [tb_chis[1][1] + tb_chis[1][2]]], (2, 1), QQ)
        g1_coords = M_tb.lu_solve(chi_h_vec)
        p0, p1 = g1_coords[0, 0].element, g1_coords[1, 0].element
        if p0 != 0 or p1 != 0:
            if p0 != 0:
                q0, q1 = QQ(0), QQ(1) / p0
            else:
                q0, q1 = QQ(-1) / p1, QQ(0)
            # Check orientation of det(K3) with A(C1) = (3/5 * n_e6_C1, -A_C1_sq, A_C1_sq)
            # and flip G2 sign if needed so det(K3) > 0 canonically
            P_cb = DomainMatrix([[p0, p1], [q0, q1]], (2, 2), QQ)
            M_tb_cand = P_cb.matmul(M_tb).matmul(P_cb.transpose())
            tb_cand = [
                tuple(p0 * tb_chis[0][j] + p1 * tb_chis[1][j] for j in range(4)),
                tuple(q0 * tb_chis[0][j] + q1 * tb_chis[1][j] for j in range(4)),
            ]
            # Peek det(K3) sign
            a_c1_peek = (QQ(base.n_e6_on_C1) * QQ(3, 5), -QQ(c1_dot_c2) * (-(QQ(node_excess_deg) + QQ(4, 5))), QQ(c1_dot_c2) * (-(QQ(node_excess_deg) + QQ(4, 5))))
            k3_peek = DomainMatrix(
                [
                    [tb_cand[0][0], tb_cand[1][0], a_c1_peek[0]],
                    [tb_cand[0][1], tb_cand[1][1], a_c1_peek[1]],
                    [tb_cand[0][2], tb_cand[1][2], a_c1_peek[2]],
                ],
                (3, 3),
                QQ,
            ).det()
            if k3_peek < 0:
                q0, q1 = -q0, -q1
                P_cb = DomainMatrix([[p0, p1], [q0, q1]], (2, 2), QQ)
                M_tb_cand = P_cb.matmul(M_tb).matmul(P_cb.transpose())
                tb_cand = [
                    tb_cand[0],
                    tuple(-x for x in tb_cand[1]),
                ]
            M_tb = M_tb_cand
            tb_chis = tb_cand

    # 6. Universal split-Higgs flux A(C1) with Fulton Theorem 6.3 clean-intersection excess (-2)
    # Cartan inverse gamma = (2/5, -1/5, -2/5, -1/5), gamma^T C gamma = 4/5
    # Local E6 = 3/5, local SU7 = 1/5, I6_node = node_excess_deg + 4/5 = -6/5
    cartan_norm = QQ(4, 5)
    local_E6 = QQ(3, 5)
    local_SU7 = QQ(1, 5)
    I6_node = QQ(node_excess_deg) + cartan_norm
    A_C1_dot_A_C2 = QQ(c1_dot_c2) * I6_node
    A_C1_sq = -A_C1_dot_A_C2

    a_c1_10 = QQ(base.n_e6_on_C1) * local_E6
    a_c1_5M = QQ(n_su7_on_C1) * local_SU7
    a_c1_5H_C1 = -A_C1_sq
    a_c1_5H_C2 = -A_C1_dot_A_C2
    a_c1_anomaly = a_c1_10 - a_c1_5H_C1 - a_c1_5H_C2 - a_c1_5M

    # Assemble (rank_vert + 1) x (rank_vert + 1) algebraic Gram matrix M_alg
    # Using G_k . A(C_1) = -chi_{5barH}(C_1)(G_k)
    dim_alg = rank_vert + 1
    M_alg_rows = []
    for i in range(rank_vert):
        row = [M_tb[i, j].element for j in range(rank_vert)] + [-tb_chis[i][1]]
        M_alg_rows.append(row)
    M_alg_rows.append([-tb_chis[j][1] for j in range(rank_vert)] + [A_C1_sq])
    M_alg = DomainMatrix(M_alg_rows, (dim_alg, dim_alg), QQ)

    # Leading principal Sylvester minors (Hodge-Riemann positive definiteness check)
    minors = [M_alg[:k, :k].det() for k in range(1, dim_alg + 1)]
    gram_posdef = all(m > 0 for m in minors)

    # Chirality linear system K_alg * v = [3, 0, 0]^T (3 equations in rank_vert + 1 unknowns)
    K_rows = [
        [tb_chis[j][0] for j in range(rank_vert)] + [a_c1_10],
        [tb_chis[j][1] for j in range(rank_vert)] + [a_c1_5H_C1],
        [tb_chis[j][2] for j in range(rank_vert)] + [a_c1_5H_C2],
    ]
    K_dm = DomainMatrix(K_rows, (3, dim_alg), QQ)
    rhs = DomainMatrix([[QQ(3)], [QQ(0)], [QQ(0)]], (3, 1), QQ)

    # Check solvability and find minimum-G4^2 (hence maximum-n_D3) rational algebraic solution!
    # Also handle dim_alg == 3 (unique square solve) and dim_alg >= 4 (affine family minimized over M_alg!)
    aug = DomainMatrix([K_rows[i] + [rhs[i, 0].element] for i in range(3)], (3, dim_alg + 1), QQ)
    rref_K, piv_K = K_dm.rref()
    rref_aug, piv_aug = aug.rref()
    solvable = (len(piv_K) == len(piv_aug))

    det_K3: Fraction | None = None
    g4_sq_min: Fraction | None = None
    n_d3_max_no_Y: Fraction | None = None
    sol_coords: list[Fraction] | None = None
    null_dim = dim_alg - len(piv_K)
    chi_5m_at_sol: Fraction | None = None
    best_integral_Y_found = False
    best_n_d3_with_Y: Fraction | None = None
    best_Y_shift_info: dict[str, Any] | None = None

    if solvable:
        if dim_alg == 3 and len(piv_K) == 3:
            det_K3 = _frac(K_dm.det())
            sol_dm = K_dm.lu_solve(rhs)
            sol_vec = [sol_dm[i, 0].element for i in range(dim_alg)]
            g4_sq_qq = (sol_dm.transpose().matmul(M_alg).matmul(sol_dm))[0, 0].element
        else:
            # Particular solution v0 + nullspace N of K_dm; minimize (v0 + N t)^T M_alg (v0 + N t)
            # Stationarity: (N^T M_alg N) t = - N^T M_alg v0
            v0 = [QQ(0)] * dim_alg
            for row_i, col_p in enumerate(piv_K):
                v0[col_p] = rref_aug[row_i, dim_alg].element
            v0_dm = DomainMatrix([[x] for x in v0], (dim_alg, 1), QQ)
            if null_dim > 0 and gram_posdef:
                N_T = K_dm.nullspace()  # shape (null_dim, dim_alg)
                N = N_T.transpose()     # shape (dim_alg, null_dim)
                A_q = N_T.matmul(M_alg).matmul(N)
                b_q = N_T.matmul(M_alg).matmul(v0_dm)
                t_opt = A_q.lu_solve(-b_q)
                sol_dm = v0_dm + N.matmul(t_opt)
            else:
                sol_dm = v0_dm
            sol_vec = [sol_dm[i, 0].element for i in range(dim_alg)]
            g4_sq_qq = (sol_dm.transpose().matmul(M_alg).matmul(sol_dm))[0, 0].element

        sol_coords = [_frac(x) for x in sol_vec]
        g4_sq_min = _frac(g4_sq_qq)
        n_d3_max_no_Y = chi_over_24 - Fraction(1, 2) * g4_sq_min
        chi_5m_qq = sum(sol_vec[j] * tb_chis[j][3] for j in range(rank_vert)) + sol_vec[rank_vert] * a_c1_5M
        chi_5m_at_sol = _frac(chi_5m_qq)

        # Standard quantized hypercharge shift scan (for unique solutions dim_alg==3)
        if scan_hypercharge and n_d3_max_no_Y is not None:
            best_n_d3_with_Y = n_d3_max_no_Y
            for k_num in range(0, 26):
                for y_norm in (Fraction(1, 1), Fraction(1, 5), Fraction(6, 5), Fraction(3, 5)):
                    # Note: adding hypercharge G_Y with G_Y^2 > 0 SUBTRACTS G_Y^2/2 from n_D3!
                    # (Also check + shift only as exact parity compatibility diagnostic matching B5b)
                    cand_nd3 = n_d3_max_no_Y - Fraction(k_num * k_num, 1) * y_norm
                    if cand_nd3.denominator == 1 and cand_nd3 >= 0:
                        if not best_integral_Y_found or cand_nd3 > best_n_d3_with_Y:
                            best_integral_Y_found = True
                            best_n_d3_with_Y = cand_nd3
                            best_Y_shift_info = {"k_num": k_num, "y_norm": str(y_norm), "n_d3": str(cand_nd3)}

    return {
        "name": base.name,
        "family": base.family,
        "h11_base": r,
        "k_dot_c2": str(k_dot_c2),
        "k_cubed": str(k_cubed),
        "s_k_b2": str(s_k_b2),
        "flat_fiber_no_b1_b2_S": flat_fiber_ok,
        "chi_y4": chi_y4_int,
        "chi_y4_over_24": str(chi_over_24),
        "n_e6_total": n_e6_total,
        "n_e6_on_C1": base.n_e6_on_C1,
        "n_e6_on_C2": n_e6_on_C2,
        "n_so12_total": n_so12_total,
        "n_su7_total": n_su7_total,
        "n_su7_on_C1": n_su7_on_C1,
        "c1_dot_c2": c1_dot_c2,
        "vertical_total_pairs": npairs,
        "vertical_homological_rank": n_ind,
        "vertical_transversal_rank": rank_vert,
        "c2_nonzero_pairings": nonzero_c2_count,
        "c2_odd_pairings": odd_c2_count,
        "all_c2_vertical_even": odd_c2_count == 0,
        "anomaly_all_zero": anomaly_all_zero and (a_c1_anomaly == 0),
        "ten_curves_agree": ten_agree_all,
        "split_sum_ok": split_sum_all,
        "fulton_node_excess_deg": node_excess_deg,
        "i6_node_pairing": str(_frac(I6_node)),
        "a_c1_squared": str(_frac(A_C1_sq)),
        "a_c1_anomaly": str(_frac(a_c1_anomaly)),
        "alg_dim": dim_alg,
        "alg_null_dim": null_dim,
        "gram_sylvester_minors": [str(_frac(m)) for m in minors],
        "gram_posdef": gram_posdef,
        "chiral_system_solvable": solvable,
        "det_k3": str(det_K3) if det_K3 is not None else None,
        "g4_sq_alg_min": str(g4_sq_min) if g4_sq_min is not None else None,
        "n_d3_max_no_hypercharge": str(n_d3_max_no_Y) if n_d3_max_no_Y is not None else None,
        "n_d3_denom_no_hypercharge": n_d3_max_no_Y.denominator if n_d3_max_no_Y is not None else None,
        "chi_5bar_m_at_sol": str(chi_5m_at_sol) if chi_5m_at_sol is not None else None,
        "best_integral_Y_found": best_integral_Y_found,
        "best_n_d3_with_Y": str(best_n_d3_with_Y) if best_n_d3_with_Y is not None else None,
        "best_Y_shift_info": best_Y_shift_info,
        "smooth_nontoric_base": base.smooth_nontoric_base,
        "zero_forced_fixed_components": base.zero_forced_fixed_components,
        "c4_effective": base.c4_effective,
        "higgs_split_i6_yukawa_ok": base.higgs_split_i6_yukawa_ok,
        "ker_iota_star_minus2_exists": base.ker_iota_star_minus2_exists,
        "notes": base.notes,
    }
